"""Find the highest-resolution post-op CT in an Imaging/ folder.

Steps
  1. Pair every NIfTI with its JSON sidecar (dcm2niix output).
  2. Reject series that are not usable CTs (wrong modality, MR overlays
     mislabelled as CT, coronal/sagittal reformats, too few slices).
  3. Rank the rest by voxel volume (smaller = higher resolution) and walk down
     the list, loading each CT to check it actually shows electrode metal.
  4. If several CTs tie on resolution, fit the .pom contacts to each and keep
     the one they fit best (the CT they were placed on fits to ~0.3 mm).
Every series and the reason it was kept or dropped goes into the returned table.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import nibabel as nib
import numpy as np
import pandas as pd

from preprocessing import CT, FitResult, load_ct
from registration import fit_pom_to_ct

MIN_SLICES = 100          # a full head at <= 1 mm slices
MIN_METAL_VOXELS = 1000   # fewer bright voxels than this = no implanted electrodes
TIE_TOLERANCE = 0.01      # voxel volumes within 1 % count as the same resolution


class NoUsableCT(RuntimeError):
    """Raised when no series qualifies; carries the candidates table for reporting."""

    def __init__(self, message: str, table: pd.DataFrame):
        super().__init__(message)
        self.table = table


def _stem(path: Path) -> str:
    return re.sub(r"\.nii(\.gz)?$", "", path.name)


def find_sidecar(nifti: Path) -> Path | None:
    """Exact-name JSON first, else '<prefix>_*_<series>.json' (e.g. hn005a_4 -> hn005a_Bra_routine_wo_4)."""
    stem = _stem(nifti)
    exact = nifti.with_name(stem + ".json")
    if exact.exists():
        return exact
    prefix, _, series = stem.partition("_")
    if series:
        matches = sorted(nifti.parent.glob(f"{prefix}_*_{series}.json"))
        if len(matches) == 1:
            return matches[0]
    return None


def _describe(nifti: Path) -> dict:
    """Header-only facts about one series (no voxel data loaded)."""
    sidecar = find_sidecar(nifti)
    meta = json.loads(sidecar.read_text()) if sidecar else {}
    img = nib.load(str(nifti))
    zooms = np.asarray(img.header.get_zooms()[:3], float)
    # which world axis the 3rd (slice) array axis points along: 2 = superior = axial
    slice_axis = int(np.argmax(np.abs(img.affine[:3, 2])))
    return {
        "nifti": nifti.name,
        "sidecar": sidecar.name if sidecar else "",
        "modality": meta.get("Modality", ""),
        "image_type": " ".join(meta.get("ImageType", [])),
        "series_description": meta.get("SeriesDescription", ""),
        "protocol": meta.get("ProtocolName", ""),
        "shape": "x".join(str(s) for s in img.shape[:3]),
        "n_slices": int(img.shape[2]) if len(img.shape) > 2 else 1,
        "voxel_mm": "x".join(f"{z:.3f}" for z in zooms),
        "voxel_volume_mm3": float(np.prod(zooms)),
        "slice_axis_is_axial": slice_axis == 2,
    }


def _rejection_reason(row: dict) -> str | None:
    if not row["sidecar"]:
        return "no JSON sidecar"
    if row["modality"] != "CT":
        return f"modality {row['modality'] or 'unknown'}"
    if "locali" in row["series_description"].lower():
        return "electrode-localization overlay (MR image)"
    if any(t in row["image_type"] for t in ("CORONAL", "SAGITTAL")) or not row["slice_axis_is_axial"]:
        return "coronal/sagittal reformat"
    if row["n_slices"] < MIN_SLICES:
        return f"only {row['n_slices']} slices"
    return None


def select_ct(imaging_dir: str | Path, pom: pd.DataFrame | None, metal_hu: float = 2500.0):
    """Return (chosen CT, its FitResult or None, table of all series with status)."""
    rows = []
    for nifti in sorted(Path(imaging_dir).glob("*.nii*")):
        try:
            row = _describe(nifti)
        except Exception as err:  # unreadable file: record and move on
            rows.append({"nifti": nifti.name, "status": "rejected", "reason": f"unreadable: {err}"})
            continue
        reason = _rejection_reason(row)
        row.update(status="rejected" if reason else "candidate", reason=reason or "")
        rows.append(row)
    table = pd.DataFrame(rows)

    candidates = table[table["status"] == "candidate"].sort_values("voxel_volume_mm3")
    if candidates.empty:
        raise NoUsableCT(f"No usable CT found in {imaging_dir}", table)

    # Walk down from the finest resolution, loading CTs only as needed.
    loaded: dict[str, CT] = {}
    best_volume = None
    for idx, row in candidates.iterrows():
        if best_volume is not None and row["voxel_volume_mm3"] > best_volume * (1 + TIE_TOLERANCE):
            table.loc[idx, ["status", "reason"]] = ["not chosen", "lower resolution"]
            continue
        ct = load_ct(Path(imaging_dir) / row["nifti"])
        n_metal = int(np.sum(ct.hu > metal_hu))
        table.loc[idx, "metal_voxels"] = n_metal
        if n_metal < MIN_METAL_VOXELS:
            table.loc[idx, ["status", "reason"]] = ["rejected", "no electrode metal (pre-op?)"]
            continue
        loaded[row["nifti"]] = ct
        best_volume = best_volume or row["voxel_volume_mm3"]

    if not loaded:
        raise NoUsableCT("No candidate CT contains electrode metal", table)

    # Tie-break on how well the .pom contacts sit on each CT's metal.
    fits: dict[str, FitResult] = {}
    if pom is not None:
        for name, ct in loaded.items():
            fits[name] = fit_pom_to_ct(pom, ct, metal_hu)
            idx = table.index[table["nifti"] == name][0]
            table.loc[idx, "fit_median_mm"] = round(fits[name].median_mm, 3)
            table.loc[idx, "fit_within_1mm"] = f"{fits[name].n_within_1mm}/{len(pom)}"
        chosen = min(fits, key=lambda n: fits[n].median_mm)
    else:
        chosen = next(iter(loaded))

    for name in loaded:
        idx = table.index[table["nifti"] == name][0]
        if name == chosen:
            table.loc[idx, ["status", "reason"]] = ["selected", "highest resolution with metal" +
                                                    (", best .pom fit" if len(loaded) > 1 else "")]
        else:
            table.loc[idx, ["status", "reason"]] = ["not chosen", "same resolution, worse .pom fit"]

    order = {"selected": 0, "not chosen": 1, "candidate": 2, "rejected": 3}
    table = table.sort_values(by="status", key=lambda s: s.map(order), kind="stable").reset_index(drop=True)
    return loaded[chosen], fits.get(chosen), table
