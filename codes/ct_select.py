"""Find the scan the .pom contacts belong to.

Places are searched in this order, stopping at the first one with a scan that fits:
  1. CTs in Imaging/ (NIfTI + dcm2niix JSON)
  2. CTs elsewhere in the patient folder (e.g. id/)
  3. CTs still stored as DICOM under Imaging/ (converted to a temporary folder)
  4. 'Electrode Localization' scans in Imaging/: an MRI with the CT's metal merged in

In each place
  a. Series that cannot be the scan are rejected (wrong modality, reformats, too few slices, no metal).
  b. If the contacts already lie on a CT's metal as stored, they were marked on that CT: use it.
  c. Otherwise the contacts are fitted to the finest CTs, then to coarser ones, until one fits.
  d. Equally good scans of one acquisition: highest tube voltage first (least metal glare),
     then no metal-artefact filter, sharpest kernel, most complete JSON.
Every series and the reason it was kept or dropped goes into the returned table.
"""

from __future__ import annotations

import json
import re
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import nibabel as nib
import numpy as np
import pandas as pd

from preprocessing import CT, FitResult, load_ct, n_on_metal_as_stored
from registration import fit_pom_to_ct, fit_to_overlay, pom_matches_ct_grid

MIN_SLICES = 100          # a full head at <= 1 mm slices
MIN_METAL_VOXELS = 1000   # fewer bright voxels than this = no implanted electrodes
TIE_TOLERANCE = 0.01      # voxel volumes within 1 % count as the same resolution
MIN_SHARE = 0.9           # a scan fits if this share of contacts is within 1 mm of metal
TIE_MEDIAN_MM = 0.05      # median distances this close count as equally good
SKIP_FOLDERS = {"voxtool", "freesurfer", "curry", "Imaging"}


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


def is_overlay(description: str) -> bool:
    return "locali" in description.lower()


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
        "n_json_fields": len(meta),
        "is_color": img.get_data_dtype().fields is not None,
    }


def _rejection_reason(row: dict, overlays: bool, need_json: bool) -> str | None:
    if need_json and not row["sidecar"]:
        return "no JSON sidecar"
    if row["sidecar"] and row["modality"] != "CT":
        return f"modality {row['modality'] or 'unknown'}"
    if is_overlay(row["series_description"]) != overlays:
        return "electrode-localization overlay (MR image)" if not overlays else "not an electrode-localization overlay"
    if row["is_color"]:
        return "colour picture"
    if any(t in row["image_type"] for t in ("CORONAL", "SAGITTAL")) or not row["slice_axis_is_axial"]:
        return "coronal/sagittal reformat"
    if row["n_slices"] < MIN_SLICES:
        return f"only {row['n_slices']} slices"
    return None


def _table(niftis: list[Path], root: Path, overlays: bool = False, need_json: bool = True) -> pd.DataFrame:
    rows = []
    for nifti in niftis:
        name = nifti.name if nifti.parent == root else str(nifti.relative_to(root))
        try:
            row = _describe(nifti)
        except Exception as err:  # unreadable file: record and move on
            rows.append({"nifti": name, "path": nifti, "status": "rejected", "reason": f"unreadable: {err}"})
            continue
        reason = _rejection_reason(row, overlays, need_json)
        row.update(nifti=name, path=nifti, status="rejected" if reason else "candidate", reason=reason or "")
        rows.append(row)
    return pd.DataFrame(rows, columns=None if rows else ["nifti", "path", "status", "reason"])


def _fits(fit: FitResult) -> bool:
    return fit.median_mm <= 1.0 and fit.n_within_1mm >= MIN_SHARE * len(fit.dist_mm)


def _preference(row: pd.Series) -> tuple:
    """Sort key for equally good scans of one acquisition (smallest = preferred)."""
    text = row["series_description"]
    kilovolt = [int(v) for v in re.findall(r"(\d+)\s?kV", text)]
    kernel = re.findall(r"[HJQ]r?(\d\d)", text)
    return (-max(kilovolt, default=0), "imar" in text.lower(), -int(kernel[0]) if kernel else 0, -row["n_json_fields"])


def _search_cts(table: pd.DataFrame, pom: pd.DataFrame, metal_hu: float) -> tuple[CT, FitResult] | None:
    """Fill in the table's status and return the CT that fits, or None."""
    def mark(idx, status, reason):
        table.loc[idx, ["status", "reason"]] = [status, reason]

    candidates = table[table["status"] == "candidate"]
    if candidates.empty:
        return None
    candidates = candidates.sort_values("voxel_volume_mm3", kind="stable")

    # b. contacts that already lie on the metal
    cts: dict[int, CT] = {}
    stored = {}
    for idx, row in candidates.iterrows():
        ct = load_ct(row["path"])
        n_metal = int(np.sum(ct.hu > metal_hu))
        table.loc[idx, "metal_voxels"] = n_metal
        if n_metal < MIN_METAL_VOXELS:
            mark(idx, "rejected", "no electrode metal (pre-op?)")
            continue
        cts[idx] = ct
        if pom_matches_ct_grid(pom, ct):
            n = n_on_metal_as_stored(pom, ct, metal_hu)
            table.loc[idx, "on_metal_as_stored"] = f"{n}/{len(pom)}"
            if n >= MIN_SHARE * len(pom):
                stored[idx] = n

    # c. otherwise fit, one resolution at a time from fine to coarse
    volumes = candidates.loc[list(cts), "voxel_volume_mm3"]
    groups = [list(stored)] if stored else []
    left = [i for i in volumes.index if i not in stored]
    while left and not stored:
        finest = volumes[left[0]] * (1 + TIE_TOLERANCE)
        groups.append([i for i in left if volumes[i] <= finest])
        left = [i for i in left if volumes[i] > finest]

    chosen, fits = None, {}
    for group in groups:
        for idx in group:
            try:
                fit = fit_pom_to_ct(pom, cts[idx], metal_hu)
            except ValueError as err:
                mark(idx, "rejected", str(err).split(": ", 1)[-1])
                continue
            fits[idx] = fit
            table.loc[idx, "fit_median_mm"] = round(fit.median_mm, 3)
            table.loc[idx, "fit_within_1mm"] = f"{fit.n_within_1mm}/{len(pom)}"
        good = {i: fits[i] for i in group if i in fits and _fits(fits[i])}
        if good:
            best = min(good, key=lambda i: good[i].median_mm)
            same = [i for i in good if cts[i].shape == cts[best].shape and np.allclose(cts[i].affine, cts[best].affine)
                    and good[i].median_mm <= good[best].median_mm + TIE_MEDIAN_MM]
            chosen = min(same, key=lambda i: _preference(table.loc[i]))
            for i in good:
                mark(i, "not chosen", "same acquisition as the chosen CT" if i in same else "worse .pom fit")
            break
    for i in cts:
        if table.loc[i, "status"] == "candidate":
            mark(i, "not chosen", "contacts do not fit" if i in fits else
                 "contacts were marked on another CT" if stored else "lower resolution")
    if chosen is None:
        return None
    mark(chosen, "selected", "contacts lie on its metal as stored" if stored else "best .pom fit")
    return cts[chosen], fits[chosen]


def _search_overlays(table: pd.DataFrame, pom: pd.DataFrame) -> tuple[CT, FitResult] | None:
    best = None
    for idx, row in table[table["status"] == "candidate"].iterrows():
        scan = load_ct(row["path"])
        try:
            fit = fit_to_overlay(pom, scan)
        except ValueError as err:
            table.loc[idx, ["status", "reason"]] = ["rejected", str(err)]
            continue
        table.loc[idx, "fit_median_mm"] = round(fit.median_mm, 3)
        table.loc[idx, "fit_within_1mm"] = f"{fit.n_within_1mm}/{len(pom)}"
        table.loc[idx, ["status", "reason"]] = ["not chosen", "worse .pom fit" if _fits(fit) else "contacts do not fit"]
        if _fits(fit) and (best is None or (-fit.n_within_1mm, fit.median_mm) < best[0]):
            best = ((-fit.n_within_1mm, fit.median_mm), idx, scan, fit)
    if best is None:
        return None
    table.loc[best[1], ["status", "reason"]] = ["selected", "MRI + CT overlay with the best .pom fit"]
    return best[2], best[3]


def convert_dicoms(folder: Path, out_dir: Path) -> dict[Path, Path]:
    """Convert every DICOM series long enough to be a CT; returns {new NIfTI: its DICOM folder}."""
    count: dict[Path, int] = {}
    for file in folder.rglob("*.dcm"):
        if not file.name.startswith("._"):
            count[file.parent] = count.get(file.parent, 0) + 1
    series = sorted(d for d, n in count.items() if n >= MIN_SLICES)
    if not series:
        return {}
    if shutil.which("dcm2niix") is None:
        print("dcm2niix is not installed: the DICOM scans were not checked")
        return {}

    def run(job):
        i, src = job
        dst = out_dir / f"series{i:03d}"
        dst.mkdir()
        subprocess.run(["dcm2niix", "-z", "y", "-b", "y", "-ba", "y", "-f", "%d_%s", "-o", str(dst), str(src)],
                       check=False, capture_output=True)
        return {nii: src for nii in sorted(dst.glob("*.nii.gz"))}

    with ThreadPoolExecutor(6) as pool:
        return {k: v for part in pool.map(run, enumerate(series)) for k, v in part.items()}


def select_ct(patient_dir: Path, imaging_dir: Path, pom: pd.DataFrame, metal_hu: float, temp_dir: Path):
    """Return (chosen scan, its FitResult, table of all series, DICOM folder it came from or None)."""
    def niftis(folder: Path) -> list[Path]:
        return [p for p in sorted(folder.glob("*.nii*")) if not p.name.startswith("._")]

    imaging = _table(niftis(imaging_dir), imaging_dir)
    tables = [imaging]
    found, dicom = _search_cts(imaging, pom, metal_hu), None

    if found is None:
        others = [p for d in sorted(patient_dir.iterdir()) if d.is_dir() and d.name not in SKIP_FOLDERS for p in niftis(d)]
        tables.append(_table(others, patient_dir, need_json=False))
        found = _search_cts(tables[-1], pom, metal_hu)
    if found is None:
        converted = convert_dicoms(imaging_dir, temp_dir)
        tables.append(_table(list(converted), temp_dir))
        found = _search_cts(tables[-1], pom, metal_hu)
        dicom = converted[found[0].path] if found else None
    if found is None:
        overlays = _table(niftis(imaging_dir), imaging_dir, overlays=True)
        tried = overlays["status"] == "candidate"
        found = _search_overlays(overlays, pom)
        tables[0] = pd.concat([imaging[~tried.to_numpy()], overlays[tried]]) if len(imaging) else imaging

    table = pd.concat([t for t in tables if len(t)] or [tables[0]], ignore_index=True)
    table = table.drop(columns=["path", "n_json_fields", "is_color"], errors="ignore")
    order = {"selected": 0, "not chosen": 1, "candidate": 2, "rejected": 3}
    table = table.sort_values(by="status", key=lambda s: s.map(order), kind="stable").reset_index(drop=True)
    if found is None:
        raise NoUsableCT("no scan shows electrodes that match the .pom contacts", table)
    return *found, table, dicom
