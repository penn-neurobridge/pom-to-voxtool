"""Write the result files that voxTool / ieeg-recon and people read."""

from __future__ import annotations

import json
import shutil
from pathlib import Path

import nibabel as nib
import pandas as pd

from ct_select import find_sidecar


def write_electrodes_txt(contacts: pd.DataFrame, path: Path) -> None:
    """voxTool 'vox_mom' format, read by ieeg-recon's --elec option.

    One line per contact, tab separated:
        label  i  j  k  D  N 1
    i, j, k : integer 0-based voxel indices in CT.nii.gz
    D       : lead type (depth)
    N 1     : lead dimensions = number of contacts on that electrode x 1
    """
    n_contacts = contacts.groupby("electrode")["label"].transform("count")
    lines = [
        f"{row.label}\t{round(row.vox_i)}\t{round(row.vox_j)}\t{round(row.vox_k)}\tD\t{n} 1"
        for row, n in zip(contacts.itertuples(), n_contacts)
    ]
    path.write_text("\n".join(lines) + "\n")


def copy_scan(source: Path, path: Path) -> Path | None:
    """Copy a CT or MRI to <name>.nii.gz (re-saved if uncompressed) and its JSON sidecar to <name>.json.

    The sidecar is copied unchanged. Returns the sidecar that was copied, or None if the scan has none.
    """
    if source.name.endswith(".nii.gz"):
        shutil.copyfile(source, path)
    else:
        nib.save(nib.load(str(source)), str(path))
    json_path = path.with_name(path.name.removesuffix(".nii.gz") + ".json")
    sidecar = find_sidecar(source)
    if sidecar is None:
        json_path.unlink(missing_ok=True)  # do not leave another scan's JSON from an earlier run
    else:
        shutil.copyfile(sidecar, json_path)
    return sidecar


def write_soz_lists(contacts: pd.DataFrame, soz_sets: dict[str, list[str]], out_dir: Path) -> None:
    """soz_electrodes.txt with every SOZ contact, plus one file per set when there are several."""
    for old in out_dir.glob("soz_electrodes*.txt"):
        old.unlink()  # sets from an earlier run may have other names
    lists = {"soz_electrodes.txt": contacts.loc[contacts["is_soz"], "label"]}
    if len(soz_sets) > 1:
        lists |= {f"soz_electrodes_{name}.txt": labels for name, labels in soz_sets.items()}
    for name, labels in lists.items():
        (out_dir / name).write_text("".join(f"{lab}\n" for lab in labels))


def write_contacts_csv(contacts: pd.DataFrame, path: Path) -> None:
    cols = ["label", "pom_label", "electrode", "vox_i", "vox_j", "vox_k", "R", "A", "S",
            "dist_to_metal_mm", "is_soz", "other_tagged", "pom_x", "pom_y", "pom_z"]
    if "soz_set" in contacts:
        cols.insert(cols.index("is_soz") + 1, "soz_set")
    contacts[cols].round(3).to_csv(path, index=False)


def write_candidates_csv(table: pd.DataFrame, path: Path) -> None:
    table.to_csv(path, index=False)


def write_summary(summary: dict, path: Path) -> None:
    path.write_text(json.dumps(summary, indent=2, default=str))
