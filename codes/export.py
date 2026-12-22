"""Write the result files that voxTool / ieeg-recon and people read."""

from __future__ import annotations

import json
import shutil
from pathlib import Path

import nibabel as nib
import pandas as pd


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


def copy_ct(source: Path, path: Path) -> None:
    """Copy the chosen CT as CT.nii.gz (re-saved if the source is uncompressed)."""
    if source.name.endswith(".nii.gz"):
        shutil.copyfile(source, path)
    else:
        nib.save(nib.load(str(source)), str(path))


def write_soz_list(contacts: pd.DataFrame, path: Path) -> None:
    path.write_text("".join(f"{lab}\n" for lab in contacts.loc[contacts["is_soz"], "label"]))


def write_contacts_csv(contacts: pd.DataFrame, path: Path) -> None:
    cols = ["label", "pom_label", "electrode", "vox_i", "vox_j", "vox_k", "R", "A", "S",
            "dist_to_metal_mm", "is_soz", "other_tagged", "pom_x", "pom_y", "pom_z"]
    contacts[cols].round(3).to_csv(path, index=False)


def write_candidates_csv(table: pd.DataFrame, path: Path) -> None:
    table.to_csv(path, index=False)


def write_summary(summary: dict, path: Path) -> None:
    path.write_text(json.dumps(summary, indent=2, default=str))
