"""Read Curry .pom point files and sort them into main / SOZ / SOZ-only roles.

A .pom file is plain text made of named blocks such as

    LOCATION_LIST START_LIST  # Do not edit!
      241.6   168.4   123.5          <- one contact per line (x y z)
    LOCATION_LIST END_LIST

The blocks we use:
    LOCATION_LIST : contact positions, in voxel units of the CT Curry loaded
    REMARK_LIST   : contact labels (RX1, RX2, ...)
    COLOR_LIST    : Curry colour index per contact (0 = untagged, 2 = SOZ, ...)
"""

from __future__ import annotations

import re
import warnings
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

# Filename hints that the coordinates were picked on an MRI instead of a CT.
MRI_SPACE_HINTS = ("mrxyno", "t1mri", "bravo", "mprage")


def _block(text: str, name: str) -> list[str]:
    """Return the non-empty lines between '<name> START_LIST' and '<name> END_LIST'."""
    match = re.search(rf"{name} START_LIST[^\n]*\n(.*?){name} END_LIST", text, re.S)
    if match is None:
        return []
    return [line.strip() for line in match.group(1).splitlines() if line.strip()]


def read_pom(path: str | Path) -> pd.DataFrame:
    """Parse one .pom file into a table with one row per contact.

    Columns: label, electrode, pom_x, pom_y, pom_z, color
    """
    text = Path(path).read_text(encoding="utf-8-sig", errors="replace")

    xyz = np.array([[float(v) for v in line.split()[:3]] for line in _block(text, "LOCATION_LIST")])
    labels = _block(text, "REMARK_LIST")
    colors = [int(float(c)) for c in _block(text, "COLOR_LIST")]

    if len(labels) != len(xyz):
        raise ValueError(f"{path}: {len(xyz)} locations but {len(labels)} labels")
    if len(colors) != len(xyz):
        colors = [0] * len(xyz)  # some files have no colour list

    table = pd.DataFrame({"label": labels, "pom_x": xyz[:, 0], "pom_y": xyz[:, 1], "pom_z": xyz[:, 2], "color": colors})
    # electrode name = label without its trailing contact number ('RX12' -> 'RX')
    table.insert(1, "electrode", table["label"].str.replace(r"\d+$", "", regex=True))
    return table


@dataclass
class PomSet:
    """The .pom files of one patient, sorted by role (None if missing)."""

    main: Path | None
    soz: Path | None
    soz_only: Path | None


def _normalise(name: str) -> str:
    return re.sub(r"[\s_\-]", "", name.lower())


def classify_pom_files(folder: str | Path) -> PomSet:
    """Find the main, SOZ and SOZ-only .pom files in a folder by their names."""
    main = soz = soz_only = None
    for path in sorted(Path(folder).glob("*.pom")):
        key = _normalise(path.stem)
        if any(hint in key for hint in MRI_SPACE_HINTS):
            warnings.warn(f"{path.name} looks like MRI-space coordinates; skipping it", stacklevel=2)
            continue
        if "sozonly" in key:
            soz_only = soz_only or path
        elif "soz" in key:
            soz = soz or path
        elif not any(tag in key for tag in ("ied", "interictal", "rfa", "test")):
            main = main or path
    return PomSet(main=main, soz=soz, soz_only=soz_only)
