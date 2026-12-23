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
    # remembered so later steps can tell what the numbers mean; kept as a plain list
    # because pandas compares attrs when merging and cannot compare arrays
    trafo = read_trafo(text)
    table.attrs["trafo"] = None if trafo is None else trafo.tolist()
    return table


def read_trafo(text: str) -> np.ndarray | None:
    """The 4x4 POINT_TRAFO block, or None if the file has none.

    Layout: row 0 = [scale 0 0 0]; rows 1-3 = [offset, 3x3 matrix L].
    A location p in the file means  curry_mm = (offset + L @ p) / scale.
    """
    values = [float(v) for line in _block(text, "POINT_TRAFO") for v in line.split()]
    return np.array(values).reshape(4, 4) if len(values) == 16 else None


def curry_mm(pom: pd.DataFrame) -> np.ndarray:
    """Contact positions in Curry's head frame, in millimetres (true geometry, no voxel units)."""
    xyz = pom[["pom_x", "pom_y", "pom_z"]].to_numpy(float)
    trafo = pom.attrs.get("trafo")
    if trafo is None:
        return xyz
    trafo = np.asarray(trafo)
    return (xyz @ trafo[1:, 1:].T + trafo[1:, 0]) / trafo[0, 0]


def make_labels_unique(pom: pd.DataFrame) -> tuple[pd.DataFrame, list[str]]:
    """Give every contact a unique label by numbering each electrode 1..n in file order.

    Some leads are labelled per contact group (RT1-RT5, RT1-RT5, RT1-RT4 on one
    14-contact lead). voxTool needs one unique name per contact, so only
    electrodes whose labels repeat are renumbered. The original name is kept in
    'pom_label'. Returns (table, names of the renumbered electrodes).
    """
    out = pom.copy()
    out.attrs = dict(pom.attrs)
    out["pom_label"] = out["label"]
    repeated = out.groupby("electrode")["label"].apply(lambda s: s.duplicated().any())
    renumbered = [e for e, flag in repeated.items() if flag]
    for electrode in renumbered:
        rows = out.index[out["electrode"] == electrode]
        out.loc[rows, "label"] = [f"{electrode}{n}" for n in range(1, len(rows) + 1)]
    return out, renumbered


@dataclass
class PomSet:
    """The .pom files of one patient, sorted by role."""

    main: Path | None       # full contact list, None if missing
    soz: list[Path]         # every file with SOZ in its name (empty if none)


def _normalise(name: str) -> str:
    return re.sub(r"[\s_\-]", "", name.lower())


def classify_pom_files(folder: str | Path) -> PomSet:
    """Find the main and SOZ .pom files in a folder by their names.

    Several main files can exist (one per scan the contacts were shown on). The
    one marked on a CT ('CTxyNo') is preferred.
    """
    mains, soz = [], []
    for path in sorted(Path(folder).glob("*.pom")):
        key = _normalise(path.stem)
        if path.name.startswith("._"):
            continue
        if "soz" in key:
            soz.append(path)
        elif any(hint in key for hint in MRI_SPACE_HINTS):
            warnings.warn(f"{path.name} looks like MRI-space coordinates; skipping it", stacklevel=2)
        elif not any(tag in key for tag in ("ied", "interictal", "rfa", "test")):
            mains.append(path)
    mains.sort(key=lambda p: "ctxyno" not in _normalise(p.stem))
    soz.sort(key=lambda p: "test" in _normalise(p.stem))
    return PomSet(main=mains[0] if mains else None, soz=soz)
