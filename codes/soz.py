"""Work out which contacts are in the seizure-onset zone (SOZ).

Rule
  * A contact is SOZ if it has colour code 2 in a .pom with SOZ in its name.
  * Files that list every contact are used first; files that list only some
    contacts ('SOZonly') are used when there is no full one.
  * Files that agree count once. If they mark different contacts (e.g. one file
    per seizure type) every set is kept under its own name, and 'is_soz' is
    true for a contact in any of them.
  * Any other non-zero colour is reported as "other tagged" (e.g. colour 30):
    its clinical meaning is not stored in the file.
"""

from __future__ import annotations

import re
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

from pom_io import PomSet, curry_mm, make_labels_unique, read_pom
from preprocessing import kabsch

SOZ_COLOR = 2
SAME_PLACE_MM = 0.5  # contacts this close (after aligning the two files) are the same contact


def tag_contacts(contacts: pd.DataFrame, poms: PomSet) -> tuple[pd.DataFrame, str, dict[str, list[str]]]:
    """Add 'is_soz' and 'other_tagged' columns (and 'soz_set' if there are several sets).

    Returns (table, description of the rule used, {set name: SOZ labels}).
    """
    out = contacts.copy()
    out["is_soz"] = False
    out["other_tagged"] = ""

    files = []
    for path in poms.soz:
        table, _ = make_labels_unique(read_pom(path))
        rows = _match_rows(out, table, path.name)
        colors = pd.Series(table["color"].to_numpy(), index=rows)
        colors = colors[colors.index >= 0]
        files.append((path, colors, len(table) >= len(out)))
    if any(full for *_, full in files):
        files = [f for f in files if f[2]]

    sets: list[tuple[Path, pd.Series]] = []
    for path, colors, _ in files:
        soz = set(colors.index[colors == SOZ_COLOR])
        if soz and not any(soz == set(c.index[c == SOZ_COLOR]) for _, c in sets):
            sets.append((path, colors))
    if not sets:
        return out, "no SOZ file found" if not files else f"no contact has colour {SOZ_COLOR} in the SOZ file", {}

    names = _set_names([path for path, _ in sets])
    labels = {}
    for name, (path, colors) in zip(names, sets):
        soz = colors.index[colors == SOZ_COLOR]
        out.loc[soz, "is_soz"] = True
        labels[name] = out.loc[sorted(soz), "label"].tolist()
        for row, color in colors[~colors.isin([0, SOZ_COLOR])].items():
            note = f"color {color}" if len(sets) == 1 else f"{name}: color {color}"
            out.loc[row, "other_tagged"] = "; ".join(filter(None, [out.loc[row, "other_tagged"], note]))
    if len(sets) > 1:
        out["soz_set"] = ["; ".join(n for n in names if lab in labels[n]) for lab in out["label"]]
    return out, f"colour {SOZ_COLOR} in " + " and ".join(path.name for path, _ in sets), labels


def _set_names(paths: list[Path]) -> list[str]:
    """Short names from the parts of the file names that differ ('setA', 'setB')."""
    parts = [re.split(r"[\s_]+", p.stem) for p in paths]
    shared = set.intersection(*map(set, parts))
    return ["_".join(x for x in part if x not in shared) or path.stem for part, path in zip(parts, paths)]


def _match_rows(main: pd.DataFrame, other: pd.DataFrame, name: str) -> np.ndarray:
    """Row of `main` for every row of `other` (-1 if it has none).

    The files can use different coordinates and sometimes spell or swap labels,
    so contacts are matched by position in the list when that order agrees with
    the geometry, and by label otherwise.
    """
    if len(other) == len(main) and _residual_mm(main, other) < SAME_PLACE_MM:
        renamed = int((_plain(main["label"]).to_numpy() != _plain(other["label"]).to_numpy()).sum())
        if renamed:
            warnings.warn(f"{name}: {renamed} contacts have another label than in the main .pom; "
                          "matched them by position", stacklevel=3)
        return main.index.to_numpy()
    lookup = dict(zip(_plain(main["label"]), main.index))
    rows = np.array([lookup.get(lab, -1) for lab in _plain(other["label"])])
    if (rows < 0).any():
        warnings.warn(f"{name}: labels not in main .pom: {list(other['label'][rows < 0])}", stacklevel=3)
    found = rows >= 0
    if found.sum() > 3 and _residual_mm(main.loc[rows[found]], other[found]) > SAME_PLACE_MM:
        warnings.warn(f"{name}: some contacts are in a different place than in the main .pom", stacklevel=3)
    return rows


def _plain(labels: pd.Series) -> pd.Series:
    return labels.str.replace(r"[\s_\-]", "", regex=True).str.upper()


def _residual_mm(a: pd.DataFrame, b: pd.DataFrame) -> float:
    """Largest distance between paired contacts after the best rigid alignment."""
    p, q = curry_mm(a), curry_mm(b)
    rot, shift = kabsch(p, q)
    return float(np.linalg.norm(p @ rot.T + shift - q, axis=1).max())

