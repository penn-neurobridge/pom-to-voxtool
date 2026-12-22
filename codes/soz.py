"""Work out which contacts are in the seizure-onset zone (SOZ).

Rule
  * If a *SOZonly* .pom exists, its labels are the SOZ.
  * Otherwise, contacts with colour code 2 in the *SOZ* .pom are the SOZ.
  * Any other non-zero colour in the *SOZ* .pom is reported as "other tagged"
    (e.g. colour 30) - its clinical meaning is not stored in the file.
"""

from __future__ import annotations

import warnings

import numpy as np
import pandas as pd

from pom_io import PomSet, make_labels_unique, read_pom

SOZ_COLOR = 2


def tag_contacts(contacts: pd.DataFrame, poms: PomSet) -> tuple[pd.DataFrame, str]:
    """Add 'is_soz' and 'other_tagged' columns. Returns (table, description of the rule used)."""
    out = contacts.copy()
    out["is_soz"] = False
    out["other_tagged"] = ""
    source = "no SOZ file found"

    soz_colors = None
    if poms.soz is not None:
        # same renumbering as the main file, so repeated labels (RT1, RT1, ...) cannot collide
        soz_table, _ = make_labels_unique(read_pom(poms.soz))
        _check_same_positions(out, soz_table, poms.soz.name)
        soz_colors = dict(zip(soz_table["label"], soz_table["color"]))
        other = {lab: c for lab, c in soz_colors.items() if c not in (0, SOZ_COLOR)}
        out["other_tagged"] = out["label"].map(lambda lab: f"color {other[lab]}" if lab in other else "")
        out["is_soz"] = out["label"].map(lambda lab: soz_colors.get(lab) == SOZ_COLOR)
        source = f"colour {SOZ_COLOR} in {poms.soz.name}"

    if poms.soz_only is not None:
        only = read_pom(poms.soz_only)
        _check_same_positions(out, only, poms.soz_only.name)
        if soz_colors is not None and set(only["label"]) != {k for k, c in soz_colors.items() if c == SOZ_COLOR}:
            warnings.warn(f"{poms.soz_only.name} and colour {SOZ_COLOR} in {poms.soz.name} disagree; "
                          f"using {poms.soz_only.name}", stacklevel=2)
        out["is_soz"] = out["label"].isin(only["label"])
        source = f"labels in {poms.soz_only.name}"

    return out, source


def _check_same_positions(main: pd.DataFrame, other: pd.DataFrame, name: str) -> None:
    merged = other.merge(main, on="label", suffixes=("", "_main"), how="left")
    missing = merged["pom_x_main"].isna()
    if missing.any():
        warnings.warn(f"{name}: labels not in main .pom: {list(merged.loc[missing, 'label'])}", stacklevel=3)
    cols = ["pom_x", "pom_y", "pom_z"]
    diff = np.abs(merged.loc[~missing, cols].to_numpy() - merged.loc[~missing, [c + "_main" for c in cols]].to_numpy())
    if diff.size and diff.max() > 0.05:
        warnings.warn(f"{name}: coordinates differ from main .pom by up to {diff.max():.2f} voxels", stacklevel=3)
