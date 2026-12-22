"""Quality-control figures: are the contacts on the electrodes, and why this CT?"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # write files only, never open windows
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.ndimage import map_coordinates

from preprocessing import CT

SOZ_COLOR, OTHER_COLOR, REST_COLOR = "red", "orange", "deepskyblue"
CT_WINDOW = (-100, 1500)       # HU range for single slices
MIP_WINDOW = (300, 3000)       # HU range for projections (bone + metal)

# (title, array axis collapsed, world axis on x, world axis on y, axis labels)
VIEWS = [("Axial", 2, 0, 1, ("R (mm)", "A (mm)")),
         ("Coronal", 1, 0, 2, ("R (mm)", "S (mm)")),
         ("Sagittal", 0, 1, 2, ("A (mm)", "S (mm)"))]


def _world_extent(ct: CT, axis: int) -> tuple[float, float]:
    """World coordinate (mm) of the first and last voxel along an array axis (axis-aligned CTs)."""
    return ct.affine[axis, 3], ct.affine[axis, axis] * (ct.shape[axis] - 1) + ct.affine[axis, 3]


def _show(ax, image_2d, ct: CT, ax_x: int, ax_y: int, window) -> None:
    x0, x1 = _world_extent(ct, ax_x)
    y0, y1 = _world_extent(ct, ax_y)
    ax.imshow(image_2d.T, cmap="gray", vmin=window[0], vmax=window[1],
              extent=(x0, x1, y0, y1), origin="lower", interpolation="nearest")
    ax.set_xlim(min(x0, x1), max(x0, x1))  # R / A / S increase to the right and up
    ax.set_ylim(min(y0, y1), max(y0, y1))


def _contact_colors(contacts: pd.DataFrame) -> list[str]:
    return [SOZ_COLOR if s else OTHER_COLOR if o else REST_COLOR
            for s, o in zip(contacts["is_soz"], contacts["other_tagged"].astype(bool))]


def plot_mip(ct: CT, contacts: pd.DataFrame, title: str, path: Path) -> None:
    """Maximum-intensity projections (every electrode visible at once) with all contacts."""
    ras = contacts[["R", "A", "S"]].to_numpy()
    colors = _contact_colors(contacts)
    fig, axes = plt.subplots(1, 3, figsize=(18, 6.5), facecolor="black")
    for ax, (name, collapse, ax_x, ax_y, labels) in zip(axes, VIEWS):
        _show(ax, ct.hu.max(axis=collapse), ct, ax_x, ax_y, MIP_WINDOW)
        ax.scatter(ras[:, ax_x], ras[:, ax_y], s=10, c=colors, edgecolors="white", linewidths=0.2)
        for _, first in contacts.groupby("electrode", sort=False).head(1).iterrows():
            ax.text(first[["R", "A", "S"]].iloc[ax_x], first[["R", "A", "S"]].iloc[ax_y], " " + first["electrode"],
                    color="yellow", fontsize=7)
        _style(ax, name, labels)
    fig.legend(handles=[plt.Line2D([], [], marker="o", ls="", color=c, label=l) for c, l in
                        [(SOZ_COLOR, "SOZ"), (OTHER_COLOR, "other tagged"), (REST_COLOR, "other contacts")]],
               loc="lower center", ncol=3, facecolor="black", labelcolor="white", frameon=False)
    fig.suptitle(title, color="white")
    fig.savefig(path, dpi=130, facecolor="black", bbox_inches="tight")
    plt.close(fig)


def plot_electrode_slices(ct: CT, contacts: pd.DataFrame, electrode: str, path: Path, slab_mm: float = 3.0) -> None:
    """Axial/coronal/sagittal slices through one electrode's centre; nearby contacts drawn."""
    ras = contacts[["R", "A", "S"]].to_numpy()
    mine = (contacts["electrode"] == electrode).to_numpy()
    centre_ras = ras[mine].mean(axis=0)
    centre_vox = np.round(contacts.loc[mine, ["vox_i", "vox_j", "vox_k"]].to_numpy().mean(axis=0)).astype(int)

    fig, axes = plt.subplots(1, 3, figsize=(18, 6.5), facecolor="black")
    for ax, (name, collapse, ax_x, ax_y, labels) in zip(axes, VIEWS):
        _show(ax, np.take(ct.hu, centre_vox[collapse], axis=collapse), ct, ax_x, ax_y, CT_WINDOW)
        near = np.abs(ras[:, collapse] - centre_ras[collapse]) <= slab_mm
        ax.scatter(ras[near & ~mine, ax_x], ras[near & ~mine, ax_y], s=20, facecolors="none", edgecolors="cyan")
        sel = near & mine
        ax.scatter(ras[sel, ax_x], ras[sel, ax_y], s=36, facecolors="none", edgecolors="red", linewidths=1.5)
        for (x, y), lab in zip(ras[sel][:, [ax_x, ax_y]], contacts.loc[sel, "label"]):
            ax.text(x, y, " " + lab, color="yellow", fontsize=7)
        _style(ax, f"{name} (+/-{slab_mm:g} mm)", labels)
    fig.suptitle(f"{ct.path.name} - electrode {electrode}", color="white")
    fig.savefig(path, dpi=110, facecolor="black", bbox_inches="tight")
    plt.close(fig)


def plot_along_electrodes(ct: CT, contacts: pd.DataFrame, title: str, path: Path) -> None:
    """One panel per electrode: the CT resliced along the shaft (+/-1.5 mm projection) with its contacts."""
    names = list(contacts["electrode"].unique())
    n_rows = int(np.ceil(len(names) / 4))
    fig, axes = plt.subplots(n_rows, 4, figsize=(22, 3.6 * n_rows), squeeze=False)
    for ax in axes.ravel()[len(names):]:
        ax.axis("off")
    for ax, name in zip(axes.ravel(), names):
        mine = contacts[contacts["electrode"] == name]
        mm = mine[["vox_i", "vox_j", "vox_k"]].to_numpy(float) * ct.pixdim
        centre = mm.mean(axis=0)
        along = np.linalg.svd(mm - centre)[2][0]
        along = along if along @ (mm[-1] - mm[0]) >= 0 else -along
        # second in-plane axis: whichever array axis is most perpendicular to the shaft
        across = np.eye(3)[np.argmin(np.abs(along))]
        across = across - (across @ along) * along
        across /= np.linalg.norm(across)
        normal = np.cross(along, across)
        u, v = (mm - centre) @ along, (mm - centre) @ across
        uu, vv = np.meshgrid(np.arange(u.min() - 12, u.max() + 12, 0.4), np.arange(-14, 14, 0.4))
        plane = centre + uu[..., None] * along + vv[..., None] * across
        slab = [map_coordinates(ct.hu, np.moveaxis((plane + d * normal) / ct.pixdim, -1, 0), order=1, cval=-1024)
                for d in np.arange(-1.5, 1.6, 0.5)]
        ax.imshow(np.max(slab, axis=0), cmap="gray", vmin=MIP_WINDOW[0] - 400, vmax=MIP_WINDOW[1], origin="lower",
                  extent=(uu.min(), uu.max(), vv.min(), vv.max()))
        ax.scatter(u, v, marker="+", s=70, c=_contact_colors(mine))
        for i in (0, -1):
            ax.annotate(mine["label"].iloc[i], (u[i], v[i]), xytext=(0, 10), textcoords="offset points",
                        color="yellow", ha="center")
        near = int((mine["dist_to_metal_mm"] <= 1).sum())
        ax.set_title(f"{name}: {near}/{len(mine)} within 1 mm of metal", fontsize=11)
        ax.set_xlabel("mm along electrode")
    fig.suptitle(f"{title} (red = SOZ, orange = other tagged, blue = rest)", fontsize=14)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(path, dpi=90)
    plt.close(fig)


def plot_fit_quality(contacts: pd.DataFrame, path: Path) -> None:
    """Histogram of each contact's distance to the nearest metal voxel."""
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.hist(contacts["dist_to_metal_mm"], bins=30, color="steelblue")
    ax.axvline(1.0, color="red", ls="--", label="1 mm")
    ax.set_xlabel("distance from contact to nearest metal voxel (mm)")
    ax.set_ylabel("contacts")
    ax.set_title(f"Fit quality: median {contacts['dist_to_metal_mm'].median():.2f} mm")
    ax.legend()
    fig.savefig(path, dpi=120, bbox_inches="tight")
    plt.close(fig)


def plot_ct_candidates(table: pd.DataFrame, path: Path) -> None:
    """Voxel volume of every CT-like series, coloured by what the selector decided."""
    shown = table[(table.get("modality", "") == "CT") & table["voxel_volume_mm3"].notna()]
    shown = shown.drop_duplicates("series_description").sort_values("voxel_volume_mm3").head(25)
    palette = {"selected": "green", "not chosen": "orange", "rejected": "lightgray", "candidate": "steelblue"}
    fig, ax = plt.subplots(figsize=(11, 0.35 * len(shown) + 1.5))
    ax.barh(range(len(shown)), shown["voxel_volume_mm3"], color=[palette.get(s, "gray") for s in shown["status"]])
    ax.set_yticks(range(len(shown)),
                  [f"{n}  [{r}]" if r else n for n, r in zip(shown["nifti"], shown["reason"])], fontsize=7)
    ax.invert_yaxis()
    ax.set_xscale("log")
    ax.set_xlabel("voxel volume (mm^3, log scale) - smaller is higher resolution")
    ax.set_title("CT series considered (one per series description)")
    fig.savefig(path, dpi=120, bbox_inches="tight")
    plt.close(fig)


def _style(ax, title: str, labels: tuple[str, str]) -> None:
    ax.set_title(title, color="white")
    ax.set_xlabel(labels[0], color="white")
    ax.set_ylabel(labels[1], color="white")
    ax.tick_params(colors="white")
    ax.set_facecolor("black")
