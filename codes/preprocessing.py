"""Load a CT and fit .pom contacts onto the electrode metal visible in it.

Coordinate conventions used everywhere in this project
------------------------------------------------------
vox : 0-based voxel indices (i, j, k) into the NIfTI array, like nibabel and
      like ieeg-recon (it multiplies them directly by the sform matrix).
mm  : the same voxel indices multiplied by the voxel size. This is a
      distance-preserving frame for fitting (no rotation/offset applied).
ras : scanner coordinates in mm from the NIfTI affine (Right, Anterior, Superior).
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import nibabel as nib
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree


@dataclass
class CT:
    path: Path
    hu: np.ndarray          # intensities in Hounsfield units (scl_slope/inter applied)
    affine: np.ndarray      # 4x4 voxel -> RAS mm
    pixdim: np.ndarray      # voxel size in mm, shape (3,)

    @property
    def shape(self) -> tuple[int, int, int]:
        return self.hu.shape[:3]


@dataclass
class FitResult:
    vox: np.ndarray         # (n, 3) float 0-based voxel indices in the CT
    ras: np.ndarray         # (n, 3) scanner mm
    dist_mm: np.ndarray     # (n,) distance of each contact to the nearest metal voxel
    method: str = "CT voxel grid + ICP"            # how the contacts were placed
    transform: np.ndarray | None = None            # 4x4 pom frame (mm) -> scanner RAS, registration path only

    @property
    def median_mm(self) -> float:
        return float(np.median(self.dist_mm))

    @property
    def n_within_1mm(self) -> int:
        return int(np.sum(self.dist_mm <= 1.0))


def load_ct(path: str | Path) -> CT:
    img = nib.load(str(path))
    # get_fdata applies the NIfTI scaling, so stored integers become HU
    hu = np.asarray(img.get_fdata(dtype=np.float32))
    if hu.ndim > 3:
        hu = hu[..., 0]
    return CT(path=Path(path), hu=hu, affine=img.affine, pixdim=np.asarray(img.header.get_zooms()[:3], float))


def metal_points_mm(ct: CT, metal_hu: float) -> np.ndarray:
    """Positions (mm frame) of every voxel brighter than metal_hu."""
    return np.argwhere(ct.hu > metal_hu) * ct.pixdim


def vox_to_ras(ct: CT, vox: np.ndarray) -> np.ndarray:
    return nib.affines.apply_affine(ct.affine, vox)


def initial_voxels(pom: pd.DataFrame, ct: CT) -> np.ndarray:
    """First guess: .pom x/z are voxel indices; Curry counts y from the far side."""
    ny = ct.shape[1]
    return np.column_stack([pom["pom_x"], (ny - 1) - pom["pom_y"], pom["pom_z"]])


def n_on_metal_as_stored(pom: pd.DataFrame, ct: CT, metal_hu: float) -> int:
    """Contacts within 1 mm of metal before any fitting (nearly all, if they were marked on this very CT)."""
    dist, _ = cKDTree(metal_points_mm(ct, metal_hu)).query(initial_voxels(pom, ct) * ct.pixdim)
    return int(np.sum(dist <= 1.0))


def kabsch(a: np.ndarray, b: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Best rotation R and shift t so that b ~= a @ R.T + t."""
    ca, cb = a.mean(axis=0), b.mean(axis=0)
    u, _, vt = np.linalg.svd((a - ca).T @ (b - cb))
    d = np.diag([1.0, 1.0, np.sign(np.linalg.det(vt.T @ u.T))])  # no reflections
    rot = vt.T @ d @ u.T
    return rot, cb - ca @ rot.T


def icp_rigid(src: np.ndarray, tree: cKDTree, radii=None) -> tuple[np.ndarray, np.ndarray]:
    """Iterative closest point: move all contacts together onto nearby metal.

    Each round matches every contact to its nearest metal voxel, ignores
    matches farther than the current radius (mm), and solves for one rigid
    transform. The radius shrinks so distant metal stops pulling the fit.
    """
    if radii is None:
        radii = np.r_[np.linspace(10, 2, 30), np.full(20, 2.0)]
    rot, shift = np.eye(3), np.zeros(3)
    for radius in radii:
        dist, idx = tree.query(src @ rot.T + shift)
        keep = dist < radius
        if keep.sum() < 3:
            break
        rot, shift = kabsch(src[keep], tree.data[idx[keep]])
    return rot, shift


def fit_contacts(pom: pd.DataFrame, ct: CT, metal_hu: float = 2500.0) -> FitResult:
    """Place .pom contacts in this CT's voxel grid, refined onto its metal."""
    metal = metal_points_mm(ct, metal_hu)
    if len(metal) < 10:
        raise ValueError(f"{ct.path.name}: no metal above {metal_hu} HU")
    tree = cKDTree(metal)

    src = initial_voxels(pom, ct) * ct.pixdim
    rot, shift = icp_rigid(src, tree)
    fitted_mm = src @ rot.T + shift

    dist, _ = tree.query(fitted_mm)
    vox = fitted_mm / ct.pixdim
    return FitResult(vox=vox, ras=vox_to_ras(ct, vox), dist_mm=dist)
