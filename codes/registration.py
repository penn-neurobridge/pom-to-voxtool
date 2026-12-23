"""Place .pom contacts in a CT, whichever coordinate system the .pom was saved in.

Two kinds of .pom exist, told apart by the POINT_TRAFO block in the file:

  * CT-grid .pom (Id_01): the numbers are voxel indices on this CT's grid and
    the TRAFO carries the CT voxel size. preprocessing.fit_contacts handles it
    (flip y, then ICP). That code path is unchanged.

  * Head-frame .pom (Id_02): the numbers are already millimetres in Curry's
    head frame (TRAFO = flips only, no voxel size). Nothing in the file says
    where the CT sits relative to that frame, so we FIND the rigid transform
    (rotation + shift) that lays the contacts on the electrode metal inside
    the head. This module does that global search.

Public entry point: fit_pom_to_ct(pom, ct, metal_hu).
"""

from __future__ import annotations

import itertools
import warnings

import nibabel as nib
import numpy as np
import pandas as pd
from scipy import ndimage
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

from pom_io import curry_mm
from preprocessing import CT, FitResult, fit_contacts, icp_rigid

SIZE_TOLERANCE = 0.05       # TRAFO voxel size must match the CT's within 5 %
HEAD_HU = -300.0            # tissue/bone are brighter than this, air is darker
MIN_DEPTH_MM = 12.0         # metal must lie this deep below the scalp (drops scalp wires/bolts)
SEARCH_RADIUS_MM = 70.0     # translations tried around the metal centroid
SEARCH_STEP_MM = 10.0
COARSE_SIGMA_MM = 6.0       # softness of the coarse score
METAL_SUBSAMPLE = 7         # coarse score uses every 7th metal voxel
TOP_PER_ROTATION = 3        # coarse candidates per rotation that get ICP-refined
POLISH_RADII_MM = np.full(40, 2.0)  # final ICP: only metal within 2 mm of a contact counts
OVERLAY_METAL_MM3 = 45.0    # metal volume per contact looked for in an MRI + CT overlay
OK_MEDIAN_MM = 1.0          # warn if the final fit is worse than this


def pom_matches_ct_grid(pom: pd.DataFrame, ct: CT) -> bool:
    """True if the .pom numbers are voxel indices on this CT's grid.

    Needs (a) the voxel size implied by POINT_TRAFO to equal the CT's voxel
    size and (b) every contact to lie inside the CT volume. A .pom with no
    TRAFO block is assumed to be CT-grid (the original behaviour).
    """
    trafo = pom.attrs.get("trafo")
    if trafo is None:
        return True
    trafo = np.asarray(trafo)
    size = np.linalg.norm(trafo[1:, 1:] / trafo[0, 0], axis=0)  # mm per file unit along x, y, z
    same_size = bool(np.all(np.abs(size / ct.pixdim - 1) < SIZE_TOLERANCE))
    xyz = pom[["pom_x", "pom_y", "pom_z"]].to_numpy(float)
    inside = bool(np.all((xyz >= 0) & (xyz <= np.array(ct.shape) - 1)))
    return same_size and inside


def intracranial_metal_ras(ct: CT, metal_hu: float, min_depth_mm: float = MIN_DEPTH_MM) -> np.ndarray:
    """Scanner-mm positions of bright (metal) voxels that are deep inside the head.

    Head = everything brighter than air (holes filled). The electrodes and their
    wires outside the scalp (and the head frame / bolts) would otherwise create
    false matches, so only metal at least min_depth_mm under the surface is kept.
    """
    head = ndimage.binary_fill_holes(ndimage.binary_opening(ct.hu > HEAD_HU, iterations=2))
    depth = ndimage.distance_transform_edt(head, sampling=ct.pixdim)
    vox = np.argwhere((ct.hu > metal_hu) & (depth > min_depth_mm))
    if len(vox) < 10:
        raise ValueError(f"{ct.path.name}: no metal above {metal_hu} HU inside the head")
    return nib.affines.apply_affine(ct.affine, vox)


def _soft_score(points: np.ndarray, tree: cKDTree) -> float:
    dist, _ = tree.query(points)
    return float(np.exp(-(dist / COARSE_SIGMA_MM) ** 2).sum())


def global_rigid_search(contacts_mm: np.ndarray, metal_ras: np.ndarray):
    """Find the rigid transform that puts contacts_mm onto metal_ras.

    1. Try all 24 axis-aligned orientations (the head can be any way round).
    2. For each, slide the contacts over a coarse grid of shifts around the
       metal's centre and score how much metal is near the contacts.
    3. Polish the best few starts with ICP and keep the one with the most
       contacts within 1 mm of metal (ties: lowest median distance).

    Returns (4x4 matrix mapping contacts_mm -> scanner RAS mm, distances in mm).
    """
    tree = cKDTree(metal_ras)
    coarse_tree = cKDTree(metal_ras[::METAL_SUBSAMPLE])
    centre = contacts_mm.mean(axis=0)
    grid = np.arange(-SEARCH_RADIUS_MM, SEARCH_RADIUS_MM + 1e-6, SEARCH_STEP_MM)
    shifts = np.array(list(itertools.product(grid, grid, grid))) + metal_ras.mean(axis=0)

    best = None
    for rot in Rotation.create_group("O").as_matrix():
        turned = (contacts_mm - centre) @ rot.T
        scores = np.array([_soft_score(turned + s, coarse_tree) for s in shifts])
        for j in np.argsort(scores)[::-1][:TOP_PER_ROTATION]:
            start = turned + shifts[j]
            radii = np.r_[np.linspace(12, 2, 40), np.full(30, 2.0)]
            r2, t2 = icp_rigid(start, tree, radii)
            dist, _ = tree.query(start @ r2.T + t2)
            key = (-int((dist <= 1).sum()), float(np.median(dist)))
            if best is None or key < best[0]:
                # full map: x -> ((x - centre) @ rot.T + shift) @ r2.T + t2
                total_rot = r2 @ rot
                matrix = np.eye(4)
                matrix[:3, :3] = total_rot
                matrix[:3, 3] = (shifts[j] @ r2.T + t2) - centre @ total_rot.T
                best = (key, matrix, dist)
    return best[1], best[2]


def fit_by_registration(pom: pd.DataFrame, ct: CT, metal_hu: float = 2500.0) -> FitResult:
    """Head-frame .pom: register to the CT's metal, return voxel positions.

    The global search uses only deep metal, so wires and bolts outside the brain
    cannot mislead it. That mask also hides the metal of contacts near the skull,
    so the last polish and the reported distances use ALL metal in the CT.
    """
    contacts_mm = curry_mm(pom)
    coarse, _ = global_rigid_search(contacts_mm, intracranial_metal_ras(ct, metal_hu))

    tree = cKDTree(nib.affines.apply_affine(ct.affine, np.argwhere(ct.hu > metal_hu)))
    start = nib.affines.apply_affine(coarse, contacts_mm)
    rot, shift = icp_rigid(start, tree, POLISH_RADII_MM)
    polish = np.eye(4)
    polish[:3, :3], polish[:3, 3] = rot, shift
    matrix = polish @ coarse

    ras = nib.affines.apply_affine(matrix, contacts_mm)
    dist, _ = tree.query(ras)
    vox = nib.affines.apply_affine(np.linalg.inv(ct.affine), ras)
    result = FitResult(vox=vox, ras=ras, dist_mm=dist, method="rigid registration to electrode metal",
                       transform=matrix)
    if result.median_mm > OK_MEDIAN_MM:
        warnings.warn(f"registration to {ct.path.name} is poor (median {result.median_mm:.2f} mm); "
                      "the contacts may not belong to this CT", stacklevel=2)
    return result


def fit_to_overlay(pom: pd.DataFrame, scan: CT) -> FitResult:
    """Fit to an 'Electrode Localization' scan: an MRI with the CT's metal merged into it.

    Its brightness is not in HU and skull or vessels can be as bright as metal, so
    metal is taken as the spots that stand out most from their surroundings.
    """
    contacts_mm = curry_mm(pom)
    spots = (ndimage.gaussian_filter(scan.hu, 0.7 / scan.pixdim) - ndimage.gaussian_filter(scan.hu, 4 / scan.pixdim))
    head = ndimage.binary_fill_holes(ndimage.binary_opening(scan.hu > HEAD_HU, iterations=2))
    deep = ndimage.distance_transform_edt(head, sampling=scan.pixdim) > MIN_DEPTH_MM
    n_spots = int(OVERLAY_METAL_MM3 * len(pom) / scan.pixdim.prod())
    if deep.sum() < 3 * n_spots:
        raise ValueError(f"{scan.path.name}: no head found")
    limit = np.partition(spots[deep], -n_spots)[-n_spots]
    coarse, _ = global_rigid_search(contacts_mm, nib.affines.apply_affine(scan.affine, np.argwhere(deep & (spots > limit))))

    tree = cKDTree(nib.affines.apply_affine(scan.affine, np.argwhere(spots > limit)))
    rot, shift = icp_rigid(nib.affines.apply_affine(coarse, contacts_mm), tree, POLISH_RADII_MM)
    polish = np.eye(4)
    polish[:3, :3], polish[:3, 3] = rot, shift
    matrix = polish @ coarse
    ras = nib.affines.apply_affine(matrix, contacts_mm)
    return FitResult(vox=nib.affines.apply_affine(np.linalg.inv(scan.affine), ras), ras=ras, dist_mm=tree.query(ras)[0],
                     method="rigid registration to the metal in an MRI + CT overlay", transform=matrix)


def fit_pom_to_ct(pom: pd.DataFrame, ct: CT, metal_hu: float = 2500.0) -> FitResult:
    """Choose the right path for this .pom and CT, then fit the contacts."""
    if pom_matches_ct_grid(pom, ct):
        return fit_contacts(pom, ct, metal_hu)  # the original Id_01 path, untouched
    return fit_by_registration(pom, ct, metal_hu)
