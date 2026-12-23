"""Entry point: turn a patient's Curry .pom files + Imaging/ folder into ieeg-recon inputs.

    uv run python codes/run_analysis.py --input /path/to/data/Id_01

The patient folder is read in place and never changed, apart from the results folder.
Writes to <input>/voxtool/ (or to <output>/<subject>/ if --output is given):
    electrodes.txt      voxTool format, voxel indices in CT.nii.gz   (-> ieeg-recon --elec)
    CT.nii.gz           the scan the contacts belong to              (-> ieeg-recon --ct)
    CT.json             the JSON sidecar of that CT, copied unchanged
    T1.nii.gz, T1.json  only with --t1: the MRI you name             (-> ieeg-recon --t1)
    soz_electrodes.txt  SOZ contact labels, one per line
    contacts.csv, ct_candidates.csv, run_summary.json, figures/*.png
"""

from __future__ import annotations

import argparse
import json
import sys
import tempfile
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))  # allow 'import pom_io' etc.

import export  # noqa: E402
import plotting  # noqa: E402
from ct_select import NoUsableCT, find_sidecar, is_overlay, select_ct  # noqa: E402
from pom_io import classify_pom_files, make_labels_unique, read_pom  # noqa: E402
from preprocessing import load_ct  # noqa: E402
from registration import fit_pom_to_ct, fit_to_overlay  # noqa: E402
from soz import tag_contacts  # noqa: E402


MAX_MEDIAN_MM = 1.0  # a worse overall fit means the contacts do not belong to this CT: write no results
FAR_MM = 2.0  # contacts farther than this from any metal are flagged as outliers


def parse_args(argv=None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", required=True, type=Path,
                   help="patient folder containing Imaging/ (NIfTI + JSON) and the .pom files "
                        "(directly inside it or in curry/)")
    p.add_argument("--output", type=Path,
                   help="output root; results go to <output>/<subject>/ (default: <input>/voxtool/)")
    p.add_argument("--subject", help="subject name for the output folder (default: name of --input)")
    p.add_argument("--imaging", type=Path, help="Imaging folder (default: <input>/Imaging)")
    p.add_argument("--pom", type=Path, help="main .pom file (default: auto-detected in --input, then in --input/curry)")
    p.add_argument("--ct", type=Path, help="use this CT instead of auto-selecting one")
    p.add_argument("--t1", type=Path, help="pre-implant T1 MRI to copy, with its JSON, to T1.nii.gz")
    p.add_argument("--metal-hu", type=float, default=2500.0,
                   help="HU above which a voxel counts as electrode metal (default 2500)")
    p.add_argument("--no-figures", action="store_true", help="skip the QA figures")
    return p.parse_args(argv)


def main(argv=None) -> int:
    args = parse_args(argv)
    with tempfile.TemporaryDirectory() as temp:  # only used to convert DICOM scans
        return run(args, Path(temp))


def _is_overlay_file(scan: Path) -> bool:
    sidecar = find_sidecar(scan)
    return bool(sidecar) and is_overlay(json.loads(sidecar.read_text()).get("SeriesDescription", ""))


def run(args: argparse.Namespace, temp_dir: Path) -> int:
    subject = args.subject or args.input.resolve().name
    imaging = args.imaging or args.input / "Imaging"
    out_dir = args.output / subject if args.output else args.input / "voxtool"
    fig_dir = out_dir / "figures"

    if args.t1 and not args.t1.is_file():
        sys.exit(f"--t1 file not found: {args.t1}")

    # 1) .pom files
    pom_dir = args.input if any(args.input.glob("*.pom")) else args.input / "curry"
    poms = classify_pom_files(pom_dir)
    if args.pom:
        poms.main = args.pom
    if poms.main is None:
        sys.exit(f"No main .pom file found in {args.input} or {args.input / 'curry'}")
    contacts = read_pom(poms.main)
    print(f"[{subject}] {poms.main.name}: {len(contacts)} contacts on {contacts['electrode'].nunique()} electrodes")
    contacts, renumbered = make_labels_unique(contacts)
    if renumbered:
        print(f"[{subject}] repeated labels on {renumbered}: renumbered 1..n per electrode "
              f"(original names kept in pom_label)")

    # 2) choose the CT and fit the contacts onto its metal
    dicom = None
    if args.ct:
        ct = load_ct(args.ct)
        fit = fit_to_overlay(contacts, ct) if _is_overlay_file(args.ct) else fit_pom_to_ct(contacts, ct, args.metal_hu)
        candidates = pd.DataFrame([{"nifti": args.ct.name, "status": "selected", "reason": "given with --ct"}])
    else:
        try:
            ct, fit, candidates, dicom = select_ct(args.input, imaging, contacts, args.metal_hu, temp_dir)
        except NoUsableCT as err:
            print(f"[{subject}] ERROR: {err}.\n"
                  f"[{subject}] Add the post-op CT to the Imaging folder, or pass it with --ct.")
            _report_failure(args, err.table, out_dir, subject)
            return 2
    print(f"[{subject}] CT: {ct.path.name}  voxel {ct.pixdim.round(3)} mm, shape {ct.shape}")
    print(f"[{subject}] placement: {fit.method}")
    print(f"[{subject}] fit: median {fit.median_mm:.2f} mm to metal, "
          f"{fit.n_within_1mm}/{len(contacts)} contacts within 1 mm")

    if fit.median_mm > MAX_MEDIAN_MM:
        _report_failure(args, candidates, out_dir, subject)
        print(f"[{subject}] ERROR: the contacts do not fit this CT (median {fit.median_mm:.2f} mm, limit "
              f"{MAX_MEDIAN_MM:g} mm). No electrodes.txt written. Check that the CT and .pom are from the same implant.")
        return 3

    contacts[["vox_i", "vox_j", "vox_k"]] = fit.vox
    contacts[["R", "A", "S"]] = fit.ras
    contacts["dist_to_metal_mm"] = fit.dist_mm
    far = contacts[contacts["dist_to_metal_mm"] > FAR_MM]
    if len(far):
        print(f"[{subject}] WARNING: {len(far)} contact(s) more than {FAR_MM:g} mm from metal: " +
              ", ".join(f"{r.label} ({r.dist_to_metal_mm:.1f} mm)" for r in far.itertuples()))

    # 3) SOZ
    contacts, soz_source, soz_sets = tag_contacts(contacts, poms)
    print(f"[{subject}] SOZ: {int(contacts['is_soz'].sum())} contacts ({soz_source}); "
          f"other tagged: {int((contacts['other_tagged'] != '').sum())}")
    if len(soz_sets) > 1:
        print(f"[{subject}] SOZ sets kept apart: " + ", ".join(f"{n} ({len(v)})" for n, v in soz_sets.items()))

    # 4) files
    fig_dir.mkdir(parents=True, exist_ok=True)
    export.write_electrodes_txt(contacts, out_dir / "electrodes.txt")
    ct_json = export.copy_scan(ct.path, out_dir / "CT.nii.gz")
    if ct_json is None:
        print(f"[{subject}] WARNING: {ct.path.name} has no JSON sidecar, so no CT.json was written")
    t1_json = None
    if args.t1:
        t1_json = export.copy_scan(args.t1, out_dir / "T1.nii.gz")
        if t1_json is None:
            print(f"[{subject}] WARNING: {args.t1.name} has no JSON sidecar, so no T1.json was written")
    export.write_soz_lists(contacts, soz_sets, out_dir)
    export.write_contacts_csv(contacts, out_dir / "contacts.csv")
    export.write_candidates_csv(candidates, out_dir / "ct_candidates.csv")
    export.write_summary({
        "subject": subject,
        "ct_source": str(dicom or ct.path),
        "ct_json_source": "made from the DICOM files by dcm2niix" if dicom else str(ct_json) if ct_json else None,
        "t1_source": str(args.t1) if args.t1 else None,
        "t1_json_source": str(t1_json) if t1_json else None,
        "ct_voxel_mm": ct.pixdim.tolist(),
        "ct_shape": list(ct.shape),
        "pom_main": poms.main.name,
        "pom_soz_files": [p.name for p in poms.soz],
        "n_contacts": len(contacts),
        "fit_median_mm": round(fit.median_mm, 3),
        "fit_within_1mm": fit.n_within_1mm,
        "fit_method": fit.method,
        "pom_to_ct_ras_matrix": None if fit.transform is None else fit.transform.round(5).tolist(),
        "renumbered_electrodes": renumbered,
        "outlier_contacts_gt_2mm": {r.label: round(r.dist_to_metal_mm, 2) for r in far.itertuples()},
        "metal_hu": args.metal_hu,
        "soz_rule": soz_source,
        "soz_contacts": contacts.loc[contacts["is_soz"], "label"].tolist(),
        "soz_sets": soz_sets,
    }, out_dir / "run_summary.json")

    # 5) figures
    if not args.no_figures:
        plotting.plot_mip(ct, contacts, f"{subject} - {ct.path.name}", fig_dir / "mip_contacts.png")
        plotting.plot_along_electrodes(ct, contacts, f"{subject} - {ct.path.name}", fig_dir / "along_electrodes.png")
        plotting.plot_fit_quality(contacts, fig_dir / "fit_quality.png")
        if "voxel_volume_mm3" in candidates:
            plotting.plot_ct_candidates(candidates, fig_dir / "ct_candidates.png")
        (fig_dir / "electrodes").mkdir(exist_ok=True)
        for electrode in contacts["electrode"].unique():
            plotting.plot_electrode_slices(ct, contacts, electrode, fig_dir / "electrodes" / f"{electrode}.png")

    print(f"[{subject}] wrote {out_dir}")
    return 0


def _report_failure(args: argparse.Namespace, table: pd.DataFrame, out_dir: Path, subject: str) -> None:
    """Say why each scan was dropped. A patient folder is never filled with a run that failed."""
    if args.output:
        out_dir.mkdir(parents=True, exist_ok=True)
        export.write_candidates_csv(table, out_dir / "ct_candidates.csv")
        print(f"[{subject}] Every series and why it was not used: {out_dir / 'ct_candidates.csv'}")
    else:
        print(f"[{subject}] Nothing was written. Add --output <folder> to get a table of every series.")


if __name__ == "__main__":
    raise SystemExit(main())
