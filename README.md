# pom-to-voxtool

Turn Curry `.pom` electrode files plus a patient's `Imaging/` folder into the three
inputs needed for [ieeg-recon](https://github.com/penn-neurobridge/ieeg-recon):

| Output | What it is | Used as |
|---|---|---|
| `electrodes.txt` | contact voxel coordinates in [voxTool](https://github.com/penn-neurobridge/voxTool) format | `ieeg-recon --elec` |
| `CT.nii.gz` | the highest-resolution post-op CT (contacts are in its voxel grid) | `ieeg-recon --ct` |
| `soz_electrodes.txt` | seizure-onset-zone contact labels, one per line | your analysis |

## Quick start

```bash
uv sync
uv run python codes/run_analysis.py --help
uv run python codes/run_analysis.py --input input/Id_01 --output output/
uv run python codes/run_analysis.py --input input/Id_02 --output output/
```

Each takes about a minute or less. Results go to `output/<subject>/`.

Then, for ieeg-recon:

```bash
docker run -v "$(pwd)/output/Id_01:/data/input" -v "/path/to/out:/data/output" \
  nishantsinha89/ieeg_recon:latest \
  --t1 /data/input/T1.nii.gz --ct /data/input/CT.nii.gz \
  --elec /data/input/electrodes.txt --output-dir /data/output --modules "1,2,3,4"
```

(You still need to add the patient's pre-implant `T1.nii.gz`.)

## The example: Id_01

`input/Id_01/` is a copy of the real patient folder (it is git-ignored, never committed):

```
input/Id_01/
  Imaging/                     # dcm2niix output: <series>.nii.gz + <series>.json sidecars
  Id_01_CTxyNo.pom             # all 149 contacts (14 depth electrodes)
  Id_01_CTxyNo_SOZ.pom         # same contacts, colour-coded (2 = SOZ, 30 = other tag)
  Id_01_CTxyNo_SOZonly.pom     # only the 18 SOZ contacts
```

Expected result: CT `N08_00A_PostOp_SEEG_DBS_48268.nii.gz`, 149/149 contacts within 1 mm of
electrode metal (median 0.27 mm), 18 SOZ contacts (ROP1-2, RJ1-6, RP1-6, RK5-8).

## The example: Id_02 (head-frame `.pom`)

Same layout as Id_01, in `input/Id_02/` (or point `--input` at the folder wherever it is):

```
input/Id_02/
  Imaging/                     # includes the post-implant CT
  Id_02_EEG.pom                # all 149 contacts (11 depth electrodes), mm in Curry's head frame
  Id_02_EEG_SOZ.pom            # same contacts, colour-coded
  Id_02_EEG_T1MRIcoords*.pom   # MRI-space copies: skipped automatically
```

```bash
uv run python codes/run_analysis.py --input input/Id_02 --output output/
```

Expected result: 149/149 contacts within 1 mm of metal (median 0.27 mm), 19 SOZ contacts, RT and RP
renumbered. The folder holds two copies of the same CT under different names; either gives the same
contacts. Add `--ct <file>` to choose one.

## Check that a run reproduces

```bash
shasum -a 256 output/Id_0[12]/electrodes.txt output/Id_0[12]/soz_electrodes.txt
```

| File | SHA-256 |
|---|---|
| `Id_01/electrodes.txt` | `747c8e86db9c79c8240cbb7a516ce6a22c8fa1cdf8bd49408bc8718dfb783684` |
| `Id_02/electrodes.txt` | `f8c1cf8326516c623867660be9cbe1fbc04552478552bd6fec98f2e1050adb33` |
| `Id_01/soz_electrodes.txt` | `8c32cdaf69c6a9a56ca7176b98c33c787b0f898337e50c183bc590363995accb` |
| `Id_02/soz_electrodes.txt` | `a7bfd970571c6ad1d4487073eaba883f1e25aaf157f1a7b2341f6735eb6cb450` |

The patient data is not in this repository: get the `input/` folders separately.

## Inputs

**Patient folder (`--input`)** containing `Imaging/` and the `.pom` files. Roles are detected
from file names (spaces/underscores/case ignored):

| Name contains | Role |
|---|---|
| `SOZonly` / `SOZ only` | SOZ-only contacts |
| `SOZ` | all contacts with SOZ colour codes |
| neither (and not `IED`, `interictal`, `RFA`, `test`) | main contact list |
| `MRxyNo`, `T1MRI`, `BRAVO`, `MPRAGE` | skipped with a warning (MRI-space coordinates) |

**`.pom` blocks used** (Curry point file, plain text):

| Block | Column(s) | Units / meaning |
|---|---|---|
| `LOCATION_LIST` | x, y, z | either CT voxel indices with y counted from the opposite side (Id_01), or mm in Curry's head frame (Id_02) |
| `REMARK_LIST` | label | contact name, e.g. `RX1`; electrode = label without trailing digits |
| `COLOR_LIST` | color | Curry colour index: 0 untagged, 2 SOZ, other values = other tags |
| `POINT_TRAFO` | 4x4 | tells the two kinds apart: it carries the CT voxel size for CT-grid files, and only axis flips for head-frame files |

Repeated labels (e.g. RT1-5, RT1-5, RT1-4 on one lead) are renumbered 1..n in file order, in both the
main and SOZ files. The original name is kept as `pom_label` in `contacts.csv`.

**`Imaging/`**: NIfTI files with dcm2niix JSON sidecars. Sidecars are matched by exact name, or by
`<prefix>_*_<series>.json` (e.g. `hn005a_4.nii.gz` <-> `hn005a_Bra_routine_wo_4.json`).

## How it works

1. **Read the `.pom` files** (`codes/pom_io.py`).
2. **Pick the CT** (`codes/ct_select.py`). A series is kept if it is `Modality: CT`, axial, has at least
   100 slices, and is not an electrode-localization overlay (those are MR images labelled CT).
   The rest are ranked by voxel volume (smaller = higher resolution). The finest ones must
   contain metal (more than 1000 voxels above 2500 HU). If several tie, the one the contacts fit best wins.
3. **Fit the contacts.** *CT-grid `.pom`* (`codes/preprocessing.py`): start from `[x, (ny-1)-y, z]`, then run a rigid
   iterative-closest-point fit that moves all contacts together onto the CT's metal voxels.
   *Head-frame `.pom`* (`codes/registration.py`): the file does not say where the CT is, so search all
   24 axis orientations and a grid of shifts against metal deep in the head, then refine with the same
   rigid fit against all metal. No scaling or per-contact adjustment is applied in either case.
   CT values are converted to Hounsfield units using the NIfTI scale factors.
4. **Tag SOZ** (`codes/soz.py`). Use the SOZ-only file if present, otherwise colour 2 in the SOZ file.
   Other non-zero colours are reported as `other_tagged`.
5. **Write outputs** (`codes/export.py`) and **QA figures** (`codes/plotting.py`).
   `codes/run_analysis.py` is the command-line entry point that runs the steps in order.

## Outputs (`output/<subject>/`)

| File | Contents |
|---|---|
| `electrodes.txt` | tab-separated `label  i  j  k  D  N 1`; `i j k` = integer **0-based** voxel indices in `CT.nii.gz`; `D` = depth lead; `N` = contacts on that electrode |
| `CT.nii.gz` | copy of the selected CT |
| `soz_electrodes.txt` | SOZ contact labels |
| `contacts.csv` | `label, pom_label, electrode, vox_i/j/k` (float, 0-based), `R, A, S` (scanner mm), `dist_to_metal_mm`, `is_soz`, `other_tagged`, original `pom_x/y/z` |
| `ct_candidates.csv` | every series in `Imaging/`, with resolution, status (`selected` / `not chosen` / `rejected`) and the reason |
| `run_summary.json` | chosen CT, fit statistics, `.pom` files and SOZ rule used |
| `figures/mip_contacts.png` | maximum-intensity projections with contacts (red SOZ, orange other tagged, blue rest) |
| `figures/along_electrodes.png` | CT resliced along every electrode with its contacts: the quickest check of the fit |
| `figures/electrodes/<name>.png` | orthogonal slices through each electrode |
| `figures/fit_quality.png` | histogram of contact-to-metal distances |
| `figures/ct_candidates.png` | resolution of the CT series considered and why each was dropped |

**Checking a run:** `fit_median_mm` should be well under 1 mm. The program stops without writing
`electrodes.txt` when it cannot give a trustworthy result:

| Exit code | Meaning | What to do |
|---|---|---|
| 0 | results written | look at `figures/along_electrodes.png` |
| 2 | no usable post-implant CT in `Imaging/` | read the reasons in `ct_candidates.csv`; add the CT or pass `--ct` |
| 3 | median fit worse than 1 mm | the CT and `.pom` are probably from different implants; try another CT with `--ct` |

## Options

| Flag | Default | Meaning |
|---|---|---|
| `--input` | required | patient folder |
| `--output` | required | output root |
| `--subject` | name of `--input` | output sub-folder name |
| `--imaging` | `<input>/Imaging` | imaging folder |
| `--pom` | auto | main `.pom` file |
| `--ct` | auto | skip selection and use this CT |
| `--metal-hu` | 2500 | HU threshold for electrode metal |
| `--no-figures` | off | skip figures |

## Layout

```
README.md  pyproject.toml  uv.lock
input/      patient folders (git-ignored)
codes/      run_analysis.py (entry point), pom_io.py, ct_select.py, preprocessing.py,
            registration.py, soz.py, export.py, plotting.py
output/     results per subject, with figures/ (git-ignored: contains patient data)
```

To get started from a fresh clone:

```bash
git clone git@github.com:penn-neurobridge/pom-to-voxtool.git
cd pom-to-voxtool
uv sync
mkdir -p input/Id_01   # put Imaging/ and the .pom files here
uv run python codes/run_analysis.py --input input/Id_01 --output output/
```
