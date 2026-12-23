# pom-to-voxtool

Turn Curry `.pom` electrode files plus a patient's `Imaging/` folder into the three
inputs needed for [ieeg-recon](https://github.com/penn-neurobridge/ieeg-recon):

| Output | What it is | Used as |
|---|---|---|
| `electrodes.txt` | contact voxel coordinates in [voxTool](https://github.com/penn-neurobridge/voxTool) format | `ieeg-recon --elec` |
| `CT.nii.gz` | the scan the contacts belong to: a post-op CT, or an MRI with the CT merged in (contacts are in its voxel grid) | `ieeg-recon --ct` |
| `CT.json` | that CT's JSON sidecar, copied unchanged | scan details for `CT.nii.gz` |
| `T1.nii.gz`, `T1.json` | the pre-implant T1 MRI and its JSON, if you name one with `--t1` | `ieeg-recon --t1` |
| `soz_electrodes.txt` | seizure-onset-zone contact labels, one per line | your analysis |

## Quick start

```bash
uv sync
uv run python codes/run_analysis.py --help
uv run python codes/run_analysis.py --input /path/to/data/Id_01
uv run python codes/run_analysis.py --input /path/to/data/Id_02
```

Each takes about a minute or less. The scans and `.pom` files are read where they are, and the results
go to a `voxtool/` folder inside the same patient folder:

```
data/Id_01/
  Imaging/     # NIfTI + JSON (input, not changed)
  curry/       # .pom files (input, not changed); they can also sit directly in Id_01/
  voxtool/     # results
```

To write somewhere else, add `--output output/`; results then go to `output/<subject>/`.

Then, for ieeg-recon:

```bash
docker run -v "$(pwd)/output/Id_01:/data/input" -v "/path/to/out:/data/output" \
  nishantsinha89/ieeg_recon:latest \
  --t1 /data/input/T1.nii.gz --ct /data/input/CT.nii.gz \
  --elec /data/input/electrodes.txt --output-dir /data/output --modules "1,2,3,4"
```

The T1 is not picked automatically: name it with `--t1 path/to/scan.nii.gz`. Use one acquired before the
implant. A scan taken afterwards can show electrode holes in the skull or ablation lesions.

## The example: Id_01

`input/Id_01/` is a copy of the real patient folder (it is git-ignored, never committed):

```
input/Id_01/
  Imaging/                     # dcm2niix output: <series>.nii.gz + <series>.json sidecars
  Id_01_CTxyNo.pom             # all 149 contacts (14 depth electrodes)
  Id_01_CTxyNo_SOZ.pom         # same contacts, colour-coded (2 = SOZ, 30 = other tag)
  Id_01_CTxyNo_SOZonly.pom     # only the 18 SOZ contacts
```

Expected result: 149/149 contacts within 1 mm of electrode metal (median 0.27 mm), 18 SOZ contacts.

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
contacts, and the one with the more complete JSON is used.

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

**Patient folder (`--input`)** containing `Imaging/` and the `.pom` files (directly inside it or in `curry/`). Roles are detected
from file names (spaces/underscores/case ignored):

| Name contains | Role |
|---|---|
| `SOZ` | contacts with SOZ colour codes (there can be several files) |
| `CTxyNo`, without `SOZ` | main contact list, preferred |
| none of these (and not `IED`, `interictal`, `RFA`, `test`) | main contact list if there is no `CTxyNo` file |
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
2. **Pick the scan** (`codes/ct_select.py`). These places are searched in order, stopping at the first
   one with a scan that fits (90 % of contacts within 1 mm of metal, median 1 mm or less):
   1. CTs in `Imaging/`: `Modality: CT`, axial, at least 100 slices, more than 1000 voxels above 2500 HU.
   2. CTs in other sub-folders of the patient folder, such as `id/`. A JSON sidecar is not required here.
   3. DICOM series under `Imaging/`, converted with `dcm2niix` (must be installed) in a temporary folder.
   4. `Electrode Localization` scans in `Imaging/`: an MRI with the CT's metal merged in.

   A `.pom` marked on a CT already lies on that CT's metal **before any fitting**, so this is tested first
   and settles which CT it is. If no CT passes, the contacts are fitted to the finest CTs, then coarser ones.
   When scans of one acquisition are equally good (such as a dual-energy pair), the order is: highest tube voltage,
   no metal-artefact filter (iMAR), sharpest kernel, most complete JSON.
3. **Fit the contacts.** *CT-grid `.pom`* (`codes/preprocessing.py`): start from `[x, (ny-1)-y, z]`, then run a rigid
   iterative-closest-point fit that moves all contacts together onto the CT's metal voxels.
   *Head-frame `.pom`* (`codes/registration.py`): the file does not say where the CT is, so search all
   24 axis orientations and a grid of shifts against metal deep in the head, then refine with the same
   rigid fit against all metal. No scaling or per-contact adjustment is applied in either case.
   CT values are converted to Hounsfield units using the NIfTI scale factors.
   *MRI + CT overlay:* same search, using the spots that stand out most from their surroundings as metal.
4. **Tag SOZ** (`codes/soz.py`). SOZ = colour 2 in the SOZ files. Files listing every contact are used before
   partial ones. If files mark different contacts (such as one file per seizure type), each set is kept
   under its own name. Other non-zero colours are reported as `other_tagged`.
5. **Write outputs** (`codes/export.py`) and **QA figures** (`codes/plotting.py`).
   `codes/run_analysis.py` is the command-line entry point that runs the steps in order.

## Outputs (`<input>/voxtool/`, or `<output>/<subject>/`)

| File | Contents |
|---|---|
| `electrodes.txt` | tab-separated `label  i  j  k  D  N 1`; `i j k` = integer **0-based** voxel indices in `CT.nii.gz`; `D` = depth lead; `N` = contacts on that electrode |
| `CT.nii.gz` | copy of the selected CT |
| `CT.json` | copy of that CT's JSON sidecar; if it has none, a warning is printed and no file is written |
| `soz_electrodes.txt` | SOZ contact labels |
| `soz_electrodes_<set>.txt` | only if the SOZ files mark different contacts: one list per set (`soz_electrodes.txt` then has all of them, and `contacts.csv` a `soz_set` column) |
| `contacts.csv` | `label, pom_label, electrode, vox_i/j/k` (float, 0-based), `R, A, S` (scanner mm), `dist_to_metal_mm`, `is_soz`, `other_tagged`, original `pom_x/y/z` |
| `ct_candidates.csv` | every series considered, with resolution, status (`selected` / `not chosen` / `rejected`) and the reason |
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
| 2 | no scan shows electrodes that match the contacts | add the CT, or pass it with `--ct` |
| 3 | the scan given with `--ct` does not fit (median worse than 1 mm) | the CT and `.pom` are probably from different implants; try another CT with `--ct` |

After a failed run nothing is written to the patient folder. Add `--output <folder>` to get `ct_candidates.csv`,
which gives the reason for every series.

## Options

| Flag | Default | Meaning |
|---|---|---|
| `--input` | required | patient folder |
| `--output` | `<input>/voxtool` | output root; results go to `<output>/<subject>/` |
| `--subject` | name of `--input` | output sub-folder name |
| `--imaging` | `<input>/Imaging` | imaging folder |
| `--pom` | auto | main `.pom` file |
| `--ct` | auto | skip selection and use this CT |
| `--t1` | none | pre-implant T1 to copy, with its JSON, to `T1.nii.gz` |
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
