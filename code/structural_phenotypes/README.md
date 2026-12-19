# RF1 structural phenotypes

## Linux2 in two commands

Use `tmux new-session -A -s rf1-structural` to start or reattach to the job.
Detach with **Ctrl-b**, release both keys, then **d**. Inside the session run

```bash
cd /ZPOOL/data/projects/rf1-wmh
git status --short --branch
git pull --ff-only origin main
git rev-parse HEAD
bash code/run_structural.sh
```

Check the status line before pulling. If the branch differs, edits conflict or a
fast-forward fails, preserve your work. Inspect `git remote -v`, `git status`,
`git diff`, `git diff --cached` and, after `git fetch origin main`,
`git log --oneline --left-right HEAD...origin/main`. Resolve the discrepancy
before continuing. No resets or forced updates.

The wrapper provisions or reuses `$HOME/.venvs/rf1-structural`, checks the three
[pinned packages](requirements.txt), checks the mounts and runs serially with headless
figures. No containers or segmentation jobs are started. The first run needs access
to Python packages or an approved wheelhouse. Use `bash code/run_structural.sh preflight`
for just the setup checks without opening images.

The run prints a private directory under `$HOME/.local/share/rf1-structural`
and, when ready, a **private preview** in that run's `github/` directory. Check
the preview's README and TSVs. Confirm these RF1 IDs and data are intended for
public release now. The run itself never publishes data.

**Publish the prepared preview** with a separate command in the same checkout

```bash
bash code/run_structural.sh publish
```

This commits and pushes directly to **public** `DVS-Lab/rf1-wmh` main.
The publisher verifies the remote commit and prints its SHA. Send the SHA back
for review. Future runs replace the seven managed files under `results/structural/`.
Previous public versions remain in Git history. No broad staging commands are needed.

| Public file | What it contains |
|---|---|
| `visits.tsv` | RF1 BIDS subject and session, scan counts, traceable left, right, bilateral and eTIV volumes and five separate WMH candidates. The PI selection field remains empty. |
| `qc.tsv` | Per-measure technical stages, first failure, selected technical flags, visual review status, within-visit source groups, available version triples and verified WMH voxel counts and voxel volumes. |
| `coverage.tsv` and `agreement.tsv` | Recomputed for the exported visits only. Pairwise comparisons require the same FLAIR. |
| `README.md` | Workflow revision, interpretation and unique-person and same-visit coverage. |
| `figures/distributions.png` and `figures/difference_all.png` | Plots of the exported measures. No image overlays. |

The public subset uses observed BIDS visits with a T1w or FLAIR acquisition,
`sub-` plus five digits and `ses-` plus two digits. Preserve leading zeros. Omit
source-excluded and colliding identities, and manifest-only visits. Unresolved
measurements stay blank. A verified zero stays zero. Protocol strings, scanner
serials, ages, identifying dates, paths, original filenames, logs, private reasons,
reviewer information, linkage and images never enter the public schema.
The complete private audit includes additional records so its denominators can differ.
Each release checks the authoritative source exclusions again. If they cannot be
read, or a previewed person is now excluded, publication stops.

The publisher validates the selected run, exact preview hashes, branch, origin,
remote tip, workflow revision and result paths. It checks committed files against
the preview before pushing. Unrelated local edits stay local. If a push is interrupted,
repeat the publish command. If main moved, inspect and fast-forward safely, then
rerun. If publication is blocked, do not copy private audit files into Git.
`paste_back.txt` is still available for reviewed aggregate feedback.

| Exit | Meaning |
|---|---|
| 0 | Successful preflight or publication, or complete technical run. Human review remains pending. |
| 3 | Private run finished with incomplete coverage or review needs. You may publish if the run printed a ready preview. |
| 2 | Setup, execution or publication stopped. See the error and, for failed runs, the private `.pending-*/diagnostic.log`. |

## Private FreeSurfer recovery

To recover existing measurements for a defined group, set `list` to a private
file with one five-digit RF1 ID per line. The `sub-` prefix is optional.
Keep leading zeros. Repeated IDs produce one row. Include IDs with no known
scan to account for missing records.

```bash
cd /ZPOOL/data/projects/rf1-wmh
git pull --ff-only origin main &&
bash code/run_structural.sh recover-fs --sublist "$list"
```

This reads the current scans, reconstruction logs, stats and fMRIPrep records.
It can run alongside MRIQC. There is no reconstruction, segmentation, network
transfer or publication step. A previous audit is optional. Use the same
`RF1_STRUCTURAL_OUT` to include its source-verified DeepWMH results. The
command checks the source exclusion directory before and after recovery and
omits excluded IDs. Missing mounts or an unavailable policy stop the run.

Each successful run prints counts and a unique `fs-preliminary-*/preliminary.tsv`
under the private output root. Exit 0 means the table was written, including
any missing or uncertain cases. Exit 2 means the command stopped. To copy just
this table, run the printed `scp` command on your Mac. Supply `--ssh-host USER@HOST`
to change the printed hostname from `linux2`. Keep all results and the selection
list private. Recovery never changes the audit receipt or the release preview.

### Reading the preliminary table

Each row represents a **person**. Each reported FreeSurfer volume describes a
single reconstruction. Never join a suggested visit to behavioral data or
copy a measurement to multiple visits. Check `visit_confidence` separately
from the label check and visual QC.

| Visit confidence | Interpretation |
|---|---|
| `verified` | Only this level fills `verified_visit`. The audit traced the reconstruction inputs to one visit and found no blocking flags. A later use of that anatomy stays at the original visit. |
| `supported` | Every numbered original matches raw T1 data or a native fMRIPrep T1 with fully resolved sources at one visit. This fills only `suggested_visit`. Equality requires matching grids and identical voxels after axis permutations and flips. |
| `suggestive` | Processing records, input names or original-to-T1 transforms point to one visit. Only `suggested_visit` is filled. |
| `single_available` | A single current T1 visit is the only basis for a suggestion. Historical inputs could differ. |
| `ambiguous`, `unresolved` | Multiple plausible visits or insufficient evidence. Both visit fields stay empty. |
| `mixed`, `conflict` | Inputs span visits or records disagree. Keep the estimate unassigned and inspect the private sources. |
| `longitudinal`, `competing` | A longitudinal product or multiple reconstructions require separate review. No reconstruction is selected. |

`visit_evidence` lists the signals used. Check `t1_visits` and `t1_count` for
repeats. `fs_status` describes extraction completeness. `complete_candidate`
means all seven numbers were recovered, including any provisional hippocampal
values. `partial_candidate` retains usable sides and independent measures.
`no_record` and `no_reconstruction` distinguish missing records from missing
derivatives. Review any processing, identity or build concern before use.
`visual_qc` stays `unreviewed`.

Volumes are in mm³. Hippocampal values use `Volume_mm3` from `aseg.stats`
with the left and right names and IDs 17 and 53. Entorhinal values use `GrayVol`
in the respective Desikan–Killiany `aparc.stats`. Each bilateral sum requires
both sides from the same reconstruction. eTIV uses the `aseg.stats` header.
Blank cells indicate missing or held results. The two DeepWMH columns refer
only to their named sessions in the last validated private preview. They
do not imply a match to the FreeSurfer anatomy. `no_snapshot` or
`snapshot_unavailable` leaves these columns empty.

`hippocampal_lut` records the independent label check. `checked_local` uses
`--lut FILE`, the reconstruction, the subjects directory or `FREESURFER_HOME`.
If no local table is found, recovery tries a single read from the installed
`/ZPOOL/data/tools/fmriprep-25.2.5.simg` with Apptainer or Singularity. Set
`FMRIPREP_IMAGE` to an absolute path to another trusted local image if needed.
`checked_image` requires the exact FreeSurfer build and both label mappings.
`build_unconfirmed` or `unavailable` leaves correctly named and numbered
hippocampal volumes provisional. A conflicting table withholds hippocampal
values. To recheck, rerun with `--lut /path/to/FreeSurferColorLUT.txt` from
the corresponding installation.

`summary.txt` contains exact private counts. `paste_back.txt` gives an
aggregate for review with counts below ten suppressed. `reconstructions.tsv` preserves the
original audit fields, stats checks and additional evidence for each
reconstruction. An original `lut_unverified` flag can coexist with a later
`checked_image` result. Use `sources.tsv` for links, `discrepancies.tsv` for
exceptions and `run_manifest.json` for settings, revision and input fingerprints.
These detailed files remain on Linux2.

## Blinded WMH comparison on Linux2

Start from the same private audit directory used for the structural preview.
The default is `$HOME/.local/share/rf1-structural`. If you changed
`RF1_STRUCTURAL_OUT`, set it to that same directory in the new shell. Keep the
selection list outside Git. Use one five-digit ID per line, optionally prefixed
with `sub-`. This command requires an explicit list and uses only `ses-01`.

For a first pass with the historical predictions, set `list` to the absolute
path of the private MRIQC list on Linux2 and run

```bash
cd /ZPOOL/data/projects/rf1-wmh
git pull --ff-only origin main &&
nice -n 10 bash code/run_structural.sh blind --sublist "$list" --include-provisional
```

Run this in a new tmux window with **Ctrl-b**, then **c**. MRIQC can keep
running. The command reads existing images one case at a time, with one
numerical thread. It starts no segmentation jobs and modifies no source
images, audit decisions, preview or Git results. An existing ready preview is
required. If it is missing, check the output root before repeating the structural
audit. Exit 3 from that audit is usable when a ready preview was created.

### What goes into the reader

- Without `--include-provisional` all five masks must have verified sources.
  Require a single usable baseline FLAIR and a verified DeepWMH result in either
  mode. The other four contours are TrUE-Net MWSC and UKBB, each with and
  without white matter masking, using probabilities strictly greater than 0.5.
- The opt-in permits historical TrUE-Net maps only when the audit links the
  count, volume and grid to a single visit and acquisition. Identical archived
  predictions can occur in multiple folders. Different thresholded locations
  at the same volume cause a hold. These comparisons remain **provisional**.
  Agreement cannot prove the original FLAIR, T1 or masking history.
- The builder checks current exclusions, input fingerprints, voxel counts,
  volumes and native grids. When the audit only recorded FLAIR size and path,
  it also checks modification time and affine and records the current hash.
  It uses lossless axis permutations and flips to orient the display. There
  is no registration, interpolation or header repair. The viewer shows
  windowed grayscale slices with a common contrast setting per scan.
- Default maximum is 20 cases. Use `--count 40` for up to 40 if a full review
  is preferred. For a sample, reserve a quarter for cases with an empty mask
  first and then the largest absolute between-method volume spread. Draw the
  rest across low, middle and high thirds of the median of the three unmasked
  volumes. Use the audit seed, balance protocols and give older scans the
  audit's 3:1 weight where its age cutoff and the scan's age are known.
  Failed image checks move to holds and the queue supplies replacements.
  If the limit covers the pool, take all eligible cases. Each new packet has
  fresh case order, case codes and independent A–E assignments per case.
  Keep the same packet to resume or obtain a second reading.

### Offline review on a Mac

If the packet has already been built, **skip the build step**. Keep the
original on Linux2 and use the same `RF1_STRUCTURAL_OUT` as before. Run the
following on Linux2, replacing `linux2` with the SSH alias or `USER@HOST`
you normally use from the Mac.

```bash
cd /ZPOOL/data/projects/rf1-wmh
git pull --ff-only origin main &&
bash code/run_structural.sh blind-pack --ssh-host linux2
```

When there is more than one packet, add `--packet blind-<id>` using the
folder name from the original viewer link. The command checks the original
key, the reader contents and current exclusions. It prints the ZIP size and
two separate Mac commands. It never connects to another machine or uploads
anything. Repeating it preserves the original case order and letters.

1. Paste the first block, including both parentheses, into a **local Mac
   Terminal**. It creates a private folder under your home directory, downloads
   the ZIP with one `scp` call, verifies SHA-256, extracts the viewer and opens
   it in your browser. Save the displayed folder path. You can disconnect now.
   To reopen, open the extracted `index.html` and use **Resume** with a saved
   progress file. No Mac checkout or additional Python environment is needed.
2. Only the original HTML and expected PNGs are copied. Older packets still
   display the original Linux2 storage reminder because the page is preserved
   byte for byte. The ZIP and extracted slices are unencrypted. Use a private
   study device and keep the folder and JSON downloads out of Git and shared
   or synced storage. Keep the assignment key and participant list on Linux2.
3. After all readers finish, use the separate printed `ssh -T` command on the
   Mac to send the final JSON to the Linux2 scorer over standard input.
   The command assumes reader R1 and the default Downloads filename. Change
   the path if needed. Only the final ratings travel back. Scoring writes
   results on Linux2 and prints their location. Keep the original Linux2
   packet intact through scoring.

### Review and decode

1. Use the downloaded viewer or open the original `reader/index.html` on
   Linux2. Leave `coordinator/` closed until all readers finish. The key is
   separated by folder, accessible to the account owner. Keep readers away
   from the original audit tables and named overlays.
2. Use a reader code such as `R1`. Scroll through all slices or use the arrow
   keys. Click a contour panel for a larger view beside the FLAIR. Press
   **C** to hide or show contours. Patient left is on the left. The jump
   buttons show the largest union, greatest disagreement and nearest central
   slice without marks when available. Check unmarked slices too, including
   the ventricular margins, deep white matter, motion and possible spill
   into CSF or outside the brain. A blank contour can also reflect a miss.
3. Rate each letter independently as **Accept**, **Uncertain** or **Fail**.
   Select a reason for any concern. **Save progress** downloads a private JSON
   checkpoint. Use **Resume** to load it. There is no automatic save. When
   every letter has a complete rating, use **Finish & export**. Confirm the
   download before closing. Keep JSON files private and outside Git.
   If a second reader is planned, use the same reader page with a fresh
   session and a different code before decoding either review.
4. Use the Mac return command above or score a file already on Linux2.
   For example, when a single final R1 file is in Linux2 Downloads, run

```bash
cd /ZPOOL/data/projects/rf1-wmh
bash code/run_structural.sh blind-score --ratings "$HOME"/Downloads/ratings-*-R1.json
```

With multiple files, replace the glob with one exact filename. Decoding
checks the packet ID, key, displayed files, current exclusions and all
ratings. Each invocation writes a separate private folder under
`coordinator/`. It contains the completed ratings, `decoded.tsv` with
second-review flags for uncertain and failed ratings, and `summary.tsv` with
counts by method, provenance and selection group. The coordinator can inspect
`holds.tsv` for omissions. Never commit these files or the selection list.
The enriched sample cannot estimate a cohort error rate. Use the review to
examine the volume discrepancy, then adjudicate concerns before choosing a
method. It does not validate a method, verify historical inputs, assign
`wmh_global_mm3`, or change the structural release.

## Fill missing WMH jobs for selected visits

Run from the project root on Linux2. Keep subject lists and review choices
private. The IDs and filenames below are fictitious. Use the latest published
audit and specify the intended session explicitly. Preview first.

```bash
bash code/run_structural.sh gaps --session 02 --subjects 00015 00017
bash code/run_structural.sh gaps --session 02 --subjects 00015 00017 --execute
```

Activate the lab's TrUE-Net and FSL environment first. The runner needs
`prepare_truenet_data`, `truenet`, `fslmaths`, `fslstats` and an identifiable
TrUE-Net version from Conda, package metadata or `truenet --version`.
Set `TRUENET_PRETRAINED_MODEL_PATH` if the weights are outside
`$CONDA_PREFIX/data/truenet/models/`. DeepWMH uses the existing
`deepwmh_all.sh` container, GPU and FSL setup.

The runner checks source exclusions, the released visit's QC rows, the
current BIDS images and existing predictions. It runs missing work serially.
An unverified prediction or ambiguous input needs review. Use one valid
FLAIR for DeepWMH. For TrUE-Net use the same FLAIR with each available valid
T1w from that visit. Both MWSC and UKBB are evaluated with and without the
WM mask. If a T1w is missing, inspect the printed counts of possible alternate
files and HeuDiConv series in that session. A baseline T1w cannot substitute
for a missing follow-up T1w.

With multiple T1w scans, compare the structural images, alignment and MRIQC
reports before selecting one. The private acquisition table also reads current
T1w and FLAIR IQMs from `derivatives/mriqc-26.1.1` in the BIDS project.
These metrics inform review and never exclude a scan automatically.
Use the exact reviewed BIDS filename to attach a saved result, for example

```bash
bash code/run_structural.sh gaps --session 02 --subjects 00015 \
  --choose-t1 00015=sub-00015_ses-02_run-1_T1w.nii.gz --execute
```

The runner verifies saved input and output hashes on reuse. Logs, cached
predictions and selected derivatives stay under the ignored
`derivatives/.wmh-fill/`, `derivatives/deepwmh-fill-*/` and
`derivatives/truenet-evaluate-fill-*/` directories. Each new DeepWMH batch
has its own summary. Existing batches are preserved. Execution returns 3 for
pending review or missing inputs and 2 for errors. Check the summary and
rerun the same command to resume eligible jobs. After processing, run
`bash code/run_structural.sh` for a fresh audit, inspect the private preview
and use the separate publication step above when ready. The gaps action
never publishes or selects a global WMH method.

## Recover existing results

To recheck the masks and look for archived evidence, use the regular audit
at the top of this page. It reads existing images and creates a new private
run. The separate `diagnose` command summarizes a previous run and leaves its
measurements unchanged. Keep the old inputs and the previous private run.

DeepWMH accepts exact 0/1 values. The [Linux2 encoding check](https://github.com/DVS-Lab/rf1-wmh/blob/afc0cc793aaedbd620d1e997b87917f485708281/results/structural/diagnostics.md)
also identified a specific 8-bit representation of binary masks. The audit
requires both stored codes 0 and 255, no other codes, zero intercept and
the exact float32 representation of 1/255 as the slope. It counts raw 255s,
then checks a separate scaled read. `wmh_candidates.tsv` records the encoding
and original scaled range. Source, grid, header, reported counts and volumes,
and optional FSL checks still apply. Never round or clip a probability map.

The public `qc.tsv` includes the following selected `technical_flags`. Use
`source_verified` for technical status. A match is a lead for review only.
Flags can coexist if several files were compared at the same visit.

| Flag | Interpretation and next check |
|---|---|
| `mask_qform_sform_conflict`, `flair_qform_sform_conflict`, `t1w_qform_sform_conflict` | A mask or an available scan at the visit has inconsistent spatial transforms. Check original geometry, processing history and alignment. No automatic header repair. |
| `map_match_same_collection`, `map_match_other_collection` | An unassigned TrUE-Net map agrees with a session summary by count and volume and with a FLAIR grid. The summary may come from another output directory. Check the run log, actual input pair and mask operation. |
| `map_numbers_only`, `map_matches_multiple_visits` | At least one numerical match lacks a matching grid, or a file fits several sessions. See private `map_checks.tsv` for each comparison. |
| `possible_cross_visit_t1` | The historical preprocessing script has an earlier T1 fallback. Confirm actual use from the log. |
| `fs_orig_compared`, `fs_orig_exact_match` | For an unresolved FreeSurfer reconstruction, an imported `mri/orig/NNN.mgz` was compared to a T1 at this visit. An exact match requires the same grid and identical voxels after axis permutations and flips only. See `orig_comparison` in private `sources.tsv`. Check all inputs, build and possible reuse. Preprocessing can prevent equality. |
| `lut_unverified` | Check the FreeSurfer label table for the reconstruction. Pass its local file via `--lut` if needed. |

Retain unresolved cases for review. No match can also mean the relevant
archive, input or grid evidence is unavailable. Do not rerun a historical
batch wrapper to diagnose missing data. Older scripts can reuse the same
output path across visits or replace a session summary.

## Diagnose an already published run

On Linux2, use the same account and `RF1_STRUCTURAL_OUT` setting as the original run.
From the project checkout on `main`, run

```bash
git pull --ff-only origin main
bash code/run_structural.sh diagnose --publish
```

This prints a Markdown report and pushes only `results/structural/diagnostics.md`
to public `main`. Omit `--publish` for a local preview. There is no need to rerun
the audit, start segmentation, copy a file or stage anything manually.

The diagnostic uses the completed private run selected by `structural-ready.json`.
It checks the release hashes, current exclusions and the exact committed
`visits.tsv` and `qc.tsv`. A newer code revision is fine if both tables still match.
If they differ, check the selected output root and checkout. Do not replace the
original receipt or upload the source tables from the private run.

Counts cover the released RF1 population. DeepWMH failures come from recorded
image checks for files at released visits. TrUE-Net and FreeSurfer totals also
include maps and reconstructions without a known visit for released people.
Only fixed labels, counts and a link to the input revision appear in the report.
Unrecognized errors are grouped as `other_private_error`. The default diagnostic reads tables only.
Publishing a new set of seven structural files leaves any previous diagnostic
in place. Run the diagnostic again to update it for the new tables.

### Investigate image checks and session links

To examine the original DeepWMH files on Linux2 and add counts to the same
report, use

```bash
bash code/run_structural.sh diagnose --inspect-masks --publish
```

Omit `--publish` for local inspection. This reads each DeepWMH mask serially
after checking its path and SHA-256 against the audit. It never rewrites
images or changes verified volumes. Use the same flag on retries. Publishing
the shorter report again will replace the extended report.

- **DeepWMH.** [The v1.0.1 final step](https://github.com/lchdl/DeepWMH/blob/v1.0.1/deepwmh/main/predict.py#L36-L48)
  creates a 0/1 array. Its [save routine](https://github.com/lchdl/DeepWMH/blob/v1.0.1/deepwmh/utilities/data_io.py#L285-L286)
  reuses the previous header. With integer storage, [NIfTI scaling](https://nipy.org/nibabel/nifti_images.html#data-scaling)
  can put the decoded foreground slightly above or below one. Check for
  exactly two raw integer endpoints, the expected slope and intercept,
  and agreement with the reported count and volume. Intermediate codes do
  not qualify. A separate check measures the largest qform versus sform
  distance at the eight mask volume corners. These ranges describe the
  discrepancy and do not define acceptance thresholds.
- **TrUE-Net.** Count maps with session directories and possible filename
  collisions. Use the existing map comparisons to count matches on grid,
  voxel count and volume. Even a unique match needs independent evidence
  connecting the output to the input scan and run.
- **FreeSurfer.** Count reconstructions with complete statistics, readable
  values, label lookup and T1 input evidence separately. A preprocessed
  anatomical reference can hide the original BIDS filename. An indirect
  T1 reference alone cannot assign a reconstruction to a visit.

## Configuration and evidence

Defaults are in [example.json](example.json). Pass `--config /absolute/path/config.json`
or `--sra-root`, `--wmh-root`, `--exclusions-root`, `--lut` and `--evidence` overrides
to the run or preflight. The publisher reuses the run's configuration.
Set `RF1_STRUCTURAL_OUT` in the shell before both commands to select another
private output root (owned by you, mode 0700, outside Git and both data trees).
Set `RF1_STRUCTURAL_PYTHON` to a Python 3.10–3.13 interpreter with venv support or
`RF1_STRUCTURAL_VENV` to another dedicated environment. No participant list,
assessment, crosswalk or age restriction is required.

For a private audit without a publication preview, the underlying entry point is
`python -B code/structural_phenotypes run --output-root "$OUT"` from an environment
with the pinned dependencies. Each run writes a fresh directory and renames it on
completion. Use the private README and input fingerprints to reproduce a run.
All filenames below refer to **private** outputs unless explicitly marked public.

- The upstream BIDS project is read-only. Inventory participants, BIDS directories,
  sessions, scans, T1w and FLAIR files, existing manifests and derivative-only records.
  Subject-only records do not create visits. A session directory is observed, while
  a manifest entry expresses an expectation. Only one literal `sub-` or `ses-`
  prefix may be stripped and restored. Preserve case and leading zeros. Do not pad
  IDs. The historical list filename `ses-1` refers to `ses-01` only for checking
  that manifest. Conflicting names or duplicate source claims require review.
- Respect the upstream source governance directory using the same directory-name
  convention as its `code/participants.py`. Hold those records from extraction and
  coverage. If unavailable, flag policy as unverified and resolve it before any use.
  Do not apply paper-specific exclusions, study lists, task QC or age cutoffs.
- Only image-specific `AgeAtScanYears` or baseline age in years with matching
  `RF1BaselineDemographics`, table digest, source entry and reference session 01
  contributes to age descriptions. Age is never propagated to a later visit.
- Supply a verified local `FreeSurferColorLUT.txt` using `--lut` if needed.
  Search also covers the reconstruction, subjects directory and `FREESURFER_HOME`.
  A missing or inconsistent LUT holds hippocampal values from visit projection.
  FreeSurfer installation is optional. Freeview and FSLeyes are optional manual
  viewers. If available, `fslstats` is checked on a synthetic threshold boundary
  and compared with direct counts. The independent image read works without FSL.
- Optional Git history recovers the [session 01 evaluation script](https://github.com/DVS-Lab/rf1-wmh/blob/79a8686bea931355f6543fe50d5b74fd46c890a6/code/truenet_all.sh).
  Both sessions used subject-only prediction filenames. The session 02 wrappers
  include possible earlier-visit T1 fallbacks. A wrapper describes intent only.
  The upstream fMRIPrep wrapper shares FreeSurfer subjects, and its Wave 2
  index may include baseline anatomy. The functional filter cannot identify T1 inputs.

### What qualifies for a visit

`acquisitions.tsv` includes separate person, visit and acquisition rows. See
`sources.tsv` for each estimate's many-to-many links and uncertain alternatives.
Check repeats, metadata changes, content hashes and symlink targets. If multiple
verified estimates compete for one field it stays empty. No joins use time, row
position, nearest ID, filename order, lesion burden or agreement.

- `anatomy.tsv` holds individual FreeSurfer reconstructions. Read original-input
  references, recon-all commands and logs, build, completion markers, stats headers,
  subject, segmentation IDs, hemisphere, annotation, units and repeated eTIV.
  fMRIPrep reports, transforms, configurations, logs and current T1 availability
  are context. A single current T1 alone cannot verify a historical reconstruction.
  Preserve longitudinal bases and time points separately, and keep multi-visit
  composites or unresolved inputs out of visit fields. A reused reconstruction with
  an established source can appear only at its origin. Check previous runs for
  unrecorded input changes, incomplete source sets and prior reuse.
- [FreeSurfer stats conventions](https://www.freesurfer.net/fswiki/FsTutorial/AnatomicalROI)
  govern hippocampal `Volume_mm3` (17, 53) and standard Desikan–Killiany
  entorhinal `GrayVol`. Require both sides within one reconstruction for sums.
  Area and thickness remain internal. eTIV is the intracranial header estimate.
  Alternative tissue summaries cannot replace it. All primary values remain raw mm³.
- `wmh_candidates.tsv` keeps DeepWMH, MWSC, UKBB and both WM-restricted variants
  separate. A session-specific final DeepWMH mask needs a matching command,
  input, output, model/container, bias-correction setting, completion and grid.
  An `exists` row alone cannot prove success. A matching success log or archived
  record can support a mask even without a summary. Failed runs and discrepancies
  stay on hold. Raw counts, recomputed values and original cells are retained.
- A TrUE-Net table can establish the reported session. A surviving prediction
  needs independent provenance. Without it, expect `summary_only` rows and
  separate unassigned maps. `map_checks.tsv` compares counts, volumes, geometry
  and masking against session records across collections without resolving identity. Recover archived
  evidence if available. No map may supply two visits. Cross-visit T1 use affects
  only the dependent estimates. Historical summaries with unknown units stay separate.
- Verify scaled finite 3D images in mm, valid affine, orientation, zooms and coded
  qform/sform agreement (absolute matrix tolerance 0.001). Count verified foreground labels or
  established probabilities strictly above 0.5. For masked maps verify `-mas`
  voxelwise against the matching unmasked probability and binary WM mask.
  Multiply by the absolute spatial determinant and compare the header product.
  Require identical counts, allowing half the last recorded volume digit, float32
  precision and determinant/header rounding drift. Zero candidates require a linked
  successful output. Never repair headers, resample or use standardized images.

### Optional private recovery records

First run without a ledger. If authoritative run metadata survives, the reader
also accepts single JSON objects at `derivatives/{deepwmh*,truenet-evaluate*}/logs/*.provenance.json`
or an external JSON **array** via `--evidence`. Keep recovery files private outside
both repositories. Do not create records by guessing from counts or current defaults.
Hash binding detects changes since evidence assembly. It cannot establish that an
untrustworthy archive is accurate. Review the actual archived run before attesting
to lineage. Each object requires the following fields.

| Fields | Contents |
|---|---|
| `subject`, `session`, `status`, `version` | String IDs, successful `ok` and exact observed processing build or container. |
| `output`, `run_record`, `inputs`, `sha256` | Absolute native output path, archived run log path, array of absolute contributing file paths and an object mapping **every** path, including output and log, to its SHA-256 hex digest. Use the exact on-host paths. |
| Anatomy | Use `stats/aseg.stats` as output and list all original T1s and auxiliary inputs. Never bridge sessions with a ledger. |
| DeepWMH | Include `flair` in inputs and give `model` and `bias_correction` (`enabled` or `skipped`). Resolve any conflict with the on-host log. |
| TrUE-Net | One record per map. Include `flair` and `t1` in inputs, `model` (`mwsc` or `ukbb`), `variant` (model plus optional `_wm`) and `threshold` (`>0.5`). The historical wrapper or run log must support the rule. Masked records also require `operation` (`-mas`), `unmasked` and `wm_mask` paths, both in inputs. |
| Changed grid | Include `corresponding_flair` and `transform` paths in inputs. Supply a documented 4×4 whitespace-delimited source RAS mm to processing RAS mm rigid transform. Only a full, one-to-one lattice permutation or flip with verified corresponding geometry is accepted. More complex changes require separate adjudication. |

### Review and decision

Use `report.md` for distinct people and complete same-visit sets, `coverage.tsv` for
visit denominators, strata and exclusive first failures, `missingness.tsv` for
shared failures, and `qc.tsv` and `visit_qc.tsv` for all reasons. Review discrepancies,
the data dictionary, historical table comparisons and independent checks. Each readable
candidate gets a second read, so repeats and unusual records are included. Missing
access is unknown. Independent source checks do not confer visual approval.

`agreement.tsv` uses identical verified FLAIR acquisitions and signed B minus A
differences. Inspect raw distributions and difference-versus-mean plots by visit
and available age strata. Average ranks handle ties. There are no significance tests,
ratio corrections, cohort normalization or behavioral analyses. Repeated visits are
dependent. Shared errors and age spread can inflate agreement.

Use `review/CHECKLIST.md`, `queue.tsv` and `scores.tsv`. Keep `private_key.tsv`
separate for the coordinator. Sampling uses seed 4517 by default. Rank each scan
once under the first verified variant in documented column order, within method
and version. Cycle through burden thirds for at most 20 scans, prioritize
underrepresented protocols and weight older ages threefold. The default older
description uses the upper third of supported FLAIR ages. `older_from` can set a
review-only threshold. These choices do not determine eligibility. Add zeros,
largest absolute disagreements, collisions, mixed inputs and suspicious anatomy.
Review triggers include absolute side difference over side sum above 0.25 and
outer fences at three IQRs in comparable strata. No automatic tail exclusions.
The enriched sample cannot establish an error rate.

Inspect linked native images and labels, masked losses and possible shared errors.
Record human decisions per measure and obtain second review for uncertainty.
DeepWMH is a working candidate only. Preserve alternative estimates while the PI
reviews provenance, coverage, reproducibility and visual quality. If credible
methods disagree materially, seek blinded expert review or an independent manual
reference. `wmh_global_mm3` stays blank. No handoff, overlap count or assessment
linkage is produced. Cross-sectional measurements cannot establish rates of atrophy,
etiology or disease stage.

## Local checks

```bash
python -B -m unittest discover -s code/structural_phenotypes/tests -v
```

Tests generate temporary fabricated records, NIfTI images, FreeSurfer volumes,
surfaces, headers and logs. The real FSL boundary test skips when FSL is absent.

Local development results on macOS with Python 3.12.14 and FSL 6.0.7.19
were 96 passed, zero skipped in 86.067 seconds. The 15 recovery tests cover
visit evidence, exact image comparisons, repeated scans, conflicting records,
mixed visits, partial statistics, label and build checks, exclusions, private
output, and an optional validated DeepWMH snapshot. The image lookup test ran
the production shell fragment with a simulated local container runtime.
Three separate wrapper runs produced byte-identical preliminary tables from
the same synthetic roster. Real Linux2 image contents and visit evidence
must be checked at run time.

The 14 blinded review tests
cover both source modes, archived predictions, changed files, competing
spatial matches, exclusions, reorientation, thresholding, sampling, incomplete
ratings, private ZIP contents, packet selection, standard input scoring and
key integrity. A separate test used a two-case packet from the previous
version, with simulated SCP and SSH. The Mac download block stopped on a
checksum mismatch. A successful extraction reproduced all 129 reader files
byte for byte. Chrome exercised linked scrolling, enlarged panels, save,
resume and export with zero external requests. All ten mock ratings decoded
and both concerns were flagged for second review.

The gap tests use simulated
external processing commands and cover retries, separate candidate T1w scans,
reviewed selection, source changes and re-audit. The synthetic complete run
without FSL returned 0. Two partial runs returned 3 with identical sorted
TSV and CSV contents. Inaccessible and unsafe output checks returned 2.
The FSL check excluded exactly 0.5 and counted two qualifying voxels as
6 mm³ on the anisotropic test grid. Synthetic FLAIR, T1 and agreement
panels were inspected for labels and alignment. The encoding tests recovered
the synthetic 8-bit example and held 16-bit scaled examples, intermediate
codes and conflicting transforms. Separate tests cover archived predictions,
ambiguous visits, shifted and flipped FreeSurfer originals, and verification
holds even when a numerical match exists.

A separate shell test started from the earlier workflow and fabricated
scaled files. The revised audit recovered 6 mm³ for the eligible mask,
kept the geometry conflict on hold and preserved the previous private run.
The test checked both sets of publication commands against a local Git remote.

Publication tests use disposable local Git remotes. They verify that the audit
pushes only its seven preview files and that the separate diagnostic pushes
only the count report. They check that retries leave the same commit in place
and unrelated staged changes stay local. Other tests check exclusion changes,
unexpected destinations, stale revisions, concurrent publication and altered
preview files.

Separately, read-only historical table checks matched the brief at the
reported precision for both tracked session tables, including tied-rank
correlations. Neither these comparisons nor the synthetic tests establish
Linux2 data coverage, processing provenance or segmentation quality.
