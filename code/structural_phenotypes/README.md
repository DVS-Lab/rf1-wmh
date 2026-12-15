# RF1 structural phenotypes

## Linux2 runbook

```bash
cd /ZPOOL/data/projects/rf1-wmh
git status --short --branch
git pull --ff-only origin main
git rev-parse HEAD
umask 077
OUT="$HOME/.local/share/rf1-structural"
python3 -m venv "$HOME/.venvs/rf1-structural"
source "$HOME/.venvs/rf1-structural/bin/activate"
python -m pip install -r code/structural_phenotypes/requirements.txt
python -B code/structural_phenotypes preflight --output-root "$OUT"
python -B code/structural_phenotypes run --output-root "$OUT"
```

Check the status line **before pulling**. Stop if this is a different branch,
there are conflicting edits, or a fast-forward fails. Inspect `git remote -v`,
`git status`, `git diff`, `git diff --cached` and
`git log --oneline --left-right HEAD...origin/main` after `git fetch origin main`.
Preserve edits and coordinate integration before continuing. No resets or forced updates.

Use a Python 3.10–3.13 interpreter for the venv. If needed, substitute e.g.
`python3.12` for `python3`. Install from an approved wheelhouse if offline.
The only required Python packages are pinned in [requirements.txt](requirements.txt).
Use a private filesystem with sufficient space. The program creates OUT with mode
0700 or checks its ownership and permissions. An existing shared folder is rejected.
Do not put it in either project, a data tree or a Git checkout. No inputs are modified.
`-B` suppresses Python bytecode files. The single entry point runs serially, with
numerical thread limits and headless Matplotlib. It never launches a model, a
container or either batch wrapper. Those wrappers can reset historical summaries.

The preflight checks dependencies, mounts, settings, access, recognized layouts,
disk space and write access without opening image data. Confirm the roots and
review missing components. Run the last command after preflight succeeds.
The run prints the new `$OUT/structural-v1-<UTC>-<random>/` directory and the exact
path to **`paste_back.txt`**. Review that short aggregate before pasting it back.
It suppresses counts below ten, including zero, and contains no participant rows,
identifiers, dates, paths, subgroup breakdowns or error text. Keep everything else
private, including `report.md`, the manifest, images, viewer commands and logs.
No uploads or automatic linkage occur.

| Exit | Meaning |
|---|---|
| 0 | Preflight succeeded, or the full run finished with complete technical coverage for inventoried visits. Human review remains pending. |
| 3 | Run finished and published reports with incomplete coverage, access gaps, technical holds or manual viewing needs. Inspect the results before any rerun. |
| 2 | Setup or execution failed. Check the error and any private `.pending-*/diagnostic.log`. Never interpret a failed run as zero participants. |

The full run writes under a fresh hidden directory and renames it only on completion.
No previous run is updated. Use the private README to repeat a run. Compare inputs,
builds, local edits and SHA-256 fingerprints in `run_manifest.json` first.

## Configuration and evidence

Defaults are in [example.json](example.json). Supply a private JSON file via
`--config /absolute/path/config.json` to either command. CLI overrides are
`--sra-root`, `--wmh-root`, `--exclusions-root`, `--lut`, `--evidence` and required
`--output-root`. No participant list, assessment, crosswalk or age restriction is needed.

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
  and masking under possible sessions without resolving identity. Recover archived
  evidence if available. No map may supply two visits. Cross-visit T1 use affects
  only the dependent estimates. Historical summaries with unknown units stay separate.
- Verify scaled finite 3D images in mm, valid affine, orientation, zooms and coded
  qform/sform agreement (absolute matrix tolerance 0.001). Count binary label 1 or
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
were 37 passed, zero skipped in 33.163 seconds. The synthetic complete run
without FSL returned 0. Two partial runs returned 3 with identical sorted
TSV and CSV contents. Inaccessible and unsafe output checks returned 2.
The FSL check excluded exactly 0.5 and counted two qualifying voxels as
6 mm³ on the anisotropic test grid. Synthetic FLAIR, T1 and agreement
panels were inspected for labels and alignment. No pre-existing automated
test suite was present in the WMH checkout.

Separately, read-only historical table checks matched the brief at the
reported precision for both tracked session tables, including tied-rank
correlations. Neither these comparisons nor the synthetic tests establish
Linux2 data coverage, processing provenance or segmentation quality.
