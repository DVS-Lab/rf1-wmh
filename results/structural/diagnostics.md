# RF1 structural diagnostics

Based on [structural tables at `280058a`](https://github.com/DVS-Lab/rf1-wmh/tree/280058afb6e6f895abda6c9980747069ab5c969c/results/structural).
The release contains 352 people and 389 visits.

| Audit measure | Count |
|---|---:|
| DeepWMH files for released visits | 322 |
| DeepWMH image check failures | 322 |
| TrUE-Net maps | 2144 |
| TrUE-Net maps without a unique session | 2144 |
| FreeSurfer reconstructions | 352 |

| DeepWMH image check | Count |
|---|---:|
| `nonbinary` | 315 |
| `qform_sform_conflict` | 7 |

| FreeSurfer classification | Count |
|---|---:|
| `unresolved` | 352 |

File counts use distinct output paths. Failures count recorded checks. TrUE-Net and FreeSurfer include records for released people even when the visit is unresolved. These counts alone cannot establish whether segmentation must be repeated.


## DeepWMH encoding and geometry

| Check | Count |
|---|---:|
| Integer endpoints with scaling roundoff | 322 |
| Scaled files with foreground count and volume matching the summary | 322 |
| Originally flagged nonbinary and explained by integer scaling | 315 |
| Of the explained files, count and volume match the summary | 315 |
| Scaled unsigned 8-bit files with codes 0 and 255 | 322 |
| Mask qform and sform conflict, maximum corner offset over 0.01 to 1 mm | 7 |

## TrUE-Net session evidence

| Check | Count |
|---|---:|
| Paths with a session directory | 0 |
| Paths flagged for possible visit collision | 80 |
| Maps compared to a summary at a released visit | 1172 |
| Maps matching one visit by count, volume and grid | 1172 |
| Maps matching multiple visits by count, volume and grid | 0 |

## FreeSurfer input evidence

| Check | Count |
|---|---:|
| Reconstructions marked complete | 352 |
| All three statistics files present | 352 |
| Both hippocampal and entorhinal sides plus eTIV parsed | 352 |
| Verified hippocampal label lookup | 0 |
| No direct BIDS T1w reference detected | 352 |
| T1w references found only in supporting material | 0 |
| At least one matched T1w input | 0 |
| Unresolved T1w reference | 0 |
| More original volumes than matched inputs | 352 |

Checks overlap. Integer scaling requires exactly two stored endpoint codes and the expected NIfTI scaling. Corner offsets describe mask headers. Numerical matches alone do not establish a visit. These checks leave all measurements and verification decisions unchanged.
