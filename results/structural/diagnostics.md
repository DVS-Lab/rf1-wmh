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
