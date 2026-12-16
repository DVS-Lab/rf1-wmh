# RF1 structural MRI candidates

352 people and 389 observed structural visits.
Technical verification only. Human visual review and PI selection of the global WMH method are pending.

| Measure | People with a value | Visits with a value |
|---|---:|---:|
| deepwmh_mm3 | 295 | 315 |
| entorhinal_bilat_mm3 | 0 | 0 |
| entorhinal_l_mm3 | 0 | 0 |
| entorhinal_r_mm3 | 0 | 0 |
| etiv_mm3 | 0 | 0 |
| hippo_bilat_mm3 | 0 | 0 |
| hippo_l_mm3 | 0 | 0 |
| hippo_r_mm3 | 0 | 0 |
| mwsc_mm3 | 0 | 0 |
| mwsc_wm_mm3 | 0 | 0 |
| ukbb_mm3 | 0 | 0 |
| ukbb_wm_mm3 | 0 | 0 |

## Same-visit completeness

Both bilateral volumes, eTIV and the indicated WMH candidate must be present together.

| WMH measure | People | Visits |
|---|---:|---:|
| deepwmh_mm3 | 0 | 0 |
| mwsc_mm3 | 0 | 0 |
| mwsc_wm_mm3 | 0 | 0 |
| ukbb_mm3 | 0 | 0 |
| ukbb_wm_mm3 | 0 | 0 |

## Interpretation

- visits.tsv retains observed BIDS visits with a T1w or FLAIR scan. Volumes are raw mm³. Blank means unavailable or unresolved. A verified zero is retained.
- qc.tsv gives technical stages for each measure. Numeric includes audit-only extractions. Technical flags are selected diagnostic codes. Only source-verified values enter visits.tsv. Source groups are meaningful only within one visit. Version triples omit build details.
- Technical flags include recovery leads. A map match means equal voxel count, compatible volume and matching grid against a summary from the same or another collection. An exact FreeSurfer original match means equal voxel values on a matching grid. Neither establishes complete input history. See the runbook for details.
- coverage.tsv summarizes visit-level stages, first failures and observed values. Visual review has not been inferred.
- agreement.tsv and the difference plot compare identical FLAIR acquisitions. Differences are B minus A. Mask contrasts also require the same version. Repeated visits are dependent.
- Scan counts describe available acquisitions. These tables do not establish study overlap or clinical validity.

Workflow revision `059322acb7b574de559f2a5178711489d6e0dfdb`. See the [runbook](../../code/structural_phenotypes/README.md).
