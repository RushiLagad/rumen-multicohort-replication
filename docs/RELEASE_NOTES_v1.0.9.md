# Release notes, v1.0.9-submission (draft 26)

Prepared 9 December 2026. Reporting only: no model was refitted and no number, estimate, interval or label changed.

## What changed in the manuscript
Draft 26 restructures draft 25 after a pre-submission review. The Results now open with the seven claims that could be tested in two independent cohorts, followed by feed efficiency, methane and the comparison of the two dairy cohorts; the ANCOM-BC2 calibration and interval coverage come last. Method detail and the amendment history moved, unchanged, to a new Additional file 5. Five references were added.

## Figure numbering, draft 25 to draft 26

| Draft 25 | Draft 26 |
|---|---|
| Fig. 1 study design | Fig. 1 question, cohorts, evidence funnel, replication criterion (new) |
| none | Fig. 2 seven claims testable in two cohorts (new) |
| Fig. 2 forest of 38 targets | Fig. 3 |
| Fig. 3 calibration | Fig. 5 |
| Fig. 4 clade ratio | Fig. 4a |
| Fig. 5 Wallace against Difford | Fig. 4b, c |
| Table 1 | Table 1 |
| Table 2 ANCOM-BC2 null | Additional file 5: Table S1 |
| Table 3 labels by analysis version | Additional file 5: Table S2 |
| Table 4 claims testable in two cohorts | Table 3 |
| Table 5 kinds of evidence | Table 2 |

## Files
- `scripts/160_figures_draft26.py`: Figures 1 to 5 and Additional file 4, black and white, 170 mm wide, from stored outputs. Fig. 5a uses the per-seed ANCOM-BC2 null fits when all 200 per table are present and otherwise `results/late_a48/ancombc2/null_per_shuffle.tsv`; it prints which. The committed figures were drawn from the audit table, on a machine that did not hold the per-seed fits; the fits are in this repository, in `results/scan_null/` and `results/methane_dryrun/`, and redrawing here uses them. The two sources give the same figure: applying the script's own rule to the per-seed files reproduces every `share_p05` value in `null_per_shuffle.tsv` to floating-point rounding, checked across all five tables.
- `scripts/161_additional_files_draft26.py`: Additional files 1 to 3 from the v1.0.8 files. Additional file 1 gains a column saying whether each published value is a q or a p, and notes on r_clr, label_a47, label_primary_a37 and the MC codes. Additional file 2 gains a reading guide with links to the Amendment 49 sheets; three sheets superseded by Amendment 49 sheets are marked "(hist.)"; the converted published effects are labelled exploratory. Additional file 3 gains a reading guide and a contents list, and the Part 0 table points to the draft 26 figures and tables.
- `scripts/150c_number_manifest_draft26.py`: carries the draft 25 number manifest to the draft 26 text and runs the check.
- The committed figure rasters were written by matplotlib 3.11.2. Redrawing from `160_figures_draft26.py` reproduces every value, label and mark (identical text, and page ink equal to within 0.3 %), but the PNG and PDF rasters are not byte-identical under a different matplotlib or font build.
- `results/figures_draft26/`, `results/additional_files_draft26/`, `results/manifest/draft25_all_numbers.tsv`, `results/manifest/draft26_*`.
