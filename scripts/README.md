# Scripts

Scripts are numbered in the order they were written, which follows the order of the analysis. Each one starts with a comment saying what it does and how to run it.

| Numbers | Stage |
|---|---|
| 00 to 14 | Cohort checks, downloads, metadata, shotgun and metatranscriptome profiling, target mapping |
| 20 to 25 | Detection checks, target estimates and pooling for the first cohorts, re-testing in the discovery animals |
| 30 to 35 | Charolais 16S processing, leave-one-animal-out checks |
| 40, 41, overnight, status | Batch runners and status helpers |
| 50 to 66 | Alberta 16S download, processing and estimates; three-cohort feed efficiency pooling |
| 70 to 87 | Methane cohorts: read processing, methanogen clade assignment, phenotypes, estimates, pooling |
| 88 to 100 | Permutation nulls (shuffled phenotypes) and rescaling of W by their SD, searches across all genera, farm-by-farm checks, sequencing depth check, second method, sensitivity analyses, summary tables |
| 101 to 104 | Manuscript figures (102 Figure 1, 103 Figures 2 to 4) and Additional files 1 and 2 (104, Python) |
| 105 to 107 | Late analyses, run after all primary results were seen (Amendment 44): LinDA and ALDEx2 fits and permutations (105), their pooling (106), Charolais Hedges' g and the Li et al. diversity indices (107) |
| 108 to 110 | Late checks (Amendment 45): positive controls for transfer (108), target-mapping concordance (109), spike-in summary (110); fits run through 105 |
| 111 | Figure 1 schematic, draft 17 (111_figure1_schematic.py; 111_render_svg.js renders the SVG) |
| 112 to 119 | Amendment 46: CLR partial correlation, Freedman-Lane permutation and pooling (112), interval coverage simulation (113), high-resolution genus scan (114), runner (115), Additional file 3 (116), farm report (117), evidence ledger (118), number manifest (119) |
| 120 to 125 | Amendment 47: pooled-interval rule chosen by coverage (120), CLR labels (121), null-scan check (122), runner (123), number manifest (124), image metadata removal (125) |
| 126, 127 | Manuscript table numbers (126) and draft 17 numbers (127) |
| 128 to 138 | Amendment 48: seven claims (128), ANCOM-BC2 configuration and null (129), dairy comparison (130), Wallace farms (131), CLR transformation grid (132), Charolais leave-one-animal-out (133), power and attenuation (134), mapping classes (135), clade ratio (136), runner (137), number manifest (138) |
| 139 to 145 | Draft 18 and 19 reporting: Figures 2, 4, 5 and Additional file 4 (139), Figure 1 (140), evidence ledger (141), Additional files 1 to 4 (142), draft 18 numbers (143), methane source audit (144), draft 19 numbers (145) |
| 146 | Draft 20 reporting: normal-theory p of the rescaled W beside the empirical permutation p, and draft 20 numbers |
| 147 | Clean-environment reproduction check (docs/REPRODUCTION_CHECK.md) |
| 148 | Sample map: every deposit run to its BioSample, animal and count-table column, with the reason when a run was not analysed (results/sample_map/) |
| 149 | Amendment 49 (corrections of the record, 29 Nov): rebuilds the direction-dependent tables with the corrected T3 direction and checks they reproduce the originals with the earlier keys (mode build); compares every Amendment 49 file with its original (mode diff). With A49=1, 128, 134, 141, 144 and 146 write the corrected files to results/late_a49/ (inputs listed in a49_redirect.tsv), and 105 and 107 rerun the diversity indices with archaeal Simpson evenness |
| 150, 150b, 150c, 150d | Full number diff (DRAFT22_NOTES item 1, DRAFT23_NOTES item 7): 150 extracts every number from the manuscript .docx (exclusions by rule, printed), matches each to its row in results/manifest/draft*_all_numbers.tsv by section, sentence or table cell, recomputes the printed value from the source cell with the row's rule, and reports mismatches, numbers with no row and rows no longer in the text; 150b built the draft 22 manifest and 150c moved it to draft 23 (new locations, Amendment 49 sources, changed and new numbers), and 150d moves a manifest to a later draft when only wording changes (draft 24); the reports are results/manifest/draft22_, draft23_ and draft24_number_diff_report.txt |
| 160 | Figures 1 to 5 and Additional file 4 in black and white, from stored outputs (results/figures_draft26/) |
| 161 | Additional files 1 to 3 for draft 26, with reading guides (results/additional_files_draft26/) |
| 162 | Figures 1 to 5 and Additional file 4 in colour for the journal, PDF and 600 dpi PNG (results/figures_colour/) |
| 163 | Post hoc test of the Li et al. phylum targets (Firmicutes, Chloroflexi) in the 567 Alberta animals, Amendment 50 (results/late_posthoc_alberta_phylum/) |
| 164 | Additional files 1, 2, 3 and 5 as submitted (results/additional_files_submission/) |
| lib_replication.R | Shared pooling and labelling functions |
| lib_clr.R | Shared functions for the second method (centred log-ratio with linear models) |
| lib_late.R | Shared functions for the late analyses (Amendment 44), called from 21, 65 and 81 |
| lib_a46.R, lib_a47.R, lib_a48.R | Shared functions for Amendments 46, 47 and 48 |
| lib_a49.R, lib_a49.py, a49_redirect.tsv | Amendment 49 switch (A49=1): corrected keys, the files that replace their originals, output folder results/late_a49/ |

Long runs were started as background jobs with memory limits, and every job can be resumed: it skips any output that already exists.
