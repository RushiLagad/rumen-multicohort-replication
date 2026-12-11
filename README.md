# Do rumen microbiome markers of feed efficiency and methane transfer between cattle herds? A five-cohort test of published claims

Rushikesh R. Lagad and Aranyak Goswami, Department of Animal Science and Center for Agricultural Data Analytics, University of Arkansas. Questions about the code: rlagad@uark.edu. Corresponding author: Dr. Aranyak Goswami, garanyak@uark.edu.

Many studies have reported rumen microbes linked to feed efficiency or to methane emissions in cattle. Most of these links come from a single herd, and few have been tested again in other animals. This repository holds the code, analysis plan, results and figures for a study that took those published claims as they were reported, fixed in advance how each one would be tested, and tested them in five public cohorts (about 2,400 cattle) that played no part in the original discoveries.

**Status.** Manuscript prepared for submission to *Microbiome*, December 2026; not yet peer reviewed. The archived version is `v1.0.10-submission` on Zenodo: https://doi.org/10.5281/zenodo.25101276 (all versions: https://doi.org/10.5281/zenodo.24170173). It adds the colour figures, the Additional files as submitted, one post hoc test (Amendment 50) and this README to `v1.0.9-submission`, which remains on Zenodo. The full release history is in [`docs/VERSION_HISTORY.md`](docs/VERSION_HISTORY.md).

## Main findings

- **No published claim replicated.** Of 21 claims that could be matched to an independent cohort by sampling site, trait and direction, 7 could be tested in two cohorts, and none met the replication criterion. No claim had support in both cohorts under either of the two estimators.
- **Most results are unresolved, not refuted.** Most estimates were imprecise and close to zero. In a post hoc analysis, centred log-ratio (CLR) 95% intervals ruled out a correlation of 0.30 for 8 of 27 feed efficiency targets, and a correlation of 0.15 for 6 of 11 methane targets. Twelve of these 14 exclusions rest on a single cohort, six of them on 30 Charolais animals.
- **Strong signals inside one herd did not carry over.** In the Wallace dairy cohort an untargeted CLR scan found 60 of 104 genera associated with methane, partly tracking sequencing depth. None of the 16 genera that were stable across its farms was supported in the second dairy cohort, where genus effects agreed poorly (descriptive Spearman rho = -0.37). A days-in-milk positive control agreed only weakly too (rho = 0.21), so the comparison between the two dairy cohorts may simply have been insensitive.
- **One widely used method needs a permutation check.** On shuffled phenotypes, ANCOM-BC2 called a median of 25 to 26% of genera significant at p < 0.05 in two tables and 4 to 10% in the other three. Every ANCOM-BC2 statistic here is therefore rescaled by its own permutation null.
- **Post hoc phylum test in Alberta (Amendment 50).** The two phylum targets of Li et al., never tested at phylum rank in the Alberta cohort, were tested after the internal review: Firmicutes r = -0.003 (95% CI -0.086 to 0.080) and Chloroflexi r = -0.076 (-0.158 to 0.007) in 567 animals. Neither interval reaches a correlation of 0.15 in the published direction. This test is labelled post hoc and changes no replication label.

The practical message: microbial markers should be validated in independent herds, with permutation-checked inference and harmonized phenotypes, before they are used in breeding or methane mitigation.

## Figures

The figures of the submitted manuscript are in [`results/figures_colour/`](results/figures_colour/), as vector PDF and 600 dpi PNG. They are drawn from stored outputs by `scripts/162_figures_colour.py`. Cohort colours come from the Okabe-Ito palette, which is safe for colour-blind readers, and each colour is paired with a marker shape so the figures also read in greyscale.

**Figure 1.** The question, the cohorts, the available evidence and the replication criterion.

![Figure 1](results/figures_colour/fig1_design.png)

**Figure 2.** The seven matched claims testable in two independent cohorts, with one transfer.

![Figure 2](results/figures_colour/fig2_seven_claims.png)

**Figure 3.** Cohort-specific or pooled CLR partial correlations for 38 testable targets, oriented to the published direction.

![Figure 3](results/figures_colour/fig3_forest_pooled.png)

**Figure 4.** Methane associations in the two dairy cohorts: the archaeal clade ratio and genus effects.

![Figure 4](results/figures_colour/fig4_dairy.png)

**Figure 5.** Permutation diagnostics show inflated ANCOM-BC2 statistics on these tables.

![Figure 5](results/figures_colour/fig5_calibration.png)

Additional file 4 (claims testable in two cohorts, with both estimators) is [`results/figures_colour/af4_seven_claims.pdf`](results/figures_colour/af4_seven_claims.pdf).

## Cohorts

| Cohort | Public accession | Animals analysed | Data | Trait |
|---|---|---|---|---|
| Nelore beef cattle | PRJNA987743 | 52 | shotgun metagenomes | feed efficiency (residual feed intake) |
| Charolais beef cattle | PRJEB70895 | 30 | metatranscriptomes and 16S | feed efficiency |
| Alberta beef cattle (Li et al. 2019, Microbiome 7:92) | PRJNA393057 | 567 | 16S | feed efficiency |
| Dairy cows (Difford et al. 2018, PLoS Genetics; Zhang et al. 2020) | PRJEB28065 | 749 | 16S, bacterial and archaeal | methane, g per day |
| Dairy cows on seven farms in Finland, Italy, Sweden and the UK (Wallace et al. 2019, Science Advances) | PRJNA517480 | 1,009 | 16S | methane, g per day; feed efficiency as a secondary analysis |

All sequence data and phenotype tables come from public archives and published supplements. Sequence files are not stored here; download them from the accessions above.

## How the tests work

1. **Targets fixed in advance.** Each published association (a taxon, its direction and its trait) was written down before any of the new cohorts were analysed.
2. **The same processing for every cohort.** Reads are processed the same way within each data type, and each cohort's design (diet, farm, herd, sequencing batch) is part of its model.
3. **A check that each cohort can detect anything at all.** Before a cohort's null results count, the same pipeline must find a strong, expected difference in those animals, such as between diets or farms. This check was set before any association test for the shotgun and metatranscriptome cohorts, and applied to the 16S cohorts after their primary results. All five cohorts pass.
4. **A permutation null.** The phenotype is shuffled 200 times within each design group and the analysis repeated. Each ANCOM-BC2 W statistic is divided by the spread of its shuffled-data values when that spread exceeds 1. The empirical permutation p value is reported beside the parametric one.
5. **Pooling across cohorts.** Effects are combined across independent cohorts, corrected for the number of tests, and an association counts as replicated only if it holds in the pooled result and survives dropping each cohort in turn.
6. **Every change on the record.** The analysis plan is a dated document. Each change to the methods is a dated amendment that says whether it came before or after the affected results were seen, corrections of earlier mistakes included. The plan was written and dated by the authors; it was not registered with a third party.

[`docs/ANALYSIS_CLASSES.md`](docs/ANALYSIS_CLASSES.md) classes every analysis in the paper as confirmatory, planned sensitivity or post hoc.

## Checking the numbers

Every number in the manuscript is listed with the result file it comes from in [`results/manifest/submission_r2_all_numbers.tsv`](results/manifest/submission_r2_all_numbers.tsv), and checked against those outputs by `scripts/150_number_diff.py`. The latest check, [`results/manifest/submission_r2_number_diff_report.txt`](results/manifest/submission_r2_number_diff_report.txt), matches 705 of 705 numbers.

## Repository layout

| Folder | Contents |
|---|---|
| `plan/` | The analysis plan with all dated amendments (`ANALYSIS_PLAN.md`) and the table of published targets (`target_keys.tsv`) |
| `docs/` | Version history, deviation table (`DEVIATIONS.md`), analysis classes, release contents, reproduction check, databases and phenotype notes |
| `scripts/` | Every step of the analysis, numbered in the order they were written; see [`scripts/README.md`](scripts/README.md) |
| `harmonized/` | Per-animal design and phenotype tables assembled from the public sources |
| `metadata/`, `PRJNA987743/`, `PRJEB70895/` | Run lists and download records |
| `profiles_16s/` | Genus count tables for the 16S cohorts |
| `results/` | All outputs: per-cohort estimates, shuffled-data runs, pooled results and summary tables. The submitted figures are in `figures_colour/` and the submitted Additional files in `additional_files_submission/`; earlier versions are kept in `figures_draft26/`, `figures_draft18/`, `additional_files_draft26/` and `additional_files_draft18/` |
| `logs/` | Run logs |
| `env/` | Software environments (conda exports and R session information) |
| `raw/` | Small reference files only (published supplementary tables, reference sequences) |

## Reproducing the analysis

The software environments are in `env/`: the analysis in R 4.3.3 with ANCOM-BC2 2.4.0 and metafor 4.8.0 (`rumen-r.yml`); number checks, Additional files and figures in Python (`reporting.yml`); and 16S processing in R 4.5.3 with DADA2 1.38.0 (`silva_taxonomy.yml`).

Four sets of files are too large for GitHub and are archived on Zenodo; unpack them at the repository root:

- the GTDB genus and species count tables for the Nelore and Charolais metagenomes and metatranscriptomes (`profiles_gtdb_full/`);
- the permutation null fits behind the untargeted genus scan, the ANCOM-BC2 calibration of Figure 5 and the spike-in check (`results/scan_null/`, about 470 MB);
- the ANCOM-BC2 output files of the Amendment 46 Freedman-Lane runs (`results/late_a46/ancombc2_fl/`);
- the read-processing record of the shotgun cohorts (quality control, host removal, Kraken 2 and Bracken reports).

Sequence data are downloaded from the accessions above with the download scripts in `scripts/`. Read-level intermediates (`processed/`, about 540 GB) are not deposited; they are rebuilt from the public reads. [`docs/RELEASE_CONTENTS.md`](docs/RELEASE_CONTENTS.md) lists what is deposited and where everything else can be found. [`docs/REPRODUCTION_CHECK.md`](docs/REPRODUCTION_CHECK.md) records a rebuild of the manuscript numbers, figures and Additional files, and an end-to-end rerun of the per-cohort CLR estimates, from a fresh clone in new environments (`scripts/147_reproduction_check.sh`).

## How to cite

Please cite the archived version: Lagad RR, Goswami A. Rumen microbiome multi-cohort replication: code, analysis plan and results. Zenodo. https://doi.org/10.5281/zenodo.24170173 (this DOI always points to the latest version). Please also cite the original studies whose data this work re-uses.

## Data sources and credit

This work re-uses data generated and shared by the authors of the studies in the cohort table and of the papers that reported the original associations, all cited in full in the analysis plan. We are grateful to them for making their data public.

## Licence

Code (`scripts/`, `env/`) is released under the MIT licence (`LICENSE`). Results, tables, figures and documentation written for this project are released under CC BY 4.0 (`LICENSE-data`). Data and files from other sources (sequence archives, published supplements, phenotype tables, and the article figures and supplementary files kept as download records in `PRJNA987743/metadata/`) remain under the terms of their original sources.
