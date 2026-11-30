# Do rumen microbiome markers of feed efficiency and methane transfer between cattle herds? A five-cohort test of published claims

A multi-cohort test, against a dated analysis plan, of whether rumen microbes reported to be associated with feed efficiency or methane emissions in cattle show the same association in independent animals.

Rushikesh R. Lagad, Goswami Lab, Department of Animal Science, University of Arkansas (principal investigator: Dr. Aranyak Goswami). Contact: rlagad@uark.edu

**Status:** prepared for submission to *Microbiome* (Lagad and Goswami), November 2026; not yet peer reviewed. The version for submission is tag `v1.0.8-submission`, archived on Zenodo with the files that are too large for this repository: https://doi.org/10.5281/zenodo.24694551 (this version; all versions: https://doi.org/10.5281/zenodo.24170173). It supersedes `v1.0.7-submission` and the earlier versions, which remain on Zenodo. v1.0.6 added Amendment 49, two corrections of the record made after all results were seen (the published direction of T3 Chloroflexi and the archaeal Simpson evenness endpoint; outputs in `results/late_a49/`); v1.0.7 added the number check of the submitted text and named the two-sided-rule columns of the Additional file 2 diversity sheet; v1.0.8 adds a dated note to the Amendment 49 result entry in the plan and Additional file 3 (the back-calculated published r of T3 is exploratory). Neither v1.0.7 nor v1.0.8 changes an analysis, number or label, and no target is replicated, as before. A clean-environment reproduction check of this version is in `docs/REPRODUCTION_CHECK.md`, the release contents are listed in `docs/RELEASE_CONTENTS.md`, and a check of every number in the manuscript against the outputs is in `results/manifest/draft24_number_diff_report.txt` and `results/manifest/final_v1.0.7_number_diff_report.txt`. The manuscript figures and Additional files are in `results/figures_draft18/` and `results/additional_files_draft18/`.

## The question

Many studies report rumen microbes linked to feed efficiency or to methane, usually from a single herd, and few of these links have been retested in other animals. This project takes the published claims as they were reported, fixes in advance how each one will be tested, and tests them in herds that played no part in the original discovery.

## Cohorts

| Cohort | Public accession | Animals analysed | Data | Trait |
|---|---|---|---|---|
| Nelore beef cattle | PRJNA987743 | 52 | shotgun metagenomes | feed efficiency (residual feed intake) |
| Charolais beef cattle | PRJEB70895 | 30 | metatranscriptomes and 16S | feed efficiency |
| Alberta beef cattle (Li et al. 2019, Microbiome 7:92) | PRJNA393057 | 567 | 16S | feed efficiency |
| Dairy cows (Difford et al. 2018, PLoS Genetics; Zhang et al. 2020) | PRJEB28065 | 749 | 16S, bacterial and archaeal | methane, g per day |
| Dairy cows, seven farms in Finland, Italy, Sweden and the UK (Wallace et al. 2019, Science Advances) | PRJNA517480 | 1,009 | 16S | methane, g per day; feed efficiency as a secondary analysis |

All sequence data and phenotype tables come from public archives and published supplements. Sequence files are not stored in this repository; the accessions above are where to download them.

## How the tests work

1. **Targets fixed in advance.** Each published association (a taxon, its direction and its trait) is written down before any of the new cohorts are analysed.
2. **Same processing for every cohort.** Reads are processed the same way within each data type, and each cohort's design (diet, farm, herd, sequencing batch) is included in its model.
3. **A check that each cohort can detect anything at all.** Before a cohort's null results count, the same pipeline must find a strong, expected difference in those animals (for example between diets or farms). The check was specified before any association test for the shotgun and metatranscriptome cohorts, and applied to the 16S rRNA gene cohorts after their primary results. All five cohorts pass.
4. **Permutation null.** The phenotype is shuffled within each design group 200 times and the analysis repeated. Each ANCOM-BC2 W is divided by the spread (SD) of its shuffled-data values when that spread exceeds 1; this corrects the spread of the null but not its shape. Labels use parametric p values of this rescaled W: a Student-t p on the residual degrees of freedom for a target in one cohort, and a REML random-effects z test on Fisher z for a target in two or more cohorts. Neither is an empirical permutation p; the empirical permutation p is reported beside them.
5. **Pooling across cohorts.** Effects are combined across the independent cohorts, corrected for the number of tests, and an association counts as replicated only if it holds in the pooled result and survives dropping each cohort in turn.
6. **Every change recorded.** The analysis plan is a dated document; any change to methods is added as a dated entry stating whether it came before or after the affected results were seen, including corrections of earlier mistakes.

## Findings (submitted version)

- **Feed efficiency:** none of the 27 published associations that could be tested replicated. For 8 of them the 95% interval excludes a correlation of 0.30 (in the published direction, or of either sign where no direction was published); 6 of these 8 rest on the 30 Charolais animals alone, and the other 2 (*Prevotella* and *Butyrivibrio*) come from pooling cohorts. For the other 19 the data are too imprecise to say.
- **Methane:** none of the 11 testable associations replicated. For 6, each tested in a single dairy cohort, the interval excludes even a modest correlation of 0.15 in the published direction (of either sign for total archaea, which has no published direction); the 5 tested in both dairy cohorts have intervals too wide to say.
- **Across cohorts:** no pooled interval excludes zero. Of the 21 claims matched to a published direction in rumen samples for the same kind of trait, 7 have an interval excluding r = 0.30, all from a single cohort; none of the 7 tested in two or more cohorts does. *Sharpea*, reported for methane yield in sheep, is counted as a transfer to daily output in cows, not as a matched claim (Amendment 48 source audit). The intervals are CLR partial correlations pooled by REML with the modified Knapp-Hartung adjustment; a simulation on each cohort's real traits and covariates showed they keep their stated coverage when between-cohort heterogeneity is small (Amendment 47).
- **Within one cohort, not across cohorts:** clear associations do appear inside a single cohort (in the Wallace dairy cows: all 29 tested genera keep their sign when any one of its seven farms is left out, but their size varies widely between farms, median I² 83%; in a random-effects model no CLR effect has a 95% prediction interval that excludes zero), but they are not supported in the other large dairy cohort. On a genus set common to both dairy cohorts, the methane effects were negatively related (Spearman rho -0.37, same sign in 24 of 61 genera; descriptive), and the effect of days in milk, a positive control on the same pipeline, showed only weak agreement (rho 0.21, same sign in 37 of 61), so differences in measurement, diet, breed and sequencing between the cohorts cannot be separated from biology.
- **Robustness of the exclusions (Amendment 48):** all six Charolais exclusions of r = 0.30 hold in every CLR transformation setting (zero handling and reference) and with each animal left out in turn; with exact genus-name mappings only, three of them remain and three have no estimate. The weaker r = 0.15 exclusions are less stable: of the five in Charolais only *Eubacterium* holds in every check. Twelve of the 14 exclusions rest on a single cohort, six of them on the 30 extreme-group Charolais animals.
- **Method:** one widely used differential abundance method (ANCOM-BC2) reported many false positives when the phenotype was shuffled, which is why every ANCOM-BC2 W here is rescaled by the spread of its permutation null; its own robustness filter lowered but did not remove this in two of the five tables. In a spike-in, the rescaling brought its false-positive rate in the large cohorts from about 25% to between 4% and 5% while still recovering about nine in ten planted effects of a modest size. Three further methods (a CLR linear model, LinDA and ALDEx2) lead to the same conclusions, and re-deriving every label under the CLR model gives 0 replicated targets. For the eight claims of Table 4 (the seven matched claims testable in two cohorts and *Sharpea* as a transfer), the Student-t p of the rescaled W and the empirical permutation p agree at the 0.05 level in 14 of 16 cohort estimates; both exceptions (two Charolais estimates) lie against the published direction.

Analyses run after the primary results had been seen are labelled as late analyses in the plan (Amendments 44 to 48), are written to their own `results/late_*` folders, and change no replication label. Amendment 49, also written after all results, corrected two transcription errors found in a final check against the source papers: the published direction of T3 Chloroflexi (higher in low-RFI Charolais steers, recorded before as not stated) and the archaeal diversity endpoint of Li et al. (Simpson evenness, not the Simpson index); its outputs are in `results/late_a49/`, every value it changed is listed in `results/late_a49/changes.tsv`, and it changes no replication label. `docs/ANALYSIS_CLASSES.md` classes every analysis in the paper as confirmatory, planned sensitivity or post hoc. The numbers reported in the manuscript are listed, each with the result file it comes from, in `results/manifest/headline_numbers.tsv`, `results/manifest/table_numbers.tsv`, `results/manifest/draft17_numbers.tsv`, `results/manifest/draft18_numbers.tsv` (Tables 4 and 5), `results/manifest/draft19_numbers.tsv`, `results/manifest/draft20_numbers.tsv`, `results/late_a47/manifest_a47.tsv` and `results/late_a48/manifest_a48.tsv`; every number in the submitted text (draft 24) is in `results/manifest/draft24_all_numbers.tsv`, checked against the outputs by script 150 (`results/manifest/draft24_number_diff_report.txt`).

## Repository layout

| Folder | Contents |
|---|---|
| `plan/` | The analysis plan with all dated changes (`ANALYSIS_PLAN.md`) and the table of published targets (`target_keys.tsv`) |
| `docs/` | Deviation table (`DEVIATIONS.md`), analysis classification (`ANALYSIS_CLASSES.md`), databases and phenotype notes |
| `scripts/` | Every step of the analysis, numbered in the order they were written; see `scripts/README.md` |
| `harmonized/` | Per-animal design and phenotype tables assembled from the public sources |
| `metadata/`, `PRJNA987743/`, `PRJEB70895/` | Run lists and download records |
| `profiles_16s/` | Genus count tables for the 16S cohorts |
| `results/` | All outputs: per-cohort estimates, shuffled-data runs, pooled results and summary tables; manuscript figures and Additional files in `figures_draft18/` and `additional_files_draft18/` (draft 17 versions in `figures_manuscript/` and `additional_files/`) |
| `logs/` | Run logs |
| `env/` | Software environments (conda exports and R session information) |
| `raw/` | Small reference files only (published supplementary tables, reference sequences) |

## Reproducing the analysis

The software environments are in `env/`: analysis and R figures in R 4.3.3 with ANCOM-BC2 2.4.0 and metafor 4.8.0 (`rumen-r.yml`), number manifests, Additional files and the Figure 1 render in Python with pandoc and rsvg-convert (`reporting.yml`), and 16S processing in R 4.5.3 with DADA2 1.38.0 (`silva_taxonomy.yml`). Four sets of files are not in this repository because of their size and are on Zenodo with the submitted version; unpack them at the repository root: the GTDB genus and species count tables for the Nelore and Charolais metagenomes and metatranscriptomes (`profiles_gtdb_full/`), the permutation null fits behind the untargeted genus scan, Figure 3 and the spike-in check (`results/scan_null/`, about 470 MB), the ANCOM-BC2 output files of the Amendment 46 Freedman-Lane runs (`results/late_a46/ancombc2_fl/`), and the read-processing record of the shotgun cohorts (quality control, host removal, Kraken 2 and Bracken reports). Sequence data are downloaded from the accessions above with the download scripts in `scripts/`; read-level intermediates (`processed/`, about 540 GB) are not deposited and are rebuilt from the public reads. `docs/RELEASE_CONTENTS.md` lists what is deposited and where everything else can be obtained, and `docs/REPRODUCTION_CHECK.md` records a rebuild of the manuscript numbers, figures and Additional files, and an end-to-end rerun of the per-cohort CLR estimates and Table 4, from a fresh clone and the Zenodo archives in new environments (`scripts/147_reproduction_check.sh`). The order of the steps is described in `scripts/README.md`, and the analysis plan states for every step what was decided and when.

## Data sources and credit

This work re-uses data generated and shared by the authors of the studies listed in the cohort table and of the papers that reported the original associations, cited in full in the analysis plan. Please cite the original studies alongside any use of this work.

## Licence

Code (`scripts/`, `env/`) is released under the MIT licence (`LICENSE`). Results, tables, figures and documentation written for this project are released under CC BY 4.0 (`LICENSE-data`). Data and files from other sources (sequence archives, published supplements, phenotype tables, and the article figures and supplementary files kept as download records in `PRJNA987743/metadata/`) remain under the terms of their original sources; see "Data sources and credit".
