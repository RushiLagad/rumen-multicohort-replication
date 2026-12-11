# Pre-specification: multi-cohort replication of rumen microbiome
# associations with feed efficiency in beef cattle

**Version 1.0 — 2026-10-28**
Rushikesh R. Lagad, Aranyak Goswami
Department of Animal Science, University of Arkansas

This document is written and committed **before any read processing or
association testing** on the cohorts described. Every analytical choice below
is fixed as of this commit. Deviations are recorded in Section 13 with dates
and reasons, never by silent edit.

---

## 1. Question

Do published rumen microbiome associations with feed efficiency in beef cattle
replicate in independent cohorts, once each cohort's sensitivity is calibrated
against a design-matched positive control?

Secondary: does moving from DNA-based taxonomy to expressed function change the
answer, where both layers exist?

The study is framed as replication, not discovery. A null result is an
anticipated and interpretable outcome, which is why positive controls and a
power statement are specified in advance rather than added in response to
findings.

---

## 2. Cohorts, frozen

Metadata is frozen at `harmonized/animal_metadata.tsv` and
`harmonized/runs.tsv`, checksums in `harmonized/CHECKSUMS.md5`.

### 2.1 Nelore, PRJNA987743 — primary
- 52 *Bos indicus* steers, Brazil, rumen shotgun metagenomes
- Continuous RFI (`RFI_GC`, `RFI_by_dieta`) and continuous residual methane
  emission (`RME_GC`, `RME_by_dieta`), from Supplementary Table S2
- Diet: Conventional 26, By-products 26
- Slaughter batch: 2 dates, 13 animals per diet per batch (fully crossed)
- `Weight` (Heavy/Light) partially aliased with batch; never modelled jointly
  with batch
- **Join provenance:** S2 `SampleID` equals ENA `sample_alias` exactly, all 52.
  Independently verified by read count: S2 `#Raw_reads` / 2 / ENA `read_count`
  falls in [1.0158, 1.0436] for every animal, a 2.8% band consistent with light
  filtering before deposit. A swapped label would fall outside it.
- `RFI_GC` is centred to zero within slaughter batch, so their contemporary
  group was the batch. It is **not** centred within diet, and diet variances
  differ about threefold (sd 1.86 by-products vs 1.10 conventional). Pooled
  analyses therefore use `RFI_by_dieta` or within-cohort z-scores.

### 2.2 Charolais, PRJEB70895 — cross-breed replication
- 30 Charolais bulls, France, abattoir-sampled rumen content
- Binary extreme RFI only. No continuous RFI exists anywhere in the deposit;
  the `RFI` column holds "Positive"/"Negative" strings on 31 of 80 rows and no
  numeric values.
- Diet (corn silage / grass silage) x year (2019 / 2020), approx. 4 per cell
- Layers: 16S amplicon and mRNA, both present for all 30 animals
- **Exclusions, decided before analysis:**
  - `8513-N-M-2-A20` (`20BAR-01326`): the name encodes N and M, the fields say
    POSITIF and GS, animal 8513 is the only ID appearing in both years, and
    every other 2020 animal is 9xxx or 190827. Its BioSample
    (SAMEA114804964) carries no attributes, so the archive cannot adjudicate.
    Excluded as unresolvable.
  - `8508`: mRNA deposited but no 16S; its mapping row is a Sonde sample.
    Excluded to keep the paired-layer set identical.
  - The 33 mid-RFI (`RFI_1 = "0"`) animals and all Sonde samples have **no
    reads deposited**. A mid-RFI monotonicity control and a within-animal
    sampling-method comparison are therefore not possible in this cohort.
- Animal `8574` has two mRNA runs sharing one sample accession
  (SAMEA115345548). Runs are concatenated, not treated as replicates.

### 2.3 Li et al., PRJNA448333 — baseline, conditional
Named by the handling editor as the baseline. Included with explicit caveats.

- 48 animals, 144 runs (Metagenome, total RNA, mRNA), Lacombe Alberta, 2014
- **Breed** is recoverable: a pure function of the `source_material_id` prefix
  (1-4 = HYB n=28, 5-6 = CHAR n=9, 7 = ANG n=11). Join to archive is 48/48.
- **Phenotypes are not traceable.** BioSample records carry only animal number,
  collection date, location and host species. No RFI, DMI, ADG, breed, sex or
  diet field exists in the archive. The 35 RFI values in
  `rumen448333/input/sample_metadata.csv` come from a source we have not
  identified, and no script in that project builds the file.
- **The deposit does not match the published design.** Li et al. (2019,
  *Microbiome* 7:6) describe 48 steers, 16 per breed, 8 high-RFI and 8 low-RFI
  in each. The deposit partitions 28/9/11, and the local metadata records
  heifers and bulls as well as steers.
- **Breed is perfectly confounded with collection date.** ANG all on
  2014-10-03; CHAR on 09-19 and 09-26; HYB across 07-18 to 08-22. No date
  contains more than one breed. Breed effects in this cohort are not
  identifiable from batch effects. This is a property of the original design,
  not of our reanalysis.
- **Status:** contributes (a) the breed-or-batch positive control, and (b) the
  RFI test **only if** per-animal phenotypes are obtained from the authors.
  A request was sent 2026-10-28. If no traceable phenotype is obtained, this
  cohort contributes the positive control and the reprocessed reads only, and
  the RFI replication rests on the two verified cohorts.

---

## 3. Pre-specified replication targets

The target list is fixed here and will not be extended after results are seen.

### 3.1 Primary target set — Li et al. 2019 (*Microbiome* 7:6)
Their complete reported RFI associations, with the rank at which each was
reported and the direction stated in their paper.

| # | feature | rank | breed reported in | direction | their p |
|---|---|---|---|---|---|
| T1 | unnamed RF19 (text: RF16) | 16S clade | ANG | higher in L-RFI | 0.045 |
| T2 | Firmicutes | phylum | CHAR | higher in L-RFI | 0.042 |
| T3 | Chloroflexi | phylum | CHAR | — | 0.046 |
| T4 | unclassified Methanomassiliicoccaceae | family | CHAR | higher in H-RFI | 0.014 |
| T5 | *Blautia* | genus | HYB | higher in L-RFI | 0.035 |
| T6 | *Methanobrevibacter smithii* | species | HYB | higher in L-RFI | 0.040 |

Diversity claims, tested separately: bacterial Shannon evenness (CHAR,
p=0.03), archaeal Simpson and inverse Simpson (CHAR, p=0.03), bacterial
Shannon (HYB, p=0.04).

**Provenance of these claims, recorded for the discussion.** All six derive
from t tests on arcsine-square-root relative abundances, run within each breed
on 8 high-RFI versus 8 low-RFI animals, across dozens of taxa at phylum and
genus level, with **no multiple-testing correction**. Breed was not a covariate.
Reported p-values span 0.014 to 0.046.

T1 is expected to be untestable: RF19 is a Greengenes 16S clade label with no
counterpart in a genome-based reference database. If it cannot be mapped, that
is reported as a finding, not treated as a missing value.

### 3.2 Secondary target set — Nelore published associations
The 64 features in `PRJNA987743/metadata/Table_7.XLSX`, with their reported
coefficients, standard errors and q-values for `RFI_GC` and `RME_GC`, in rumen
and faeces. Tested for replication in the other cohorts.

### 3.3 Tertiary target set — canonical literature genera
*Methanobrevibacter*, Succinivibrionaceae, *Fibrobacter*, *Ruminococcus*,
*Prevotella*, *Butyrivibrio*. Named in our 2026 review as the recurrent
candidates. Treated as a separate family of six tests.

Each target set is corrected within itself. Sets are not pooled for correction.

---

## 4. Feature space, fixed

- **Primary: genus level.** Short-read species assignment at these depths is
  not reliable, and a 5,467-feature species-level space at n=35 cannot support
  any correction (BH requires p < 1.8e-4 at the top rank; the observed minimum
  was 4.7e-4).
- **Sensitivity: species level**, reported as such.
- Prevalence filter: retained in a cohort if present in at least 10% of that
  cohort's samples.
- Zero replacement: `zCompositions::cmultRepl`, CZM.
- Transform: centred log-ratio, computed **within cohort**, after filtering.
- Targets specified at phylum or family rank (T2, T3, T4) are tested at the
  rank at which they were reported, by aggregating counts to that rank before
  CLR.

---

## 5. Read processing, fixed

Identical for all cohorts, except where the assay forbids it.

1. `fastp`: adapter and quality trimming, per-sample JSON retained as the QC
   record. No separate FastQC/MultiQC step.
2. Host removal: ARS-UCD2.0 for *Bos taurus* cohorts. For Nelore
   (*Bos indicus*), host removal is run against ARS-UCD2.0 **and** against a
   *Bos indicus* assembly, and the retained-read difference is reported. If it
   exceeds 2% of reads, the *Bos indicus* mapping is used for that cohort and
   the choice is reported as a cohort-specific deviation.
3. Taxonomic profiling: Kraken2 plus Bracken.
4. Functional profiling: HUMAnN3 for shotgun layers.
5. Charolais 16S is profiled separately and never merged with shotgun counts;
   it enters only as its own cohort-level effect estimate.

**Database choice is a declared open decision.** The Li et al. reanalysis
returned dozens of *Faecalibacterium* strain-level features among its
top-ranked taxa in rumen content, which indicates a reference database weighted
toward human gut genomes. The database must be rumen-inclusive and is fixed by
amendment to this document before any profiling run, with the chosen release
and date recorded. It is not selected after seeing association results.

---

## 6. Models, per cohort

RFI is standardised to mean 0 and sd 1 **within cohort** before modelling, so
coefficients are per-SD and comparable across cohorts whose RFI derivations and
units differ (Li et al. sd 0.465; Nelore `RFI_GC` sd 1.522).

- **Nelore:** `CLR(taxon) ~ diet + batch + RFI_z`. Marginal terms. Methane
  tested in a separate model of identical form with `RME_z`.
- **Charolais:** `CLR(taxon) ~ diet + year + RFI_class`. 16S and mRNA modelled
  separately, never pooled.
- **Li et al., if phenotypes are obtained:** within-breed tests reproducing
  their design, and a pooled model with a single combined breed-batch term,
  since the two are not separable. Both reported.

Composition-aware differential abundance: ANCOM-BC2 as primary, with ALDEx2 and
LinDA as pre-specified sensitivity methods. ANCOM-BC2 is run with
`p_adj_method = "BH"`. Where `group` is set, structural-zero handling is
reported, because it interacts with group size.

Dispersion is tested with `betadisper` before any location test (PERMANOVA), and
a significant dispersion difference is reported alongside the location result
rather than ignored.

---

## 7. Positive controls, declared in advance

Each cohort must demonstrate that the pipeline can detect a strong effect in
those same animals before its RFI result is interpretable.

| cohort | positive control | status |
|---|---|---|
| Nelore | diet, Conventional vs By-products | to be run |
| Charolais | diet (CS/GS) and year | to be run |
| Li et al. | breed-or-batch (confounded, reported as such) | 42 taxa at q<0.05, min p 9.8e-12, species level |

**Interpretation rule, fixed now:** a cohort's RFI null is reported as
informative only if that cohort's positive control yields at least one taxon at
BH q < 0.05 in the same feature space and model family. If a cohort fails its
own positive control, its RFI result is reported as uninformative rather than
as evidence of absence.

The Li et al. control is a breed-or-batch contrast and will be labelled that way
throughout. It calibrates sensitivity; it does not establish a breed effect.

---

## 8. Multiple-testing correction

- **Replication tests:** Benjamini-Hochberg within each target set separately
  (6 tests for set 1, 64 for set 2, 6 for set 3).
- **Discovery scans:** Benjamini-Hochberg across the full genus-level feature
  space, reported separately from the replication tests and never merged with
  them.
- Nominal uncorrected p-values are reported alongside, explicitly labelled, so
  that comparison with the original publications is possible.

---

## 9. Pooling across cohorts

Random-effects meta-analysis, REML, on per-SD standardised effects.

- Continuous-RFI cohorts contribute standardised regression coefficients.
- Charolais contributes Hedges' *g* from its binary contrast, converted to a
  comparable scale, with the conversion stated and the extreme-group selection
  noted as inflating *g* relative to an underlying correlation.
- Reported for every target: pooled estimate, 95% CI, tau-squared, I-squared,
  and a forest plot.
- Leave-one-cohort-out is run for every pooled estimate.

---

## 10. Replication criteria, fixed before results

A target counts as **replicated** only if all three hold:

1. The effect has the same sign as originally reported.
2. The pooled 95% CI excludes zero after BH within its target set.
3. It survives leave-one-cohort-out, i.e. it is not carried by a single cohort.

A target counts as **not replicated** if the pooled CI includes zero in a
cohort set whose positive controls passed.

A target counts as **untestable** if it cannot be mapped into the feature space
(expected for T1) or if every cohort holding it failed its positive control.

---

## 11. Power, computed

Two-sided alpha 0.05, correlation test.

| n | min detectable r at 80% power | power at r=0.2 | r=0.3 | r=0.4 |
|---|---|---|---|---|
| 30 (Charolais) | 0.492 | 0.18 | 0.36 | 0.60 |
| 35 (Li et al.) | 0.458 | 0.21 | 0.42 | 0.67 |
| 52 (Nelore) | 0.380 | 0.29 | 0.58 | 0.84 |
| 87 (pooled, if Li et al. joins) | 0.296 | 0.46 | 0.81 | 0.97 |

Charolais, simulated as 15 vs 15 drawn from the top and bottom 16% of 100
animals, has power 0.36 at underlying r=0.20, 0.69 at 0.30 and 0.92 at 0.40.
Extreme-group selection concentrates the contrast, so this 30-animal arm has
more power for a true effect than the 35-animal baseline.

**Stated consequence.** No cohort here can detect r below about 0.3 reliably.
Any null reported in this study is a null with respect to effects of roughly
r >= 0.3, and will be stated in those terms. Claims of absence beyond that
range are not supported by these data and will not be made.

---

## 12. What will not be done

- No target added to any set after results are seen.
- No cohort added or removed after results are seen. PRJEB31266 is excluded for
  reasons of scale and heterogeneity and will not be added later.
- No change of primary feature space after seeing results. Genus is primary;
  species is sensitivity.
- No change of correction method after seeing results.
- No subgroup or interaction analysis not named in this document.
- No reporting of uncorrected p-values as evidence of association.
- Li et al. phenotypes will not be reconstructed by inference, rank-matching, or
  any procedure other than receipt from the authors or a citable published
  source.

---

## 13. Deviations log

| date | section | change | reason |
|---|---|---|---|
| | | | |

---

## 14. Data provenance record

| file | md5 | source |
|---|---|---|
| harmonized/animal_metadata.tsv | see CHECKSUMS.md5 | this pipeline |
| harmonized/runs.tsv | see CHECKSUMS.md5 | this pipeline |
| PRJNA987743/metadata/Table_2.XLSX | | Europe PMC, PMC10754987, supplement S2 |
| PRJEB70895/metadata/mapping.tab | 3e87555a73920feb3648f19a25f706c7 | Dataverse doi:10.57745/ACNRVQ |
| rumen448333/metadata/biosample_attrs.tsv | | ENA BioSample XML, PRJNA448333 |
| rumen448333/input/sample_metadata.csv | | **PROVENANCE UNKNOWN** — not used for any phenotype claim until resolved |

---

## Amendment 1, 2026-10-29: database decision (Section 5)

Kraken2 Standard, build k2_standard_20240605, 49,138 taxa, 78 GB, fixed as the
profiling database for all cohorts. Composition recorded before any profiling:

| rumen genus | refs | gut genus | refs |
|---|---|---|---|
| Prevotella | 34 | Bacteroides | 57 |
| Fibrobacter | 8 | Faecalibacterium | 22 |
| Ruminococcus | 11 | Akkermansia | 11 |
| Methanobrevibacter | 11 | | |
| Succinivibrio | 3 | | |
| Methanomassiliicoccus | 1 | | |
| Ruminobacter | 0 (absent) | | |
| Anaerovibrio | 0 (absent) | | |

The build is weighted toward human gut genomes. It is adopted because it is
applied identically to every cohort, which preserves the validity of a
replication comparison at reduced sensitivity, and because a rumen-specific
build is a multi-day rebuild that may not change the conclusion.

**Declared consequences, before seeing any result:**
1. Targets T4 (unclassified Methanomassiliicoccaceae, 1 reference genome) and
   the canonical Succinivibrionaceae (3) are flagged a priori as
   low-confidence. A null for either is reported as uninformative about the
   taxon, not as failure to replicate.
2. Ruminobacter and Anaerovibrio are absent and will not be reported at all.

**Pre-specified adequacy test.** After the first cohort is profiled, the median
per-sample classified-read fraction is computed. If it falls below 60%, the
database is judged inadequate for rumen content, this amendment is superseded,
and a rumen-inclusive build is constructed before any association testing. The
threshold is fixed here, before any profiling output exists.

## Amendment 2, 2026-10-29: pipeline deviations (Section 5)

- minimap2 -x sr replaces bowtie2 for host depletion. Index builds in 37 s
  against several hours, accuracy for depletion of short reads is equivalent.
- The ARS-UCD2.0 versus UOA_Brahman_1 comparison runs on 8 Nelore samples
  rather than all 52. The quantity estimated is a per-genome mapping rate,
  which 8 samples resolve well inside the 2% decision boundary.


## Amendment 3, 2026-10-29: host reference and the as-deposited state of PRJNA987743

**Reference decision.** ARS-UCD2.0 (Bos taurus) is used for every cohort.
Comparison on 8 Nelore samples, 400,000 read pairs each: mean retained-read
difference between ARS-UCD2.0 and UOA_Brahman_1 was 0.005%, maximum 0.018%,
far below the 2% threshold set in Section 5. A single reference across cohorts
also removes a between-cohort technical factor.

**PRJNA987743 was deposited already host-depleted.** The ENA read count equals
Supplementary Table S2's `#Non-host reads` divided by two for all 52 rumen
samples, mean ratio 1.0000 with standard deviation 0.0000, while the ratio to
`#Raw_reads` is 0.9771. The authors report 2.08% host removal, and our pipeline
finds a further 0.4% median residual. The submitters deposited filtered reads.

Consequences, recorded before analysis:
1. Host depletion is close to a no-op for Nelore. The step is still run, so the
   procedure stays uniform across cohorts, but the cohorts differ in their
   as-deposited state. Li et al. and Charolais deposits have not been checked
   and may contain raw reads.
2. Non-host read yield is therefore NOT a comparable QC metric across cohorts
   and will be reported per cohort, never pooled or compared between them.
3. The reference comparison above is uninformative about whether ARS-UCD2.0 and
   UOA_Brahman_1 differ on raw Bos indicus rumen data, because only ~0.3% host
   DNA remained for them to differentiate. The decision stands, but it rests on
   there being nothing left to separate rather than on demonstrated equivalence.
   If a future cohort supplies raw Bos indicus reads, the comparison is rerun.


## Amendment 5, 2026-10-30: adequacy test, corrected and complete

Amendment 4 reported 17.0, 19.4 and 16.0 percent from the first three samples.
The full 52-sample Nelore profile with Kraken2 Standard gives a classified-read
fraction of **median 16.9%, range 15.3 to 19.4%**. The Amendment 1 threshold of
60% FAILS.

A reporting bug in 08_profile.sh initially printed this as "median 100.0%, PASS".
The adequacy calculation globbed kraken/*.report, which also matched the Bracken
reports; those carry no `unclassified` line, so the code recorded them as 100%
classified and the median fell on the Bracken files rather than the Kraken2 ones.
The script has been corrected to exclude Bracken outputs. The erroneous PASS was
never acted on.

**The failure is depth, not misassignment.** Genus composition of the classified
fraction is characteristically ruminal:

| taxon | % of classified | taxon | % of classified |
|---|---|---|---|
| Prevotella | 11.04 | Bacteroides | 2.18 |
| Fibrobacter | 2.24 | Faecalibacterium | 0.98 |
| Methanobrevibacter | 2.49 | Ruminococcus | 0.96 |
| Butyrivibrio | 1.17 | | |

Prevotella exceeds Bacteroides fivefold and Fibrobacter exceeds Faecalibacterium
by 2.3x, the opposite of what database-driven misassignment to human gut taxa
would produce. The classified minority is real rumen signal; the database simply
lacks the uncultured majority of the community.

Consequences:
1. A rumen-inclusive database is still required before association testing, per
   Amendment 1. The threshold is not revised.
2. The Standard-database profile (2,725 genera, 11,605 species across 52 samples)
   is retained as a pre-specified sensitivity analysis rather than discarded. The
   classified fraction varies by only 4 percentage points across samples, so the
   loss is approximately non-differential and between-sample CLR comparisons on
   that subset remain interpretable.
3. Database route selected: GTDB release 207 (62,443 genomes) from the Struo2
   distribution, built locally with a size cap, since the pre-built hash.k2d is
   287 GB against 122 GB of available RAM.


## Amendment 6, 2026-10-30: contamination screen, pre-specified

Supplementary Table 7 of the Nelore source paper (Front Microbiol 2023,
PMC10754987) reports 64 features associated with RFI or residual methane. Their
habitat distribution is asymmetric:

- Rumen / RFI_GC, 22 genera: 17 are soil or environmental organisms
  (Actinomadura, Actinoplanes, Anaeromyxobacter, Bosea, Caulobacter,
  Cellulomonas, Comamonas, Gordonia, Lysobacter, Nonomuraea, Pseudonocardia,
  Rubrobacter, Sinorhizobium, Sorangium, Sphingobium, Brevibacterium,
  Burkholderia); 4 are genuine rumen taxa.
- Feces / RFI_GC, 7 genera: 5 are marine (Aliivibrio, Idiomarina, Marinomonas,
  Photobacterium, Psychromonas).
- Feces / RME_GC, 22 genera: include deep-sea, hot-spring, freshwater bloom and
  insect-endosymbiont organisms.
- Rumen / RME_GC, 13 genera: biologically coherent, 12 of 13 Lachnospiraceae or
  related anaerobes.

Several rumen RFI genera (Bosea, Burkholderia, Caulobacter, Comamonas,
Sphingobium, Brevibacterium, Gordonia, Pseudonocardia) are documented reagent
and extraction-kit contaminants (Salter et al. 2014, BMC Biology 12:87).

**Screen, criteria fixed before examination.** For each Table 7 feature, in our
harmonized Nelore profile: (a) median relative abundance across 52 samples;
(b) Spearman correlation of CLR abundance with total non-host depth;
(c) association with slaughter batch. A feature is flagged
contamination-consistent if median relative abundance < 0.01% AND it shows a
negative depth correlation or a batch association at BH q < 0.05 across these
64 tests.

Applied to the published feature list only. It does not alter the replication
targets fixed in Section 3, and is reported as a property of the source study.


## Amendment 7, 2026-10-30: contamination screen result, NEGATIVE

The Amendment 6 screen was run against the Nelore Standard-database genus
profile (2,725 genera x 52 samples, 26 animals per slaughter batch).

**The pre-specified criterion is not met. No Table 7 feature is flagged
contamination-consistent.**

- Relative abundance: rumen RFI genera median 0.065%, rumen RME genera median
  0.150%. **Zero of 21 RFI genera fall below the 0.01% threshold.** Burkholderia
  0.189%, Selenomonas 0.241%, Comamonas 0.116%. These are not the trace levels
  characteristic of reagent contamination in low-biomass samples.
- Depth correlation: the implementation correlated log raw counts with total
  depth rather than CLR-transformed abundance, so all 34 genera returned rho
  0.54 to 0.82 at p < 1e-4 as an arithmetic consequence. **This test was invalid
  and is reported as uninformative, not as evidence either way.**
- Batch association: 12 of 21 rumen RFI genera versus 2 of 13 rumen RME genera
  reach nominal p < 0.05 (Fisher exact OR 7.3, p = 0.030). **No individual
  genus survives BH correction across the 34 tests (minimum q = 0.099).**

**Conclusion recorded as specified.** The hypothesis that the source study's RFI
associations reflect reagent contamination is not supported. The habitat-based
observation in Amendment 6 stands as an observation about the published feature
list, and the group-level batch asymmetry is reported with its effect size and
its failure to survive correction. Neither is claimed as a contamination finding.

**Alternative hypothesis, to be tested with the GTDB database.** The soil and
marine genera may instead reflect misassignment: with Kraken2 Standard
classifying only 16.9% of rumen reads, unclassifiable sequences from uncultured
rumen organisms can be assigned to the nearest represented relative. If so,
their apparent abundance should fall substantially when profiled against a
database with genuine rumen coverage. This is a pre-specified comparison:
for the 64 Table 7 features, relative abundance under Kraken2 Standard versus
GTDB r207, same samples, same pipeline otherwise. A median reduction exceeding
50% in the environmental genera, with the Lachnospiraceae set stable, supports
misassignment.


### Amendment 8 (2026-10-30): GTDB r207 database build — defects found and corrected
1. The Struo2-distributed `seqid2taxid.map` did not match the Struo2 `library.tar.gz` headers (0 of 7.7M contigs assigned; the 15:13 build produced an 80 GB table containing 0 sequences). Map regenerated from the 62,444 `prelim_map*.txt` files shipped inside the library; deduplicated to 7,745,746 contigs.
2. kraken2 (conda build reported as 2.17.2) silently dropped every sequence whose leaf taxid exceeded 2^31 (3-genome test: 362/519 counted; 31,330 of 62,443 genomes affected). All taxids renumbered to sequential integers (root = 1, max 401,815) in nodes.dmp, names.dmp and the map; `scripts/10b_renumber_taxids.py`; old-to-new table at `taxonomy/taxid_remap.tsv`; originals in `taxonomy/orig/`. Verified 519/519 on the 3-genome test and 62,443/62,443 on a one-stub-per-genome build.
3. Library used as shipped (`*.fna`, unmasked); the `.fna.masked` twins carry different headers and no masking characters and were not usable. The Standard DB is masked; noted as a difference in the Standard-vs-GTDB comparison.
4. Capacity: estimate_capacity 7.70e10 distinct minimizers; cap 85 GB = 2.125e10 cells. The DB therefore retains a hash-subsampled minority of minimizers; adequacy is judged by the pre-registered 60% test (Amendment 1), not assumed.
5. systemd-oomd killed the 11:48 build (pressure-based kill of the user session); disabled on the build host.
6. Acceptance gate added (`scripts/11_verify_db.sh`): processed sequences must equal map lines; hash.k2d > 80 GB; kraken2-inspect and a smoke classification before the 5-sample adequacy test. Final build launched 15:56, build_db from 16:05:42.

### Amendment 9 (2026-11-01, written with 3 of 52 Nelore samples profiled: 54.1, 47.1, 51.3% classified): adequacy branch and genus match keys
**Context.** The capped GTDB r207 database (Amendment 8) retains roughly a quarter of library minimizers. A 136 bp read carries ~40 minimizers, so reads from genomes present in the library are still classified; the unclassified fraction is dominated by reads from lineages absent from GTDB r207 representatives or too divergent for exact 35-mer matches. A full-minimizer table recovers part of the latter (Smith et al. 2022). The pre-registered test (Amendment 1: median classified fraction across Nelore samples ≥ 60%) is evaluated on all 52 Nelore samples from the run started 2026-11-01 16:39.

**Branch, fixed before the result is known.**
- If median ≥ 60%: the capped database is the primary database. No further build.
- If median < 60%: two-pass, full-resolution database.
  1. Screen = the completed capped run over all 131 samples (3 cohorts).
  2. Genome set = every library genome whose species has ≥ 10 clade-level reads in the Kraken2 report of at least one sample, any cohort. Threshold fixed here; not tuned.
  3. Rebuild from that genome set with no `--max-db-size` cap (full minimizers), same k/l/taxonomy (renumbered, Amendment 8), Bracken distributions at 136, 150 and 100 bp.
  4. Acceptance: all selected genomes counted (processed sequences = contigs of the set); the Amendment 1 test re-run on the new database and reported whether it passes or not. If it also fails, the full-resolution database is still primary (it dominates the capped one on sensitivity) and the shortfall is reported as a limitation; no third build.
  5. The capped-database profiles are retained as a sensitivity analysis (database-choice comparison alongside Standard vs GTDB).
  Rationale for the subset: reads from excluded genomes cannot contribute meaningfully, since the screen saw all 62,443 genomes with enough minimizers to detect presence at the 10-read level; exclusion removes capacity, not signal. Option rejected: memory-mapping the 287 GB Struo2 table (download time, random-access throughput, and an unverified build).

**Genus match keys (GTDB suffixes).** GTDB splits NCBI genera into suffixed genera (e.g. Ruminococcus_B/_E/_G, Methanobrevibacter_A/_C, Treponema_D/_F). Rules: (a) the primary feature space keeps GTDB genera as named; (b) a published target genus named in NCBI nomenclature matches the set of GTDB genera whose name equals the target or the target followed by `_` and a suffix, with counts summed across that set for the replication test; (c) phylum-level targets use current names (Bacillota for Firmicutes, Chloroflexota for Chloroflexi) and their GTDB equivalents where GTDB names differ (Bacillota = Firmicutes + Firmicutes_A/_B/_C… in GTDB r207, summed). The target-to-key table is written to `plan/target_keys.tsv` before association testing and committed.

### Amendment 10 (2026-11-01, before any association test): target key table committed
`plan/target_keys.tsv` built by `scripts/12_target_keys.py` from the Amendment 9 rule against the names present in k2_gtdb207. Result: 76 targets; 71 mapped; 4 Nelore genera with no GTDB r207 counterpart (Sorangium, Novisyntrophococcus, Saccharothrix, Desulfosediminicola) are untestable per Section 3 and reported as such; T1 untestable by design.
1. **Site strata.** 29 of the 64 Nelore Table 7 associations were reported in faeces. All 64 remain in the set and are corrected together, as pre-registered. Results are reported in two strata, rumen-site (35) and faecal-site (29); a faecal association tested in rumen data is a cross-site claim and the headline replication count for the Nelore set uses the rumen stratum.
2. **Composite keys.** Where the suffix rule maps one target to several GTDB taxa, counts are summed before CLR and the result is reported as the composite (e.g. Eubacterium = 14 GTDB genera; Firmicutes = Firmicutes + Firmicutes_A..H; Methanobrevibacter smithii = Methanobrevibacter_A smithii + smithii_A). Composite membership is fixed in the table.
3. Targets appearing in more than one set (Blautia in Li T5 and Nelore N40; Eubacterium for RFI and RME) are separate tests, corrected within their own set, as Section 3 states.

**Amendment 9 result (2026-11-01 22:02):** capped GTDB r207, Nelore n=52, median classified 53.0% (range 45.1–64.5%). FAIL against 60%. Two-pass branch executed as specified (`scripts/13_twopass_db.sh`); outputs in `profiles_gtdb_full/`, capped profiles retained in `profiles_gtdb/`.

**Amendment 11 (2026-11-02, before the second-pass build):** The Amendment 9 screen (species with >=10 clade reads in any sample) selected 58,360 of 62,443 genomes (93%) and so cannot shrink the library to fit the 96 GB table. This was found from the selection count alone, before any second-pass build or adequacy test, so the correction does not depend on the outcome. GTDB r207 holds one representative genome per species, so species and genome counts coincide. The threshold is replaced by the smallest power of ten whose selection fits the table by genome count (at most 15,000 genomes, 24% of the library, against a table that holds about 31% of the full minimizer estimate). Maximum clade reads per species across the 131 samples: >=10 gives 58,360; >=100 gives 12,111; >=1,000 gives 4,802; >=10,000 gives 2,016. The rule is therefore >=100 clade reads in any sample (12,111 genomes). All other terms of Amendment 9 stand, including the 60% median adequacy test, a single rebuild only, and reporting the shortfall if the test fails. The first extraction under the old threshold was aborted before pruning.

**Amendment 12 (2026-11-02, before the second-pass profile and before any association test):** Under the Amendment 9/11 database, 29 Nelore Table_7 genera (N05, N07, N09, N12, N14, N16, N18, N24, N25, N26, N27, N29, N43, N44, N46, N48, N50, N51, N52, N53, N54, N56, N57, N58, N59, N60, N61, N63, N64) have genomes in GTDB r207 but none among the 12,111 selected, because no species in them reached 100 clade reads in any of the 131 samples on the capped database. Being unmappable into the primary feature space, they are untestable under the existing Section 3 definition. They are reported as their own class, "untestable: below detection on GTDB", distinct from the 4 genera with no GTDB counterpart and from T1. The replication rate is reported twice: among testable targets (42 of the 71 mapped), and as a lower bound with these 29 counted as not replicated. Their detection on the capped database, which holds all 62,443 genomes, is reported descriptively (maximum reads and prevalence per cohort) and serves as the Amendment 7 misassignment comparison; no association test is run on them. Coverage of every target is in `plan/target_coverage.tsv` (`scripts/14_target_coverage.py`).

**Amendment 13 (2026-11-02, before any positive control or association test was run):** Data handling and interpretation fixed in advance. (1) Charolais animal 8574 has two mRNA runs; their counts are summed as technical replicates, giving 30 animals and 30 mRNA samples. (2) The Charolais positive control (Section 7, "diet (CS/GS) and year") is passed if at least one genus has BH q < 0.05 for the diet term or the year term of `diet + year + RFI_class`; both terms are reported. The Nelore control is the diet term of `diet + batch + RFI_z`. (3) Controls use ANCOM-BC2 (`p_adj_method = "BH"`, `group` set to the contrast, structural zeros on, `prv_cut = 0.10` matching the plan's prevalence filter, other settings at package defaults) and, for the same terms, PERMANOVA (marginal terms, 9,999 permutations, Aitchison distance on CZM-replaced CLR) and betadisper; seed 20261102. (4) The Nelore RFI column is `rfi_value` (sd 1.529 in the 52 animals, against 1.522 quoted in Section 6); RFI is z-scored within cohort, so the difference does not enter the model. (5) Primary controls use the full-resolution profiles (`profiles_gtdb_full`); the capped profiles (`profiles_gtdb`) are the sensitivity set and are used for development runs. Script: `scripts/20_positive_controls.R`.

**Amendment 9 result, second pass (2026-11-02 14:25):** Full-resolution GTDB r207 database built from the 12,111 genomes selected under Amendment 11 (1,522,143 contigs, 54 GB table, uncapped, verification passed). Nelore, n=52: median classified fraction 61.8% (range 53.9 to 72.6%). PASS against the 60% threshold of Amendment 1. This database gives the primary profile set (`profiles_gtdb_full`). The capped GTDB profiles (median 53.0%, FAIL) and the Standard RefSeq profiles (16.9%, FAIL) are retained as sensitivity sets, and all three results are reported. No third build is made.

**Positive control results (2026-11-02), primary profiles (`profiles_gtdb_full`):** Nelore, diet: 637 of 2,887 genera at BH q < 0.05 (min q 1.7e-4), PERMANOVA R2 0.040, p 0.001, betadisper p 0.35: PASS. Charolais mRNA, diet: 456 of 2,761 genera (min q 1.8e-8), R2 0.106, p 1e-4, betadisper p 0.82; year: 113 genera (min q 3.7e-6), R2 0.067, p 1e-4, betadisper p 0.50: PASS. The capped profiles (sensitivity set) also pass for both cohorts; in the capped Charolais year contrast the dispersion test is significant (betadisper p 0.006) and is reported alongside. The Li et al. control awaits breed labels. Under Section 7 the Nelore and Charolais RFI results are therefore interpretable.

**Amendment 14 (2026-11-02, before any replication test was run):** Specification where Section 10 is silent; no new criterion for "replicated" is added. (1) Effect scale: per target, cohort and RFI term, t = lfc/se from ANCOM-BC2 in the Section 6 model (RFI_z in Nelore, high versus low RFI_class in Charolais); effect = partial r = t/sqrt(t^2 + df), df = n minus fitted coefficients; pooled on Fisher z with variance 1/(n - 3 - q), q = other covariates. Hedges' g is also reported for Charolais; extreme-group inflation is stated, not corrected. Sensitivity: t from lm on CLR. (2) Sign: positive means more abundant with higher RFI, so "higher in L-RFI" and "lower with higher RFI" are negative, and "higher in H-RFI" and "higher with higher RFI" positive. T3 has no stated direction, so criterion 1 is not applied to it and its label says so. (3) Cohort roles: Li-set targets (T2 to T6) and canonical targets are tested in Nelore and Charolais mRNA (and Li if phenotypes arrive). Nelore-set targets are tested in Charolais mRNA only, Nelore being their discovery cohort; the Nelore re-analysis is reported as reproducibility and is not pooled. Of the 64, the 21 mapped rumen RFI targets form the replication stratum; the 7 mapped faeces RFI targets are tested in rumen data and reported as a separate cross-site stratum; the 32 mapped RME targets cannot be tested outside Nelore (no methane data) and are classed "untestable: phenotype not available", the 12 rumen ones being reported for Nelore reproducibility only. (4) Pooling: REML with Wald z as in Section 9; with k = 2 the fixed-effect and Hartung-Knapp estimates are shown as sensitivity. With k = 1 there is no pooling; a target whose single estimate has the stated sign and BH-adjusted p < 0.05 is labelled "single-cohort support", not "replicated", since criterion 3 cannot be evaluated. Criterion 2 is met when the BH-adjusted pooled p < 0.05. (5) BH uses the Section 8 family sizes (6, 64, 6), untestable targets entering with p = 1; the same correction over testable targets only is a sensitivity. (6) Charolais 16S is reported beside the mRNA result and not pooled, as the 30 animals are the same. (7) Any "not replicated" is stated as a null for effects of roughly r >= 0.3 (Section 11).

**Amendment 14b (2026-11-02): classification rules, committed before any target estimate.**
1. Cohort roles. Sets L and C: Nelore and Charolais mRNA (expected k=2). Set N: Charolais mRNA only (k=1). Faeces-site targets are tested on rumen profiles and labelled cross-site. RME targets and the 29 targets of Amendment 12 are untestable.
2. Model. ANCOM-BC2 on the primary profile (profiles_gtdb_full), prv_cut=0.10, group=NULL, struc_zero=FALSE, other arguments at package defaults. Term of interest: rfi_z (Nelore), high_RFI vs low_RFI (Charolais). Genus targets are collapsed over their gtdb_keys before fitting; family, phylum and species targets are fitted on the table aggregated to that rank. Targets with identical key sets share one feature. Partial overlaps stop the script and are resolved by amendment.
3. Missing estimates. A target removed by the 10% prevalence rule, or given no estimate, in a cohort contributes nothing there. k is the number of cohorts with an estimate. BH family sizes (6, 64, 6) do not change; untestable targets enter with p=1.
4. Labels. Concordant: pooled sign equals published sign (positive = more abundant with higher RFI). Significant: BH q<0.05 within the set.
- replicated: k>=2, concordant, significant, criterion 3 holds.
- single-cohort support: k=1, concordant, significant; or k>=2, concordant, significant, criterion 3 fails.
- opposite sign: significant but not concordant. Counts as not replicated, reported separately.
- not replicated: every other testable target.
- untestable: k=0, unmapped, or no phenotype.
5. Criterion 3. For k>=2 each cohort is left out in turn and the target re-estimated from the rest. Concordance and BH q<0.05 (same family size) must hold in every leave-one-out estimate. At k=2 each cohort alone must be significant. A nominal variant (p<0.05, uncorrected) is a sensitivity column and sets no label. k=1 targets have no criterion 3 and cannot exceed single-cohort support.
6. Pooling as Amendment 14. Hartung-Knapp and fixed-effect p-values at k=2 are sensitivities and set no label.

**Amendment 14c (2026-11-02): reporting additions, committed before any target estimate. Labels of Amendment 14b are unchanged.**
1. Scale. Nelore uses a continuous contrast (rfi_z), Charolais a high vs low RFI class contrast. Partial r from the two designs is not on one scale. Cohort-specific estimates are primary; the pooled r is labelled approximate. Labels rest on direction and BH significance only.
2. BH sensitivity. q-values are also computed within testable targets only, and reported beside the pre-registered q. Labels use the pre-registered q.
3. Cross-site. Faeces-site targets carry a cross_site flag and are not described as replications of the faecal association.
4. p-value check. ANCOM-BC2 p-values are reported beside the t-based p. A tenfold disagreement is flagged.
5. Large-effect flag. A not-replicated target whose 95% CI includes both 0 and |r|=0.3 in the published direction is flagged, so absence of replication is not read as absence of effect.
6. Assay. Nelore is DNA shotgun and Charolais is mRNA. Heterogeneity is not attributed to breed or diet alone.
7. Few-feature ranks. If the phylum or family ANCOM-BC2 logs show convergence problems or implausible estimates, those targets are reported as exploratory and a CLR-based check is added by amendment before interpretation.

**Amendment 14d (2026-11-02), committed before any target was classified.**
1. Targets without a stated direction (T3 and canonical C1 to C6) follow the T3 rule of Amendment 14: criterion 1 is not applied. Concordance is replaced by agreement of sign: the pooled estimate and every leave-one-out estimate must share one sign. Labels carry "(direction not stated)". "Opposite sign" cannot occur for them.
2. Disclosure. The Nelore phylum fit log, printed to check that ANCOM-BC2 ran, showed T2 (W 0.24) and T3 (W -0.31), both null. No other target estimate had been viewed before this amendment.
3. Report columns. coverage is the minimum over cohorts of keys present divided by keys listed; partial_coverage flags values below 1. Hedges' g for Charolais uses the adjusted t with group sizes 14 and 16.

**Amendment 15 (2026-11-02): Level 1 reproducibility, added after the replication results were seen and committed before it was run.**
1. Purpose. The 64 Nelore-set targets (Section 3.2) were tested in Charolais only. To read that result, the same targets are re-tested in Nelore, where they were discovered. This is a reproducibility check of the published associations under this pipeline, not an independent test, and is reported as such. It is not specified in Sections 1 to 14 and is declared post hoc with respect to the replication results.
2. Targets and family. The same 64 targets, no additions. BH over the same family of 64, untestable targets entering with p = 1. A correction over testable targets only is a sensitivity. Faecal-site targets are tested on rumen profiles and labelled cross-site, as in Amendment 14b.
3. Models. ANCOM-BC2 on profiles_gtdb_full with the settings of Amendment 14b item 2. RFI_GC targets: diet + batch + RFI_z. RME_GC targets: diet + batch + RME_z, with RME_z the standardised methane_value. Each target is tested once, for its own phenotype.
4. Labels. reproduced: BH q < 0.05 and the published sign. opposite sign: q < 0.05 and the other sign. not reproduced: every other testable target. untestable: below detection, filtered, or no genome-based counterpart.
5. Reporting. Proportion of testable targets with the published sign, with an exact binomial 95% CI. Spearman correlation between the published coefficient and this estimate, descriptive only because the scales differ. No uncorrected p-values are reported as evidence (Section 12).
6. Caveat stated in advance. The targets were selected from these same animals, so sign agreement is expected to exceed chance even under no true effect. A high reproduction rate is not independent confirmation.
7. Level 3 (transfer) is not specified here. Any such analysis gets its own amendment before it is run.

**Amendment 16 (2026-11-02): the Amendment 7 misassignment comparison, operationalised and committed before it was run.**
1. Data. Nelore genus profiles for the same 52 samples: Kraken2 Standard (profiles/) and capped GTDB r207 (profiles_gtdb/). The capped database holds every genome, so a drop is a real test. The two-pass database is not used: it holds only genomes the screen found, so absent genera would fall to zero by construction (Amendment 12).
2. Metric. Per feature, the median across samples of the genus share of classified reads in each profile (the metric of Amendment 6). Standard: the row whose name equals the Table 7 name. GTDB: summed over the gtdb_keys of plan/target_keys.tsv. Reduction = 1 - GTDB median / Standard median; a feature absent in GTDB has reduction 1. Features with no Standard counts and the unmapped genera are listed and excluded.
3. Groups, from Amendment 6. Environmental: the 17 rumen RFI soil or environmental genera and the 5 marine faecal genera it names. Stable comparison set (Amendment 7 "Lachnospiraceae set"): the rumen RME targets. Other groups are reported, not tested.
4. Criterion. Amendment 7 left "stable" undefined; it is defined here. Misassignment is supported if the median reduction in the environmental group exceeds 50% and the median reduction in the stable set is below 25%. Medians carry bootstrap 95% CIs over features (2,000 resamples, seed 20261102). Otherwise the result is reported as not supporting, with the full distribution.
5. Secondary, descriptive. The two databases classify different fractions of reads (16.9% vs 53.0%), so shares of classified reads can move for reasons unrelated to misassignment. The difference between the two group medians is reported beside the primary result.
6. Limit. A drop supports misassignment as an explanation for the source study's environmental genera. It does not show that the source study's associations are false.

**Amendment 16 result (2026-11-02): the pre-specified criterion is NOT met.** Environmental group (22 named, 21 included): median reduction 94% (bootstrap 95% CI 90 to 96%); all 21 are reduced by at least 63%. Stable set (13 rumen RME targets, 12 included): median reduction 85% (CI 22 to 95%), above the 25% limit, so the criterion fails. The difference between the group medians is 9 points. Stable-set values range from an increase of 185% (Eubacterium) to a reduction of 97%, and three of 12 increased. The comparison therefore does not distinguish misassignment from database and taxonomy change: shares of classified reads fall when classification spreads over 12,423 genera instead of 2,725, and GTDB reorganises Lachnospiraceae genera, which plausibly explains the stable set's spread. The stable set also contains one marine genus (Winogradskyella, reduction 76%). Reported as not supported by the pre-specified criterion, and not refuted. Per-feature table: results/misassignment/standard_vs_gtdb.tsv. No further comparison is planned; any later analysis of this question is exploratory and needs its own amendment before it is run.

**Amendment 17 (2026-11-02, before any Charolais 16S read was processed):** Specification of the Charolais 16S layer, which the plan defines only as separate and unpooled. (1) Role: the same 30 animals as the Charolais mRNA layer, so it is an assay sensitivity check on that estimate. It is never pooled with the mRNA layer, with Nelore or with shotgun counts, receives no replication label and does not enter the Section 10 classification. (2) Reads: the 341F primer CCTAYGGGRBGCASCAG and the 806R primer GGACTACHVGGGTWTCTAAT, each preceded by a variable spacer, are removed with cutadapt (-e 0.12, -O 12, pairs lacking either primer discarded, minimum length 100). Only forward reads are analysed: after trimming, reads of about 230 and 225 bp must span an insert of about 428 bp, an expected overlap of about 25 bp, so merging would discard pairs by length. Merged pairs are not analysed. (3) DADA2 with the default error model, per-sample inference and consensus chimera removal; maxN 0, maxEE 2, truncQ 2, PhiX removed. Forward truncation length is the last position (capped at 220) at which the median Q pooled over the 30 samples is at least 30. It uses read quality only, and no phenotype file is loaded before the genus table exists. (4) Taxonomy: assignTaxonomy, minBoot 50, against the local SILVA 138.1 nr reference in /data/references/silva (mothur format, converted to a DADA2 training file without edits). (5) Genus names: brackets removed, a trailing " group" removed, a trailing space plus digits removed. Names ending in _ge, and "uncultured", "unidentified" and unassigned, are dropped, and only classified reads enter the table. A target key matches only by exact equality with these names. GTDB suffixed keys (for example Eubacterium_A) do not match, so coverage is partial for such targets and is reported as such. (6) Ranks: genus and family only. Family comes from the same genus lineage used for the other layers. Species (not resolved by about 230 bp of V3-V4) and phylum (SILVA and NCBI phylum names differ) are not tested. (7) Estimation is unchanged from Amendment 14b (ANCOM-BC2, diet + year + RFI_class, prv_cut 0.10, partial r, df 26), written to results/charolais16s. Reported per target: coverage, r, p, sign agreement with the mRNA estimate, and the rank correlation of r between the two layers. No threshold is added. Any change to these rules after the genus table exists needs a new amendment.

**Amendment 18 (2026-11-02, exploratory, before any leave-one-animal-out fit was run):** Influence check on the Charolais mRNA estimates. It is exploratory, is not part of the pre-registered classification, and creates or changes no label. (1) Design: each of the 30 animals is removed in turn and the Amendment 14b fit is repeated unchanged (same model, filters and target definitions; n 29, df 25) for the genus, family and phylum targets. Species targets are omitted because each species fit is slow. Nelore is not repeated because the question concerns the n 30 cohort. (2) Reported per target: the full-data r, the range of r over the 30 fits, the largest absolute change and the animal causing it, the number of fits whose sign differs from the full-data sign, and, for targets with p below 0.05 on all animals (exact t on W, as for k = 1), the share of fits keeping p below 0.05. (3) No threshold is added. Targets whose sign flips under any single deletion are listed in the supplement as influenced by single animals, and the paper states that this check was exploratory. (4) Any further use of these fits needs a new amendment.

**Amendment 17 result (2026-11-03):** The forward-read DADA2 run (truncation 220) kept 98.5% of the 2,434,300 input read pairs through primer removal and gave 8,628 ASVs; after the naming rule 187 genera remain, and a median of 66% of non-chimeric reads are classified to genus. Of 34 genus targets, 11 matched a 16S genus by exact name and 9 were estimable in 16S; 22 were estimable in the Charolais mRNA layer and 9 in both. Among those 9, the signs agreed for 4 (4.5 expected by chance), the rank correlation of r between layers was 0.25, and none had p below 0.05 in 16S. At family rank 1 of 2 targets matched (C2: 16S r about 0.17, mRNA r 0.35, same sign). The 16S layer neither supports nor contradicts the mRNA estimates: coverage is low and both layers have little power at n 30. It is reported descriptively and assigns no label. Per-target table: results/charolais16s/comparison_with_mrna.tsv.

**Amendment 18 result (2026-11-03, exploratory):** All 30 leave-one-animal-out fits completed for genus, family and phylum (26 estimable targets). No target had p below 0.05 in the full data. The median of the largest single-deletion change in r was 0.089 (maximum 0.207: N01, genus, animal 9597). Seven targets changed sign under at least one deletion; all seven have a full-data |r| below 0.06. Five targets have |r| of 0.2 or more (N01, N10, N28, T4, C2): none changes sign, four stay within about 0.1 of their full-data value, and N01 ranges from 0.05 to 0.38. No label was changed. Per-target table: results/loo/influence_charolais_mrna.tsv.

**Amendment 19 (2026-11-03, before any read or per-animal phenotype of a new cohort was downloaded):** Expansion to a multi-cohort study with methane as a co-primary outcome (decision with Dr. Goswami: option B). Only run-level metadata from ENA has been inspected (metadata/candidates/).
(1) Inclusion rule for a cohort: rumen sample; public raw reads; a public per-animal phenotype file located before analysis; design covariates documented in the paper; at least 25 animals; no animal shared with another included cohort. Overlap is checked by birth year, site and IDs and recorded in metadata/candidates/.
(2) Cohorts and roles. RFI: Nelore PRJNA987743 (52, shotgun, existing); Charolais PRJEB70895 (30, mRNA and 16S, existing); Alberta PRJNA393057 (Li et al. 2019 Microbiome 7:92; 706 runs, 16S, RFI on 572 per Table S1; born 2013 at Kinsella, so independent of the 2014-born PRJNA448333 steers). Methane: Wallace et al. 2019 PRJNA517480 (1,016 cows, 7 farms, phenotypes in Data S1); Difford et al. 2018 / Zhang et al. 2020 PRJEB28065 (750 cows, 6 herds, S4 Table and Dryad); Nelore RME (existing). Wallace RFI or feed conversion is a sensitivity analysis only, because intake was partly estimated with alkane markers. SRUC beef (PRJEB10338, PRJEB21624, PRJEB31266) enters only if a per-animal methane file and at least 250 metagenomes are located before analysis; ENA currently lists 291 metagenomes against 359 reported. Nelore 16S PRJNA638250 is the same 52 animals: a 16S against shotgun calibration, never an independent cohort. PRJNA448333 enters only if its phenotypes arrive.
(3) Processing, blind to phenotypes. Shotgun: unchanged (Kraken2 and Bracken, two-pass GTDB). 16S: the Amendment 17 pipeline per cohort and marker. Primers are identified from read starts and recorded before processing. Pairs are merged when the expected overlap after primer removal is at least 40 bp; otherwise forward reads only. SILVA 138.1, minBoot 50, and the Amendment 17 genus-name rule. Phenotype files are downloaded with the reads but joined only after every genus table of that cohort is written.
(4) Targets. RFI: the existing pre-registered sets, unchanged. Methane primary set, chosen because the literature reports each in more than one country: M1, log ratio of the Methanobrevibacter gottschalkii clade (M. gottschalkii, M. millerae, M. thaueri) to the M. ruminantium clade (M. ruminantium, M. olleyae), higher with higher methane; M2, Succinivibrionaceae, lower with higher methane; M3, total archaeal relative abundance, two-sided with no direction stated, because the literature is split. Methane secondary set, reported in a single region: Sharpea, Kandleria and Megasphaera, each lower with higher methane. A target the cohort cannot resolve (for example M1 without species-level archaea) is untestable there. The existing Nelore RME targets are tested in the new methane cohorts as a further stratum.
(5) Per-cohort model: ANCOM-BC2 as in Amendment 14b, with covariates taken from each paper's design before phenotypes are joined. Alberta: diet + breed + sex + collection date. Wallace: farm (which carries country, breed, diet and methane method) + parity + days in milk where available. Difford/Zhang: herd + parity + lactation stage where available. A covariate missing from the public file is dropped and the drop is recorded. Phenotype: RFI as a z-score; methane as each cohort's own primary published trait, with units recorded. Effects are converted to partial r as before.
(6) Pooling: REML random effects per target, separately for RFI and for methane. Assay (16S, shotgun, mRNA) enters a meta-regression as a sensitivity analysis only. BH correction within each set. Labels unchanged. Criterion 3 at k of 3 or more: every leave-one-cohort-out pooled estimate is concordant with q below 0.05. At k = 2 the existing rule applies. Wallace is also run leave-one-farm-out, because farm and methane method coincide.
(7) Pre-specified contrast: the share of methane primary targets labelled replicated is compared with the share of RFI targets labelled replicated, with exact 95% CIs. This is descriptive; no threshold is added.
(8) Level 3 transfer: a signature score per animal (signed mean CLR of the set's targets; nothing fitted), tested only in cohorts not yet analysed (Alberta for RFI; Wallace and Difford/Zhang for methane) with 10,000 permutations within diet, farm or herd cells. Nelore and Charolais receive a dry run with shuffled phenotypes only, to test the code.
(9) Exploratory, labelled as such: rerun the original published methods (relative abundance with LEfSe or Spearman, no covariates) in Nelore and Alberta to show how covariate omission produces associations. Release harmonised tables, the effect-size atlas, a power calculator and code with a Zenodo DOI. Power is recomputed once the final cohort set is known, before any fit.

**Amendment 20 (2026-11-03): provenance finding for the PRJNA448333 phenotypes; no change to any analysis rule.** A March 2026 file, /data/rumen448333/input/sample_metadata.csv, gives RFI, DMI, ADG and FCR for 35 of the 48 PRJNA448333 steers. All 35 RFI values equal, to four decimals, the RFI of the animal with the same ID number in Additional file 1 of Li et al. 2019 Microbiome 7:92 (the Alberta cohort, 709 cattle born in 2013 at Kinsella; file raw/phenotypes/Li2019_709_MOESM1.xlsx, md5 1f04d2e6a73b45d534bcfcec01d3b5aa). The PRJNA448333 steers were born in 2014 and sampled at Lacombe, so these phenotypes belong to different animals that share ID numbers. The breed counts (11, 9, 28 against 16 per breed) and the bulls and heifers (against steers only) in that file follow from the same mismatch. Consequences: (1) every earlier analysis of PRJNA448333 against RFI, DMI, ADG or FCR, including the March and August 2026 reanalyses and the CausalRFI pilot, is invalid and is not used; collection-date results that used no phenotype are unaffected; (2) PRJNA448333 phenotypes remain unavailable, and Amendment 19 item 2 stands; (3) the Alberta phenotype file was opened only to count exact RFI equalities by ID number; no Alberta phenotype value was displayed and nothing was joined to microbiome data, so Amendment 19 item 3 holds for the Alberta cohort.

**Amendment 21 (2026-11-03, before any Alberta read was processed): paired-end 16S rules.** Read starts in PRJNA393057 (three runs inspected, sequences only) show a 27F-type forward primer (GAGTTTGATCMTGGCTCAG, without its leading A) and a 519R-type reverse primer (CCGCGGCKGCTGGCAC), 2 x 300 bp, about 90 bp of expected overlap after primer removal, so pairs are merged under Amendment 19 item 3. Where the Amendment 17 rules are silent for paired reads: (1) cutadapt removes both primers (-e 0.12, -O 12, pairs lacking either primer discarded). (2) Truncation: R1 at the last position, capped at 280, where the pooled median Q over all samples is at least 30; R2 at the last position, capped at 260, where it is at least 25. If the expected overlap after truncation falls below 40 bp, R2 is lengthened one position at a time until it reaches 40. (3) maxEE 2 for each read, truncQ 2, maxN 0, PhiX removed; mergePairs with minOverlap 20 and maxMismatch 0; consensus chimera removal; SILVA 138.1 with minBoot 50 and the Amendment 17 genus-name rule. (4) Fallback: if the median sample keeps fewer than 50% of its filtered pairs after merging, the cohort is processed with forward reads only under Amendment 17 instead; the switch and its trigger value are reported. (5) The bacterial amplicon cannot measure archaea reliably: archaeal targets are untestable in this cohort unless an archaeal amplicon deposit is found before analysis. These rules apply to every later paired-end 16S cohort, with the primers recorded per cohort in the same way.

**Amendment 22 (2026-11-03, while Alberta DADA2 was running and before any Alberta phenotype was joined): sample exclusion rules for 16S cohorts.** (1) Wrong marker: a run whose primer-matched fraction after trimming is below 10% and whose most frequent read starts are a non-16S marker (for example fungal ITS or eukaryotic 18S primers) is excluded as a mis-deposited amplicon. In Alberta (PRJNA393057) this applies to SRR9056754 and SRR9056234, whose read starts carry ITS2 and eukaryotic 18S primer sequences and which kept 0.3% and under 10% of pairs. (2) Minimum depth: a sample with fewer than 1,000 non-chimeric reads after DADA2 is excluded from that cohort's genus table. (3) Both rules apply to every 16S cohort, use read data only, and the excluded runs are listed with the reason in results/16s/<project>/excluded_runs.tsv. Animals whose only run is excluded are untestable in that cohort. Primer-matched fractions from 10% to 50% (16 Alberta samples) are retained, subject to rule 2.

**Amendment 23 (2026-11-03, after the Alberta design cross-tabs and before any Alberta association was estimated): covariates that cannot be separated.** The Alberta cross-tabs (counts only; scripts/64_harmonize_alberta.py) show that the Amendment 19 item 5 covariates are confounded: all 46 bulls are on Diet 3, Diet 4 is heifers only and Diet 2 steers only, and the Diet 4 animals are exactly those sampled on 5 and 13 February 2014, so the model diet + breed + sex + collection date is not of full rank. Rule, for Alberta and any later cohort with the same problem: (1) covariates that are collinear with one another are replaced by a single factor, management group, formed from their observed combinations (Alberta: diet x sex x collection date); (2) a management group with fewer than 5 animals with the phenotype is excluded from that cohort's fit and listed; (3) the remaining covariates stay as separate terms (Alberta: breed), and the fitted design must be of full rank, checked before the fit; (4) the RFI effect is then estimated within management groups, so diet, sex and sampling-date differences cannot enter it. Alberta model: management group + breed + RFI_z.

**Amendment 24 (2026-11-03, before any Alberta association was viewed; corrects Amendment 20):** Li et al. 2019 Microbiome 7:92 states that its 709 cattle were born in 2013 at the Roy Berg Kinsella Research Ranch and were sampled by oro-gastric tube at 292.9 ± 0.6 days of age. Li et al. 2019 Microbiome 7:6 states that its 48 steers were selected from a Kinsella herd of 738 born in 2014 and sampled at slaughter at Lacombe, but ENA dates those samples to July to October 2014, which fits a 2013 birth better. The corresponding author has written that the lab has no 2013 cohort. Whether the 48 steers are a subset of the 709 is therefore unresolved. (1) Correction to Amendment 20: its conclusion that the two sets are different animals rested on the stated birth years and is withdrawn. Whether the March 2026 phenotype file joined the right animals is unresolved: all 41 PRJNA448333 ID numbers present in Table S1 fall in the matching breed block, but 22 of them are recorded there as heifers or bulls, against a steers-only description. The consequences of Amendment 20 stand: earlier PRJNA448333 phenotype analyses are not used, and PRJNA448333 phenotypes remain unavailable until the lab confirms the ID mapping. (2) Independence: because the Li-set targets were derived from PRJNA448333, the primary Alberta analysis excludes every animal whose ID equals a PRJNA448333 source_material_id followed by A (list in harmonized/alberta_overlap_448333.txt, built from ENA metadata). The full Alberta cohort is a sensitivity analysis, labelled alberta_all. (3) This rule replaces the independence statement for Alberta in Amendment 19 item 2. (4) Disclosure: Alberta fits on all 567 animals under Amendment 23 completed at 16:45 on 2026-11-03 before this amendment. Their output files were not opened. They are moved unread to results/alberta/sealed_20261103/ and are not used. Both modes are rerun from scratch under this amendment.

**Amendment 25 (2026-11-03, before any Alberta estimate was viewed): RFI pooling with Alberta.** (1) The RFI arm is pooled over Nelore, Charolais mRNA and Alberta, with the Amendment 14 and 19 rules unchanged; Alberta enters as its primary analysis (PRJNA448333 ID numbers excluded), and the same pooling with alberta_all is the sensitivity analysis. (2) The Fisher-z variance 1/(n − 3 − q) uses each cohort's own number of covariate columns q, which equals 1/(df − 1). For Nelore and Charolais (q = 2) this is identical to the value used so far; for Alberta (q = 7 in the primary analysis, 8 in the sensitivity analysis) it is the correct value, where a fixed q = 2 would understate the variance slightly. (3) Charolais 16S stays unpooled. Wallace RFI (sensitivity only) and PRJNA448333 (only if its phenotypes arrive) are added later under Amendment 19. (4) Results go to results/replication_rfi3/. The two-cohort classification in results/replication/ is kept unchanged as the pre-expansion result.

**Amendment 26 (2026-11-03): the PRJNA448333 steers are part of the Alberta cohort; no change to any analysis rule.** The corresponding author of both Li et al. 2019 papers confirmed by email (3 November 2026, 17:53) that the 48 PRJNA448333 animals are the same animals as in the PRJNA393057 cohort, selected from it for slaughter; PRJNA393057 is rumen fluid from live animals (amplicon sequencing) and PRJNA448333 is rumen digesta collected at slaughter. Consequences: (1) the Amendment 24 primary Alberta analysis, which excludes these animals, is the correct independent test of the Li-set targets, and its result (0 of 27 replicated; identical labels with and without them) stands; (2) PRJNA448333 cannot serve as an independent replication cohort; (3) whether the March 2026 phenotype file joined the right records depends on whether the SRA source_material_id values equal the Table S1 Animal IDs without the suffix A, which has been asked of the authors; until they answer, PRJNA448333 phenotypes stay unused and Amendment 20 item 1 is neither confirmed nor withdrawn; (4) any within-animal comparison of live rumen fluid and slaughter digesta would be a new, exploratory analysis needing its own amendment.

**Amendment 27 (2026-11-04): corrections to the wording of Amendments 24 and 26; no change to any analysis rule or result.** (1) Amendment 24 item (1) states that all 41 PRJNA448333 ID numbers present in Table S1 fall in the matching breed block. The breed assignment used for that check came from the March 2026 joined file, which was itself built by matching ID numbers to Table S1, so the agreement follows from the join and is not evidence that the join is correct. That sentence is withdrawn. The other finding in the same item stands: Table S1 records 22 of these 41 IDs as heifers or bulls, against a steers-only description of PRJNA448333. (2) Amendment 26 item (1) calls the primary Alberta analysis "the correct independent test of the Li-set targets". The corresponding author confirmed that the 48 animals belong to the PRJNA393057 cohort but has not confirmed which Table S1 IDs they are. The primary analysis excludes animals by ID-number equality (Amendment 24 item 2), which is unverified, and the 22 heifers or bulls among the matched IDs suggest that it may not identify the 48 steers. Some of the 48 may therefore remain in the primary fit, and some excluded animals may be unrelated. Item (1) is replaced by: the primary Alberta analysis applies the pre-registered exclusion rule, and its independence from the Li et al. discovery animals is not established until the ID mapping is confirmed. (3) The conclusion does not depend on this: the primary and alberta_all classifications are identical (Amendment 25 result), and at most 48 of the 529 animals in the primary fit could be discovery animals. (4) If the authors supply the mapping, the primary analysis is rerun with the confirmed exclusion under a new amendment; if they do not, the current rule stays and the uncertainty is reported.

**Amendment 28 (2026-11-04, before any Difford or Wallace association was estimated): processing of the Difford (PRJEB28065) and Wallace (PRJNA517480) amplicons.** Only run metadata, read starts, ID fields and herd by sequencing-batch counts have been viewed; no phenotype value has been displayed or joined to microbiome data. Difford. (1) Markers: each run is bacterial V1-V3 (27F AGAGTTTGATCCTGGCTCAG / 534R ATTACCGCGGCTGCTGG) or archaeal V4-V6 (S-D-Arch-0519-a-S-15 CAGCMGCCGCGGTAA / S-D-Arch-1041-a-A-18 GGCCATGCACCWCCTCTC), as published in Difford et al. 2018. The read-start census (scripts/70_marker_census.py) assigns 1,302 bacterial and 1,015 archaeal runs and agrees with the Bact or Arch tag of every run that carries one. (2) Animals: runs are linked to S4 Table cows through the ENA sample alias with the submission prefix (IC-# or NG-#) and the library tag (_lib#, _Bact, _Arch, _V#) removed. The suffixes _c and _J are part of the cow ID; 81 numbers occur with and without a suffix and are different cows. This links 1,676 runs, giving bacterial data for 750 of 750 cows and archaeal data for 735. The remaining 641 runs (cows not in S4, the a and b libraries, and the Standard_A and Standard_B samples) are not used. Map: harmonized/difford_runs.tsv (scripts/71_difford_map.py). (3) Processing: cutadapt with the marker's forward primer required on R1 and reverse primer on R2 (--discard-untrimmed); DADA2 paired-end under the Amendment 21 rules, with error models learned separately for each flowcell (24 flowcells; MiSeq and HiSeq runs are never pooled for error learning). Sequence tables from several runs of the same cow and marker are summed before chimera removal. Amendment 22 exclusions apply. Taxonomy and genus naming as for Alberta. (4) Archaeal estimand: the archaeal amplicon measures abundance within the archaea, not within the whole community. Difford archaeal targets are estimated from that table and reported separately; they are not pooled with whole-community estimates. Bacterial targets use the bacterial table. (5) Model: herd + parity (S4 Lactatation, factor) + days in milk (linear) + sequencing batch (S4 Sequencing_Batch, factor) + methane_z, where methane_z is methane_grams_per_day as a z-score. Sequencing batch is added because the platform and flowcell differ between batches. Sequencing_Instrument is dropped if it is determined by batch. The design must be of full rank, checked before the fit; if it is not, herd and batch are combined into a management group under Amendment 23. Wallace. (6) Markers are taken from the library_name field (Prokaryotes, Bacteria, Archaea, Protozoa, Fungi; rounds SR1 and SR2). Each label has one dominant read start in the census, with median lengths of 252, 256, 88, 226 and 190 bp respectively. (7) The primary table for all bacterial and archaeal targets is Prokaryotes (ProkA, V4, MiSeq), the paper's main prokaryote marker, which measures abundance relative to the whole prokaryote community as the shotgun and universal 16S cohorts do. Sensitivity analyses: the Bacteria marker for bacterial targets, and the Archaea marker (HiSeq, about 88 bp) for archaeal targets, flagged as short-read. Fungi and Protozoa are not processed, because no pre-registered target uses them. (8) Processing: the deposited reads are already merged, have no primers and carry a flat quality score, so quality-based truncation and expected-error filtering do not apply and denoising rests on abundance alone; this is reported as a limitation. DADA2 single-end with maxN = 0, a length window of the marker's census median plus or minus 10 bp, error models learned per marker and sequencing round, and denoising per run. SR1 and SR2 tables are summed per cow before chimera removal. Amendment 22 exclusions apply. Taxonomy and genus naming as for Alberta. (9) Model per Amendment 19 item 5 (farm + parity + days in milk where Data S1 provides them). Methane is z-scored within farm, because the measurement method differs by country (breath sampling in the UK, GreenFeed in Italy and Sweden, respiration chambers in Finland).

**Amendment 29 (2026-11-04, before any Difford association was estimated): read subsampling for Difford and an explicit archaeal filter.** (1) A test on 8 runs per marker showed that full-depth DADA2 (about 600,000 read pairs per run) would take several days. Each trimmed Difford run is therefore subsampled at random to 50,000 read pairs (all pairs if fewer), with mates kept together and the seed fixed by run accession (scripts/75_subsample_pairs.py), before filtering and denoising. Cows with several runs keep the sum of their subsampled runs; differences in depth are handled by the model as before. (2) In the archaeal table, ASVs that SILVA does not assign to the kingdom Archaea are removed before genus aggregation, which implements Amendment 28 item 4; the test found an off-target share of 0.4%. (3) The test outputs were used only to check run time, truncation, merge rate and off-target share; no association was estimated and no phenotype was loaded.

**Amendment 30 (2026-11-04, before any Difford association was estimated): forward-read sensitivity table for Difford bacteria.** The 8-run test gave a bacterial median merge rate of 0.541, close to the Amendment 21 fallback threshold of 0.5. With R1 truncated at 250 bp the expected overlap is 39 bp, so pairs from taxa with longer V1-V3 amplicons are more likely to fail to merge, which can bias the merged table. (1) The Amendment 21 rule still decides the primary Difford bacterial table. (2) A forward-read table (R1 only, truncation by the Amendment 21 item 4 rule) is also always produced for Difford bacteria, and every Difford bacterial target is estimated from it as a sensitivity analysis; a target whose label differs between the two tables is reported as such. (3) The archaeal table (test merge rate 0.98) is unaffected. (4) The processing script's minimum-genus check is set to at least one genus for the archaeal table, which holds only a few methanogen genera. Qualities are not binned (22 to 23 distinct quality symbols on HiSeq and MiSeq), so error models are learned as usual.

**Amendment 31 (2026-11-05, before any Difford association was estimated): computational changes after a memory failure.** (1) The full Difford run started on 4 November exhausted the workstation's memory about six minutes after both DADA2 jobs began (system journal: memory pressure from 14:07, allocation failures from 14:12) and froze it; nothing beyond trimming and subsampling was produced. The trimmed and subsampled files are complete (1,788 bacterial and 1,564 archaeal files) and are reused. (2) The median quality profile that sets truncation (Amendment 21) is estimated from 1,000 randomly sampled reads per run instead of 5,000, still over all runs, so that the profile is not held in memory for about 4.5 million reads at once. (3) Within each flowcell, runs are denoised and merged one at a time with the flowcell's error models; DADA2 treats samples independently (no pooling), so results are unchanged and only memory use differs. (4) Each marker runs as a separate job with a 50 GB memory cap and lowered priority.

**Amendment 32 (2026-11-05, before any methane association was estimated in Difford or Wallace): independence of methane targets, M1 measurement, and record corrections.** Sources checked for the methane targets: Shi et al. 2014 and Kittelmann et al. 2014 (New Zealand sheep), Danielsson et al. 2017 (Swedish dairy cows, Lovsta research herd, SLU), Wallace et al. 2015 (UK beef), Kamke et al. 2016 (New Zealand sheep), Wallace et al. 2019, Difford et al. 2018 (text and S1 Table) and Zhang et al. 2020. (1) Independence rule: a target is not counted as replication in a cohort whose own published analysis reported an association between that target and methane, or contributed to choosing the target. Such a test is labelled re-analysis, reported, and enters only a sensitivity pooling. Applied: M2 (Succinivibrionaceae) in Wallace is re-analysis, because Wallace et al. 2019 reported Succinivibrionaceae as linked to methane in this cohort and the evidence summary behind Amendment 19 cited it. M3 in Difford is untestable (Amendment 19 item 4, Amendment 28 item 4) and was in any case examined by Zhang et al. 2020. Difford et al. 2018 name Sporobacter, Sphaerochaeta and Bacteroidales as their methane-associated taxa; their S1 Table lists estimates for Methanobrevibacter, Succinivibrionaceae genera and Sharpea, which did not contribute to target choice, so Difford remains independent for its testable targets. The S1 Table was viewed before any Difford fit. The same rule is applied to the Nelore RME publications before any Nelore methane test of the new targets. (2) Possible overlap: Danielsson et al. 2017 studied cows at Lovsta; Wallace et al. 2019 does not name its Swedish farm (SE1, 100 Nordic Red). Unless records show the animals differ, M1 and M2 in Wallace are also estimated without SE1 as a sensitivity analysis. (3) Pooling: a target's replication label (Amendment 19 item 6) uses only its independent cohorts; a target with fewer than three is reported as independent evidence in the cohorts it has and cannot be labelled replicated. (4) M1 measurement: RIM-DB (Seedorf et al. 2014) was not downloadable, so Methanobrevibacter ASVs are assigned by identity to NCBI RefSeq 16S type-strain sequences of the M. gottschalkii clade (M. gottschalkii, M. millerae, M. thaueri) and the M. ruminantium clade (M. ruminantium, M. olleyae). An ASV is assigned to a clade only if its best match to that clade has at least one fewer mismatch than its best match to the other clade; otherwise it is unassigned. Before any fit, an in silico check on the reference sequences confirms that each cohort's amplified region separates the two clades. M1 is untestable in a cohort if the region does not separate them or if fewer than 70% of the cohort's Methanobrevibacter reads are assigned. Per animal, M1 = log(gottschalkii-clade reads + 0.5) - log(ruminantium-clade reads + 0.5), analysed by linear regression with the cohort's covariates and converted to partial r; animals with fewer than 100 assigned Methanobrevibacter reads are excluded from M1. (5) Corrections: Amendment 31 item 3 should read that results are unchanged apart from DADA2's usual run-to-run variation from random read sampling in error learning. The truncation profile is now computed from per-position quality histograms, which gives medians identical to the previous method (checked on 100 runs, 0 positions differ) without holding all sampled reads in memory; filtering uses 8 processes.

**Amendment 33 (2026-11-05, before any Wallace association was estimated): Wallace read qualities, Wallace archaeal filter, and the Difford M1 gate.** (1) Correction to Amendment 28 item 8: the Wallace reads do not carry a flat quality score. Thirty runs per marker (2,000 reads each) show Phred scores from 3 to 80, with 67% (Bacteria), 71% (Prokaryotes) and 95% (Archaea) of bases above Q41 and under 0.6% below Q20, consistent with quality values recomputed during read merging. The earlier statement rested on too few reads and is withdrawn. (2) Wallace processing therefore uses DADA2's standard error model, which estimates the empirical error rate for each reported quality value from the data, with error models learned per marker and sequencing round as before, and the expected-error filter used for all other cohorts (maxEE = 2, truncQ = 2) together with the length window of Amendment 28 item 8. Reads removed by the filter are reported. (3) In the Wallace Archaea table, ASVs that SILVA does not assign to the kingdom Archaea are removed before genus aggregation, as for Difford (Amendment 29 item 2). (4) Difford M1 gate (Amendment 32 item 4): 240 Methanobrevibacter ASVs (64.6% of archaeal reads); 100% of Methanobrevibacter reads are assigned to a clade, and 99.7% are at least 10 bases closer to one clade's type strains than to the other's. M1 is therefore testable in Difford. The gate for Wallace is run on the Prokaryotes table after processing.

**Amendment 34 (2026-11-05, before any Wallace phenotype was joined to microbiome data): Wallace phenotypes, and a disclosure.** (1) Source: Wallace et al. 2019 Data S1 (aav8391_Data_S1.xlsx, from PMC6609165; raw/phenotypes/Wallace2019_Data_S1.xlsx, md5 1d94d40e85e6b02b5343aac241caa5b6), sheet "Phenotype data", 1,016 cows. Sequenced cows are linked by farm code and Cow ID (sample alias NR_FI1_S981 = farm FI1, Cow ID 981); all 1,012 sequenced cows match on both, and Cow IDs are unique. (2) Methane, primary: CH4 in g/d (column "Ruminal CH4 gas production, g/d"), the trait recorded on every farm and the unit used for Difford, z-scored within farm because the measurement method differs by country (column "Measurement method"). Sensitivity: CH4 in g/kg DMI, labelled as depending on intake estimated with alkane markers in the UK and Italy. (3) Covariates: farm (factor; it carries country, breed, diet and methane method), parity from "Lactation number" coded 1, 2, or 3 or more, and days in milk (linear). Cows missing the trait or a covariate are excluded from that fit and counted. (4) RFI sensitivity (Amendment 19 item 2): "RFI NRC", defined in the Data key as dry matter intake minus the NRC (2001) predicted intake, z-scored within farm. It is not a regression-based RFI and rests on alkane-estimated intake in the UK and Italy; it is reported as sensitivity only. (5) Disclosure: a structure check on 5 November matched numeric cells against numeric cow IDs and therefore printed three raw values from each of several Data S1 columns (ear tag, breed, days in milk, lactation number, live weight, diet composition, digestibility, milk urea, CO2 intensity, plasma creatinine). No methane value (columns 68 to 71) and no RFI value (column 52) was displayed, nothing was joined to microbiome data, and the displayed values cannot show any association. Later checks print names and counts only.

**Amendment 35 (2026-11-05): correction of family assignment in 16S cohorts.** (1) Error: family-level targets in the 16S cohorts (Alberta, Charolais 16S) were aggregated with the GTDB genus-to-family table built for the shotgun cohorts (results/replication/genus_lineage.tsv). 102 of Alberta's 361 SILVA genera, holding 43% of reads, are absent from that table and were pooled as unassigned_family. Of the two family-level targets, C2 (Succinivibrionaceae) therefore covered 4 genera and 0.86% of Alberta reads instead of 6 genera and 5.46%; Succinivibrionaceae_UCG-001 and UCG-002 were missing. T4 (Methanomassiliicoccaceae) has no Alberta reads under either mapping. Genus-level targets, and the shotgun cohorts, are unaffected. (2) Correction: in 16S cohorts a genus's family is taken from that cohort's own SILVA assignment (scripts/84_silva_lineage.R); a genus whose ASVs fall in more than one SILVA family takes the family holding most of its reads. (3) The Alberta family-level fits (primary and alberta_all) and the RFI pooling (Amendment 25) are rerun. The earlier outputs are kept unchanged in results/alberta/superseded_gtdb_family/ and results/replication_rfi3/superseded_gtdb_family/ and are reported as superseded. The Charolais 16S family fit is rerun the same way. (4) The methane cohorts use the corrected rule from the start. (5) This correction is made after the Amendment 25 results were viewed. It arose from a mapping error found while preparing the methane analysis, not from those results, and both versions are reported.

**Amendment 35 result (2026-11-05):** with SILVA families, Alberta C2 (Succinivibrionaceae) covers 6 genera and 5.46% of reads; Alberta r = -0.037 (primary; alberta_all -0.027), previously 0.054 (0.027). Pooled C2 r = 0.184 (95% CI -0.104 to 0.444, q = 0.54), previously 0.205; label unchanged (not replicated). No other target changed in either mode. The RFI arm still has 0 of 27 testable targets replicated. Superseded outputs remain in results/alberta/superseded_gtdb_family/ and results/replication_rfi3/superseded_gtdb_family/.

**Amendments 28 to 33, processing results (2026-11-05):** Difford bacteria: 894 runs, 750 cows; truncation R1 251, R2 260 (expected overlap 40 bp); median merge rate 0.424, below the Amendment 21 threshold, so the forward-read table (truncation 220 bp) is the primary and only bacterial table, and the Amendment 30 merged-versus-forward comparison does not arise; 55,420 ASVs, 357 genera, median 77% of reads classified to genus; 1 cow excluded under Amendment 22. Difford archaea: 735 cows, truncation 277/260, merge rate 0.989, 565 ASVs, 7 genera, 7 cows excluded; non-archaeal reads 0.2%. Wallace Prokaryotes: 2,022 runs, 1,012 cows, 12,392 ASVs, 451 genera, 79% classified, 0 excluded. Wallace Archaea: 1,012 cows, 726 ASVs, 0.6% non-archaeal reads. Wallace Bacteria: 1,877 of 1,920 runs passed filtering; processing in progress. M1 gate passed in both Difford (Amendment 33) and Wallace Prokaryotes (45 Methanobrevibacter ASVs, 100% assigned, 96.6% with a clade gap of at least 10 bases). Families for all 16S cohorts come from each cohort's SILVA assignment (Amendment 35).

**Amendment 36 (2026-11-05, before any methane association was estimated): methane target rows and estimation details.** (1) The Amendment 19 methane targets are added to plan/target_keys.tsv as set Methane (M1 clade log-ratio; M2 Succinivibrionaceae, family; M3 total archaea) and set MethaneSecondary (Sharpea, Kandleria, Megasphaera, genus), each with its published direction; BH correction is applied within each set, as for the RFI sets. (2) In 16S cohorts, targets are matched by exact name to SILVA genera, and families are formed from each cohort's SILVA lineage (Amendment 35). (3) M3 is estimated in the Wallace Prokaryotes table as one feature formed by summing all genera that SILVA assigns to the kingdom Archaea, fitted by ANCOM-BC2 alongside the other features. (4) M1 is estimated by linear regression of log((gottschalkii-clade reads + 0.5)/(ruminantium-clade reads + 0.5)) on the cohort covariates and the methane z-score (Amendment 32 item 4), from the Difford archaeal table and the Wallace Prokaryotes table; cows with fewer than 100 clade-assigned reads are excluded. (5) Covariates: Difford, herd + parity (1, 2, 3 or more) + days in milk + sequencing batch, with Sequencing_Instrument dropped if it is determined by batch and the design checked for full rank (Amendment 28 item 5); Wallace, farm + parity + days in milk (Amendment 34). Methane: Difford, CH4 g/d as a z-score; Wallace, CH4 g/d z-scored within farm. (6) Dry run: before any real fit, every cohort script is run with methane permuted at random within herd or farm (fixed seed), writing only to results/methane_dryrun/; this tests the code and is reported as such. (7) The Nelore RME targets (set Nelore, phenotype RME_GC) are tested in the new cohorts as a further stratum, matched by name as in (2).

**Amendment 36 dry-run result (2026-11-05 to 06):** scripts/81_estimate_methane.R ran end to end in shuffle mode on difford_arch, difford_bact and wallace_prokaryotes (designs of full rank; Difford 728 and 749 cows, Wallace 1,009; M1 from 728 and 853 cows with at least 100 clade-assigned reads). Thirty within-farm or within-herd permutations per table showed that the ANCOM-BC2 test statistic W is calibrated for prevalent targets (null SD of W 0.74 to 1.07 for M2, Pseudobutyrivibrio, Lachnospira; 0.67 to 0.87 for M1 and M3) but inflated for sparse targets (null SD 1.4 to 2.2 for Coprococcus, Eubacterium and Blautia at 17 to 59% prevalence; 4.66 for Sharpea in Wallace at 12% prevalence, where 67% of null permutations gave |W| > 1.96). The permutation itself is sound: extreme values fall on different targets under different seeds.

**Amendment 37 (2026-11-06, before any real methane fit): empirical calibration of ANCOM-BC2 statistics.** (1) For every cohort table and target, the phenotype is permuted 200 times within farm, herd or management group (seeds 1001 to 1200), the model is refitted, and the null standard deviation of W is recorded. (2) The calibrated statistic is W_cal = W / max(1, SD_null): a target whose null SD exceeds 1 is deflated, and a target whose null SD is below 1 is left unchanged, so calibration can only reduce significance. (3) W_cal replaces W in the conversion to partial r, in pooling (Amendment 14 and 25 rules), and in all labels; the Fisher-z variance is unchanged. A permutation p-value, the share of null |W| at or above the observed |W|, is reported beside the parametric one. (4) The rule applies to every cohort, including the RFI arm; the Nelore, Charolais and Alberta fits receive shuffle modes (permutation within diet or management group), the RFI arm is re-pooled with calibrated statistics, and the earlier classification is kept and reported as the uncalibrated version. (5) Real methane fits run only after the 200-permutation nulls exist for that table. (6) Wallace Bacteria (1,012 cows, 40,349 ASVs, 539 genera, 76% classified) is the sensitivity table for bacterial targets; the Wallace Archaea marker (88 bp) is not used for any target because M1 needs clade-level assignment that the marker's unknown primers do not permit, and M3 needs a whole-community table.

**Amendment 37 result, methane arm (2026-11-06):** 200-permutation nulls for all four tables; real fits and pooling run once, after the nulls. Primary pooling over the independent cohorts (Difford and Wallace; Wallace M2 as re-analysis): M1 clade log-ratio r = 0.030 (95% CI -0.020 to 0.079; Difford 0.032, Wallace 0.028), q = 0.47; M2 Succinivibrionaceae (Difford only) r = 0.006, q = 0.88; M3 total archaea (Wallace only) r = 0.032, q = 0.47; Sharpea r = -0.034, q = 0.55; Kandleria absent and Megasphaera below prevalence in both cohorts; all Nelore RME targets q = 1. No methane target is replicated or reaches single-cohort support. Calibration factors ranged from 1.0 (M1, M2, M3) to 5.3 (Sharpea in Wallace, raw W -9.38, calibrated -1.78, permutation p 0.07). Wallace M2 re-analysis: calibrated W -3.94 (lower with higher methane, as Wallace et al. 2019 reported); the independent Difford estimate is null. Lachnospira (N42) in Wallace: calibrated W -4.50, permutation p < 0.005, direction opposite to the Nelore report; Difford null. Outputs in results/methane/ and results/methane_pooled/.

**Methane sensitivity results (2026-11-06):** Wallace M2 (re-analysis) is stable across all Wallace subsets and traits (raw W -4.12 full, -4.17 without SE1, -4.21 for CH4 per kg DMI, -3.55 on the Bacteria marker) and null in Difford (W 0.16). Lachnospira likewise (-7.30, -5.90, -6.89, -5.98; Difford 0.04 after calibration). M1 is null for CH4 g/d in both cohorts (Wallace 0.83, no SE1 0.58, Difford -0.65) but W = 3.91 for CH4 per kg DMI in Wallace, a pre-registered sensitivity trait available only in Wallace; recorded as exploratory. M3 on the Bacteria marker is not interpretable (the bacterial primer under-amplifies archaea) and is not used. Pooling with Wallace M2 included: r = -0.061 (95% CI -0.186 to 0.066), q = 0.35, not replicated.

**Amendment 37 result, RFI arm (2026-11-08).** Item 4 done. 200 within-design permutations per table (Nelore within diet; Charolais mRNA within diet x year; Alberta within management group), seeds 1001 to 1200, 12 tables, 2,400 fits, 0 failures (scripts/88_rfi_null.sh, 2026-11-06 6:00 pm to 2026-11-07 8:13 pm; results/rfi_null/). Calibrated pooling in scripts/89_pool_rfi_calibrated.R, outputs in results/replication_rfi3_calibrated/; the uncalibrated outputs in results/replication_rfi3/ are kept and are now the superseded version, the calibrated classification is the primary one for the paper.
Null SD of W by table (median over targets): nelore_species 0.86, nelore_genus 1.05, nelore_family 1.16, nelore_phylum 1.01, charolais_mrna_species 0.90, charolais_mrna_genus 0.81, charolais_mrna_family 0.99, charolais_mrna_phylum 0.75, alberta_genus 0.92, alberta_family 1.12; maximum 1.66 (Fibrobacter, Alberta). ANCOM-BC2 is close to nominal on these denser tables, unlike the sparse methane targets (Amendment 37 result, methane arm). 17 of 50 cohort-level W values were shrunk, by at most 40 percent.
Result: 0 of 76 labels change between uncalibrated and calibrated pooling; 0 of 27 testable targets replicate; primary and sensitivity (Alberta all 567) agree on every label; 10 of 27 not-replicated targets still have a CI that includes the published r = 0.3, unchanged. Largest movements: Methanomassiliicoccaceae (T4) pooled r -0.279 to -0.256, CI -0.457 to -0.031, q 0.09 to 0.16, driven by Charolais mRNA (p_perm 0.015), Nelore p_perm 0.19; Succinivibrionaceae (C2) r 0.184 to 0.157, CI -0.105 to 0.399, q 0.65; Anaeromyxobacter (N01) r 0.257 to 0.195. Largest single-cohort permutation signals: Ruminococcus in Nelore (p_perm 0.015) and Succinivibrionaceae in Nelore (p_perm 0.030), both absent in the other cohorts. T4 is the closest thing to a signal in the RFI arm and is reported as such, not as a replication.

**Amendment 38 (2026-11-08, committed before any of it was run): positive controls for the three 16S cohorts, and a de novo discovery scan.**
1. Gap. Section 7 requires a positive control per cohort before its result is read as informative. Alberta, Difford and Wallace have none on record; until they pass one, their RFI and methane nulls are formally uninformative. This amendment supplies them.
2. Controls, one per cohort table, on the same animals, genus feature space (10 percent prevalence) and model family as the real fit (scripts 65 and 81), with the blocking factor replaced by the control contrast and the phenotype term retained: Alberta, diet (4 levels), diet + breed + RFI_z; Difford bacterial and archaeal tables, herd (6 levels), herd + parity + dim + CH4_z, labelled herd-or-batch because herd is confounded with sequencing batch and instrument; Wallace prokaryotic table, farm (7 levels), farm + parity + dim + CH4_z, labelled farm-or-breed because each farm has one breed and one methane method. ANCOM-BC2 with the real fits' settings (group NULL, struc_zero FALSE, prv_cut 0.10). Pass: at least one genus with BH q < 0.05 for any level of the control term. PERMANOVA (Aitchison distance, marginal, 1,999 permutations) and betadisper on the control term are reported alongside, as for Nelore and Charolais. A cohort that fails keeps its results but they are reported as uninformative (Section 7). Script 90_positive_controls_16s.R; outputs results/positive_controls/16s/. No phenotype value is printed.
3. De novo scan, exploratory, never merged with the replication labels (Section 8). For each real fit that already wrote a full ANCOM-BC2 table (Nelore genus, Charolais mRNA genus, Alberta genus primary, Difford bacterial, Wallace prokaryotic; the methane tables for CH4_z, the others for RFI), the phenotype coefficient is read for every genus (target aggregates TGT_* excluded), BH is applied across all genera of that table, and the number of genera at q < 0.05 and at nominal p < 0.05 is reported. Cross-cohort overlap is reported only between tables sharing a taxonomy namespace (GTDB: Nelore and Charolais; SILVA: Alberta, Difford, Wallace), as the count of genera nominally significant with the same sign in both tables against the hypergeometric expectation, and sign concordance over all shared genera (Spearman of W). Empirical calibration: 20 within-design permutations per table with the full ANCOM-BC2 table kept (results/scan_null/), giving the false-positive rate at nominal p < 0.05 and the ratio of median |W| to 0.674 per table. Twenty is enough for a table-level rate, not for per-feature SDs, and is labelled so. Script 91_denovo_scan.R; the permutations reuse 21, 65 and 81 with KEEP_CSV=1.
4. Reading rule, fixed now. If a cohort has within-cohort signal (genera at q < 0.05 after calibration) and little or no cross-cohort overlap beyond expectation, the paper says so: associations exist within herds and do not transfer. If no cohort has within-cohort signal, the paper says the phenotypes are not resolvable at taxon level at these sample sizes, and the replication nulls are read in that light. Neither reading changes any replication label.

**Amendment 38 item 2 result (2026-11-08).** All four 16S positive controls pass (results/positive_controls/16s/, logs/positive_controls/). Alberta, diet: 46 of 97 genera at BH q < 0.05 (min q 1.2e-14), PERMANOVA R2 0.15, p 5e-4. Difford bacterial, herd-or-batch: 77 of 104 (min q 6.2e-20), R2 0.15, p 5e-4. Difford archaeal, herd-or-batch: 3 of 3 (min q 8.4e-29), R2 0.14, p 5e-4. Wallace prokaryotic, farm-or-breed: 48 of 104 (min q 9.1e-61), R2 0.215, p 5e-4. Group dispersion differs in all four (betadisper p 5e-4), reported alongside. Under Section 7 the Alberta RFI and the Difford and Wallace methane results are informative. The 16S feature space after the 10 percent prevalence filter is about 100 genera per table (3 for the archaeal table), the same space the real fits used.

**Amendment 38 item 3 result, first pass (2026-11-09).** Nulls: 20 full-table permutations per RFI genus table (seeds 2001 to 2020, results/scan_null/), 200 per methane table (results/methane_dryrun/). Statistic: W = lfc/se throughout, as in the target work; ANCOM-BC2 2.4.0 p-values are not a normal transform of W (checked: W -14.2 with p 2e-6, and p not monotone in |W|), so they are used only for the nominal counts and the null false-positive rate. Deviation from item 3 recorded: the table-level inflation factor is replaced by the pooled empirical null of W (all genera, all permutations), and by a per-genus null where 200 permutations exist, because the null is heavy-tailed, not merely wide.
ANCOM-BC2 under the null: false-positive rate at nominal p < 0.05 of 0.089 (Nelore), 0.058 (Charolais mRNA), 0.225 (Alberta), 0.105 (Difford bacterial), 0.258 (Wallace prokaryotic); null W SD 1.31, 1.40, 1.96, 1.31, 2.37; null |W| 99th percentile 3.6, 4.6, 6.8, 4.6, 8.5 (2.6 if normal); largest number of genera at BH q < 0.05 in a single permutation 678, 1, 24, 21, 45.
RFI, real data against the pooled empirical null: 0 genera at BH q < 0.05 in Nelore (2,869 genera, top VMEW01 W -14.2, q_emp 0.75), Charolais mRNA (2,658, top Alkaliflexus W -27.7, q_emp 0.35) and Alberta (91, top Ruminobacter W 8.7, q_emp 0.41). Nelore x Charolais overlap of empirical-null hits: 10 observed vs 4.4 expected (p 0.01), 5 same-sign, Spearman of W over 2,654 shared genera 0.026; the same-sign genera (Sulfurifustis, Rudanella, Fen-1039, JAGLBA01, Erythrobacter) are environmental taxa, read as misassignment rather than biology.
Methane: Wallace 28 genera at per-genus permutation q < 0.05 (6 against the pooled null; top Dialister lfc -0.61 per SD CH4, W -23.3, q_perm 0.022; FD2005, Sphaerochaeta, Elusimicrobium, NED5E9 lower and Lactobacillus higher with methane). Difford 0 by either null. Across the 80 shared genera the two cohorts' W are negatively correlated (Spearman -0.30, p 0.007). Cross-trait pairs (Alberta RFI vs the methane tables) show no overlap.
Reading (item 4): RFI takes the second reading, no within-cohort genus-level signal in any of three cohorts under a calibrated test. Methane takes the first, within-cohort signal in Wallace that does not transfer to Difford. Both exploratory; no replication label changes. Pending before the RFI statement is final: 200 permutations per RFI genus table for a per-genus null (seeds 2021 to 2200), because the pooled null is conservative (Wallace: 6 pooled vs 28 per-genus) and "no signal" must not rest on a conservative null.

**Amendment 39 (2026-11-09): the Amendment 24 overlap exclusion was based on a spurious ID match; Alberta primary becomes the all-animal analysis.**
1. Evidence. ENA sample metadata for PRJNA448333 (raw/metadata/PRJNA448333_ena_runs.tsv): the 48 steers were sampled at Lacombe on seven dates, 2014-07-18 to 2014-10-03, and the first digit of each source_material_id (101 to 712) corresponds one to one with the slaughter date (1 = 18 July, 7 = 3 October), with within-batch numbers 01 to 12. The IDs are slaughter-batch sample codes, not animal tags. Table S1 of Microbiome 7:92 uses tag numbers with an A suffix (for example 906A). The number match used in Amendment 24 (101 to 101A) therefore linked sample codes to unrelated animals, which is why it produced heifers and bulls.
2. Birth year. Slaughter at finishing weight in July to October 2014 means the 48 were born in 2013, not 2014 as the 7:6 Methods state; this agrees with Dr. Guan's email (2026-11-06) that the 48 are a subset of the 709-animal 2013 cohort. The 48 are therefore present in PRJNA393057 but unidentifiable from public records. Difference in sample type also noted: the 48 are rumen digesta at slaughter, the 709 are rumen fluid by oro-gastric tube at about 293 days.
3. Change. The all-animal Alberta analysis (tag _all, 567 animals, previously the sensitivity) becomes the primary for the Li-set targets in Alberta; the 35-exclusion analysis (529 animals) is kept as superseded. The overlap with the Li discovery animals is reported as a bounded limitation: at most 48 of 567 Alberta animals (8.5 percent) are discovery animals for the Li set; for the Canonical and Nelore sets there is no overlap issue. Under both 66 and 89 the two versions agreed on every label, so no classification changes. A mapping list from the Guan lab, if it comes, replaces the bound with an exact exclusion under a further amendment.
4. Disclosure. While checking the Table S1 ID format, breed, sex and diet of two Alberta animals were displayed (906A and 904A: ANG, Heifer, Diet_4). No RFI value was displayed.

**Power and equivalence result (2026-11-09; scripts/93_power_equivalence.R, results/power/).** From the calibrated pooled CIs (Alberta all-animal primary, Amendment 39). Methane: 11 testable targets, effective n 732 to 1,729, minimum detectable r at 80 percent power 0.067 to 0.103; all 11 exclude effects of r >= 0.15 in the published direction. RFI: 27 testable targets; 17 exclude r >= 0.30 in the published direction, 5 of those exclude r >= 0.15, and T4 (unclassified Methanomassiliicoccaceae, pooled r -0.256, CI -0.457 to -0.031) excludes any effect in the published direction; 10 are underpowered for a published-size effect (power for r = 0.3 of 0.34 for the nine Nelore-set genera testable only in Charolais mRNA, effective n 28, detectable r 0.51; 0.23 for Methanobrevibacter smithii, effective n 18) and are reported as not excluded rather than as evidence of absence. C2 Succinivibrionaceae and C4 Ruminococcus have effective n of 61 and 62 despite three cohorts, because between-cohort heterogeneity inflates the random-effects variance; the cohorts disagree on these effects. N15 Selenomonas: positive in the Nelore discovery data (Level 1) and in both replication cohorts, pooled r 0.118, CI 0.037 to 0.197, q 0.27 after BH over the 64-target family; reported as consistent in direction and not significant after correction. Arm comparison: median effective n 1,000 (methane) vs 28 (RFI); median detectable r 0.088 vs 0.508.

**Amendment 40 (2026-11-10, committed before it was run): does the Wallace within-cohort methane signal hold across farms?**
1. Purpose. The de novo scan (Amendment 38 item 3) found 28 genera associated with methane in Wallace under a per-genus permutation null, and none in Difford. Before that is read as a cohort-level signal, it must be shown not to come from one farm. Exploratory; no replication label depends on it.
2. Genera. The 28 with permutation q < 0.05 in results/denovo_scan/wallace_prokaryotes_scan.tsv, plus the Succinivibrionaceae aggregate (M2) and Lachnospira (N42), fixed now.
3. Leave-one-farm-out (primary). The real Wallace model (farm + parity + dim + CH4_z, CH4 standardised within farm, Amendment 36) refitted seven times, each without one farm. A genus is called farm-robust if its W keeps the sign of the full fit in all seven refits and its smallest |W| across refits still exceeds the per-genus null 95th percentile from the 200 permutations of the full fit (approximate, since n changes by 5 to 24 percent).
4. Per-farm fits (descriptive). ANCOM-BC2 within each farm with parity + dim + CH4_z (parity dropped where a farm has one level). Reported: number of farms (of 7) whose sign agrees with the full fit, and heterogeneity of the per-farm log fold changes (random-effects I2). No significance is attached to per-farm W, which have no null.
5. Reporting. A table of the 30 genera with full-fit W, leave-one-farm-out range of W, farm-robust flag, farms agreeing in sign, and I2; and the count of farm-robust genera. Script 94_wallace_farms.R; outputs results/wallace_farms/. No phenotype value is printed.

**Amendment 40 result (2026-11-10; scripts/94_wallace_farms.R, results/wallace_farms/).** 29 genera tested (28 from the scan plus the Succinivibrionaceae aggregate; Lachnospira was already among the 28). Leave-one-farm-out: 17 of 29 are farm-robust (sign kept in all seven refits and |W| above the per-genus null 95th percentile). The three largest full-fit effects are not: Dialister (W -23.3) falls to -2.3 without IT1, Lactobacillus (12.5) to 4.7 without UK1, Sphaerochaeta could be fitted within only two farms; all three are low-prevalence genera carried by one or two farms, the same sparse-feature inflation seen in the permutation nulls. The robust set is the prevalent rumen genera (Prevotella_7, Prevotella_9, Prevotellaceae UCG-001, UCG-003, UCG-004 and NK3B31, Oribacterium, Shuttleworthia, Moryella, Christensenellaceae R-7, NK4A214, Butyrivibrio, Ruminococcus, FD2005, NED5E9, Elusimicrobium) and the Succinivibrionaceae aggregate; per-farm sign agreement 4 to 7 of 7, between-farm I2 42 to 95 percent (same direction, farm-dependent magnitude), IT1 the most influential farm for nearly all. Succinivibrionaceae (M2): sign kept in all seven leave-one-farm-out refits (W -2.8 to -5.0), same sign in 7 of 7 per-farm fits, I2 69. Lachnospira keeps its sign but falls below the null threshold without IT1 and is not called robust.
Transfer to Difford: all 16 robust genera are present in the Difford bacterial table; 8 of 16 share the sign, 0 have permutation p < 0.05 in Difford (smallest 0.07), all have |W| < 1.1 there (735 cows), Spearman of W -0.21. Reading: Wallace carries a cohort-level methane signal that is consistent in direction across its seven farms, including its own published Succinivibrionaceae association, and none of it is detectable in Difford. This is the paper's clearest instance of within-cohort reproducibility without cross-cohort transfer. Exploratory; no replication label changes.

**Amendment 41 (2026-11-10, committed before it was run): sequencing depth is associated with methane in Wallace; depth-adjusted sensitivity.**
1. Finding. Spearman rho of log10 library size with the phenotype, within design groups: Wallace, methane within farm, pooled +0.155 (p 7e-7); FI1 +0.18, IT1 +0.33, IT2 +0.35, IT3 +0.09, SE1 +0.03, UK1 -0.03, UK2 -0.04. Difford, within herd, +0.052 (p 0.16). Alberta, RFI within diet, -0.072 (p 0.09). Depth-dependent detection of sparse genera can create methane associations that a phenotype permutation does not remove, because permuting methane also breaks the depth link.
2. Sensitivity, Wallace only. Model farm + parity + dim + log_depth + CH4_z (script 81 with DEPTH=1, tag _depth), 200 within-farm permutations under the same model (seeds 1001 to 1200), then pooling (83), scan (91) and farm check (94) repeated on the depth-adjusted fits. Primary results stay as pre-registered. If any target changes label, or the Wallace robust set shrinks by more than half, the depth-adjusted version goes in the main text alongside the primary.
3. Rule. A Wallace genus or target is depth-robust if its depth-adjusted W keeps its sign and exceeds the per-genus null 95th percentile from the depth-adjusted permutations.

**Amendment 41 result (2026-11-10).** Depth-adjusted Wallace model farm + parity + dim + log_depth + CH4_z (1,009 cows, df 997), 200 permutations under the same model (0 failures). (a) Pooling (results/methane_pooled_depth/): 0 label changes; M1 r 0.042 (q 0.30, was 0.030, q 0.47), M3 0.034 (q 0.42), S1 Sharpea -0.002 (was -0.034). (b) Raw W, depth vs unadjusted: no sign flips, Spearman 0.94, median |W| over all genera 2.74 to 1.20. Sharpea: Wallace W -9.4 in the published direction unadjusted, -0.08 adjusted; the raw Wallace Sharpea association is a sequencing-depth effect. Succinivibrionaceae (M2) unchanged (-4.12 to -4.18). (c) Scan: 14 genera at per-genus permutation q < 0.05 (was 28), 0 against the pooled null (was 6); Difford x Wallace Spearman of W -0.31 (p 0.005), no overlap of hits. (d) Farm consistency (results/wallace_farms_depth/): 13 of 29 farm-robust (was 17); dropped FD2005, NED5E9, Elusimicrobium and Ruminococcus, the genera whose W fell most under depth adjustment (ratio 0.23 to 0.37). Robust after depth adjustment: Prevotella_7, Prevotella_9, Prevotellaceae UCG-001, UCG-003, UCG-004 and NK3B31, Oribacterium, Shuttleworthia, Moryella, NK4A214, Christensenellaceae R-7, Butyrivibrio and the Succinivibrionaceae aggregate (7 of 7 farms same sign). Under item 2 the depth-adjusted results do not meet the threshold for main-text reporting (no label change; robust set 17 to 13); they are reported as a sensitivity, with one main-text sentence and the Sharpea example. Depth may be partly biological (microbial biomass) rather than technical; its concentration in IT1 and IT2 points to processing batch, but the two cannot be separated, so both versions are reported.

**Amendment 42 (2026-11-10, committed before it was run): second estimator.**
1. Purpose. Every result so far uses ANCOM-BC2. To show the conclusions are not specific to it, all targets in both arms are re-estimated with a centred log-ratio (CLR) linear model.
2. Method. Same animals, covariates, target features and 10 percent prevalence filter as the primary fits (scripts 21, 65 and 81 with CLR=1, exiting before ANCOM-BC2). log(count + 0.5), centred on the mean log over all non-aggregate features, then an ordinary linear model with the primary terms; W = t statistic, df as primary. M1 is already a linear model on a log ratio and keeps its primary estimate. Alberta uses the all-animal analysis (Amendment 39). Outputs: results/clr/, pooled in results/clr_pooled/ by script 96 with the same pooling and labelling as 89 and 83 (uncalibrated; no CLR permutations).
3. Reported. Label changes against the calibrated ANCOM-BC2 classification; pooled r under both estimators per target; Spearman of W across all target-cohort pairs; for the 16 farm-robust Wallace genera (Amendment 40), sign agreement between estimators and the CLR W in Difford.
4. Reading. If labels agree and pooled effects agree in sign, the conclusions are estimator-robust. Any label that changes is reported in the main text with both estimates.

**Amendment 42 addendum (2026-11-10, before running).** One methane label changes under CLR (N38 Eubacterium, "opposite sign", uncalibrated). As for ANCOM-BC2 (Amendment 37), the CLR estimates of the two methane tables are calibrated by 200 within-herd or within-farm permutations (seeds 1001 to 1200, script 81 with CLR=1 in shuffle mode, results/clr/), and N38 and every other methane target get a CLR permutation p. The depth-adjusted CLR fit of Wallace (DEPTH=1 CLR=1) is added for the same target. The label is read from the calibrated CLR result.

**Amendment 42 result (2026-11-10; scripts/lib_clr.R, 96_clr_compare.R; results/clr/, results/clr_pooled/).** RFI (CLR, uncalibrated, Alberta all-animal): 0 label changes; pooled r same sign as calibrated ANCOM-BC2 for 21 of 27 testable targets (Spearman 0.61), cohort-level W same sign for 31 of 45 pairs (Spearman 0.66); the sign disagreements are near-zero estimates, mostly from the 30-animal Charolais mRNA cohort. T4 r -0.347 (CI -0.68 to 0.10, q 0.74), same direction as ANCOM-BC2. Wallace farm-robust genera (16): same sign under CLR in 16 of 16, CLR |W| > 2 in 14; in Difford same sign 7 of 16, CLR |W| > 2 in 0; Difford vs Wallace CLR W Spearman -0.23 over 80 genera.
CLR permutation null, methane tables (200 within-herd or within-farm permutations each): null SD of CLR W per target 0.95 to 1.08 in both cohorts, i.e. CLR is close to nominal here, unlike ANCOM-BC2 (per-feature null SD 2 to 4 for sparse Wallace features, Amendment 37). Calibrated CLR, Wallace: N38 Eubacterium W -3.80 (p_perm 0.005; depth-adjusted W -2.32), N30 Pseudobutyrivibrio +4.99 (0.005; depth +4.05), N42 Lachnospira -2.65 (0.015; depth -2.91), M2 -5.19 (0.005; depth -5.29), S1 Sharpea -5.47 (0.005; depth -3.71); Difford: all |W| < 1.7 (N32 Roseburia -1.70, p 0.085; M2 +1.09; S1 +0.76). One methane label changes: N38 Eubacterium (Nelore set, published higher with higher methane, tested in Wallace only) is "opposite sign" under calibrated CLR and "not replicated" under calibrated ANCOM-BC2, whose per-feature null for this genus is about three times wider; before calibration the two estimators agree (W -3.55 and -3.86). Reported in the main text with both estimates, as a single-cohort result in the opposite direction.
Correction to the Amendment 41 result: the statement that the raw Wallace Sharpea association is a sequencing-depth effect holds for ANCOM-BC2 only (W -9.4 to -0.08 under depth adjustment). Under CLR, Wallace Sharpea is W -5.47 unadjusted and -3.71 depth-adjusted, both in the published direction. Whether the Wallace Sharpea signal survives depth adjustment is estimator-dependent and is reported as such; the pooled label (not replicated, Difford +0.76) is unchanged under every version.

**Robustness summary (2026-11-10; scripts/97_robustness_table.R, results/robustness/).** Confirmatory replication labels across every pooled version on file. RFI, 27 testable targets, 5 versions (uncalibrated and calibrated, Alberta excluding the number-matched IDs and all-animal, CLR): no target changes label; 0 replicated in every version; pooled r changes sign for 6 near-zero targets (T5, T6, N01, N20, N28, C1), all between ANCOM-BC2 and CLR. Methane, 11 testable targets, 5 versions (calibrated primary and with the Wallace M2 re-analysis, each also depth-adjusted, and CLR): 0 replicated in every version; one label differs, N38 Eubacterium, opposite sign under CLR only (Amendment 42 result); M2 changes sign by design between the Difford-only primary and the with-re-analysis version. Not yet in the table: the Wallace no-SE1 and CH4-per-kg-DMI methane sensitivities, which were reported directly and are to be pooled into classification files for completeness. Wallace ANCOM-BC2 per-target null SD checked directly: N38 2.90, S1 Sharpea 5.26, M2 1.04, N30 0.85; CLR null means -0.12 to 0.05, SD 0.97 to 1.08.

**Amendment 43 (2026-11-10, before any Wallace RFI estimate): implementing the Wallace RFI sensitivity (Amendment 19 item 2, Amendment 34 item 4).**
1. Trait and model as fixed in Amendment 34: RFI NRC (dry matter intake minus NRC 2001 predicted intake), z-scored within farm; farm + parity + dim + RFI_z; prokaryotic 16S table (wallace_prokaryotes); ANCOM-BC2 as for methane. Script 81 with TRAIT=rfi_nrc (the phenotype term keeps the internal name CH4_z). Not a regression RFI; intake alkane-estimated in the UK and Italy; sensitivity only.
2. Targets: the RFI targets at genus and family rank, mapped as for Alberta (same SILVA namespace and key matching), all sets; other ranks untestable in this table.
3. Calibration as Amendment 37: 200 within-farm permutations (seeds 1001 to 1200, results/methane_dryrun/wallace_prokaryotes_rfi_nrc_seed####_targets.tsv), W_cal = W / max(1, SD_null).
4. Pooling: the calibrated RFI pooling (89, Alberta all-animal) with Wallace added as a fourth cohort, written to results/replication_rfi4_wallace_sensitivity/. The primary RFI classification is not changed by this analysis. Reported: labels and pooled r with and without Wallace, and the Wallace-only estimates.
5. Positive control: the Wallace farm control (Amendment 38 item 2) used the same animals, table and model family, so it covers this fit.

**Amendment 35 item 3 carried out (2026-11-10).** Charolais 16S family fit rerun with its own SILVA lineage (scripts/84_silva_lineage.R on results/charolais16s/dada2.rds: 187 of 187 genera mapped, 1 split across SILVA families, majority used; results/16s/charolais_16s/genus_lineage_silva.tsv; script 21 now reads it for charolais_16s, PROFILE=profiles_16s as in the original run). Family table 79 features, 57 kept. C2 Succinivibrionaceae W 0.90 (GTDB lineage, superseded, kept in results/charolais16s/superseded_gtdb_family/) to 1.29 (SILVA; lfc 0.34, p 0.21), same sign as Charolais mRNA (W 1.90); T4 no feature under either. Charolais 16S is a descriptive 16S-versus-mRNA comparison on the same 30 animals (Amendment 17) and enters no pooling, so no classification changes. A first rerun attempt failed on a missing PROFILE setting and wrote nothing; it is not part of the record.

**Amendment 43 result (2026-11-10; scripts/98_wallace_rfi_null.sh, 99_pool_rfi4_wallace.R; results/replication_rfi4_wallace_sensitivity/).** Wallace RFI NRC: 1,004 cows, df 993; 10 RFI targets testable (C1 to C6, T5, N13, N15, N23 cross-site; T4 absent at family level as in Alberta); 200 within-farm permutations, 0 failures. Calibrated Wallace estimates: all |W| < 1.9; C2 Succinivibrionaceae W 1.84 (p_perm 0.040, r 0.058), C5 Prevotella 1.21 (0.060), C4 Ruminococcus 1.05 (0.12), N23 Succinivibrio -1.37 (0.19), others |W| < 0.9; null SD up to 2.43 (Blautia, Eubacterium). Four-cohort pooling (Alberta all-animal; sensitivity only): 0 label changes, 0 replicated. For the targets gaining Wallace: C1 r 0.112 to 0.000 (CI -0.07 to 0.07), C2 0.159 to 0.098 (-0.05 to 0.24), C3 -0.024 to -0.010 (-0.06 to 0.04), C4 0.120 to 0.069 (-0.07 to 0.21), C5 0.040 to 0.039 (-0.01 to 0.09), C6 0.003 to -0.009 (-0.06 to 0.04), N15 Selenomonas 0.118 to 0.064 (-0.03 to 0.16; Wallace r 0.008), T5 0.059 to -0.022, N13 -0.118 to -0.007, N23 0.059 to 0.006. With Wallace, all six Canonical targets exclude r = 0.3 (C1, C2 and C4 did not with three cohorts); because RFI NRC is not a regression RFI and rests partly on alkane-estimated intake, this is stated as a sensitivity result only.

**Methane sensitivities calibrated (2026-11-10; scripts/100_methane_sens_null.sh; results/methane_pooled_noSE1/, results/methane_pooled_ch4_dmi/).** 200 within-farm permutations for each Wallace sensitivity (no SE1; CH4 per kg DMI), 0 failures; pooled with 83 (WTAG), Difford unchanged (g/d). Robustness table now has 9 methane versions; N38 under CLR remains the only label that differs in either arm, and no target is replicated in any version. No SE1: M1 r 0.026 (Wallace W_cal 0.58), M3 0.014, S1 -0.027, all not replicated. CH4 per kg DMI: M1 Wallace W_raw 3.91, null SD 1.06, W_cal 3.69, p_perm < 0.005 (0 of 200), r 0.126, published direction; pooled with Difford (g/d) r 0.080 (CI -0.013 to 0.172), q 0.14, not replicated. M3 per kg DMI, Wallace only, r 0.075 (CI 0.013 to 0.137), q 0.05, not replicated (direction not stated). Reading: in Wallace the archaeal targets associate with methane yield (per kg intake) and not with daily output; single cohort, pre-registered sensitivity trait, intake alkane-estimated in the UK and Italy, not testable in Difford; exploratory.

**M1 source traits (2026-11-10, recorded after the sensitivity results were seen; descriptive).** Checked against the M1 source papers: Shi et al. 2014 (Genome Research 24:1517) contrasted sheep by methane yield ("differed by 4.41 g of CH4 produced per kilogram of dry matter intake") and found the M. gottschalkii clade higher in high-yield sheep; Danielsson et al. 2017 (Front Microbiol 8:226) grouped cows by daily output ("total mean CH4 production (g/day)") and found M. gottschalkii 1.5-fold higher in high emitters and the M. ruminantium clade higher in low emitters. Kittelmann et al. 2014 used the same New Zealand sheep resource as Shi et al. (not re-checked). The M1 claim was therefore published for both traits. Results: daily output (pre-registered primary, Danielsson's trait) null in Wallace and Difford and in Wallace without SE1; yield (pre-registered sensitivity, Shi's trait) supported in Wallace only (W_cal 3.69, p_perm < 0.005), untestable in Difford. Reported as: the daily-output form does not replicate; the yield form has support in one independent cohort and needs a second cohort with measured intake. No label changes.

**Amendment 44 (2026-11-11, committed before any of it was run): late analyses, run after all primary results were seen.**
1. Status. Four analyses named in plan version 1.0 or in Amendment 14 were not run when their arms were analysed: ALDEx2 and LinDA as sensitivity methods (Section 6), Hedges' g for the Charolais binary contrast (Section 9; Amendment 14 item 1), and the Li et al. diversity claims (Section 3.1, "tested separately"). They are run now, after every primary and sensitivity result in Amendments 15 to 43 has been seen. Every output is labelled "late analysis, run after all primary results were seen", is written only to new folders (results/late_linda/, results/late_aldex2/, results/late_hedges_g/, results/late_diversity/), changes no primary label, and will be reported whatever it shows. No existing result is overwritten. Scripts: lib_late.R (called from 21, 65 and 81 with LATE set, on the objects those scripts build before ANCOM-BC2, as for CLR in Amendment 42), 105_late_fits.sh, 106_late_pool.R, 107_late_hedges_diversity.R; jobs run under systemd-run with MemoryMax and MemorySwapMax=0.
2. LinDA and ALDEx2, common rules. Same tables, animals, covariates, trait term, target features and target aggregates as the primary ANCOM-BC2 fits. RFI: Nelore and Charolais mRNA (species, genus, family and phylum tables) and Alberta all animals (genus and family; Amendment 39). Methane: Difford bacterial and Wallace prokaryotic tables, CH4 g/d; M1 stays the primary calibrated linear-model estimate, as in Amendment 42; Wallace M2 is re-analysis and is excluded from the primary pooling (Amendment 32), with the re-analysis version also written. Feature space: the Section 4 prevalence filter (10% of animals) is applied to each table before fitting, as ANCOM-BC2 applied it through prv_cut; each method's own filters stay at their defaults. Effect: the trait-term t and df, partial r = t/sqrt(t^2 + df), pooled with lib_replication.R (REML on Fisher z, BH within each target set, the Amendment 14b labels). Calibration exactly as Amendment 37: 200 permutations of the trait within the design groups (Nelore within diet; Charolais within diet x year; Alberta within management group; Difford within herd; Wallace within farm), seeds 1001 to 1200, W_cal = W / max(1, SD of the null W for that table and target), p_perm = share of null |W| at least |W|, and at least 95% of the permutations usable for each target. Reported against the calibrated ANCOM-BC2 primary: replicated count per arm, every label that differs, sign agreement of pooled r and of cohort-level W, and the null SD range per table.
3. LinDA: MicrobiomeStat::linda(feature.dat.type = "count"), formula = the primary model, all other arguments at their defaults; the stat and df of the trait term are taken from its output. Run in a new conda environment, rumen-late (env/rumen-late.yml and env/rumen-late_sessionInfo.txt committed with the scripts); rumen-r is not changed.
4. ALDEx2 1.34.0 (rumen-r): aldex.clr with the primary model matrix as conds, mc.samples = 128, denom = "all", then aldex.glm; the trait t is aldex.glm's t.val (the mean over Monte Carlo instances) and df = n minus the columns of the model matrix. Each permutation draws fresh Monte Carlo instances. aldex.glm fits one glm per feature and instance, so for the permutation fits the same per-instance least-squares t is computed by matrix algebra on the aldex.clr instances; on every real fit the two are compared and the run stops if any t differs by 1e-6 or more. Timing: the real fit and 2 permutations of every table are run first; if the projected time for the remaining permutations is under 12 hours on the configured workers, 200 permutations are run, otherwise 50, and the result says which (results/late_aldex2/permutation_count.txt).
5. Hedges' g, Charolais mRNA, descriptive only; it does not enter any pooling. For every Charolais target with an estimate at each rank: CLR abundance as in Amendment 42 (10% prevalence, log(count + 0.5), centred on the mean of the non-target features). Unadjusted g = J (mean high RFI - mean low RFI) / pooled SD. Covariate-adjusted g = J t sqrt(1/n1 + 1/n2), with t the RFI_class t from lm(CLR ~ diet + year + RFI_class). J = 1 - 3 / (4 (n1 + n2) - 9). Positive means higher in high-RFI animals. Reported beside the calibrated ANCOM-BC2 and CLR partial r. Only the RFI tails of a larger herd were sequenced, and this extreme-group selection inflates g relative to an underlying correlation; this is stated, not corrected (Section 9).
6. Li et al. diversity claims (Section 3.1): bacterial Shannon evenness (H / ln S, S = genera observed), bacterial Shannon (H, natural log), archaeal Simpson (1 - sum p^2) and archaeal inverse Simpson (1 / sum p^2), in Nelore, Charolais mRNA and Alberta (all animals). Genus counts, all genera (no prevalence filter, since the indices describe the whole community), split by domain with each cohort's lineage (GTDB taxonomy for Nelore and Charolais, SILVA kingdom for Alberta). Each domain table is rarefied to that cohort's minimum library size for the domain, 100 times, and each index is averaged over the rarefactions for each animal. A domain with fewer than 3 genera present in a cohort is untestable there. Model: index ~ cohort covariates + trait term (lm), partial r, REML pooling over cohorts, BH over the four indices. Li et al.'s claims were breed-specific (CHAR, HYB) and the plan does not record their direction, so every test is two-sided and labelled "direction not stated". Charolais values come from metatranscriptome genus counts and describe the expressed community; this is stated with the result.
7. Record corrections, entered in docs/DEVIATIONS.md (Additional file 3, Part 1); no analysis rule changes. (a) Hedges' g and the Li et al. diversity tests were not run until this amendment. (b) The CLR linear model run in Amendment 42 was pre-specified in Amendment 14 item 1 ("Sensitivity: t from lm on CLR") and was run late; the deviation table had described it as added after the results. (c) HUMAnN3 was never run, so the Section 1 secondary question (whether expressed function changes the answer) is not addressed. (d) Amendments 19, 37, 38 and 40 depart from Section 12 ("What will not be done"). (e) PRJNA448333, the conditional baseline cohort of Section 2.3, was dropped because its phenotypes could not be traced (Amendment 20).

**Amendment 44 result (2026-11-11; late analyses, run after all primary results were seen; scripts lib_late.R, 105 to 107; results/late_linda/, results/late_aldex2/, results/late_hedges_g/, results/late_diversity/).** No replication label changes in any of the four analyses.
1. LinDA (MicrobiomeStat 1.4, rumen-late), 12 tables, 200 permutations each (2,400 null fits, none failed). RFI: 27 testable, 0 replicated, 0 labels differing from the calibrated ANCOM-BC2 primary; pooled r has the ANCOM-BC2 sign for 24 of 27 targets and cohort-level W for 40 of 45 target-cohort pairs (Spearman 0.81); smallest q 0.28 (T4 unclassified Methanomassiliicoccaceae, r -0.275, 95% CI -0.51 to 0.00, the primary's opposite-sign target). Methane: 11 testable, 0 replicated, 0 labels differing; pooled sign 10 of 11, cohort-level W 10 of 15 (Spearman 0.62); smallest q 0.29 (M1 0.030, M2 0.039, M3 0.049); N38 Eubacterium r -0.076 (CI -0.14 to -0.01, against its published direction), q 0.56, not replicated; with the Wallace M2 re-analysis, 0 replicated. Null SD of W 0.53 to 1.37 by target (table medians 0.63 to 1.20; highest in Nelore genus and phylum).
2. ALDEx2 1.34.0 (rumen-r), 12 tables. Timing rule (item 4): projected 0.42 h (+0.10 h for the slowest chunk) for the remaining permutations on 6 workers, so 200 permutations were run (2,400 null fits, none failed). On every real fit aldex.glm and the per-instance least-squares t agreed (largest difference 1.3e-13 over the 12 tables). RFI: 27 testable, 0 replicated, 0 labels differing; pooled sign 19 of 27, cohort-level W 30 of 45 (Spearman 0.61); smallest q 0.60 (T4, r -0.339). Methane: 11 testable, 0 replicated, 0 labels differing; pooled sign 9 of 11, cohort-level W 9 of 15 (Spearman 0.56); smallest q 0.35; with re-analysis, 0 replicated. Null SD of W 0.58 to 1.22 (table medians 0.82 to 1.08): unlike ANCOM-BC2 (null SD up to 2.4, Amendment 37), ALDEx2 is close to nominal on these tables, so calibration changed few of its estimates.
3. Hedges' g, Charolais mRNA (14 high, 16 low RFI; J 0.973; 27 targets with an estimate, all ranks): unadjusted g -0.90 to 0.45 (median |g| 0.37), covariate-adjusted g -1.20 to 0.49 (median |g| 0.44); largest T4 unclassified Methanomassiliicoccaceae (adjusted -1.20). Descriptive; extreme-group selection inflates g. In these 30 animals the CLR partial r and the calibrated ANCOM-BC2 r often differ in sign (for example T6 M. smithii -0.06 and +0.36), an estimator difference at n = 30.
4. Li et al. diversity claims, pooled two-sided over cohorts (direction not stated), BH over the four indices: bacterial Shannon evenness r 0.020 (95% CI -0.058 to 0.098; 3 cohorts), bacterial Shannon 0.023 (-0.055 to 0.101; 3 cohorts), archaeal Simpson -0.127 (-0.344 to 0.103; Nelore and Charolais), archaeal inverse Simpson -0.119 (-0.336 to 0.111; Nelore and Charolais); q 0.61 for all four, none supported. Alberta has no archaeal genera in its SILVA lineage (361 bacterial genera), so its archaeal indices are untestable. Domains: Nelore 2,805 bacterial and 88 archaeal genera, Charolais 2,773 and 86, Alberta 322 bacterial genera present; rarefaction depths per domain are in results/late_diversity/*_diversity.tsv. Charolais values describe the expressed (metatranscriptome) community.
5. Runtimes and execution record. LinDA: the first launch (16:07) was stopped by the kernel OOM killer after 21 s at the 100G MemoryMax, because linda() calls vcov() on one multivariate lm, a (features x coefficients)^2 matrix (about 15 to 30 GB per species-table process, four running at once); the driver was changed to run the two species tables on 2 workers after the other ten (commit 983cb31; no analysis change) and resumed at 16:24, skipping completed outputs; the ten non-species tables took 3 min and the species tables 1 h 36 min (about 28 s per fit; 82 GB peak memory seen while running). ALDEx2: 45 min (16:52 to 17:38, 6 workers, 20G MemoryMax, run alongside LinDA); the aldex.glm real fits on the species tables took 23 and 25 min. Hedges' g about 1 s; diversity with pooling about 20 s. Commits: Amendment 44 eed2a71; scripts and rumen-late env 4d7f2db; driver fix 983cb31; Hedges' g 89d0bc0; diversity 9a504b3; complete LinDA and ALDEx2 results 6100534. Two earlier commits (56477c0 LinDA, dcbc8d0 ALDEx2) were made while the runs were in progress and hold partial outputs; 6100534 supersedes them, and no output file was overwritten.

**Amendment 45 (2026-11-11, committed before any of it was run): late checks on transfer, calibration and target mapping.** Late analyses, run after all primary results were seen, written in response to anticipated review objections: that non-replication reflects technical heterogeneity between platforms and taxonomies, that permutation calibration removes power, and that targets were matched across GTDB and SILVA by name only. None of them can change a replication label; each is reported whatever it shows. Outputs go only to new folders (results/late_positive_controls/, results/late_spikein/, results/late_mapping/); no existing result is overwritten. Scripts: lib_late.R (functions late_spike and late_mapping, called from 21, 65 and 81 with LATE set), 105_late_fits.sh (cases poscontrol, mapping, spikein), 108_late_positive_controls.R, 109_late_mapping.R, 110_late_spikein.R.
1. Positive controls for transfer, from fits already on file (no new model fit). (a) Across cohorts on the same platform and taxonomy: the genus-level ANCOM-BC2 W of days in milk, parity 2 vs 1 and parity 3+ vs 1, which are covariates in the primary Difford and Wallace methane fits (results/methane/*_ancombc2.csv), compared between the two cohorts over the genera they share, beside the methane term. (b) Same animals, different platform and taxonomy: the genus-level W of diet (grass vs corn silage) and year in the Charolais mRNA (GTDB) and 16S (SILVA) fits of the same 30 animals, genera matched by exact name, beside the RFI class term. Statistics: Spearman correlation of W; genera with |W| > 1.96 in both against the hypergeometric expectation; sign agreement among them (binomial). Pass rule for a term, fixed now: Spearman above 0 with p < 0.05 and more same-sign genera with |W| > 1.96 in both than expected by chance (half the expected overlap). Raw W is used for every term, the tested traits included, because the covariate terms were not permuted. Reading rule: if the covariate terms transfer and the tested trait does not, non-transfer is not a property of the pipeline or of name matching; if the covariate terms also fail, herd- and platform-specificity is general, and the paper says so.
2. Spike-in. Tables: Wallace prokaryotic (CH4 g/d), Alberta genus without the 35 ID matches (the table whose 200-permutation null is on file, results/scan_null/) and Nelore genus. For each of 20 bases, the trait is permuted within the design groups (seeds 4001 to 4020, disjoint from every null used for calibration), so the base has no true association; 10% of the genera at 10% prevalence or more (at least 5) are chosen at random, and their counts are multiplied by exp(+b z) for half of them and exp(-b z) for the other half (z the permuted, standardized trait), for b = 0.1, 0.25 and 0.5 natural-log fold per SD, the same planted genera for each b of one base; ANCOM-BC2 is refitted with the primary model and settings (60 fits per table, 180 in all). Reported per table and b: recovery (share of planted genera with |W| > 1.96 in the planted direction) and false-positive rate (share of unplanted genera with |W| > 1.96), raw and calibrated (W / max(1, per-genus null SD) from the existing 200 permutations: methane_dryrun for Wallace, scan_null for Alberta and Nelore; table median where a genus has no null); estimated over planted fold change; implied partial r.
3. Target-mapping concordance. Per target and cohort: match keys, matched feature and fit status, from the primary target files. In the 30 Charolais animals that have both mRNA (GTDB) and 16S (SILVA) data, the per-animal CLR abundance (as Amendment 42) of each target feature present at 10% prevalence or more in both layers, at genus, family and phylum rank (species only in mRNA): Spearman correlation across animals, and the diet W of the target in each layer. DNA and RNA differ as well as the taxonomies here, so this agreement is a lower bound for name mapping; stated with the result.

**Amendment 45 result (2026-11-12; late analyses, run after all primary results were seen; scripts lib_late.R, 105_late_fits.sh, 108 to 110; results/late_positive_controls/, results/late_mapping/, results/late_spikein/).** No replication label changes; none of these checks can change one.
1. Positive controls for transfer (raw W, pass rule as fixed in item 1). (a) Difford vs Wallace, 80 shared genera: days in milk Spearman 0.211 (p 0.060), 4 same-sign genera with |W| > 1.96 in both against 1.73 expected (binomial p 0.063), fails on the correlation; parity 2 vs 1 -0.014 (p 0.90), 0 against 0.28, fails; parity 3+ vs 1 -0.226 (p 0.044), 1 against 1.05, fails; methane (the tested trait, for reference) -0.298 (p 0.007), 0 against 1.18, fails. (b) Charolais mRNA (GTDB) vs 16S (SILVA), same 30 animals: diet 0.295 (p 0.047; 46 genera), 7 same-sign against 4.30 expected (p 0.17), passes; year 0.026 (p 0.87; 43 genera), 3 against 1.97, fails; RFI class (reference) -0.047 (p 0.77; 42 genera), 0 against 0.10, fails. Reading (item 1 rule): the covariate terms do not transfer between the two dairy herds either, although both are 16S rRNA gene data classified against SILVA 138.1 by the same pipeline, so herd specificity is general and not confined to the tested traits; across platforms and taxonomies in the same animals, name matching recovers the strongest known effect (diet), weakly, and not the weaker year effect.
2. Spike-in. 180 of 180 fits, none failed (Wallace 10 planted of 104 eligible genera per fit, Alberta 10 of 97, Nelore 289 of 2,887). Null SD of W from the existing 200 permutations, median over genera: Wallace 1.49 (104 genera), Alberta 1.65 (91), Nelore 1.09 (2,869). Per table at b = 0.1, 0.25 and 0.5 natural-log fold per SD (results/late_spikein/spikein_summary.tsv): false-positive rate among unplanted genera, raw then calibrated, Wallace 0.259, 0.257, 0.267 then 0.046, 0.043, 0.047; Alberta 0.236, 0.219, 0.223 then 0.051, 0.040, 0.045; Nelore 0.055, 0.050, 0.047 then 0.027, 0.024, 0.022. Recovery of planted genera (|W| > 1.96 in the planted direction), raw then calibrated: Wallace 0.835, 1.000, 1.000 then 0.540, 0.940, 0.995; Alberta 0.605, 0.990, 1.000 then 0.365, 0.885, 0.995; Nelore 0.518, 0.919, 0.985 then 0.443, 0.887, 0.976 (calibrating with the table median null SD instead of the per-genus SD: Wallace 0.625, 0.995, 1.000; Alberta 0.310, 0.940, 1.000; Nelore 0.450, 0.904, 0.981). Estimated over planted fold change, median 0.95 to 1.02. Median partial r of the planted genera, raw then calibrated: Wallace 0.110, 0.282, 0.511 then 0.068, 0.169, 0.307 (df 998); Alberta 0.111, 0.262, 0.473 then 0.066, 0.167, 0.319 (df 520); Nelore 0.280, 0.587, 0.823 then 0.254, 0.542, 0.790 (df 48). Reading: uncalibrated ANCOM-BC2 is anticonservative in the two large tables (about a quarter of null genera with |W| > 1.96), and calibration restores a false-positive rate near 5% while recovering about nine in ten planted effects that appear as a calibrated partial r near 0.17 and nearly all at r near 0.3, the effect size whose exclusion the main analysis reports; calibration costs power mainly at the smallest effect (b = 0.1, calibrated r about 0.07). Planted effects are a simple multiplicative model on real tables with a permuted trait; they do not reproduce correlated or community-wide effects.
3. Target mapping. Targets with a matched feature (fitted at 10% prevalence): Nelore 11 (11), Charolais mRNA 27 (27), Alberta 14 (7), Difford bacterial 9 (7), Wallace prokaryotic 12 (9); per target in results/late_mapping/target_mapping_by_cohort.tsv. Charolais same animals: 12 targets at 10% prevalence or more in both layers; Spearman of CLR across the 30 animals median 0.24 (range -0.10 to 0.91), positive with p < 0.05 for 4: N15 Selenomonas 0.905 (diet W -8.51 in mRNA, -8.95 in 16S), C2 Succinivibrionaceae 0.803 (-6.97, -11.84), N23 Succinivibrio 0.627 (-3.84, -3.28) and C4 Ruminococcus 0.565 (-4.68, -4.20); T2 Firmicutes (phylum) -0.10. Agreement is close where a strong biological effect exists and weak otherwise; DNA and RNA differ here as well as the taxonomies, so this is a lower bound for name mapping (item 3).
4. Execution record. Positive controls and mapping started 09:48 on 2026-11-12 under systemd-run, and the spike-in at 09:48 (unit late-spikein, P 10). In the first mapping run the Charolais 16S family and phylum target fits failed ("row names contain missing values": a named prevalence vector indexed by unmatched names); late_mapping was fixed to drop the names (commit 93f5907; no analysis change) and those two fits rerun at 09:51; the first summary is kept in results/late_mapping/incomplete_run1/ and logs/late_mapping/mapping.log, the rerun in logs/late_mapping/mapping_rerun.log. That fix replaced lib_late.R on disk while the spike-in was running, against the rule not to edit a running script; it was harmless because each spike-in unit sources lib_late.R when it starts and late_spike is byte-identical in both versions, but it is recorded. The driver logs print "Amendment 44 commit 7599cdc"; 7599cdc is the Amendment 45 commit, and the label is a fixed string in 105_late_fits.sh (cosmetic). Spike-in fits: Alberta about 20 s each (all 60 done by 09:58), Wallace about 39 s (done by 10:03), Nelore 425 to 498 s; 180 of 180 at 10:58, summary (110) at 10:58. To shorten the Nelore part, 8 further workers were started at 10:11 (unit late-spikein-extra) for seeds 4004, 4005, 4009, 4010, 4014, 4015, 4019 and 4020, the last two seeds of each running worker's range, by calling 21_estimate_targets.R with LATE=spikein and one seed in LATE_SEEDS, as 105 does; no script was changed. systemd-run substituted its own (empty) value for $s, so the 8 processes started with LATE_SEEDS empty and one shared log (logs/late_spikein/nelore_genus_-_extra.log); they were stopped at 10:13 while still loading packages, before any fit or write (no new file, no temporary file), and relaunched at 10:13 with the variable escaped (unit late-spikein-extra2, logs/late_spikein/*_extra2.log, logs/late_spikein/extra_driver.log), finishing at 10:37. The main workers fitted only the first three seeds of their ranges and skipped the rest (seed lines in logs/late_spikein/nelore_genus_*.log), so no seed was fitted twice; outputs do not depend on which process fits a seed, because the permutation and the planted genera are seeded per seed and the three effect sizes of a seed are fitted in the same order. Commits: Amendment 45 7599cdc; scripts 5918c29; mapping fix 93f5907; positive-control results fd0a3c2; mapping results 4e92389; spike-in results committed separately just before this entry (git log -- results/late_spikein).

**Amendment 46 (2026-11-12, committed before any of it was run; written after all primary and late results had been seen): effect-size estimand, interval coverage, covariate-preserving permutation, scan resolution and reporting.**

**Timing.** Written after every primary and late analysis had been seen, in response to an external statistical review of the submission draft (12 November 2026; Rumen_Manuscript_Detailed_Reviewer_Report, action items A2 to A6). Every output of this amendment is a late analysis, written only to `results/late_a46/`, and labelled as such. Nothing already in `results/` is overwritten, except that the Additional files in `results/additional_files/` are regenerated (46.5). This text and its pass rules are committed before any script for it is run.

**Why.** The review raised five points that the existing outputs confirm:
1. The partial correlations used for the equivalence statements are derived from the calibrated ANCOM-BC2 statistic, r = W_cal / sqrt(W_cal^2 + df), with Fisher-z variance 1/(df - 1). That identity holds for ordinary regression t statistics, not for a rescaled ANCOM-BC2 W, so the intervals have no defined estimand and their coverage is unknown. The exclusion counts also depend on the estimator: RFI targets excluding r = 0.30 are 17 (ANCOM-BC2), 12 (CLR), 18 (LinDA) and 12 (ALDEx2) of 27; methane targets excluding r = 0.15 are 11, 9, 9 and 9 of 11.
2. With 200 permutations the smallest attainable p is 1/201. A Benjamini-Hochberg discovery in the genus scan therefore requires at least 286 (Nelore) or 265 (Charolais) genera at that minimum, and at least 10 or 11 in the 16S tables, so the scans could not detect a small set of associated genera.
3. Permuting the trait within design groups breaks its association with the other covariates (days in milk, parity, batch), so the permutation null may not be exchangeable.
4. Seventeen permutation p values in Additional file 2 are 0.
5. Leave-one-farm-out refits were compared with the per-genus threshold of the full data, not with their own nulls, and stability to leaving out a farm is not consistency within farms (FD2005 has the overall sign in 2 of 5 individually fitted farms).

**What does not change.** The replication criterion (Section 10, Amendment 14) and the calibrated ANCOM-BC2 analysis as the primary test of replication are unchanged. The primary labels recorded under Amendment 37 stay the primary labels. They are recomputed once with p = (b + 1)/(B + 1) (46.5.1); any label that would change is reported beside the Amendment 37 label and does not replace it. No existing result file is overwritten; Additional files 2 and 3 are regenerated, and git keeps the earlier versions.

**46.1 Effect-size estimand (new).** For every primary target and cohort: the partial correlation between the target's CLR abundance (as in the second estimator: pseudocount 0.5, reference excluding summed target features) and the standardized trait, conditional on the cohort's design covariates. Estimated by ordinary least squares as r = t / sqrt(t^2 + df_resid), Fisher z with standard error 1/sqrt(df_resid - 1). For the Charolais binary RFI class this is a point-biserial partial correlation (inflated by the extreme-group design; stated). The clade ratio (M1) uses its existing linear model.
Pooling: REML random effects with Hartung-Knapp-Sidik-Jonkman (HKSJ) intervals (t on k - 1 df); k = 1, the cohort's own interval; fixed-effect intervals reported beside HKSJ as a sensitivity. Benchmarks r = 0.15 and r = 0.30 in the published direction (both bounds where no direction was published).
**Rule.** Exclusion statements in the manuscript use this estimand and the HKSJ interval, and only if 46.2 passes. The ANCOM-BC2-derived r is still reported, but no exclusion claim rests on it.

**46.2 Coverage check (new).** The simulated variable is the CLR abundance, so that each cohort's real trait (including the binary Charolais RFI class), covariates and design groups are kept. For each primary target-cohort table: residualize the observed trait on the covariates and standardize it (t_r); take the CLR residual from the 46.1 model, permute it within design groups and standardize it (e). Set x* = rho * t_r + sqrt(1 - rho^2) * e, so the population partial correlation is rho, and refit the 46.1 model. rho in {0, 0.10, 0.20, 0.30}, signed in the published direction; 1,000 replicates per table and rho (Monte Carlo SE of a single coverage about 0.007); seeds 46001 to 47000. Pooled coverage per target under HKSJ from the same replicates, with a common rho in every cohort (tau = 0), and again with between-cohort heterogeneity: cohort-specific rho drawn as tanh(atanh(rho) + N(0, tau^2)) with tau = 0.05 and 0.10 on the Fisher-z scale. The rho = 0 replicates also give the type I error of the per-cohort test at alpha 0.05. Bias of the estimated r (mean minus rho) is reported for every rho.
**Pass rule.** (a) Per cohort: coverage averaged over that cohort's primary targets lies between 0.93 and 0.97 at every rho. (b) Pooled: HKSJ coverage averaged over targets with k >= 2 is at least 0.93 at every rho; over-coverage is not a failure, because wider intervals make exclusion claims conservative. Per-target coverages and the heterogeneity scenarios (tau > 0) are reported but are not part of the rule; if pooled coverage at tau = 0.10 is below 0.90, the exclusion statements say so. If (a) or (b) fails, the manuscript reports intervals descriptively and makes no exclusion claim.

**46.3 Covariate-preserving permutation (new).** Freedman-Lane: residualize the trait on the design covariates, permute the residuals within design groups, add back the fitted values, refit. For the 46.1 CLR estimator on every primary target table: 9,999 permutations, p = (b + 1)/(B + 1). For ANCOM-BC2 on the methane primary targets: 200 Freedman-Lane permutations only if the projected wall-clock time with 10 parallel workers (from timing two fits per table) is under 24 h; otherwise not run, and recorded. Seeds 46101 to 46300 (ANCOM-BC2) and 461001 onwards (CLR).

**46.4 Genus scan at adequate resolution (new).** CLR OLS with Freedman-Lane permutation on every genus table of the scan (Nelore, Charolais mRNA, Alberta, Difford, Wallace, Wallace depth-adjusted): 99,999 permutations for the shotgun and metatranscriptome tables (smallest p 1e-5, so a single Benjamini-Hochberg discovery is attainable), 9,999 for the 16S tables. BH across genera within each table; the smallest number of discoveries attainable is reported beside each result. Exceedance counts are accumulated per genus during the run (the null matrix is not stored); seeds 470001 onwards, one per table. Null check: the whole 46.4 procedure is repeated on 20 Freedman-Lane-permuted traits per table (seeds 480001 onwards), and the number of BH discoveries per null replicate is reported (expected about 0); for every permutation p the Monte Carlo standard error and the number of failed fits are recorded.

**46.5 Reporting changes (no new fits).** 1. Every permutation p is reported as (b + 1)/(B + 1); Additional file 2 is rebuilt so that no p is 0.
2. Targets are reported in strata: rumen vs fecal source site; with vs without a published direction; tested in one vs two or more independent cohorts. Of the 27 testable RFI targets, 2 are fecal associations (N23, N28) and 7 have no published direction (C1 to C6, T3); of the remaining 18 directed rumen associations, 5 were tested in two or more independent cohorts (T2, T4, T5, T6, N15) and 13 in one. Across all 27, 14 were testable in one independent cohort (counts from Additional files 1 and 2). Of the 11 methane targets, 7 Nelore genera were reported for residual methane (RME_GC) and are tested against daily output, 1 has no direction (M3), and 6 were testable in one independent cohort.
3. r = 0.30 and r = 0.15 are called benchmarks, not published effect sizes.
4. Leave-one-farm-out is described as stability against the full-data threshold; per-farm sign counts, per-farm estimates with intervals, the number of farms fitted and I^2 are reported beside it. The Wallace versus Difford genus correlation is reported descriptively, without a p value that would treat genera as independent.
5. The Figure 4 pooling of Difford daily output with Wallace methane per kg intake is labelled an exploratory comparison of different outcomes.
6. Additional file 2: "pre-registered classification" replaced by "pre-specified classification (the plan was not registered with a third party)"; published direction filled in for the CLR rows.
7. Figures: taxon names in italics in Figures 2 to 5; Figure 2 gains a column with the number of independent cohorts (k) and its band label reads "r >= 0.30 benchmark"; Figure 1 redrawn with body text of at least 8 pt at 170 mm.

Scripts: 112_a46_effect_size.R (46.1, 46.3), 113_a46_coverage.R (46.2), 114_a46_scan.R (46.4), with shared functions in lib_a46.R; Additional files rebuilt by 104_additional_files.py (46.5). Outputs only in results/late_a46/; logs in logs/late_a46/.

**Amendment 46 result (2026-11-12; late analysis, run after all primary results were seen; scripts lib_a46.R, 112 to 115 and the A46 hooks in 21, 65 and 81; results/late_a46/).** No replication label changes. The replication criterion and the Amendment 37 primary labels are unchanged.
1. 46.1 estimand. 14 estimation units: the 12 primary target tables plus the M1 linear models in Difford archaea and Wallace. In every unit the OLS t equals the second-estimator value on file (results/clr; results/methane for M1) to within 3e-14, with the same df. Testable targets: RFI 27 (2 fecal source, 7 without a published direction, 18 directed rumen; 13 with k >= 2, 14 with k = 1); methane 11 (7 Nelore RME_GC genera tested against daily output, 3 directed rumen, M3 without a direction; 5 with k >= 2, 6 with k = 1). Pooled CLR partial r: RFI -0.425 (N13 Eubacterium, Charolais only) to 0.244 (N20 Pseudonocardia, Charolais only); methane -0.121 (N38 Eubacterium, Wallace only) to 0.072 (N30 Pseudobutyrivibrio).
Exclusions, HKSJ interval for k >= 2 and the cohort's own interval for k = 1 (results/late_a46/effect_size/pooled.tsv, exclusion_counts.tsv):
(a) RFI, r = 0.30 in the published direction excluded for 9 of 27: C5 Prevotella, C6 Butyrivibrio, N15 Selenomonas (k >= 2); N02 Actinomadura, N04 Acidaminococcus, N11 Comamonas, N13 Eubacterium, N20 Pseudonocardia, N22 Nonomuraea (k = 1, all Charolais). By stratum: directed rumen 7 of 18, fecal 0 of 2, no published direction 2 of 7. By k: 3 of 13 with k >= 2, 6 of 14 with k = 1. r = 0.15 excluded for 7 of 27 (C5, C6, N04, N11, N13, N20, N22). One interval lies wholly against the published direction: N13 Eubacterium (Charolais r -0.425, -0.689 to -0.062).
(b) Methane, r = 0.30 and r = 0.15 both excluded for 7 of 11: M1 (k = 2); N32 Roseburia, N39 Anaerostipes, M2 Succinivibrionaceae (Difford only); N38 Eubacterium, N40 Blautia, M3 total archaea (Wallace only). Two intervals lie wholly against the published direction, both in Wallace: N38 (r -0.121, -0.182 to -0.060) and N40 (r -0.062, -0.124 to -0.0005).
(c) For comparison only (no claim rests on them): the ANCOM-BC2-derived intervals of Amendment 37 exclude r = 0.30 for 17 of 27 RFI and 11 of 11 methane targets, and r = 0.15 for 5 of 27 and 11 of 11. The fixed-effect CLR intervals exclude r = 0.30 for 18 of 27 and 11 of 11, and r = 0.15 for 13 of 27 and 11 of 11; the fixed-effect intervals undercover under heterogeneity (item 2).
(d) Properties of the HKSJ interval. With k = 2 or 3 the interval uses a t on 1 or 2 df and is often nearly uninformative (T4 -0.998 to 0.990; C1 -0.997 to 0.997; T2 -0.975 to 0.977), which is why only 3 of 13 RFI targets with k >= 2 exclude r = 0.30. Where the cohort estimates agree more closely than their standard errors imply (Q below its df), HKSJ is narrower than the fixed-effect interval: C6 Butyrivibrio 0.005 to 0.097 (fixed effect -0.027 to 0.129) and M1 0.009 to 0.051 (fixed effect -0.020 to 0.080). These two HKSJ intervals exclude 0, the fixed-effect and REML-Wald intervals do not, and neither is read as an association. The four k >= 2 exclusions of r = 0.30 (C5, C6, N15, M1) also hold under the fixed-effect and REML-Wald intervals.
2. 46.2 coverage (results/late_a46/coverage_fix1/; 1,000 replicates per table and rho, seeds 46001 to 47000). (a) Per-cohort coverage averaged over targets: 0.944 to 0.966 in all 20 cohort-by-rho cells, so rule (a) passes; mean bias of r at most 0.011 in absolute value (Charolais, n = 30); type I error of the per-cohort test at alpha 0.05: Difford 0.050, Wallace 0.048, Alberta 0.048, Charolais 0.042, Nelore 0.056. (b) Pooled HKSJ coverage averaged over the 18 targets with k >= 2 (13 RFI, 5 methane) at tau = 0: 0.944 at every rho (single targets 0.916 to 0.960; lowest N15), so rule (b) passes and 46.2 passes. Under heterogeneity: tau = 0.05, 0.933 to 0.936; tau = 0.10, 0.920 to 0.921 (at least 0.90 at every rho, so no caveat is required under the rule), but 0.86 to 0.90 for the targets pooled with Alberta (C2 to C6, N15, N23), whose large n dominates the fixed part. Fixed-effect coverage at tau = 0.10: 0.65; REML-Wald: 0.82. First run: the first coverage run (results/late_a46/coverage/, kept unchanged, commit 1827bd09) reported rule (b) as failed (0.904 at rho = 0.10). The failure was a coding error, not a property of the intervals. a46_dir_of() was called with a single arm value, and ifelse() then returned the first target's published direction for every target of a table. So six targets pooled across Alberta and Charolais or Nelore (C3 to C6, N15, N23) were simulated with opposite true rho in different cohorts and scored against one truth. Fixed in lib_a46.R (commit 38a44984; 113 now stops unless every simulated sign equals the published direction, + where none, in every cohort) and rerun into coverage_fix1/. Rule (a), the per-cohort results and the 12 unaffected pooled targets are the same in both runs to Monte Carlo error. Scripts 112 and 114 call the function with one arm value per target and are unaffected.
3. 46.3 Freedman-Lane. (a) CLR, 9,999 permutations for each of the 61 target-cohort estimates (seeds 461001 to 461014, one per unit), no failed permutation fit, Monte Carlo SE of p at most 0.005; the permutation p differs from the parametric t p by at most 0.073. p < 0.05 for 12 of 61. RFI (7, each in one cohort, none in a second): in the published direction N06 Actinoplanes (Charolais, r -0.420, p 0.019) and N08 Gordonia (Charolais, r -0.372, p 0.049); against it T4 unclassified Methanomassiliicoccaceae (Charolais, r -0.550, p 0.002) and N13 Eubacterium (Charolais, r -0.425, p 0.013); no published direction C4 Ruminococcus (Nelore, r 0.337, p 0.013), C2 Succinivibrionaceae (Nelore, r 0.295, p 0.038) and C3 Fibrobacter (Charolais, r -0.392, p 0.034). Methane (5, all Wallace): in the published direction N30 Pseudobutyrivibrio (r 0.168, p 0.0001) and S1 Sharpea (r -0.171, p 0.0001), both absent or reversed in Difford (pooled I2 94%); against it N38 Eubacterium (r -0.121, p 0.0001), N42 Lachnospira (r -0.088, p 0.005) and N40 Blautia (r -0.062, p 0.049). (b) ANCOM-BC2 on the methane primary targets: two timed fits per table took 58 s (Difford) and 49 s (Wallace), projecting 0.6 h on 10 workers, so all 200 permutations per table were run (seeds 46101 to 46300; 400 fits, none failed). Freedman-Lane p, (b + 1)/(B + 1), beside the Amendment 37 within-design p recomputed the same way: Difford N32 Roseburia 0.020 (0.109), N37 Coprococcus 0.408 (0.617), others 0.69 to 0.96; Wallace N42 Lachnospira 0.005 (0.005), N37 Coprococcus 0.050 (0.055), N30 Pseudobutyrivibrio 0.104 (0.080), S1 Sharpea 0.159 (0.075), M3 0.209 (0.254), N38 0.358 (0.189), M1 0.423 (0.408), N40 0.821 (0.816). Freedman-Lane null SD of W 0.68 to 6.55 (largest Wallace S1 and N38). Calibrated W and the labels are not recomputed from these permutations; under the replication criterion a p value in one cohort cannot make a target replicate.
4. 46.4 scan (CLR OLS, Freedman-Lane, BH within table; results/late_a46/scan/). Genera tested and BH discoveries at q < 0.05, with 99,999 permutations (Nelore, Charolais) or 9,999 (16S), the smallest attainable p being 1e-5 or 1e-4 and the smallest attainable number of discoveries 1 in every table: Nelore 2,869 genera, 0 (124 with p < 0.05); Charolais mRNA 2,758, 0 (229); Alberta all-animal 91, 0 (6); Difford 104, 1 (Sphaerochaeta, r -0.125, q 0.042; 11 with p < 0.05); Wallace 104, 60 (62); Wallace depth-adjusted 104, 45 (49). Largest Wallace effects: Dialister r -0.279, Syntrophococcus -0.228, Prevotellaceae UCG-001 0.219, Butyrivibrio 0.218 (all q 0.0003). No failed fit; Monte Carlo SE of p at most 0.005. Null check, BH discoveries per Freedman-Lane-permuted trait (20 per table, seeds 480001 onwards): mean 0.05 (max 1) Nelore, 0.35 (max 7) Charolais, 0 Alberta, 0.15 (max 1) Difford, 0.05 (max 1) Wallace, 0 Wallace depth-adjusted; share of null genera with p < 0.05 0.038 to 0.054. Wallace against Difford over 80 shared genera (descriptive, no p value): Spearman of t -0.23 (-0.26 depth-adjusted), same sign for 32 of 80, and 1 genus with p < 0.05 in both with the same sign. Reading: with adequate permutation resolution the shotgun and metatranscriptome cohorts still show no genus-level association with RFI, Wallace shows many genera associated with daily methane, and these do not carry to Difford. The Charolais null replicate with 7 discoveries shows that BH in 30 animals is not fully reliable. Exploratory, as Amendment 38.
5. 46.5.1. Of the 61 Amendment 37 primary per-cohort permutation p values, 3 were 0 (Alberta N15 Selenomonas; Wallace N42 Lachnospira and M2 Succinivibrionaceae); as (b + 1)/(B + 1) with B = 200 they are 0.005. b/B reproduces every recorded p exactly. No label changes, and none can: the labels are computed from W_cal = W / max(1, SD_null), not from p_perm (results/late_a46/effect_size/a37_perm_p_recomputed.tsv). The remaining zeros in Additional file 2 belong to other versions; they are recomputed when that file is rebuilt (46.5, separate commit).
6. Execution record. Started 7:08 pm on 2026-11-12 under systemd-run (unit late-a46, MemoryMax 64G, MemorySwapMax 0, P 10, C 4); the driver checked that Amendment 46 (7ea2d3b6) and the scripts (f4b1e24c) were committed and unmodified. 14 dumps by 7:08 pm (work/a46_inputs/, not committed; animals and df equal to the primary fits); ANCOM-BC2 timing and decision by 7:10 pm; 112 done 7:10 pm; 113 (first run) 7:19 pm; 114 7:23 pm; ANCOM-BC2 Freedman-Lane fits 7:45 pm (400 files); summary and end 7:45 pm. First-run results and logs committed as 1827bd09. Sign fix 38a44984; 113 rerun under unit late-a46-cov from about 9:23 pm to 9:37 pm (logs/late_a46/113_coverage_fix1.log), committed as 1d9596ad. No script was edited while it ran, and no output was overwritten.
7. 46.5 reporting (no new fit). Additional files 2 and 3 rebuilt (commit ba17f848): the 17 permutation p values of 0 are now (b + 1)/(B + 1), 282 values converted in all; "pre-registered classification" replaced by "pre-specified classification (the plan was not registered with a third party)"; published direction and stratum filled in for the CLR rows; the Amendment 46 results added as sheets; no label and no row count changed. Additional file 3 is now built by script 116 from docs/DEVIATIONS.md and this plan. Wallace farms (script 117, results/late_a46/wallace_farms/, commit 1d2917c6): of the 29 genera of Amendment 40, all keep their sign in every leave-one-farm-out refit and 17 also stay above the full-data null 95th percentile, but only 4 have the same sign in all seven separately fitted farms (9 in every farm where they could be fitted), median I2 83% (0 to 98), and 4 have a farm with a significant estimate in the opposite direction; the README sentence "consistently across its seven farms" was corrected (commit 80b40462). Figures (46.5.7): taxon names in italics in Figures 2, 3b and 5; Figure 2 gains the k column and the band label "r >= 0.30 benchmark". By decision on 12 November 2026, after this amendment's results had been seen, Figure 2 shows the CLR partial r with HKSJ intervals (k = 1: the cohort's own interval), the estimand on which the exclusion statements rest, instead of the ANCOM-BC2-derived intervals, which stay in Additional file 2; its effective-n column, which described the ANCOM-BC2-derived intervals, is dropped. Figure 4 shows permutation p as (b + 1)/(B + 1) and labels the pooled Difford g per day with Wallace per kg intake row an exploratory comparison of different outcomes; Figure 5 gives the Wallace against Difford correlation without a p value. Figure 1 was redrawn (script 111): every text is at least 8 pt at 170 mm (the script measures each text against its space and stops on any overflow), the cohort cards became a table, panel d now describes the CLR partial r with HKSJ intervals and the coverage check, and panel e lists the Freedman-Lane permutation and the spike-in among the analyses run after the primary results.
8. Evidence ledger and overlap audit (review items A1 and A4; script 118, results/late_a46/ledger/, sheets in Additional file 1; no new fit). Evidence categories of the testable targets: RFI 18 matched claims (rumen, RFI, published direction), 1 published claim without direction (T3), 6 candidate taxa without a single source claim (C1 to C6) and 2 cross-site transfers (fecal claims N23 and N28 tested in rumen); methane 3 matched claims (M1, M2, S1), 1 claim without direction (M3) and 7 cross-phenotype transfers (Nelore residual methane claims tested against daily output). Overlap audit, per target and cohort: 60 independent tests; 16 Nelore-set targets not tested in their discovery cohort; Wallace M2 re-analysis, sensitivity pooling only; two possible overlaps, Wallace farm SE1 for M1 (sensitivity without SE1 on file) and up to 48 Li et al. discovery animals in Alberta, which affect no estimate because no Li target has a tested feature in the Alberta tables.

**Amendment 47 (2026-11-13, committed before any of it was run; written after all primary, late and Amendment 46 results had been seen): one interval rule chosen by per-target coverage, decision-level labels under the CLR estimand, null-scan calibration, and the sensitivity statements under the CLR estimand.**

**Timing.** Written after every primary, late and Amendment 46 result had been seen, in response to a second external review of the submission draft (13 November 2026). Every output is a late analysis, written only to `results/late_a47/`, with logs in `logs/late_a47/`. Nothing in `results/` is overwritten. One dump is added to `work/a46_inputs/` (never committed) through a new A47 hook in 81. Figure 2 and Additional file 2 are regenerated afterwards (47.5), and git keeps the earlier versions. This text and its rules are committed before any script for it is run. The draft sent from the review chat is reconciled with the committed Amendment 46; the differences are marked "Reconciliation" below.

**Why.** The review found five points, and the files on record confirm each of them:
1. **Coverage was averaged.** Rule (b) of 46.2 covered the zero-heterogeneity scenario only, averaged over the 18 targets with k >= 2. At tau = 0.10 it required only a caveat, and only if the average fell below 0.90. Per target at tau = 0.10 (results/late_a46/coverage_fix1/pooled_target.tsv), HKSJ coverage was 0.86 to 0.90 for the seven targets pooled with Alberta: C2 0.865 to 0.871, C3 0.860 to 0.865, C4 0.860 to 0.865, C5 0.887 to 0.888, C6 0.856 to 0.861, N15 0.884 to 0.891 and N23 0.900 to 0.901 across rho. At rho = 0.30 it was C5 *Prevotella* 0.888, C6 *Butyrivibrio* 0.856 and N15 *Selenomonas* 0.891, the three multi-cohort RFI targets reported as excluding r = 0.30.
2. **HKSJ was used inconsistently.** Narrow HKSJ intervals (C6 0.005 to 0.097; M1 0.009 to 0.051; Amendment 46 result, item 1(d)) were accepted for excluding benchmarks but not read as associations.
3. **The replication labels were never re-derived under the 46.1 estimand.**
4. **The null check measured the wrong quantity.** Under a complete null, the FDR equals the probability of any rejection. The share of the 20 null replicates with at least one BH discovery (results/late_a46/scan/null_check.tsv) was:
   - Nelore 1;
   - Charolais 1 (that replicate had 7 discoveries);
   - Alberta 0;
   - Difford 3;
   - Wallace 1;
   - Wallace depth-adjusted 0.
   Twenty replicates are too few to estimate it.
5. **Two sensitivity statements rest on the ANCOM-BC2 analysis:** the four-cohort canonical exclusions (Amendment 43 result) and the depth-adjusted scan count of 14 (Amendment 41 result, item (c)).
6. **Reconciliation (found when checking the draft against 113_a46_coverage.R).** The 46.2 generator added the permuted CLR residual to the standardized trait residual without residualizing it on the covariates. The covariate residual of x* then contains a slightly shortened noise vector, so the population partial correlation of x* differs slightly from rho, most in the smallest cohort. 47.1 measures the difference and uses a corrected generator.

**What does not change.** The replication criterion (Section 10, Amendments 14 and 14b) is unchanged, and so are the Amendment 37 primary labels and every Amendment 46 result file. The Amendment 46 HKSJ intervals stay on file; the 47.1 intervals are added beside them.

**47.1 One interval rule, chosen by coverage.**
*Methods.* For every target tested in two or more cohorts, the CLR per-cohort estimates (Fisher z = atanh(r), v = 1/(df - 1); results/late_a46/effect_size/cohort_estimates.tsv) are pooled with four methods:
- (i) HKSJ (metafor test = "knha", the current method);
- (ii) modified Knapp-Hartung (test = "adhoc": the Knapp-Hartung scale factor q is replaced by max(1, q), so the adjusted SE is never below the unadjusted one);
- (iii) REML-Wald (test = "z");
- (iv) fixed effect.

Methods (i) to (iii) share one REML fit; DerSimonian-Laird is used if REML fails, and that fallback is recorded. Methods (i) and (ii) use a t on k - 1 df. The intervals are computed in closed form from that fit and checked against metafor's knha, adhoc and z output on the real data; the run stops if any differs by more than 1e-8. HKSJ must also reproduce the Amendment 46 intervals. A fit that fails under both REML and DL counts as a failure: it is recorded and counted as not covering, never replaced. Pooled estimates do not change, and single-cohort targets keep the cohort's own interval.

*Check 1, pooling alone.* For each distinct cohort configuration (the df vector of the cohorts pooled for a target), simulate theta_i ~ N(mu_z, tau^2) and z_i ~ N(theta_i, 1/(df_i - 1)), with mu_z = atanh(mu). Coverage is scored against mu_z (tanh(mu_z) on the r scale), never against the mean of the cohort correlations. This is done for:
- the configurations of the primary pooling (18 targets: 13 RFI and 5 methane);
- reported only, the four-cohort RFI configurations of 47.4.

Replicate b uses seed 4710000 + b and draws every configuration and cell in a fixed order.

*Check 2, end to end.* The 46.2 simulation is repeated on each cohort's real trait, covariates and design groups, with one change. The permuted standardized CLR residual is first residualized on the covariates and rescaled to the length of t_r, and only then is x* = rho_c t_r + sqrt(1 - rho_c^2) e formed. The covariate residual of x* is thus a combination of two vectors of equal length, both orthogonal to the covariates, and its population partial correlation is rho_c.

Before the run, a verification is made for every table and target at rho_c = ±0.15 and ±0.30. The population partial correlation is estimated over 20,000 permutations (seed 4729000 + table index) as the mean of <M_Z x*, t_r> divided by the square root of the product of the mean squared lengths. It must lie within 0.005 of rho_c, or the run stops. The same quantity is reported for the 46.2 generator.

Cohort-specific rho_c = tanh(mu_z + tau z_ic), with z_ic ~ N(0, 1) per target, cohort and replicate. One within-group permutation per table and replicate is shared by all cells. Seeds are 4720000 + b, shared by all tables, so that replicate b of every cohort enters pooled interval b. Coverage is scored against mu_z.

*Grid.*
- mu (r scale): 0, ±0.10, ±0.15, ±0.20 and ±0.30, both signs for every target (the A46 grid had no 0.15 and one sign);
- tau (Fisher-z scale): 0, 0.05, 0.10 and 0.20;
- every configuration (Check 1) and every target with k >= 2 (Check 2);
- B = 1,000 per cell.

In a selection cell (below) where any method's coverage lies within 2 MCSE of 0.93, both checks extend that cell to B = 5,000 (replicates 1,001 to 5,000, same seeding), and that cell is decided at 5,000.

*Outcomes, per target or configuration, cell and method (not averaged).*
- coverage with MCSE;
- bias of the pooled estimate (z and r scale);
- median interval width (z scale);
- failed fits and DL fallbacks;
- the false benchmark exclusion rate: for delta = 0.15 and 0.30, in the cells where the true effect reaches delta, the share of replicates in which the interval excludes delta. "Reaches delta" means published direction x mu >= delta for directed targets, and |mu| >= delta, under the magnitude rule, for targets without a direction. Check 1 reports both the positive-direction and the magnitude version for each configuration.

Per-cohort coverage of the k = 1 intervals under the corrected generator is reported as in 46.2.

*Selection rule, fixed now.*
- **Selection cells:** tau = 0, 0.05 and 0.10, every mu, every configuration of the primary pooling (Check 1) and each of the 18 targets with k >= 2 (Check 2).
- **Passing a cell:** a method passes a cell if coverage + 2 MCSE >= 0.93, where MCSE = sqrt(c(1 - c)/B) at the final B and failed fits count as not covering. Conservative coverage is acceptable, and its cost in width is reported.
- **Qualifying:** a method qualifies if it passes every selection cell of both checks.
- **Choosing:** if several qualify, the one with the smallest median, over the Check 2 selection cells, of the per-cell median z-width is chosen.
- **If none qualifies:** the multi-cohort exclusions are reported as descriptive only, and 47.2 uses modified Knapp-Hartung, labelled descriptive.
- **Scope:** the chosen method applies to every target with k >= 2, both for association statements (pooled p, interval excluding 0) and for exclusion statements. Nothing is chosen target by target. tau = 0.20 and the four-cohort configurations are reported but are not part of the rule.
- **Reconciliation:** the draft limited the rule to configurations "that support a claim". It is applied to every k >= 2 configuration here, because which targets support a claim depends on the method being chosen.

*Exclusion logic, stated in the paper.*
- Published positive direction: delta is excluded if U < delta.
- Published negative direction: the interval is oriented first, [L+, U+] = [-U, -L], and delta is excluded if U+ < delta.
- No published direction: a magnitude of delta is excluded only if L > -delta and U < delta.

This is the a46_bound rule of Amendment 46. Every count is labelled pointwise, because BH does not adjust these claims. Counts are split into single-cohort vs pooled and directional vs magnitude, at delta = 0.30 and 0.15 in both arms; the RFI statements use 0.30 and the methane statements 0.15. Intervals describe the average effect across cohorts, not the effect in any one herd. No prediction-interval claims are made.

*Diagnostic expectation, from the reviewer's reconstruction (not a result).* Under modified Knapp-Hartung:
- the clade ratio (-0.285 to 0.339) and *Selenomonas* (-0.460 to 0.506) would lose their exclusions;
- *Butyrivibrio* and *Prevotella* would keep the magnitude exclusion at 0.30 but not at 0.15.

If so, every benchmark exclusion except those two rests on a single cohort, and that is reported as found.

**47.2 Decision-level replication under the CLR estimand (sensitivity).** The per-cohort input is the 46.1 CLR estimates (OLS t and df). Classification follows Amendments 14b and 14d (classify_set in lib_replication.R), with one change: every pooled estimate with k >= 2, including every leave-one-cohort-out pool with k >= 2, uses the p and interval of the 47.1 method. A k = 1 estimate uses the OLS t p, whose type I error at alpha 0.05 was 0.042 to 0.056 in 46.2.

The steps run in order: pooling, BH within each target set with the Section 8 family sizes (untestable targets entering with p = 1), the published-direction check, then leave-one-cohort-out. Target sets, testability and BH families are those of 96_clr_compare.R. Labels use the categories of the primary analysis and are reported target by target beside the Amendment 37 primary label and the Amendment 42 CLR label. A sensitivity column uses the 46.3 Freedman-Lane p in place of the t p for k = 1 estimates.

As a check, the same classification with REML-Wald pooling must reproduce the Amendment 42 CLR labels on file (results/clr_pooled/), or the script stops. The Amendment 37 labels stay the primary, historical analysis.

**47.3 Null-scan calibration at an adequate replicate count.** For each of the six 46.4 tables, there are 200 outer null replicates. Each is a Freedman-Lane-permuted trait (trait residuals permuted within design groups; covariate residual M_Z P r_x), scanned exactly as in 46.4: CLR OLS, the same genera, 99,999 or 9,999 inner Freedman-Lane permutations, and BH within the table.

Seeds are 4730000 + 1000 x (table index) + replicate, with the inner permutations continuing the same stream. Three things are reported per table:
- the proportion of replicates with at least one BH rejection at q < 0.05 (the FDR under the complete null), with a Clopper-Pearson 95% CI;
- the distribution of discovery counts, separately;
- the share of null p values below 0.05.

*Projected run time.* Replicate 1 of every table is timed first, and the projected wall time for 200 is written to results/late_a47/null_scan/projection.txt before the rest runs. If it exceeds 48 h for a table, that table runs the largest replicate count that fits in 48 h on its cores, and the count is written to the same file before it runs. The 20 Amendment 46 replicates are kept and are not pooled with these.

**47.4 Sensitivity statements under the CLR estimand.**
(a) **Four-cohort RFI pooling.** Wallace RFI NRC is the Amendment 43 table:
- 1,004 cows;
- model farm + parity + dim + RFI NRC standardized within farm;
- 200 within-farm permutations on file.

It is estimated under the 46.1 CLR estimand from a dump made by 81 with A47=1 TRAIT=rfi_nrc. Its df must equal Amendment 43's 993. It is pooled with the three-cohort CLR estimates for the targets it adds to (C1 to C6, T5, N13, N15 and N23, cross-site where they were). The 47.1 method is used, with the other three methods beside it. The script reports:
- the canonical-target (C1 to C6) exclusions;
- the other targets;
- labels as in 47.2;
- the coverage of the four-cohort configurations from both 47.1 checks.

This is a sensitivity only, as in Amendment 43.

(b) **Depth adjustment, stated by estimator, with no new fit.** Wallace genera at q < 0.05:
- 60 to 45 under the CLR Freedman-Lane scan (46.4);
- 28 to 14 under the per-genus ANCOM-BC2 scan (Amendment 41 result, item (c)).

**47.5 Reporting and release (no new fits).**
- State the 46.2 pass rule exactly as committed, including that it covered the zero-heterogeneity scenario only, and report per-target coverage.
- Table 2 note: replace "zero to a few genera at q < 0.05" with the 47.3 probability of any rejection under the null.
- Figure 2 is regenerated with the chosen method's intervals (k = 1: the cohort's own interval). Additional file 2 gains the Amendment 47 sheets.
- Replace the precursor AMENDMENT_46.md in Box with the committed Amendment 46 text, keeping the precursor, dated, in the archive.
- Update the README headline counts once the Amendment 47 numbers are final.
- Tag v1.0.2-submission only after the text, figures, Additional files and cover letter are checked against one manifest.

Scripts:
- lib_a47.R (shared functions);
- 120_a47_intervals.R (47.1);
- 121_a47_labels.R (47.2, 47.4);
- 122_a47_null_scan.R (47.3);
- 123_a47_run.sh (driver, under systemd-run with MemoryMax and MemorySwapMax=0);
- the A47 hook in 81 (Wallace RFI NRC dump only).

Outputs go only to results/late_a47/.

**Amendment 47 addendum (2026-11-13, committed before any part of Amendment 47 was run; no Amendment 47 script had been committed or run).** A review of the committed text (forwarded the same day) asked that the rules be fixed so that the run leaves nothing to choose. The following items replace the corresponding parts of Amendment 47; everything else stands.

1. **One candidate, not a selection.** REML with modified Knapp-Hartung (metafor test = "adhoc") is the designated procedure. HKSJ, REML-Wald and fixed effect are computed beside it as comparators only, and no method is chosen by its results.
   - Reason: the Amendment 46 output on file already shows that HKSJ (0.856 to 0.900 for the seven targets pooled with Alberta), REML-Wald (0.82 averaged) and fixed effect (0.65) fall short at tau = 0.10. A selection among the four would therefore not have been open, and a fresh-seed confirmation of a selected method becomes unnecessary.
   - **Validation rule (exact).** A cell passes if c + 2 sqrt(c(1 - c)/B) >= 0.93, where c is the coverage at the final B and failed fits count as not covering. A cell at B = 1,000 with |c - 0.93| < 2 MCSE is extended to B = 5,000, and the same inequality decides it at 5,000. There is no further extension, and no tie-break is needed.
   - **Validated range.** Modified Knapp-Hartung is validated if it passes every cell with tau <= 0.10, at every rho, in Check 1 (every configuration of the primary pooling) and in Check 2 (each of the 18 primary targets with k >= 2).
   - **If it is not validated:** every pooled (k >= 2) exclusion and association statement is reported as descriptive. 47.2 is then still computed with modified Knapp-Hartung and labelled descriptive. No other method takes its place.
2. **Notation.** The grid is set on the correlation scale as rho (0, ±0.10, ±0.15, ±0.20, ±0.30); mu = atanh(rho) is the Fisher-z value that the pooled interval estimates and is scored against.
   - Methods (i) to (iii) share one REML model: the same point estimate, and different intervals and p values.
   - The fixed-effect comparator uses different weights, so its point estimate can also differ. "Pooled estimates do not change" in 47.1 refers to (i) to (iii) only.
3. **Higher heterogeneity.** The grid is extended to tau = 0, 0.05, 0.10, 0.20 and 0.30, giving 45 cells per configuration.
   - Stored REML estimates of tau reach about 0.25 to 0.32 for some targets with k = 2 (T5, T4, C1), so the validated range alone is not enough for every target.
   - **Rule, per pooled target:** let tau_req be the smallest grid value >= max(0.10, tau-hat), capped at 0.30. The target's pooled statement under modified Knapp-Hartung stands only if its configuration (Check 1) and the target itself (Check 2) pass every cell with tau <= tau_req. Otherwise the statement is reported as descriptive, with tau-hat and the coverage at which it failed.
   - A target with tau-hat > 0.30 is marked "heterogeneity beyond the simulated range" and is descriptive.
   - Validation is described as covering tau up to 0.10 for the procedure, and up to tau_req for each target, never as general.
4. **Every configuration used in a claim is evaluated.** Check 1 and Check 2 also include, with the same pass criterion and as part of no global rule:
   - (a) the four-cohort RFI configurations of 47.4;
   - (b) every leave-one-cohort-out configuration with k >= 2 that 47.2 uses (from the primary and the four-cohort pooling).

   A label or statement that rests on a configuration failing at tau <= 0.10 is marked "configuration not validated".

   47.2 decisions are spelled out as follows:
   - (i) **One remaining cohort.** A leave-one-out analysis that leaves one cohort uses that cohort's OLS t p and its own interval; at k = 2, each cohort alone must therefore be significant (Amendment 14b, item 5).
   - (ii) **BH in leave-one-out.** BH is recomputed within each leave-one-out analysis over the same family (Section 8 family size). Targets that do not contain the left-out cohort keep their full pooled p, and untestable targets enter with p = 1.
   - (iii) **Unavailable targets.** Targets with no estimate, or untestable under Amendment 14, enter every BH family with p = 1.
   - (iv) **Targets without a published direction.** T3, C1 to C6 and M3 cannot meet criterion 1. Under Amendment 14d it is replaced by sign agreement of the pooled estimate and every leave-one-out estimate, and their labels carry "(direction not stated)". They cannot be "opposite sign". Their exclusions are magnitude exclusions, not contradictions of a published association.
5. **Null scan.** 200 replicates per table give a diagnostic, not proof of calibration. If, for a table, the Clopper-Pearson 95% CI from 200 replicates contains both 0.05 and 0.10, that table is extended to 1,000 replicates, provided the projected time is within 48 h. The extension uses replicates 201 to 1,000 with the same seeding, and the projection is written before it runs. The extended estimate is then reported with its CI. Otherwise the table stays at 200.
6. **Workload.** The projection is computed by the scripts from timed fits, not from the handoff's estimate of 12 cells:
   - 9 rho x 5 tau = 45 cells;
   - both checks;
   - every configuration and leave-one-out configuration;
   - any extension to 5,000 replicates.

**Amendment 47 addendum 2 (2026-11-13, after the first launch stopped at the 47.1 generator check; nothing past that check had run).**
1. **What happened.** The driver started at 1:52 pm (plan f9cb173e, scripts 7e37cc6f). The Wallace RFI NRC dump was made (1,004 cows, 452 features, df 993, as Amendment 43), and 120 then stopped at its pre-specified generator check. No coverage, interval, label or null-scan result was computed.
   - The check found the corrected generator outside the 0.005 tolerance in Charolais only: genus table up to 0.054 (N15), phylum 0.019, family 0.015, species 0.005. It was within 0.003 everywhere else, with MCSE at most 0.0014.
   - The deviation had the same sign at +rho_c and -rho_c, so the permuted noise was correlated with the trait on average. The 46.2 generator had the same deviation, to the same digits.
2. **Cause.** Charolais is fitted with the additive model diet + year + RFI class, but permuted within diet x year cells (Amendment 46 dumps; perm_by diet, year). The model residual is orthogonal to the main effects but not to the cells. A within-cell permutation keeps each cell's mean residual, and the trait residual also differs between cells, so the permuted noise keeps a systematic correlation with the trait.
   - In every other cohort the permutation groups are model terms (Nelore diet, Alberta diet, Difford herd x batch groups within herd, Wallace farm), so their cell means are zero and the problem does not arise.
   - The Amendment 46 coverage check (46.2) for Charolais was therefore run with a generator whose true partial correlation differed from the stated rho by up to about 0.05 for some targets. Its averaged per-cohort result (rule (a)) is recorded as affected. It is restated from the 47.1 Check 2 per-cohort coverage under the corrected generator.
3. **Fix.** Before it is permuted, the standardized CLR residual is centred within the permutation groups and restandardized; the rest of the corrected generator is unchanged. For cohorts whose groups are model terms this changes nothing (the centring removes means that are already zero). The 46.2 generator stays as the comparison column of generator_check.tsv. The 0.005 tolerance and every other rule are unchanged.
4. **Record.** The stopped run's files are kept, unchanged, in results/late_a47/intervals_run1_generator_stop/ (generator_check.tsv, projection.txt) and logs/late_a47/run1_generator_stop/, and are committed before the rerun. The rerun writes to results/late_a47/intervals/ as planned. The Wallace RFI NRC dump is reused (it is identical, and the driver does not overwrite a dump).
5. **Scope.** The Freedman-Lane tests (46.3, 46.4, 47.3) permute the trait residual within the same cells. They keep the cell means of the trait, so they test association within cells. That is a property of those tests as specified, not a generator error, and it is stated where the Charolais permutation results are reported. No other analysis changes.

**Amendment 47 result (2026-11-13; late analysis, run after all primary, late and Amendment 46 results were seen; scripts lib_a47.R, 120 to 124 and the A47 hook in 81; results/late_a47/, manifest results/late_a47/manifest_a47.tsv).** The replication criterion and the Amendment 37 primary labels are unchanged, and no target is replicated in any version.
1. **Execution.**
   - The first launch at 1:52 pm (plan f9cb173e, scripts 7e37cc6f) stopped at the 47.1 generator check (addendum 2; files in results/late_a47/intervals_run1_generator_stop/, commit 288a867c).
   - The rerun ran from 2:05 pm to 2:33 pm under systemd-run (unit late-a47, MemoryMax 64G, MemorySwapMax 0, C 30; plan 08fe47a9, fixed 120 fd736062): 120 done 2:25 pm, 121 2:25 pm, 122 2:33 pm.
   - Results were committed as e9f91e5d and the manifest (305 rows) as f3b77913. No script was edited while it ran, and no output was overwritten.
2. **Generator (47.1).**
   - Corrected generator: largest |population partial r - rho_c| over all tables and targets 0.0026 (tolerance 0.005; MCSE at most 0.0014).
   - 46.2 generator: Charolais 0.054, Nelore 0.005, Difford 0.003, Alberta 0.001, Wallace 0.001.
   - Per-cohort coverage of the k = 1 intervals under the corrected generator, averaged over targets, range over rho: Alberta 0.954 to 0.963, Charolais 0.945 to 0.955, Difford 0.949 to 0.958, Nelore 0.947 to 0.957, Wallace 0.951 to 0.960. 46.2 rule (a) restated therefore passes.
   - Type I error at alpha 0.05: 0.046 to 0.054.
3. **Validation (47.1).** (13 configurations + 75 pools) x 45 cells = 3,960 tasks at B = 1,000; 586 cells were within 2 MCSE of 0.93 and were extended to 5,000.
   - **Modified Knapp-Hartung** passes all 135 Check 1 and all 486 Check 2 rule cells (lowest coverage 0.975 and 0.966), so it is validated.
   - **Comparators, under the same rule:**
     - HKSJ 115 of 135 and 379 of 486 (lowest 0.858 and 0.841; C3 *Fibrobacter* at rho 0.30, tau 0.10);
     - REML-Wald 63 and 271 (0.720, 0.730);
     - fixed effect 58 and 221 (0.441, 0.452).
   - **Per target:** 17 of the 18 pooled primary targets pass up to their tau_req. C1 *Methanobrevibacter* (tau-hat 0.318) lies beyond the simulated range and is descriptive. All 15 primary leave-one-out pools pass at tau <= 0.10.
   - **Four-cohort pools:**
     - 5 of 10 pass at tau <= 0.10. The four-cohort configuration of C2 to C6 covers only 0.902 to 0.906, so those pools are descriptive.
     - C1 (k = 3) fails at its tau_req of 0.20.
     - T5, N13, N15 and N23 are validated.
   - The closed forms match metafor to 4e-15, and HKSJ reproduces the Amendment 46 intervals.
4. **Intervals and exclusions (modified Knapp-Hartung; pointwise, not adjusted by BH).**
   - **RFI:** r = 0.30 is excluded for 8 of 27 targets.
     - Pooled: C5 *Prevotella* (-0.163 to 0.177) and C6 *Butyrivibrio* (-0.120 to 0.219). Both are magnitude exclusions, because neither target has a published direction.
     - Single cohort (Charolais): N02, N04, N11, N13, N20, N22.
   - **RFI:** r = 0.15 is excluded for 5 (N04, N11, N13, N20, N22), all single cohort.
   - **Methane:** r = 0.15 (and 0.30) is excluded for 6 of 11, all single cohort: M2, N32, N39 (Difford) and M3, N38, N40 (Wallace).
   - **Lost relative to the Amendment 46 HKSJ intervals:**
     - N15 *Selenomonas* (HKSJ -0.153 to 0.211, modified KH -0.460 to 0.506);
     - M1, the clade ratio (0.009 to 0.051 becomes -0.285 to 0.339);
     - C5 and C6 at r = 0.15.
   - **Intervals excluding 0:** 4, all single cohort: RFI N06 *Actinoplanes* and N13 *Eubacterium* (Charolais); methane N38 *Eubacterium* and N40 *Blautia* (Wallace). No pooled interval excludes 0 (under HKSJ, C6 and M1 did).
   - Every benchmark exclusion except C5 and C6 therefore rests on a single cohort.
5. **47.2 labels under the CLR estimand.**
   - RFI, 27 testable: not replicated 20, not replicated (direction not stated) 7, identical to Amendment 37 and Amendment 42.
   - Methane, 11 testable: not replicated 9, not replicated (direction not stated) 1, opposite sign 1. The opposite-sign target is N38 *Eubacterium* (Wallace only, r -0.121, q 0.004); its Amendment 37 label is not replicated, and it is opposite sign as under Amendment 42.
   - With the Freedman-Lane p for k = 1, the labels are identical.
   - REML-Wald pooling reproduced all 117 Amendment 42 CLR label rows.
   - One label rests on a configuration that is not validated: C1, not replicated (direction not stated).
6. **47.3 null scan.** 200 null replicates per table; P(any BH rejection at q < 0.05) with Clopper-Pearson 95% CI and the discovery counts:

   | Table | P(any rejection), 95% CI | Discovery counts (count:replicates) |
   |---|---|---|
   | Nelore | 5/200 = 0.025 (0.008 to 0.057) | 0:195; 1:3; 2:1; 313:1 |
   | Charolais | 5/200 = 0.025 (0.008 to 0.057) | 0:195; 1:3; 5:1; 20:1 |
   | Alberta | 6/200 = 0.030 (0.011 to 0.064) | 0:194; 1:4; 3:1; 6:1 |
   | Difford | 8/200 = 0.040 (0.017 to 0.077) | 0:192; 1:7; 4:1 |
   | Wallace | 9/200 = 0.045 (0.021 to 0.084) | 0:191; 1:4; 2:2; 3:1; 4:1; 9:1 |
   | Wallace depth-adjusted | 4/200 = 0.020 (0.005 to 0.050) | 0:196; 1:4 |

   No CI contains both 0.05 and 0.10, so no table was extended. When BH rejects under the null it can reject many genera, so a discovery count is not a measure of signal.
7. **47.4.**
   - (a) **Four-cohort RFI.** Wallace RFI NRC under CLR has 1,004 cows, df 993 and 10 targets. With four cohorts and modified Knapp-Hartung:
     - the canonical targets exclude r = 0.30 for 5 of 6 (C2 to C6) and r = 0.15 for 3 (C3, C5, C6), but these are descriptive (configuration coverage 0.902 to 0.906);
     - C1 is -0.489 to 0.448;
     - T5, N15 and N23 exclude 0.30 (validated); N13 does not;
     - 0 targets are replicated.

     The Amendment 43 statement that all six canonical targets exclude r = 0.3 rested on ANCOM-BC2-derived intervals and is replaced by this result.
   - (b) **Depth adjustment.** Wallace genera at q < 0.05: 60 to 45 under CLR Freedman-Lane, and 28 to 14 under the per-genus ANCOM-BC2 scan.
8. **47.5 reporting.**
   - Figure 2 is redrawn with the modified Knapp-Hartung intervals (script 102, which requires the 47.1 validation and stops if a descriptive pooled interval would be drawn as an exclusion).
   - Additional file 2 gains the A47 sheets (script 104), and its A46 notes now say that the A46 HKSJ intervals are superseded.
   - The committed Amendment 46 text is supplied for Box as AMENDMENT_46_committed.md.

**Amendment 48 (2026-11-17, committed before any of it was run; written after all primary, late, Amendment 46 and Amendment 47 results had been seen): seven-claim evidence, ANCOM-BC2 configuration and filtered calibration, harmonized dairy comparison, farm random effects, transformation and influence sensitivity, power and attenuation, mapping confidence, clade-ratio robustness, and an analysis classification table.**

**Timing.** Written after every result in Amendments 15 to 47 had been seen, in response to a pre-submission review by the corresponding author (A. Goswami, 16 November 2026; assessment in Box, 07_Revision_A46). Every output is a late analysis, written only to `results/late_a48/`, with logs in `logs/late_a48/`. Nothing in `results/` is overwritten. Dumps that the existing hooks in 21, 65 and 81 write to `work/` are never committed. This text and its rules are committed before any script for it is run. Scripts are numbered from 128. Every result is reported whatever it shows. No analysis in this amendment is repeated with different settings to change a result; any further change needs a new amendment.

**Why.** The review asked whether the replication result reflects real disagreement between populations or a lack of precision, and whether the methodological criticism of ANCOM-BC2 depends on our configuration. Points it raised that the files confirm:
1. Only 7 of the 21 matched claims were testable in two or more independent cohorts (T2, T4, T5, T6, N15, S1, M1), and their evidence is reported only through pooled labels.
2. The ANCOM-BC2 false-positive proportions in Table 2 count raw nominal p < 0.05 per genus. ANCOMBC 2.4.0 ran its pseudo-count sensitivity analysis by default (pseudo_sens = TRUE), but the passed_ss filter that the package recommends before calling a taxon differential was not applied.
3. The Wallace vs Difford comparison (Fig. 5) uses each cohort's own feature space and CLR reference, with no per-genus uncertainty.
4. The Wallace farm analysis gives leave-one-farm-out stability and per-farm estimates, but no random-effects summary or prediction interval.
5. The CLR estimand fixes the pseudo-count at 0.5 and one reference. Six benchmark exclusions rest on 30 Charolais animals, and three are within 0.01 of r = 0.15.
6. Power is reported as detection of design contrasts and planted effects, not as the smallest effect each cohort could detect, and not against the published effects where those exist.

**What does not change.** The replication criterion (Section 10, Amendments 14 and 14b), the Amendment 37 primary labels, the Amendment 47 CLR labels, the designated modified Knapp-Hartung (mKH) interval procedure and every existing result file. Nothing here sets or changes a replication label. Secondary criteria (48.1) are reported beside the labels and are never called replication.

**48.1 Seven-claim evidence table.**

*Scope.* The matched claims with k_independent >= 2 in the evidence ledger: RFI T2, T4, T5, T6, N15; methane S1, M1. Script 128.

*Per cohort.* n, df; CLR partial r with 95% Fisher interval, parametric p and the Freedman-Lane p already on file (results/late_a46/effect_size/cohort_estimates.tsv); calibrated ANCOM-BC2 W, r with 95% interval and permutation p (Amendment 37 files; for M1 the calibrated linear model of the log ratio); the minimum detectable r at 80% power, two-sided alpha 0.05, tanh(2.8016 / sqrt(df - 1)).

*Pooled.* mKH r and interval, tau-hat, I-squared and Cochran's Q p (CLR); the Amendment 37 pooled r, q and label; fixed-effect r and p, labelled as a comparator.

*Reason for no replicated label.* Coded from the Section 10 conditions, all that apply: pooled q >= 0.05; pooled sign against the published direction; leave-one-cohort-out condition fails.

*Pattern (CLR, fixed now; first rule that applies).*
- A. Support in one cohort only: at least one cohort interval excludes 0 in the published direction and at least one does not.
- B. Against the published direction: every cohort estimate has the sign opposite to the published direction.
- C. Bounded: every cohort interval excludes r = 0.15 in the published direction.
- D. Discordant: cohort estimates differ in sign.
- E. Consistent, inconclusive: every other case.

The same pattern is computed under calibrated ANCOM-BC2 and reported beside it. Disagreement between the two estimators is reported per claim.

*Secondary criteria, reported only.*
- S-a, nominal single-cohort support: at least one independent cohort with p < 0.05 in the published direction (Freedman-Lane p for CLR, permutation p for calibrated ANCOM-BC2), and a pooled estimate in the published direction.
- S-b, fixed-effect support: fixed-effect pooled p < 0.05 in the published direction.

Each is applied per estimator and reported as "nominal support under a secondary criterion", never as replication.

*Directional concordance.* The share of cohort estimates with the published sign, with an exact binomial test against 0.5, per estimator, for the seven claims. The same is computed for every independent target-cohort test with a published direction across all 38 targets.

*Outputs.* `results/late_a48/seven/seven_claims.tsv`, `concordance.tsv`; forest plot `fig_seven_claims.pdf` (per-cohort CLR and ANCOM-BC2 intervals, mKH pooled, r = 0.15 and 0.30 marked, oriented to the published direction).

**48.2 ANCOM-BC2 configuration and filtered calibration.**

*(a) Audit.* For scripts 20, 21, 65, 81 and 90, print the full ancombc2() call as executed, with every argument resolved to its value (defaults included), and the ANCOMBC version from sessionInfo. Write `results/late_a48/ancombc2/config.tsv`. Check that the labels and pooled q values use the parametric p of the calibrated W and not the 200-permutation p, and record which. Script 129.

*(b) Filtered null.* For each of the five primary tables (Nelore genus, Charolais mRNA genus, Alberta all-animal genus, Difford bacterial, Wallace prokaryotic), first check whether at least 20 saved within-design permutation fits kept the full ANCOM-BC2 result with the passed_ss column for the trait term. If they did, use the saved fits. If not, run 50 new within-design permutations per table (seeds 4801001 to 4801050, the Amendment 37 design groups) with the primary call unchanged, keeping the full result. Per shuffle, record:
- the share of genera with p < 0.05 (as Table 2);
- the share with p < 0.05 and passed_ss TRUE;
- the number with BH q < 0.05;
- the number with diff_robust TRUE (q < 0.05 and passed_ss).

Per table, report the median and range of each over shuffles, P(any q < 0.05) and P(any diff_robust) with Clopper-Pearson 95% intervals, and how many saved or new fits were used.

*(c) Structural zeros, Charolais only.* The binary RFI class is the one trait for which structural-zero detection is defined. Refit the real Charolais genus table with group = RFI_class and struc_zero = TRUE, other arguments as the primary call. Report the taxa flagged as structural zeros and any change in the target estimates. This is a sensitivity analysis only and sets nothing.

*(d) Reading, fixed now.*
- If the median filtered rate (p < 0.05 and passed_ss) is at most 0.07 in all five tables, the paper says the inflation concerns unfiltered nominal p values. It then reports the filtered rates beside Table 2, and replaces "poorly calibrated" and "miscalibrated" (Background, Results heading, Fig. 3 title, Conclusions) by a statement of what was inflated under which settings.
- Otherwise, the inflation statement stands, with the configuration stated and the filtered rates reported beside it.

In both cases, the permutation calibration of W used for the effect sizes and labels is unchanged. The filter is a decision rule for calling taxa, not a correction of W.

**48.3 Harmonized Wallace vs Difford comparison.**

*Feature set.* SILVA 138.1 genus names cleaned as in Amendment 17 item 5. A genus enters if it is present in at least 10% of animals and has a mean relative abundance of at least 1e-4 in each cohort separately. CLR is computed within each cohort on this shared set only, so both cohorts use the same reference, with pseudo-count 0.5. Script 130.

*Model.* Each cohort's primary methane model (Difford: herd, parity, days in milk, sequencing batch; Wallace: farm, parity, days in milk), CH4 g/d z-scored as in the primary analysis. OLS t for the trait gives the partial r with a 95% Fisher interval. Freedman-Lane p uses 9,999 permutations within herd or farm (seeds 4830001 onward).

*Agreement.*
- Spearman rho of r between cohorts, with a 95% bootstrap interval (2,000 resamples of genera, seed 4839001; descriptive, since genera are not independent);
- Pearson correlation of Fisher z;
- sign agreement with an exact binomial test against 0.5;
- per-genus Cochran's Q and I-squared, and the share of genera with I-squared > 50%;
- the same restricted to the 16 farm-robust Wallace genera and to the Wallace genera with q < 0.05 in the Amendment 46 scan.

*Depth.* All of the above repeated with log library size added in both cohorts.

*Positive control on the same pipeline.* The same harmonized comparison applied to the days-in-milk term, the one covariate common to both models. It shows whether this comparison can detect shared structure when it exists.

*Not harmonizable.* Primer set, read length (Difford analysed on forward reads), breed composition, production system and methane measurement method. These are tabulated from the source papers in `not_harmonized.tsv` and are not modelled.

*Reading, fixed now.*
- If the rho interval includes 0 and the sign-agreement p is above 0.05, the paper reports no detectable agreement.
- If the rho interval lies below 0, the paper reports a negative relationship, descriptively.

In neither case is the difference attributed to biology. Fig. 5 is redrawn as an effect-vs-effect plot with interval bars from this analysis.

**48.4 Wallace farm random effects.**

*Inputs.* The per-farm estimates behind the Additional file 2 sheet "A46 Wallace farms, per farm" (29 features, up to 7 farms; uncalibrated, model-based). The same features are also refitted per farm with the CLR OLS estimand (farm-specific model: parity, days in milk, CH4 z). Script 131.

*Method.* Per feature and estimand, using metafor:
- REML random effects (DerSimonian-Laird if REML fails, recorded);
- mKH 95% interval;
- tau-squared, I-squared, Q p;
- 95% prediction interval (t on k - 2 df, for k >= 3);
- leave-one-farm-out with metafor leave1out, and farms with |studentized residual| > 2.

Each is reported beside the pooled-regression W, the leave-one-farm-out stability flag and the per-farm sign counts.

*Reading, fixed now.* A feature is called consistent across farms only if its 95% prediction interval excludes 0. Otherwise the text keeps "stable to leaving out any farm", and reports the share of features whose prediction interval includes 0.

**48.5 CLR transformation sensitivity.**

*Grid.*
- Zero handling: pseudo-counts 0.1, 0.5 (current) and 1, and multiplicative replacement (zCompositions::cmultRepl, method CZM).
- References: R0, the current one (all features except summed target features); R1, all features including the target; R2, a core reference, the geometric mean of genera present in at least 90% of that cohort's animals, excluding the target.

That gives 12 cells; the cell with pseudo-count 0.5 and R0 must reproduce the Amendment 46 estimates to 1e-8, or the run stops. Script 132.

*Scope.* The seven claims of 48.1 (all their cohorts, with mKH pooling); the 14 targets whose interval excludes a benchmark (RFI C5, C6, N02, N04, N11, N13, N20, N22; methane M2, M3, N32, N38, N39, N40); and the two Charolais intervals excluding 0 (N06, N13).

*Reported per cell.* r, interval, pooled interval where k >= 2, exclusion status for r = 0.15 and 0.30, interval excluding 0, CLR label under the Amendment 47 rules. Every change from R0 at pseudo-count 0.5 is listed.

*Reading, fixed now.* An exclusion is called robust to the transformation only if it holds in all 12 cells. Otherwise it is reported as transformation-sensitive, with the cells where it fails.

**48.6 Charolais influence.**

*Scope.* The six Charolais benchmark exclusions (N02, N04, N11, N13, N20, N22) and the two Charolais intervals excluding 0 (N06, N13). Script 133.

*Method.*
- Leave-one-animal-out: 30 refits of the CLR OLS model (diet, year, RFI class; df 25), reporting the minimum and maximum of r and of the interval bound in the published direction, the number of refits in which the exclusion holds, and the most influential animal by DFBETAS for the RFI-class term.
- The 48.5 grid applied to these targets is reported beside it.

*Reading, fixed now.* An exclusion is called robust to single animals only if it holds in all 30 refits. The three exclusions with bounds of 0.142 to 0.149 are described as at the threshold whatever the result.

**48.7 Power, published effects and attenuation (arithmetic, no fits).**

*Minimum detectable r.* At 80% power, per cohort (from df) and per pooled configuration (fixed effect from summed df - 1, and the expected mKH half-width at tau = 0 from the Amendment 47 Check 1 output). Script 134.

*Published effects.*
- Nelore set: r of about t / sqrt(t^2 + df), from the Supplementary Table 7 coefficient and SE. df comes from the source model if recoverable; otherwise 48 is used, flagged as approximate.
- Li et al. set: extreme-group point-biserial r from the reported p with a two-sample t on 14 df (8 vs 8). This is flagged as inflated by extreme-group selection and comparable only with the Charolais design.
- Methane sources: no convertible effect; stated as such.

Each published r is compared with each independent cohort's interval: is the published magnitude inside the interval, excluded, or untestable.

*Attenuation.* Observed r = true r × sqrt(trait reliability × feature reliability), with each reliability in {0.5, 0.7, 0.9}. For each cohort's minimum detectable r and each benchmark exclusion bound, the corresponding true r is reported. The Charolais GTDB vs SILVA agreement (Amendment 45) is cited as an empirical lower bound for feature reliability only.

**48.8 Mapping confidence.**

*Classes.* Per target and cohort, assigned by rule from plan/target_keys.tsv and the coverage logs. Script 135.
- MC1: one key, exact genus name in that cohort's taxonomy.
- MC2: GTDB-suffixed genus, or several keys summed.
- MC3: family or phylum aggregate.
- MC4: species level.

*Re-tabulation.* Labels (Amendment 47 rules) and benchmark exclusions are recomputed using only MC1 cohort estimates, re-pooling with mKH where k >= 2 remains. No model is refitted. Additional file 1 gains a mapping-confidence column.

**48.9 Clade-ratio robustness.**

*Grid.*
- Assignment margin: at least 1 (current), 2 or 3 mismatches.
- Pseudo-count: 0.1, 0.5 (current) or 1.
- Minimum assigned share: 70% (current) or 80%.

The traits are Wallace CH4 per kg DMI and CH4 g/d, and Difford CH4 g/d. Script 136.

*Per cell.* The linear model t and r with a 95% interval, and a Freedman-Lane p (9,999 permutations within farm or herd).

*Influence, Wallace CH4 per kg DMI.*
- Cook's distance, and a refit without animals with D > 4/n;
- MM regression (robustbase::lmrob, default settings), with its t;
- the existing analysis without SE1, carried into the grid.

*Reading, fixed now.* The yield association is described as robust within Wallace only if its interval excludes 0 in every cell and in both influence refits. In all cases it remains a single-cohort exploratory association.

**48.10 Analysis classification table.**

Every analysis in the paper is classed in one table for Additional file 3 (`docs/ANALYSIS_CLASSES.md`), with the amendment and its timing relative to the affected results:
- confirmatory: plan version 1.0, or an amendment committed before the affected results were seen;
- planned sensitivity: named as a sensitivity before the results;
- post hoc: written after the affected results.

**48.11 Reporting.**

- New main-text Table 4 from 48.1.
- New Additional file 4: the 48.1 forest plot (PDF).
- Fig. 5 redrawn from 48.3.
- Additional file 2 gains A48 sheets (script 104 extended).
- `results/late_a48/manifest_a48.tsv` gets one row per number cited in draft 18 (file, column, row key, value, rounding). check13.py and check_tables.py are extended to it.

The manuscript reports every 48.x result whatever it shows, including results that weaken a current statement.

**Reconciliation with the code (server, 2026-11-17, before commit; no Amendment 48 script had been written or run).** The draft from the review chat was checked against the scripts and files. Nothing below changes a reading fixed above.
1. *Seen before commit.* While mapping the files for this amendment, the server chat read the trait-term columns of three saved null fits per table (seeds 2001 to 2003 or 1001 to 1003) to find whether `passed_ss` had been kept. In those 15 fits, BH discoveries fell from 0 to 24 per fit unfiltered to 0 or 1 with `diff` and `passed_ss`. The 48.2 reading was fixed in the review chat without this preview and is not changed.
2. *48.2(a).* The calls cannot be re-executed as they ran, so the audit reconstructs each one from the code, with every argument not set there resolved from `formals(ANCOMBC::ancombc2)` of the installed version. The target fits (21, 65, 81, 90) use `group = NULL, struc_zero = FALSE`; the positive-control fits (20) use `group` = the control term and `struc_zero = TRUE`. The audit reports both.
3. *48.2(b).* Every saved null fit kept `diff_` and `passed_ss_` for the trait term (200 per table: `results/scan_null/` for Nelore, Charolais mRNA and Alberta, seeds 2001 to 2200; `results/methane_dryrun/` for Difford and Wallace, seeds 1001 to 1200). All 200 per table are used, with the genus filter of Figure 3a (103, 126). No new permutation is run, and seeds 4801001 to 4801050 are not used.
4. *48.2(c).* The Charolais refit uses the Amendment 46 dump `charolais_mrna_genus` (the count table and design of the primary call). It first refits the primary call and must reproduce the trait-term W of `results/replication/charolais_mrna_genus_ancombc2.csv` to 1e-6 for every taxon, or it stops. It then refits with `group = "RFI_class", struc_zero = TRUE`.
5. *48.3.* The 16 farm-robust genera are the `farm_robust` rows of `results/wallace_farms/farm_consistency.tsv` other than `TGT_M2` (Succinivibrionaceae). Days in milk is `dim` in both models. The genus names of the two dumps are the cleaned SILVA names already used by 114.
6. *48.5 and 48.6 scope.* The Charolais intervals that exclude 0 are N06, N13, C3 and T4. T4 is in 48.1, and C3 (no published direction) is added to 48.5 and 48.6 beside N06 and N13 (scope only). For the labels in 48.5, all 38 targets are refitted in each cell, because the Benjamini-Hochberg families need every target; only the listed targets are reported. M1 is a log ratio, not a CLR feature, so 48.5 leaves it unchanged (its pseudo-count is in 48.9). Multiplicative replacement is applied to the count matrix after the 10% prevalence filter, with samples as rows, and no feature is deleted (`z.warning = 1`, `z.delete = FALSE`).
7. *48.6.* Each leave-one-animal-out refit recomputes the whole CLR pipeline on the remaining 29 animals: prevalence filter, zero handling, reference, covariate residuals and r. DFBETAS comes from the OLS fit of the full-data CLR value on diet, year and RFI class.
8. *48.7.* The Li et al. values are the `qval` column of `plan/target_keys.tsv`, which holds the p values as the source reports them. The Nelore coefficients and SEs are its `coef` and `stderr` columns.
9. *48.8.* The cohort features and their status come from `results/late_mapping/target_mapping_by_cohort.tsv` (Amendment 45).
10. *48.9.* Wallace CH4 per kg DMI needs a new dump. An A48 hook in 81 (`A48=1 TRAIT=ch4_dmi`, real mode, all farms) writes `work/a46_inputs/wallace_prokaryotes_ch4_dmi.rds` with the design of the Amendment 34 fit. Clade counts at each margin are rebuilt from `results/16s/<cohort>/m1_asv_clades.tsv` and the DADA2 tables `results/16s/<cohort>/dada2.rds`. Margin 1 must reproduce `profiles_16s/<cohort>/<cohort>_m1_counts.tsv` exactly, or the run stops. A cohort whose assigned share falls below the minimum in a cell is reported as untestable in that cell. "Without SE1" drops farm SE1 from the Wallace design, as Amendment 32 item 2.
11. *Scripts and run.* The scripts are 128 to 136 as numbered above, with `lib_a48.R` (gate on this heading, output helpers, and copies of the 47.2 classification functions from 121), `137_a48_run.sh` (driver: `systemd-run --user` with MemoryMax and MemorySwapMax = 0, log directories created first) and `138_a48_manifest.py`. Every script refuses to start if any of its outputs exists, and none runs on shuffled data. Figure 5, Additional files 1 to 4 and the classification table (48.10, 48.11) are produced after the results are recorded, by 102, 103 and 104 extended for A48.
12. *Classification of S1 and M2 (readiness review, 17 November 2026, received before commit).* The review questions whether S1 *Sharpea* is a matched claim: the cited sheep study concerns methane yield (g CH4 per kg DMI) and community types, while the primary cattle test is daily output. The source-level check of S1 and M2 (exact source, table or figure, units, host, contrast and direction) is done in the review chat and recorded in a separate entry before 48.1 is reported. 48.1 does not wait for it. Every count in 48.1 (matched claims, claims with k >= 2, the secondary criteria and concordance) is reported twice: with S1 as a matched claim (the current classification) and with S1 as a phenotype-transfer test. The same is done for M2 if its check changes its category. 48.1 also adds S1's CLR estimate against Wallace CH4 per kg DMI, the source's trait type (host still different), from the 48.9 dump. It sits beside the calibrated ANCOM-BC2 value already on file (`results/methane_pooled_ch4_dmi/estimates_calibrated.tsv`). Difford has no yield trait, so that test has k = 1. No label changes.
13. *Reporting additions (48.11), from the same review; no new analysis.*
   - Additional file 1's evidence ledger is rebuilt from the final Amendment 47 intervals and flags (method, role, validation statement), with the Amendment 46 values kept in a separate sheet marked historical.
   - Figure 4 shows the final CLR mKH interval for M1, and its pooled rows that combine different outcomes move to the supplement.
   - Figures 1 and 2 are re-laid out to fit 170 x 225 mm with their legends.

**Amendment 48 addendum 1 (2026-11-17, committed before the corrected 48.6 run; no rule of Amendment 48 changes).**
1. *Commit order.* The reconciliation above says that no Amendment 48 script had been written or run when it was committed. In fact the scripts were written before it and committed and pushed first (76df4d9e), a few minutes before the amendment (4c43bdec), by mistake of order. A launch made between the two commits stopped at the driver's check, which requires this amendment to be committed, so nothing ran. The run began at 2026-11-17 11:37:53, after 4c43bdec, with the scripts as committed in 76df4d9e. A corrected reconciliation item saying this was prepared but was not the version committed; this addendum replaces it.
2. *48.6, run 1.* Script 133 passed one published direction to `a46_bound` and `a47_excl`, which take the direction per row (`ifelse` on `is.na(dir)`). Every leave-one-animal-out refit therefore carried the first refit's interval bound and its 0.15 and 0.30 exclusion flags. The per-refit r, interval, `excl_0` and DFBETAS were computed correctly. The run-1 files are kept, unchanged, in `results/late_a48/charolais_run1_scalar_direction_bug/`. 133 is corrected to pass the direction per row, and 48.6 alone is run again into `results/late_a48/charolais/`. The other Amendment 48 scripts pass the direction per row or call these functions with one row at a time (128, 132, 134 and `a48_pool_targets`), so none is affected. No other output is rerun.

**Amendment 48 addendum 2 (2026-11-17, committed before the third run of 132 and 135; no rule of Amendment 48 changes).**
1. *48.5 and 48.8, label merge (scripts 132 and 135).* Both merged the 47.2 labels with the estimates by target id alone. The four Nelore targets tested against methane (N32, N38, N39, N40) also have a row in the RFI family, where they are untestable, and that row was taken: their label column read "untestable". Estimates, intervals and exclusions were unaffected. Labels are now merged by arm and id (`a48_pool_targets` in `lib_a48.R` carries the arm). 132 also now requires its reference cell to reproduce the Amendment 47 labels exactly, or it stops, beside the existing check on the estimates. Checked beforehand on the archived per-cohort estimates, `a48_labels` reproduces all 117 Amendment 47 labels.
2. *Second run.* This fix and a longer addendum 1 covering it were prepared before the second run. The file transfer to the server, however, delivered the earlier versions. Addendum 1 as committed (ea21b19f) therefore covers only the commit order and 133, and the fixes commit (04120916) contains only 133. The second run of 132 and 135 used the unchanged code and repeated run 1. Its outputs are kept unchanged in `results/late_a48/clr_grid_run2_unfixed/` and `mapping_run2_unfixed/`, beside the run-1 files. The second run of 133 used the corrected 133 and stands. It reads only the exclusion columns of 132, which the label merge did not affect.
3. *Third run.* 132 and 135 are run again, with `lib_a48.R`, 132 and 135 as corrected (file checksums verified on the server before commit), into `results/late_a48/clr_grid/` and `mapping/`. No other output is rerun: 128, 129, 130, 131, 134 and 136 do not use the label merge or `a48_pool_targets`.

**Amendment 48 result (2026-11-17; late analysis, run after all primary, late, Amendment 46 and Amendment 47 results were seen; scripts lib_a48.R, 128 to 137 and the A48 hook in 81; results/late_a48/, manifest results/late_a48/manifest_a48.tsv).** The replication criterion, the Amendment 37 primary labels and the Amendment 47 CLR labels are unchanged, and no target is replicated in any version. Each reading below is the one fixed in Amendment 48, applied as written.
1. **Execution.**
   - Run 1 went from 11:37:53 am to 11:57:28 am under `systemd-run --user` (plan 4c43bdec, scripts 76df4d9e): the Wallace CH4 per kg DMI dump (1,007 animals, 453 features, df 996), then 128 to 136.
   - Run 2 (addendum 1): 133 corrected (04120916) and rerun into `charolais/`, logs ending 2:22 pm. 132 and 135 repeated run 1 because the corrected files had not arrived (addendum 2).
   - Run 3 (addendum 2; scripts ca4a1ab2): 132 and 135 rerun into `clr_grid/` and `mapping/`, logs ending 2:28 pm.
   - The run-1 and run-2 files of 132, 133 and 135 are kept unchanged in the folders named in the addenda. Results were committed as b1103efd. No script was edited while it ran, and no output was overwritten.
   - Checks: 129 reproduced the primary Charolais W (largest difference below 1e-13). The 132 reference cell reproduced the Amendment 46 estimates (largest |dr| 4.7e-16) and the Amendment 47 labels (117 of 117). 136 margin 1 reproduced the clade counts on file in both cohorts.
   - *Output note (no rerun).* In 136, `a48_write` replaces the `analysis` column with the late-analysis label, and the script had used that column for the trait. In `clade_ratio/grid.tsv` the analysis is therefore identified by the seed column (seed = 4890000 + 100 x analysis + cell): 1, Wallace CH4 per kg DMI; 2, Wallace CH4 g/d; 3, Difford CH4 g/d; 4, Wallace CH4 per kg DMI without SE1. The decoding is exact (seed minus 4890000, modulo 100, equals the cell in all 72 rows), and the run log prints the analysis names in the same order. `influence.tsv` and `reading.tsv` concern analysis 1 only. The manifest decodes the seed, and no other Amendment 48 script uses that column.
2. **Seven-claim evidence (48.1).** All seven claims are "not replicated" under Amendments 37 and 47. All seven fail on pooled q >= 0.05 and on the leave-one-cohort-out condition. T2, T4, T5 and T6 also have a pooled sign against the published direction.
   - Pattern (CLR / calibrated ANCOM-BC2):
     - T2 Firmicutes: D / B
     - T4 unclassified Methanomassiliicoccaceae: B / B
     - T5 Blautia: D / D
     - T6 *M. smithii*: E / D
     - N15 Selenomonas: D / A
     - S1 Sharpea: A / C
     - M1 clade ratio: C / C
   - The estimators agree on T4, T5 and M1 and differ on T2, T6, N15 and S1.
   - mKH pooled CLR intervals span most of the r scale for the k = 2 RFI claims (T2 -0.975 to 0.977, T4 -0.998 to 0.990, T5 -0.993 to 0.991, T6 -0.922 to 0.884, N15 -0.460 to 0.506) and for S1 (-0.873 to 0.834). M1 is -0.285 to 0.339.
   - Minimum detectable r at 80% power: Nelore 0.387, Charolais 0.508, Alberta 0.118, Difford 0.103 (arch M1 0.105), Wallace 0.088 (M1 table 0.096).
   - Single-cohort intervals that exclude 0:
     - T4, Charolais CLR: -0.550 (-0.766, -0.222), against the published direction.
     - S1, Wallace CLR: -0.171 (-0.230, -0.110), in the published direction. Difford: 0.028 (-0.044, 0.100).
     - N15, Alberta ANCOM-BC2: 0.116 (0.034, 0.197), in the published direction. Alberta CLR: 0.033 (-0.050, 0.116).
   - Secondary criteria (reported only, never replication), with S1 as a matched claim (21 matched; 7 with k >= 2, 14 with k = 1):
     - S-a CLR: S1, N06, N08. S-a ANCOM-BC2: N15.
     - S-b CLR: S1. S-b ANCOM-BC2: N15.
   - With S1 as a phenotype-transfer test (20 matched; 6 with k >= 2): S-a CLR N06, N08; S-a ANCOM-BC2 N15; S-b CLR none; S-b ANCOM-BC2 N15.
   - S1 against methane yield (Wallace CH4 per kg DMI, n 1,007, df 996; k = 1, since Difford has no yield trait): CLR -0.063 (-0.125, -0.001), p 0.047; calibrated ANCOM-BC2 -0.018 (-0.080, 0.044), permutation p 0.54.
   - Directional concordance (descriptive; estimates are not independent across targets):
     - Seven claims: 8 of 14 cohort estimates have the published sign under each estimator (binomial p 0.79), and 6 of 14 under both.
     - Six claims (S1 as transfer): CLR 7 of 12, ANCOM-BC2 6 of 12.
     - All 41 independent tests with a published direction: CLR 19 (p 0.76), ANCOM-BC2 17 (p 0.35).
   - Files: `seven/`, forest plot `seven/fig_seven_claims.pdf`.
3. **ANCOM-BC2 configuration and filtered calibration (48.2).**
   - (a) ANCOMBC 2.4.0. The target fits (21, 65, 81, 90) ran with `group = NULL, struc_zero = FALSE`; the positive controls (20) with `group` = the control term and `struc_zero = TRUE`. The remaining arguments were the package defaults: `prv_cut 0.10, lib_cut 0, s0_perc 0.05, pseudo_sens TRUE, p_adj_method BH, alpha 0.05, neg_lb FALSE, iter_control tol 0.01 / max_iter 20, mdfdr_control holm / B 100, global FALSE, pairwise FALSE` (`ancombc2/config.tsv`). Labels and pooled q values use the parametric p of the calibrated W, not the 200-permutation p (20 of 20 checked, `label_p_check.tsv`).
   - (b) 200 saved null fits per table, all with `passed_ss`. Median share of genera with p < 0.05, unfiltered / with passed_ss:
     - Nelore: 0.037 / 0.022
     - Charolais: 0.058 / 0.045
     - Alberta: 0.264 / 0.088
     - Difford: 0.096 / 0.067
     - Wallace: 0.250 / 0.087
   - P(any BH q < 0.05) / P(any diff_robust), with Clopper-Pearson 95% intervals:
     - Nelore: 0.805 / 0.305 (0.242 to 0.374)
     - Charolais: 0.255 / 0.035 (0.014 to 0.071)
     - Alberta: 0.960 / 0.495 (0.424 to 0.566)
     - Difford: 0.710 / 0.110 (0.070 to 0.162)
     - Wallace: 1.000 / 0.525 (0.453 to 0.596)
   - Real fits, BH discoveries -> diff_robust: Nelore 1 -> 1, Charolais 4 -> 1, Alberta 20 -> 2, Difford 0 -> 0, Wallace 56 -> 29.
   - (c) Charolais with `group = RFI_class, struc_zero = TRUE`: 63 taxa flagged as structural zeros, none of them a target feature. The largest change in a target W was 0.001, and no target q fell below 0.05.
   - **Reading:** the filtered median exceeds 0.07 in Alberta (0.088) and Wallace (0.087), so the inflation statement stands, with the configuration stated and the filtered rates reported beside it. The permutation calibration of W is unchanged.
4. **Harmonized Wallace vs Difford comparison (48.3).**
   - 61 shared genera. Spearman rho of r -0.367 (bootstrap -0.574 to -0.113); Pearson r of Fisher z -0.358.
   - Same sign in 24 of 61 (p 0.12); median I-squared 83%; 66% of genera have I-squared > 50%. 35 Wallace genera and 0 Difford genera have q < 0.05.
   - Depth-adjusted: rho -0.364 (-0.566 to -0.124), same sign 26 of 61 (p 0.31).
   - Subsets: the 14 shared farm-robust genera, rho -0.481 (-0.878 to 0.120); the 39 shared A46-scan genera, rho -0.250 (-0.538 to 0.078).
   - Days-in-milk positive control on the same pipeline: rho 0.211 (-0.046 to 0.449), same sign 37 of 61 (p 0.12). Its interval includes 0, so the comparison did not clearly detect the shared covariate structure it was included to show.
   - **Reading:** the rho interval lies below 0, so the paper reports a negative relationship, descriptively, and does not attribute it to biology. Fig. 5 is redrawn from `dairy/genera.tsv`.
5. **Wallace farm random effects (48.4).** 29 features; a prediction interval is estimable for 28 (k >= 3 farms).
   - CLR partial r: no prediction interval excludes 0 (28 of 28 include 0).
   - Per-farm ANCOM-BC2 lfc (uncalibrated): 1 of 28 excludes 0, *Tyzzerella* (5 farms, lfc -0.083, PI -0.160 to -0.006); 27 of 28 (96%) include 0.
   - **Reading:** *Tyzzerella* is consistent across farms under the per-farm ANCOM-BC2 lfc only, not under CLR. Every other feature keeps "stable to leaving out any farm", and the shares of prediction intervals that include 0 are reported (CLR 100%, ANCOM-BC2 96%).
6. **CLR transformation sensitivity (48.5).** 12 cells; 23 targets reported; all 38 refitted per cell for the BH families.
   - Robust to the transformation (holds in all 12 cells):
     - r = 0.30 exclusions: C5, C6, N02.
     - r = 0.15 exclusions: N13, N20, M2, N32, N38, N39, N40.
   - Transformation-sensitive, with the cells where it fails:
     - N04 (0.15): pc0.5 R2, pc1 R2.
     - N11 (0.15): pc1 R0, pc1 R1.
     - N22 (0.15): pc0.1 R0, czm R0, pc0.1 R1, czm R1.
     - M3 (0.15): pc0.1 R2.
   - Charolais single-cohort intervals that exclude 0:
     - N06 and N13 fail in all four R2 cells.
     - C3 fails in pc1 R0, pc1 R1 and all four R2 cells (`clr_grid/cohort_cells.tsv`).
     - T4 excludes 0 in all 12.
   - Other changes:
     - N40's interval excluding 0 (bound -0.0005) fails in pc0.1 R0, pc0.1 R1, pc0.5 R1 and czm R1.
     - Labels: N38 loses "opposite sign" in pc0.1 R0 and R1. N40 gains "opposite sign" in pc0.5 R2, pc1 R2 and czm R2. M3 becomes "single-cohort support (direction not stated)" in pc0.1 R2, pc0.5 R2 and czm R2.
   - No target is replicated in any cell, and no seven-claim interval excludes a benchmark in any cell. Every change is listed in `clr_grid/changes.tsv`.
7. **Charolais influence (48.6).** 30 leave-one-animal-out refits, each recomputing the whole CLR pipeline.
   - Robust to single animals (holds in 30 of 30): N02, N04 and N13 benchmark exclusions; N06 interval excluding 0.
   - Not robust: N11 (11 of 30), N20 (14 of 30), N22 (11 of 30); C3 interval excluding 0 (18 of 30).
   - N11, N20 and N22 (full-data bounds 0.149, 0.142, 0.148) are described as at the threshold, as fixed.
   - Largest |DFBETAS| for the RFI-class term: N04 1.39 (animal 9); 0.34 to 0.82 for the others. The 48.5 grid is reported beside it in `charolais/summary.tsv`.
8. **Power, published effects and attenuation (48.7).**
   - Minimum detectable r: as in item 2. Fixed-effect pools: 0.067 to 0.319. Expected mKH half-width at tau = 0: 0.297 to 0.905 for k = 2, 0.170 for k = 3.
   - Published effects against cohort intervals:
     - Li et al. (extreme-group point-biserial r 0.51 to 0.60, flagged as inflated by selection): excluded in 6 of 8 testable comparisons, inside in 2 (T2, T5 in Charolais); T3 has no published direction.
     - Nelore set: excluded in 23 of 28, inside in 5 (N06, N08, N10, N17, N19, all in Charolais).
     - Methane sources: no convertible effect.
   - Attenuation, true r = observed r / sqrt(trait x feature reliability):
     - At reliabilities 0.7 x 0.7, the minimum detectable r of Nelore, Charolais and Wallace correspond to true r 0.553, 0.726 and 0.126.
     - The RFI r = 0.30 exclusion bounds C5, C6 and N02 (0.177, 0.219, 0.211) correspond to 0.253, 0.313 and 0.301.
     - The Charolais GTDB vs SILVA median Spearman 0.24 (Amendment 45) is cited as a lower bound for feature reliability only.
9. **Mapping confidence (48.8).**
   - 61 target-cohort tests: MC1 31, MC2 15, MC3 13, MC4 2.
   - With MC1 estimates only, 22 targets stay testable (31 tests):
     - RFI r = 0.30 exclusions: 7 of 8 (N02 has no MC1 estimate).
     - Methane r = 0.15 exclusions: 4 of 6 (M2 and M3 have none).
     - Replicated: 0.
   - Additional file 1 gains the mapping-confidence column.
10. **Clade-ratio robustness (48.9).**
    - Wallace CH4 per kg DMI: the interval excludes 0 in all 18 cells (r 0.123 to 0.148, lower bounds 0.056 to 0.081; Freedman-Lane p <= 0.0005).
    - Influence refits: without Cook's D > 4/n (47 animals removed), r 0.165 (0.096 to 0.232); MM regression t 4.06. Without SE1: 18 of 18 cells (r 0.150 to 0.176).
    - Wallace CH4 g/d (r 0.014 to 0.050) and Difford CH4 g/d (0.031 to 0.033): no cell excludes 0.
    - Assigned share: Wallace 0.974 to 1, Difford 0.997 to 1.
    - **Reading:** robust within Wallace, and still a single-cohort exploratory association.
11. **Still to do (48.10, 48.11), from these files and without new fits:**
    - Table 4.
    - Additional file 4.
    - Fig. 5.
    - Fig. 4 with the final M1 mKH interval.
    - The Fig. 1 and 2 layout.
    - Additional files 1 to 3, including the rebuilt ledger, the A48 sheets and `docs/ANALYSIS_CLASSES.md`.
    - The S1 and M2 source check (reconciliation item 12) stays with the review chat. Item 2 gives both counts, so neither depends on its outcome.

**Correction to the Amendment 48 result (2026-11-17, found the same day while building the Additional file 1 ledger; no analysis rerun, no result file changed).** Item 9 misread `mapping/summary.tsv`, whose MC1 row counts every exclusion present when only MC1 estimates are used, including exclusions that appear only because a pool loses cohorts. From `mapping/mc1_pooled.tsv`:
   - RFI r = 0.30 exclusions: 5 of the 8 hold with MC1 estimates only (C5, C6, N04, N20, N22). N02, N11 and N13 have no MC1 estimate in Charolais (MC2, summed GTDB keys).
   - Two further targets exclude r = 0.30 only when reduced to their single MC1 cohort, Alberta: C4 (-0.119 to 0.046) and N15 (-0.050 to 0.116). These are not benchmark exclusions of the paper.
   - Methane r = 0.15 exclusions: 4 of 6, as stated (M2 and M3 have no MC1 estimate).
   - The summary file's counts (RFI 7, methane 4) are unchanged and are counts of the MC1 re-tabulation, not of exclusions retained. Deviations row 48 is corrected to match.

**Amendment 48 source audit (2026-11-17, reconciliation item 12; record only, no analysis rerun, no estimate, interval or label changed; script 144).** The source-level check of the methane claims was done in the review chat (SOURCE_AUDIT_48_11.md) under the rule of 48.11: a methane target is a matched claim only if at least one source independent of the test cohort reports it in cattle for daily output (g/d) with a stated direction; otherwise it is a cross-phenotype and, where relevant, cross-host transfer.
   - S1 *Sharpea*: sources report methane yield in sheep (Kittelmann et al. 2014; Kamke et al. 2016). It is reclassed as a cross-phenotype and cross-host transfer.
   - M2 Succinivibrionaceae and M1 clade ratio: Danielsson et al. 2017 reports daily output in dairy cows. Both stay matched claims, flagged because the source contrast is a group or cluster comparison, so a linear association is a different estimand.
   - Counts after the audit: 20 matched claims (6 with k >= 2, 14 with k = 1), 18 other targets, 8 methane cross-phenotype transfers. Result item 2 already gives the 48.1 counts both ways.
   - Files: results/late_a48/source_audit.tsv; results/late_a48/ledger/evidence_ledger_a47_v2.tsv (S1 class, M1, M2 and S1 sources; "met the Amendment 47 coverage rule" in place of "validated"); results/late_a48/ledger/category_counts_v2.tsv; results/late_a48/dairy/not_harmonized_sources.tsv (48.3 not-harmonizable items filled from Difford et al. 2018 and Wallace et al. 2019). The draft 18 numbers of Tables 4 and 5 are in results/manifest/draft18_numbers.tsv (script 143).

**Wording note on the Amendment 48 result (2026-11-17, draft 19; no analysis or number changed).** Written after the second readiness review of draft 18. It records how four parts of the result are reported; the result files are unchanged.
1. *Attenuation (48.7).* The grid gives hypothetical reliability scenarios (assumed reliabilities 0.5, 0.7 and 0.9). The Charolais GTDB vs SILVA correlation (Amendment 45) compares two profiling routes and two molecules in the same animals; it is not a measure of feature reliability and is not cited as a lower bound.
2. *Descriptive statistics.* The bootstrap interval for the dairy rho (48.3) resamples genera, which share animals and the CLR reference, so it does not preserve their dependence. It is descriptive only, as are the binomial p values for sign agreement (48.1 concordance, 48.3). The manuscript reports rho and the sign counts without an interval or a test.
3. *Published effects (48.7).* The Li et al. extreme-group r (from a reported p) and the Nelore conversions (coefficient/SE with an assumed df) are not on the CLR partial-correlation scale. The comparison of published magnitudes with the cohort intervals is not used in the manuscript; Selenomonas in Alberta is reported directly (CLR r 0.033, -0.050 to 0.116).
4. *Robustness (48.5, 48.6).* Result items 6 and 7 list failures of each target's reference statement, which is r = 0.15 for N04, N11, N13, N20 and N22 (r = 0.30 for N02) or the exclusion of zero. All six Charolais r = 0.30 exclusions (N02, N04, N11, N13, N20, N22) hold in 12 of 12 transformation cells and in 30 of 30 leave-one-animal-out refits (computed from clr_grid/cohort_cells.tsv and charolais/loao.tsv; results/manifest/draft19_numbers.tsv). With exact-genus mappings only, three remain excluded at r = 0.30 (N04, N20, N22) and three have no estimate (N02, N11, N13). At r = 0.15 only N13 holds in every check; N20 holds in 14 of 30 refits, N04 fails 2 cells, and N11 and N22 fail both checks.

**Wording note on the Amendment 48 result, addendum (2026-11-17, evening, draft 19; no analysis or number changed).** Two further points, written after the draft 19 correction pass; the entries above are left as committed.
5. *Amendment 45 transfer checks (item 1).* The pass rule fixed in Amendment 45 item 1 used a nominal Spearman p < 0.05 and a binomial comparison with the expected overlap. Genus W values from one table share animals and the model's reference, so these p values are not valid tests, and the transfer checks (Charolais diet and year across mRNA/GTDB and 16S/SILVA; Difford vs Wallace covariates) are descriptive. Draft 19 reports the correlations and counts and says the diet term met the Amendment 45 rule, without the p values (0.047, 0.17 and 0.060). The two dairy methane correlations are different comparisons and are reported separately: -0.298 is the Amendment 45 comparison of ANCOM-BC2 W over 80 shared genera; -0.37 is the harmonized 61-genus comparison of 48.3.
6. *Review wording.* Amendments 46, 47 and 48, their result entries and the wording note above refer to "external statistical review(s)", a "pre-submission review" and "readiness reviews". These were internal pre-submission assessments of the draft, not independent statistical review. The committed text is left unedited; docs/DEVIATIONS.md (Part 1 of Additional file 3) and the manuscript carry the same clarification ("pre-submission assessments of the draft").

**Draft 20 reporting note (2026-11-18; no analysis, model fit or permutation; script 146).** Written after Dr. Goswami's review of draft 19. The entries above are left as committed.
1. *Parametric and empirical permutation p.* For each primary target-cohort estimate the stored Amendment 37 values give the rescaled W (W / max(1, permutation-null SD)), the normal-theory p of that W, which is what the labels use (results/late_a48/ancombc2/label_p_check.tsv), and the empirical permutation p (b + 1)/(B + 1) from the stored share b/B (B = 200 for every estimate except N11 in Charolais, B = 198). The rescaling corrects the spread of the null but not its shape, so the two p values can differ. For the seven claims of 48.1 they agree at 0.05 in 13 of 14 cohort estimates; the exception, T6 *Methanobrevibacter smithii* in Charolais (empirical 0.030, parametric 0.052), lies against the published direction. No claim has an empirical p below 0.05 in the published direction in both of its cohorts; only N15 *Selenomonas* in Alberta does in one (0.005; parametric 0.006). Over all 61 primary target-cohort tests (the M2 Wallace reanalysis excluded) the two p values disagree at 0.05 in 2 (T6 Charolais; N37 Wallace, parametric 0.041, empirical 0.055), both against the published direction. No label or pattern changes. Files: results/late_p_compare/ (seven_claims_p.tsv, all_targets_p.tsv, summary.tsv); results/manifest/draft20_numbers.tsv; Additional file 2, sheet 'A48 seven claims, per cohort' (the stored b/B column is renamed 'p_perm_ancombc2_b_over_B (as stored)').
2. *Wording.* Draft 20 describes the Amendment 37 step as a rescaling of W by its permutation-null SD, not as permutation-calibrated inference. README.md, docs/DEVIATIONS.md and docs/ANALYSIS_CLASSES.md (Parts 1 and 0 of Additional file 3) are aligned; where the amendment text above says "calibrated" or "calibration" for this step, it means this rescaling. docs/ANALYSIS_CLASSES.md row 32 now says that the published-effect conversions appear in Additional file 2 only (wording note, item 3).
3. *Reproduction check (draft 20 item 3, requested by Dr. Goswami; scripts 147_reproduction_check.sh and 147_compare.py).* From a fresh clone of the GitHub repository (commit 42c59476), the four data archives downloaded from the published Zenodo record 24327001 and MD5-checked, and two environments built new from `env/rumen-r.yml` and the new `env/reporting.yml` (Python, pandas, openpyxl, pandoc and rsvg-convert at the versions that produced the committed outputs): the number manifests (126, 127, 143, 145, 146), Figures 1 to 5 (140 with rsvg-convert, 139, 103) and Additional files 1 to 4 (142) were regenerated, and the Amendment 46 model-input dumps (21, 65, 81), the per-cohort CLR estimates with 9,999 Freedman-Lane permutations (112) and the 48.1 seven claims with the Table 4 patterns (128) were rerun from the processed inputs. Every output matched the committed file (byte-identical, or the same values, pixels or extracted text where files embed creation times or a commit hash), and the permutation-null SD, B and b/B of all 62 rescaled W were recomputed from the 2,600 stored null fits. Read processing, profiling and the ANCOM-BC2 fits and nulls were not rerun. The check ran on the analysis machine, and mamba linked packages from its local cache, so it does not show that every pinned package can still be downloaded. The first attempt stopped while building the environment: `env/rumen-r.yml` and `env/cutadapt.yml` named the environment by the exporting machine's path, which mamba 2 refuses; both were renamed (commit c25d8c3d; package lists unchanged). Record: docs/REPRODUCTION_CHECK.md. What is deposited and where everything else lives: docs/RELEASE_CONTENTS.md (item 4).

**Draft 21 reporting note (2026-11-19; no analysis, model fit or permutation; scripts 146 and 142).** Written after the readiness review of draft 20. The entries above are left as committed; this note corrects item 1 of the draft 20 reporting note.
1. *Which parametric p the labels use.* The draft 20 note says the labels use the normal-theory p of the rescaled W. That is not exact. In scripts/lib_replication.R, pool_one() uses the Student-t p on the residual df, 2 * pt(-|W|, df), for a target in one cohort, including a leave-one-cohort-out analysis reduced to one cohort; for a target in two or more cohorts it uses a REML random-effects z test on Fisher z of W / sqrt(W^2 + df). Neither is an empirical permutation p. Script 146 now also reports the Student-t p (p_t_ancombc2) and its agreement with the empirical p (agree_t_at_0.05); Additional file 2 carries both. With the Student-t reference the two p values agree at 0.05 in 12 of 14 cohort estimates of the seven claims: T4 in Charolais (Student-t 0.052, empirical 0.020) and T6 in Charolais (0.063 and 0.030) differ, both against the published direction. Over the 61 primary target-cohort tests they differ in 3 (T4 and T6 in Charolais; N37 in Wallace, Student-t 0.041, empirical 0.055), none in the published direction. N15 in Alberta: Student-t 0.006, empirical 0.005. The normal-tail values of the draft 20 note are unchanged. No label or pattern changes. Files: results/late_p_compare/ and results/manifest/draft21_numbers.tsv. README.md, docs/DEVIATIONS.md and docs/ANALYSIS_CLASSES.md are corrected to match.
2. *Two Benjamini-Hochberg families.* Table 2 and Fig. 3a (script 103) apply BH to the p values of the genera only, after the TGT_ rows are removed. The filtered-null sheet of 48.2(b) (script 129) counts ANCOM-BC2's own diff_ calls over the same genera, but the package's internal BH includes the added target features. The most genera at q < 0.05 in one shuffle therefore differs for Charolais (65 in Table 2, 60 in 48.2(b)); the other four tables agree. Additional file 2 says so in the 48.2(b) note.
3. *Documentation.* README item 3 now says that the detection check was specified before any association test for the shotgun and metatranscriptome cohorts and applied to the 16S rRNA gene cohorts after their primary results. In Additional file 2 the Amendment 46 and 47 notes mark "an external statistical review" and "a second external review" as the amendments' historical wording; these were internal pre-submission assessments of the draft.
4. *Journal style and sample identifiers (added 25 Nov; no analysis changed).* Figure 1 now sets *Succinivibrionaceae* in italic (script 140) and the Figure 3a axis labels read "16S rRNA gene" (script 103); no value in either figure changed. A new sample map (script 148, results/sample_map/) gives every run in the five deposits with its BioSample accession, the animal ID used in the phenotype tables, the count table and column it enters, and the reason when it was not analysed; the script stops unless every column of every analysed count table maps to the deposit, one animal per column (except Charolais animal 8574, whose two runs of one BioSample are summed under Amendment 13). The count tables use run accessions (Nelore, Charolais, Alberta), the authors' animal IDs (Difford) or the deposit sample aliases (Wallace).

**Amendment 49 (2026-11-29, written after all results had been seen; two corrections of the record found by the readiness review of the draft 22 package, committed before either correction was run): the published direction of T3 Chloroflexi and the archaeal diversity endpoint of Li et al. 2019.** Both are errors made when the plan was transcribed from the source, not new hypotheses or new targets. Each was checked against the source paper before this entry was written. The replication criterion, the families, the estimators and the interval rule are unchanged. Everything this amendment produces is labelled as a correction made after all results were seen and goes to new files (results/late_a49/); no earlier result file is overwritten, and the classifications made before this amendment are kept in their files, in the sheets of Additional files 1 and 2 marked historical, and in this plan.

*49.1 T3 Chloroflexi has a published direction.* Li et al. 2019 (Microbiome 7:6), Results, section "Differential microbial taxonomic features between RFI groups", report Chloroflexi in Charolais steers as "Chloroflexi (L-RFI: 0.05 ± 0.01% vs. H-RFI: 0.03 ± 0.01%; P = 0.046)", in the same sentence that gives Firmicutes (T2) as higher in low-RFI steers. Chloroflexi was therefore higher in low-RFI (efficient) Charolais steers, a negative association with RFI. Section 3.1 and plan/target_keys.tsv recorded T3 as "not stated (CHAR)", a transcription error.
1. plan/target_keys.tsv: the direction of T3 becomes "higher in L-RFI (CHAR)"; no other field or target changes. The file as it was before this correction is kept as plan/target_keys_a48.tsv, and scripts/12_target_keys.py records the change in a comment (the script cannot be rerun: its inputs are no longer on disk).
2. No model is refitted. The two-sided fits, their p values and the within-set q values do not depend on a direction and are unchanged. What changes is only what follows from a direction: the published direction column, the stratum ("directed rumen"), the claim type (directional), directional concordance, the label suffix "(direction not stated)", the one-sided benchmark exclusions, the evidence category (T3 becomes a matched claim: rumen, same trait type, published direction), the orientation in the figures, and every count built on these.
3. Procedure. scripts/149_a49_direction.R (mode build) rebuilds, from the stored estimates and intervals and with the rules of the scripts that wrote them, the direction-dependent tables the later steps read: the Amendment 37 primary labels (89), the Amendment 47.2 CLR labels and their summary (121), and the direction-dependent columns and exclusion counts of the Amendment 47.1 intervals (120). Each table is first rebuilt with plan/target_keys_a48.tsv and must reproduce the file on disk (numbers to 1e-6, every label and string exactly), or nothing is written. With A49=1 the scripts that depend on a direction then run on the corrected keys and on those tables (scripts/a49_redirect.tsv): 128 (the 48.1 claim table, which now holds eight claims, seven matched claims tested in two cohorts plus S1 Sharpea as a cross-phenotype transfer; its counts are reported under all four classifications, S1 as a matched claim or as a transfer and T3 without or with its direction, with the final classification marked), 134 (published-effect comparison), 141 and 144 (evidence ledger and the counts by kind of evidence) and 146 (parametric and empirical p of the claim estimates). 149 (mode diff) then compares every rebuilt file with its original and stops unless every changed, added or removed row that carries a target id is T3. Figures 2 and Additional file 4 and the Table 4 and Table 5 inputs are redrawn from these files (139, 142).
4. Not rerun, because T3 is outside their scope and adding it would need refits: the 48.5 CLR transformation grid and the 48.6 Charolais leave-one-animal-out refits (their target lists were fixed in Amendment 48). The 48.8 MC1-only re-tabulation is not rerun: T3 is a phylum target (class MC3), so it has no MC1 estimate, and its full-data exclusions are false under either direction.

*49.2 The archaeal diversity endpoint is Simpson evenness.* Li et al. 2019 (Table 4 and Results) report, for Charolais steers, inverse Simpson and Simpson evenness of the archaeal community (P = 0.03 each). Their Table 4 values (Simpson evenness about 0.20 to 0.26, inverse Simpson about 4.7 to 5.9) fit mothur's simpsoneven, the inverse Simpson index divided by the observed richness; the paper names mothur but does not define the index. Section 3.1 and Amendment 44 used the Simpson index 1 − D (scripts/lib_late.R, late_div), a different endpoint. The two bacterial endpoints (Shannon evenness H / ln S and the Shannon index) match the source.
1. late_div gains archaeal_simpson_evenness = (1/D) / S, computed in each rarefied sample (S = archaeal genera present in that sample) and averaged over the same 100 rarefactions; seed, rarefaction depth (the cohort minimum per domain), covariates, model and cohorts are as in Amendment 44. The Simpson index 1 − D stays in the output, labelled "Simpson index (1 − D), not the source endpoint". Computing the new index uses no random draw, so the rerun must reproduce the four Amendment 44 indices exactly; scripts/107 stops otherwise.
2. Run: A49=1 scripts/105_late_fits.sh diversity (the three beef cohorts, then 107), outputs in results/late_a49/diversity/, logs in logs/late_a49/diversity/.
3. Analysis: the four source endpoints (bacterial Shannon evenness, bacterial Shannon index, archaeal Simpson evenness, archaeal inverse Simpson) are pooled by REML over the cohorts with BH over these four, two-sided as in the plan ("direction not stated"). The Simpson index is pooled alone and reported as exploratory, outside the correction family. Beside each pooled estimate: the direction Li et al. report (archaeal Simpson evenness and inverse Simpson higher in H-RFI Charolais; bacterial Shannon evenness higher in L-RFI Charolais; bacterial Shannon index higher in L-RFI hybrid (HYB) steers) and whether the pooled sign agrees.

*49.3 Reporting corrections (no analysis).* Additional file 4 labels the second estimator per row: M1, the clade ratio, uses the calibrated primary linear model of the log ratio, not ANCOM-BC2. Annotation text in Fig. 2 is set at 6.8 pt or more at the printed width; the arrows that mark intervals running off the axis are kept. docs/RELEASE_CONTENTS.md describes release v1.0.6.

**Amendment 49 result (2026-11-30; correction made after all results were seen; no model refitted for 49.1; scripts 149, 128, 134, 141, 144, 146 with A49=1, and 105 diversity then 107 with A49=1; results/late_a49/, change log results/late_a49/changes.tsv).** The replication criterion, the families, the estimators and the interval rule are unchanged, and no target is replicated in any version.

*49.1, T3 Chloroflexi.*
1. Build check: with plan/target_keys_a48.tsv, 149 rebuilt all five direction-dependent tables and reproduced the files on disk (largest difference 4.4e-15; every label and string identical), then wrote the corrected tables.
2. T3 is now a directed rumen, directional claim with published direction negative (higher in L-RFI). Its label is "not replicated" (previously "not replicated (direction not stated)") under the Amendment 37 primary labels, the Amendment 42 CLR labels and the Amendment 47 labels. Amendment 37 primary (calibrated ANCOM-BC2): pooled r -0.012 (-0.239 to 0.215), q = 1, pooled sign in the published direction. CLR, modified Knapp-Hartung: pooled r -0.076 (-0.922 to 0.896), tau 0.032, I2 3.3%; Nelore 0.012 (-0.267 to 0.290, n = 52), Charolais -0.235 (-0.559 to 0.151, n = 30). Calibrated ANCOM-BC2 per cohort: Nelore W -0.27 (Student-t p 0.789, empirical p 0.741, in the published direction), Charolais W 0.19 (Student-t p 0.851, empirical p 0.806, against). Table 4 pattern D (cohort signs differ) under both estimators; secondary readings Sa and Sb false under both. Reasons not replicated: pooled q >= 0.05 and the leave-one-cohort-out condition fails. Neither the r = 0.30 nor the r = 0.15 benchmark is excluded, and the interval does not exclude 0. The published effect (r 0.505, oriented to the published direction) lies outside the Nelore CLR interval and inside the Charolais one. Note (30 Nov 2026, added after the third readiness review): the r 0.505 above is an approximate correlation derived from the source's group-contrast p value. It is exploratory and not directly comparable with the CLR partial correlation, so the preceding sentence is not a comparison of like quantities and supports no inference. The same holds for the `comparison` column of `results/late_a49/power/published_effects.tsv` and `results/late_a48/power/published_effects.tsv` (Additional file 2, sheet 'A49 published effects'): it is exploratory and is not used in the manuscript (wording note on the Amendment 48 result, item 3).
3. Counts. Matched claims 20 to 21; matched claims tested in two cohorts 6 to 7; matched claims with k = 1 unchanged at 14; other testable targets 18 to 17; RFI published claims without a direction 1 to 0. RFI directional targets 20 to 21 and RFI magnitude targets 7 to 6. Benchmark exclusions are unchanged: RFI 8 at r = 0.30 and 5 at r = 0.15; methane 6 at r = 0.15. Across the 38 targets the labels are 30 "not replicated", 7 "not replicated (direction not stated)" and 1 "opposite sign". The 48.1 table now holds eight claims. Counts under the four classifications: 21 matched and 7 in two cohorts as Amendment 48 was run (draft 17); 20 and 6 after the 48.11 source audit (drafts 18 to 22); 22 and 8 with S1 matched and T3 directed (not used); 21 and 7 with S1 as a cross-phenotype transfer and T3 directed (final, draft 23). Cross-phenotype methane transfers: 8.
4. Concordance (descriptive; estimates are not independent across targets). Seven claims with S1 as a transfer test: CLR 8 of 14 cohort estimates in the published direction (previously 7 of 12), calibrated ANCOM-BC2 7 of 14 (previously 6 of 12). Eight claims with S1 matched: 9 of 16 under each estimator; 6 of 16 in the published direction under both. Every independent test with a published direction: CLR 20 of 43, calibrated ANCOM-BC2 18 of 43.
5. Parametric against empirical p for the eight claims: 15 of 16 agree at 0.05 with the normal tail and 14 of 16 with the Student-t; the disagreements are the T6 Charolais and (Student-t only) T4 Charolais estimates already recorded in Amendment 48.
6. Change log: 149 (mode diff) compared 21 rebuilt files with their originals; every changed, added or removed row that carries a target id is T3 (108 change rows). Fig. 2, Additional files 1, 2 and 4, and the Table 4 input were redrawn from these files. Not rerun, as fixed in 49.1 item 4: the 48.5 CLR grid, the 48.6 leave-one-animal-out refits and the 48.8 MC1 re-tabulation.

*49.2, archaeal Simpson evenness.*
1. The rerun reproduced the four Amendment 44 indices exactly (largest difference in W and r: 0), so the outputs were written.
2. Archaeal Simpson evenness (1/D)/S, per cohort: Nelore r -0.091 (W -0.63, n = 52), Charolais r -0.293 (W -1.56, n = 30); Alberta untestable (fewer than 3 archaeal genera present, as for the other archaeal indices). Pooled (REML, k = 2): r -0.163 (-0.376 to 0.067), p 0.163, q 0.613, tau2 0.
3. The four source endpoints, BH over four, two-sided: bacterial Shannon evenness r 0.020 (-0.058 to 0.098), bacterial Shannon index 0.023 (-0.055 to 0.101), archaeal Simpson evenness -0.163 (-0.376 to 0.067), archaeal inverse Simpson -0.119 (-0.336 to 0.111); every q = 0.613, every label "not replicated (direction not stated)". The pooled sign is opposite to the direction Li et al. report for all four (source: bacterial indices higher in L-RFI, archaeal indices higher in H-RFI). Exploratory, outside the correction family: Simpson index 1 - D, r -0.127 (-0.344 to 0.103), p 0.277, as in Amendment 44.

*Reproduction.* scripts/147 rebuilt the release from a fresh clone at commit 584c8a07, the four published Zenodo data archives and new environments, ran the Amendment 48 steps with the keys as they were before this amendment and then the Amendment 49 chain end to end, including the diversity rerun: PASS, every regenerated output matches the committed file (docs/REPRODUCTION_CHECK.md).

**Amendment 50 (2026-12-10, written after all results had been seen, following an internal review of the submission package; post hoc).** 1. Omission. Section 4 requires targets specified at phylum rank (T2 Firmicutes, T3 Chloroflexi) to be tested at that rank by aggregating counts. This was done for Nelore and Charolais (script 21), but script 65 builds only genus and family tables for Alberta, so T2 and T3 were never tested there, and no earlier amendment recorded it. 2. Post hoc test. scripts/163_alberta_phylum_posthoc.py sums the Alberta SILVA 138.1 genus counts to phylum, maps T2 to Firmicutes and T3 to Chloroflexi (the SILVA names of the GTDB phyla in plan/target_keys.tsv) and estimates the CLR partial correlation as for the other Alberta CLR estimates (the script 65 convention: target keys replaced by a summed TGT_ feature left out of the CLR reference; 10% prevalence; pseudocount 0.5; all 567 animals, Amendment 39; management group and breed as covariates), with 9,999 Freedman-Lane permutations within management group. It first reproduces the stored genus-level N15 estimate (r 0.033174) exactly. The result is post hoc, enters no label, pooling or figure, and is written to results/late_posthoc_alberta_phylum/. Result, oriented to the published direction: T2 r -0.003 (95% CI -0.086 to 0.080), Freedman-Lane p 0.951; T3 r -0.076 (-0.158 to 0.007), p 0.075; both intervals exclude r = 0.15 in the published direction. Up to 48 of the 567 animals may be Li et al. discovery animals (Amendment 39). 3. Disclosure, no refit. In the methane ANCOM-BC2 fits (script 81, Amendment 36 item 3) the summed target features M2 and M3 were added beside their member genera, so their reads entered the model twice (one or two of about 105 features per table); scripts 21 and 65 replace the member genera. The permutation nulls used the same tables. The manuscript states this and limits the inflation statement to the configuration used. 4. Reporting only. Fig. 3 prints interval bounds with three decimals where two would put them on a benchmark they do not reach (script 162); Additional files 1 and 2 are rebuilt without historical sheets or references to drafts (script 164); the main text gives the pre-specified and post hoc analyses in one Methods paragraph and leaves amendment numbers to Additional file 3. No estimate, interval or label of any earlier analysis changes.
