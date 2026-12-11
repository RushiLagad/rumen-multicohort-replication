#!/usr/bin/env python3
"""164: Additional files 1 and 2 for submission (reporting only; no estimate changes except the added post hoc sheet).

Reads results/additional_files_draft26/ and writes results/additional_files_submission/; refuses to overwrite.
Asked for by the internal review of 10 December 2026:
  - historical and superseded sheets are left out (they stay in results/additional_files_draft26/ and in the archive);
  - sheets get plain names in a reading order, and each Notes sheet becomes a guide with one row per sheet;
  - no reference to manuscript drafts; figure and table numbers are those of the submitted manuscript;
  - Alberta status of the Li phylum targets T2 and T3 and their overlap rows now say what happened: the phylum table was
    not built for Alberta, against plan Section 4, and a post hoc CLR test was run (script 163), added to Additional file 2.
Usage: 164_additional_files_submission.py [root]   (needs openpyxl)
"""
import os, sys, csv
import openpyxl
from openpyxl.styles import Font, Alignment

root = sys.argv[1] if len(sys.argv) > 1 else "/data/rumen_multicohort"
src = os.path.join(root, "results", "additional_files_draft26")
out = os.path.join(root, "results", "additional_files_submission")
os.makedirs(out, exist_ok=True)
F1, F2 = "Additional_file_1_targets.xlsx", "Additional_file_2_estimates.xlsx"
for f in (F1, F2):
    if os.path.exists(os.path.join(out, f)):
        sys.exit(f"exists, not overwritten: {f}")
BOLD = Font(bold=True)


def notes_sheet(wb, rows, title="Notes"):
    if title in wb.sheetnames:
        del wb[title]
    ws = wb.create_sheet(title, 0)
    for r in rows:
        ws.append(list(r))
    for c in ws[1]:
        c.font = BOLD
    ws.column_dimensions["A"].width = 32
    ws.column_dimensions["B"].width = 120
    for row in ws.iter_rows(min_row=2):
        row[1].alignment = Alignment(wrap_text=True, vertical="top")
        row[0].alignment = Alignment(vertical="top")


def replace_text(ws, mapping):
    n = 0
    for row in ws.iter_rows():
        for c in row:
            if isinstance(c.value, str):
                v = c.value
                for a, b in mapping.items():
                    v = v.replace(a, b)
                if v != c.value:
                    c.value = v; n += 1
    return n


# ------------------------------------------------------------------ Additional file 1
wb = openpyxl.load_workbook(os.path.join(src, F1))
for s in ["Ledger A48 (historical)", "Ledger A46 (historical)"]:
    del wb[s]
ws = wb["Targets"]; hdr = [c.value for c in ws[1]]
ci, cs = hdr.index("ID"), hdr.index("Alberta (16S, RFI, all animals): status")
for row in ws.iter_rows(min_row=2):
    if row[ci].value in ("T2", "T3"):
        row[cs].value = ("phylum table not built for Alberta, against plan section 4; post hoc CLR test in Additional file 2, "
                         "sheet 'Alberta phylum (post hoc)'")
ws.cell(row=1, column=hdr.index("Mapping confidence (48.8)") + 1).value = "Mapping confidence"
ws = wb["Overlap audit"]; hdr = [c.value for c in ws[1]]
ia, ic, ib, ir, ip = (hdr.index(k) for k in ("id", "cohort", "basis", "role", "in_primary_estimate"))
for row in ws.iter_rows(min_row=2):
    if row[ia].value in ("T2", "T3") and row[ic].value == "alberta_all":
        row[ir].value = "Possible overlap, post hoc estimate only"
        row[ib].value = ("Up to 48 Alberta animals are Li et al. discovery animals (Amendment 39). No primary estimate exists: the phylum table "
                         "was not built for Alberta. The post hoc CLR estimate (Additional file 2, 'Alberta phylum (post hoc)') includes all "
                         "567 animals, so the bound applies to it.")
notes_sheet(wb, [
    ("Sheet or item", "Description"),
    ("How to read this file", "Start with 'Targets' (every pre-specified target, its published value and how it maps in each cohort) and "
     "'Evidence ledger' (one row per testable target with its estimate, interval and labels). Amendment numbers refer to the analysis "
     "plan and its dated amendments in Additional file 3."),
    ("Targets", "All 82 targets drawn from the literature (plan/target_keys.tsv): Li et al. set (6, codes T), Nelore set (64, N), canonical "
     "set (6, C), methane set (3, M) and secondary methane set (3, S). For each cohort: mapped feature, prevalence and status. TGT_<id> is "
     "a feature formed by summing the reference keys of that target. Published value type: q for the Nelore set (Supplementary Table 7 of "
     "Conteville et al. 2023), p for the Li set; blank where no value was published. The published direction of T3 (Chloroflexi) was "
     "corrected after a final check against the source (Amendment 49); the earlier entry is kept beside it."),
    ("Evidence ledger", "One row per testable target (27 RFI, 11 methane): source claim, site, phenotype, published direction and kind of "
     "evidence; r_clr, the CLR partial correlation (single-cohort estimate when k = 1, pooled REML estimate when k >= 2) with lo_95 and "
     "hi_95, the modified Knapp-Hartung interval or the cohort's Fisher-z interval; benchmark exclusions; label_primary_a37, the primary "
     "replication label (calibrated ANCOM-BC2); label_a47, the label re-derived under the CLR estimand; mapping_lowest, the lowest mapping "
     "confidence class over the cohorts that tested the target."),
    ("Overlap audit", "One row per target and cohort: independent test, discovery cohort (not tested), re-analysis (sensitivity pooling only) "
     "or possible overlap, with whether a primary estimate is affected. Up to 48 Li et al. discovery animals are among the 567 Alberta "
     "animals; the only Li targets with an Alberta estimate are T2 and T3, in the post hoc test. Wallace farm SE1 may overlap the "
     "Danielsson et al. herd for the clade ratio (M1)."),
    ("Mapping confidence", "One row per target and independent cohort: MC1, one key with the exact genus name in that cohort's taxonomy; MC2, "
     "a GTDB-suffixed genus or several keys summed; MC3, a family or phylum aggregate, or the clade ratio; MC4, species level."),
    ("Source audit", "Source, host and n, contrast, phenotype and units, and direction behind each methane claim. A methane target is a "
     "matched claim only if a source independent of the test cohort reports it in cattle for daily output with a stated direction; only "
     "S1 (Sharpea) changes class, to a cross-phenotype transfer."),
    ("Status codes", "tested; below 10% prevalence, not tested; no matching feature; not resolvable in this table (M1 and M3 where the "
     "amplified region or table cannot resolve them); not in this cohort's target list (for example Nelore-set targets in the Nelore "
     "discovery cohort)."),
    ("Cohorts", "Nelore PRJNA987743 (52 animals); Charolais PRJEB70895, metatranscriptomes (30); Alberta PRJNA393057, 16S rRNA gene, all "
     "animals (567); Difford PRJEB28065, 16S rRNA gene (749 cows; M1 from the archaeal table); Wallace PRJNA517480, 16S rRNA gene "
     "(1,009 cows); Wallace RFI from NRC-predicted intake (1,004 cows, sensitivity only)."),
    ("Reference keys", "GTDB release 207 keys for the shotgun and metatranscriptome cohorts; the 16S rRNA gene cohorts match SILVA 138.1 "
     "names exactly. The Alberta phylum test uses the SILVA names of the GTDB phyla (Firmicutes; Chloroflexi)."),
    ("Built by", "scripts/104_additional_files.py, revised by scripts/161 and scripts/164 (reporting only)."),
])
for ws in wb.worksheets:
    replace_text(ws, {"Mapping confidence (48.8)": "Mapping confidence"})
wb.save(os.path.join(out, F1))

# ------------------------------------------------------------------ Additional file 2
wb = openpyxl.load_workbook(os.path.join(src, F2))
DROP = ["A46 effect size, pooled", "A46 exclusion counts", "A46 coverage", "A47 intervals (hist.)", "A47 exclusion counts (hist.)",
        "A47 labels (hist.)", "A49 published effects", "A49 changes", "A49 changes, summary"]
for s in DROP:
    del wb[s]
replace_text(wb["A49 counts"], {"final (draft 23)": "final", "Amendment 48 as run (draft 17)": "Amendment 48 as run",
                                "drafts 18 to 22 (after the 48.11 source audit)": "after the 48.11 source audit, before Amendment 49"})
replace_text(wb["A48 dairy not harmonized"], {"filled from the source papers for draft 18 (Amendment 48.3 'not harmonizable'); tabulated, not modelled":
                                              "filled from the source papers (Amendment 48.3); tabulated, not modelled"})
# post hoc Alberta phylum test (script 163)
ws = wb.create_sheet("Alberta phylum (post hoc)")
with open(os.path.join(root, "results", "late_posthoc_alberta_phylum", "alberta_phylum_li_targets.tsv")) as fh:
    for r in csv.reader(fh, delimiter="\t"):
        ws.append([float(v) if v.replace(".", "", 1).replace("-", "", 1).replace("e", "", 1).isdigit() else v for v in r])
for c in ws[1]:
    c.font = BOLD

# plain names, in reading order: (old, new, description)
S = [
 ("Versions", "Analysis versions", "Every analysis version: the RFI and methane primaries, sensitivity analyses, superseded versions and the late LinDA and ALDEx2 analyses, with the source file of each."),
 ("Per-cohort estimates", "Per-cohort estimates", "One row per target, cohort and version. W_raw, ANCOM-BC2 (or CLR) estimate / SE; null_SD_of_W, its SD over 200 within-design permutations; W_calibrated = W_raw / max(1, null SD); p_permutation = (b + 1) / (n + 1). Made before the T3 direction was corrected: T3 is recorded here as a claim without a direction."),
 ("Pooled results", "Pooled results", "One row per target and version: REML random-effects pooling of Fisher z over cohorts; k, cohorts pooled; q, Benjamini-Hochberg within each target set; loo_*, the leave-one-cohort-out checks; label, the pre-specified classification. published_dir: +1 higher with higher trait, -1 lower. Made before the T3 correction, as above."),
 ("A49 A37 labels", "Primary labels", "The primary replication labels (calibrated ANCOM-BC2, all Alberta animals), with the corrected T3 direction."),
 ("A49 labels", "CLR labels", "The labels re-derived under the CLR estimand with modified Knapp-Hartung pooling, with the corrected T3 direction (post hoc)."),
 ("A49 intervals", "CLR intervals", "Per target: the CLR partial r pooled by REML with modified Knapp-Hartung intervals (the designated procedure) and HKSJ, REML-Wald and fixed-effect comparators; k = 1, the cohort's own interval; benchmark exclusions in the published direction (Fig. 3) (post hoc)."),
 ("A49 exclusion counts", "CLR exclusion counts", "Exclusion counts by arm, single cohort or pooled, and method (post hoc)."),
 ("A49 eight claims, per cohort", "Claims tested twice, cohorts", "The seven matched claims testable in two cohorts and the Sharpea transfer (Table 3, Fig. 2, Additional file 4): per cohort n, df, CLR partial r with Fisher-z interval, parametric and Freedman-Lane p; calibrated ANCOM-BC2 W, r and interval; permutation p (post hoc)."),
 ("A49 eight claims, pooled", "Claims tested twice, pooled", "Pooled CLR r with modified Knapp-Hartung interval, tau-hat, I-squared; primary pooled r, q and label; reasons for no replicated label; pattern codes A to E per estimator; secondary criteria (reported only, never replication)."),
 ("A49 eight claims, secondary", "Secondary criteria", "Secondary criteria for every matched claim."),
 ("A49 concordance", "Directional concordance", "Share of cohort estimates with the published sign; the binomial p is descriptive only, because the estimates are not independent."),
 ("A49 counts", "Claim counts", "Matched claims and secondary-criterion counts under each classification of S1 (Sharpea) and T3."),
 ("A48 S1 against yield", "Sharpea against yield", "S1 (Sharpea) against Wallace methane per kg dry matter intake (k = 1)."),
 ("Alberta phylum (post hoc)", "Alberta phylum (post hoc)", "Post hoc (10 December 2026): T2 (Firmicutes) and T3 (Chloroflexi) at phylum rank in all 567 Alberta animals, required by plan section 4 but omitted for Alberta. CLR partial r with Fisher-z interval and Freedman-Lane p (9,999 permutations within management group), raw and oriented to the published direction; same design, filter, pseudocount and reference convention as the other Alberta CLR estimates (scripts/163_alberta_phylum_posthoc.py, which first reproduces the stored Selenomonas estimate exactly). Not part of the labels, the pooled estimates or Figs. 2 and 3."),
 ("A46 effect size, per cohort", "CLR effects, per cohort", "Per target and cohort: the CLR partial correlation with the trait given the covariates (r = t / sqrt(t^2 + df), Fisher-z SE 1 / sqrt(df - 1)); for Charolais a point-biserial partial correlation (post hoc)."),
 ("A46 Freedman-Lane ANCOM-BC2", "Freedman-Lane ANCOM-BC2", "ANCOM-BC2 on the methane primary targets with 200 Freedman-Lane permutations, p = (b + 1)/(B + 1); sensitivity only."),
 ("A47 validation", "Coverage, summary", "Interval coverage by simulation: result per method under the rule coverage + 2 MCSE >= 0.93 in every cell with tau <= 0.10."),
 ("A47 coverage, Check 1", "Coverage, pooling only", "Coverage of the pooling step alone, per cohort configuration and cell."),
 ("A47 coverage, Check 2", "Coverage, end to end", "End-to-end coverage on the real traits and covariates, per cell."),
 ("A47 configurations", "Coverage, configurations", "The cohort configurations simulated."),
 ("A47 per-cohort coverage", "Coverage, per cohort", "Per-cohort interval coverage."),
 ("A47 generator check", "Coverage, generator check", "Check that the simulation generator reproduces the intended true r and tau."),
 ("A47 four-cohort RFI", "Four-cohort RFI", "The RFI analysis with Wallace (NRC-predicted intake) as a fourth cohort, under the CLR estimand (sensitivity)."),
 ("A47 four-cohort labels", "Four-cohort RFI labels", "Labels of the four-cohort sensitivity analysis."),
 ("A47 null scan", "Scan null check", "For each scan table, 200 Freedman-Lane null replicates: probability of any Benjamini-Hochberg rejection at q < 0.05 with a Clopper-Pearson interval."),
 ("A47 null scan, replicates", "Scan null replicates", "The replicates behind the scan null check."),
 ("A48 ANCOM-BC2 configuration", "ANCOM-BC2 configuration", "Every ancombc2() argument as executed, with defaults resolved from the installed version. In the dairy tables the summed target features (Succinivibrionaceae, total archaea) were in the count table beside their member genera."),
 ("A48 ANCOM-BC2 label p check", "ANCOM-BC2 label p check", "The labels use parametric p values of the rescaled W; comparison with empirical permutation p values."),
 ("A48 ANCOM-BC2 filtered null", "ANCOM-BC2 null summary", "200 within-design permutation fits per table: share of genera at p < 0.05, unfiltered and passing the pseudo-count sensitivity filter; Benjamini-Hochberg and diff_robust counts (Fig. 5a; Additional file 5: Table S1)."),
 ("A48 ANCOM-BC2 null, per shuffle", "ANCOM-BC2 null per shuffle", "The per-shuffle values behind the null summary."),
 ("A48 ANCOM-BC2 real fits", "ANCOM-BC2 real fits", "The same quantities in the real fits."),
 ("A48 ANCOM-BC2 positive controls", "ANCOM-BC2 positive controls", "Benjamini-Hochberg and diff_robust counts for the detection-check terms."),
 ("A48 Charolais structural zeros", "Charolais structural zeros", "Charolais refit with structural-zero detection for the RFI class; sensitivity only."),
 ("A48 ANCOM-BC2 reading", "ANCOM-BC2 reading rule", "The reading of the filtered null fixed before it was run."),
 ("A48 dairy genera", "Dairy genera", "The 61 genera shared by Wallace and Difford: CLR partial r with 95% interval per cohort, Freedman-Lane p, Q and I-squared; methane, depth-adjusted and days-in-milk variants (Fig. 4b, c) (post hoc)."),
 ("A48 dairy agreement", "Dairy agreement", "Spearman rho, sign agreement and I-squared per variant; descriptive only, because genus estimates share animals and the CLR reference."),
 ("A48 dairy not harmonized", "Dairy differences", "Differences between the two dairy cohorts that cannot be harmonized (breed, production system and diet, methane method, rumen sampling, primers and read length), from the source papers."),
 ("A46 Wallace farms, summary", "Wallace farms, summary", "Leave-one-farm-out stability of the Wallace methane genera, with sign agreement and I-squared."),
 ("A46 Wallace farms, per farm", "Wallace farms, per farm", "Per-farm estimates with 95% intervals (uncalibrated within-farm ANCOM-BC2 fits)."),
 ("A48 farm random effects", "Wallace farm random effects", "REML random effects over the Wallace farms per feature and estimand, modified Knapp-Hartung interval and 95% prediction interval (post hoc)."),
 ("A48 farm leave-one-out", "Wallace farm leave-one-out", "Leave-one-farm-out refits of the random-effects model."),
 ("A48 farms, per farm CLR", "Wallace per-farm CLR", "Per-farm CLR partial r behind the random effects."),
 ("A48 CLR grid, robustness", "CLR grid, robustness", "Per target, whether its exclusion statement holds in all 12 cells of zero handling by CLR reference, and the cells where it fails (post hoc)."),
 ("A48 CLR grid, changes", "CLR grid, changes", "Every change from the reference cell (pseudocount 0.5, reference all features except the target)."),
 ("A48 CLR grid, pooled", "CLR grid, pooled", "Pooled estimates per cell."),
 ("A48 CLR grid, per cohort", "CLR grid, per cohort", "Cohort estimates per cell."),
 ("A48 Charolais influence", "Charolais influence", "30 leave-one-animal-out refits of the CLR pipeline: refits in which each exclusion holds, DFBETAS (post hoc)."),
 ("A48 Charolais refits", "Charolais refits", "Every leave-one-animal-out refit."),
 ("A48 MDE, per cohort", "Detectable effects, cohorts", "Minimum detectable r at 80% power, two-sided alpha 0.05, per cohort and table."),
 ("A48 MDE, pooled", "Detectable effects, pooled", "Fixed-effect minimum detectable r and expected modified Knapp-Hartung half-width at tau = 0 per pooled configuration."),
 ("A48 attenuation", "Attenuation scenarios", "Hypothetical reliability scenarios: observed r = true r x sqrt(trait x feature reliability), with assumed reliabilities 0.5, 0.7 and 0.9; no reliability is estimated."),
 ("A48 mapping, MC1 only", "Exact-genus mappings only", "Labels and exclusions using only exact-genus (MC1) cohort estimates, without refitting."),
 ("A48 clade ratio grid", "Clade ratio grid", "18 cells (assignment margin x pseudocount x minimum assigned share) x 4 analyses (post hoc)."),
 ("A48 clade ratio influence", "Clade ratio influence", "Wallace methane per kg dry matter intake: Cook's distance refit and MM regression."),
 ("A48 clade ratio assignment", "Clade ratio assignment", "Share of amplicon sequence variants assigned at each margin."),
 ("A49 diversity", "Li diversity endpoints", "The four diversity differences reported by Li et al., tested in the Nelore and Charolais cohorts (archaeal Simpson evenness as corrected)."),
 ("A49 diversity, per cohort", "Li diversity, per cohort", "Per cohort and index: genera present, rarefaction depth, n, df, t and partial r of the RFI term."),
]
names = [o for o, _, _ in S]
missing = [s for s in wb.sheetnames if s != "Notes" and s not in names]
assert not missing, f"sheets without a description: {missing}"
for old, new, _ in S:
    assert len(new) <= 31, new
    wb[old].title = new
wb._sheets = [wb["Notes"]] + [wb[new] for _, new, _ in S]
notes_sheet(wb, [("Sheet", "What it holds")] + [(new, d) for _, new, d in S] + [
    ("Reading", "Analyses marked post hoc were added after all primary results had been seen; they set no replication label. Superseded "
     "versions (Hartung-Knapp-Sidik-Jonkman intervals, labels before the T3 correction, and file comparisons) are kept in the archived "
     "repository. Amendment numbers refer to Additional file 3."),
    ("Built by", "scripts/104_additional_files.py, revised by scripts/161 and scripts/164 (reporting only); each sheet's source file is in "
     "the archived repository under results/."),
])
wb.save(os.path.join(out, F2))
print("written:", os.path.join(out, F1), os.path.join(out, F2), "| AF2 sheets:", len(wb.sheetnames))
