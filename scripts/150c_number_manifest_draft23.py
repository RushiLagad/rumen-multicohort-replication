#!/usr/bin/env python3
"""150c: builds results/manifest/draft23_all_numbers.tsv from the draft 22 manifest (150b) for the draft 23 manuscript.
1. Every row is moved to its draft 23 unit: the draft 22 unit it matched (by 150's rules) is paired with the most similar draft 23 unit in the same
   section and subsection (the subsection "None of the six claims ..." is now "None of the seven claims ..."); a table cell keeps its row label and
   column header, and two cells with the same key are told apart by their text.
2. Sources are moved to the Amendment 49 outputs (scripts/a49_redirect.tsv; the counts by kind of evidence read column after_49; the diversity rows
   read results/late_a49/diversity/diversity_pooled.tsv). Every row whose source has an Amendment 49 version reads that version, whether or not
   its printed value changed, so a value left at its draft 22 number is caught as a mismatch.
3. Printed values that changed in draft 23 are set here (PRINTED), rows whose number left the text are dropped (DROP), and rows for the new numbers
   are added (the T3 row of Table 4, the exploratory Simpson index, the Fig. 4 benchmark bands and the definition 1 - D).
Stored values are filled by 150 (mode fill).
Usage: python3 scripts/150c_number_manifest_draft23.py DRAFT22.docx DRAFT23.docx results/manifest/draft22_all_numbers.tsv results/manifest/draft23_all_numbers.tsv [root]"""
import sys, os, re, difflib, collections, importlib.util
H = os.path.dirname(os.path.abspath(__file__))
s = importlib.util.spec_from_file_location("nd", os.path.join(H, "150_number_diff.py")); nd = importlib.util.module_from_spec(s); s.loader.exec_module(nd)
D22, D23, M22, OUT = sys.argv[1:5]; ROOT = sys.argv[5] if len(sys.argv) > 5 else os.environ.get("RUMEN_ROOT", "/data/rumen_multicohort")
U22, U23 = nd.units(D22), nd.units(D23)
SUB = {"None of the six claims testable in two cohorts met the criterion, and they failed in different ways":
       "None of the seven claims testable in two cohorts met the criterion, and they failed in different ways"}
def ratio(a, b): return difflib.SequenceMatcher(None, a, b, autojunk=False).ratio()

def unit22(r):
    if r["cell"]:
        hit = [i for i, u in enumerate(U22) if u["section"] == r["section"] and u["subsection"] == r["subsection"] and u.get("cell") == r["cell"]]
        if len(hit) > 1: hit = [max(hit, key=lambda i: ratio(r["sentence"], U22[i]["text"]))]
        return hit[0] if hit else None
    c = [(ratio(r["sentence"], u["text"]), i) for i, u in enumerate(U22) if u["section"] == r["section"] and u["subsection"] == r["subsection"]]
    c = [x for x in c if x[0] >= 0.6]
    return max(c)[1] if c else None

def unit23(i22):
    u = U22[i22]; sub = SUB.get(u["subsection"], u["subsection"])
    if u.get("cell"):
        hit = [i for i, v in enumerate(U23) if v["section"] == u["section"] and v["subsection"] == sub and v.get("cell") == u["cell"]]
        if len(hit) > 1: hit = [max(hit, key=lambda i: ratio(u["text"], U23[i]["text"]))]
        return hit[0] if hit else None
    c = [(ratio(u["text"], v["text"]), i) for i, v in enumerate(U23) if v["section"] == u["section"] and v["subsection"] == sub]
    c = [x for x in c if x[0] >= 0.5]
    return max(c)[1] if c else None

A49 = "results/late_a49/"
RED = {l.split("\t")[0]: A49 + l.split("\t")[1] for l in open(os.path.join(ROOT, "scripts/a49_redirect.tsv")).read().splitlines()[1:] if l.strip()}
RED["results/late_diversity/diversity_pooled.tsv"] = A49 + "diversity/diversity_pooled.tsv"

# printed values that changed in draft 23 (id: printed, plus any field that changes with it)
PRINTED = {
    "matched": "21", "matched_k2": "7", "d0092": "0.913", "d0135": "19", "d0148": "21", "d0149": "7",
    "d0219": "14", "d0220": "16", "d0221": "15", "d0222": "16", "d0477": "21", "d0478": "6", "d0519": "0.10",
    "d0530": "43", "d0531": "20", "d0532": "18", "d0559": "−0.16", "d0612": "21", "d0645": "21", "d0669": "21", "d0672": "17",
    "d0877": "6", "d0879": "19", "d0881": "0", "d0883": "0"}
FIELDS = {
    "d0559": {"row_key": "index == 'archaeal_simpson_evenness'", "note": "archaeal Simpson evenness (1/D)/S, the source endpoint (Amendment 49)"},
    "d0561": {"row_key": "family.str.startswith('source endpoints')", "note": "q for the four source endpoints, BH over four (Amendment 49)"}}
DROP = {"d0136": "the RFI published claim without a direction (T3) is now a matched claim (Amendment 49)"}

rows = nd.read_manifest(M22); out = []; problems = []
for r in rows:
    if r["id"] in DROP: continue
    i22 = unit22(r)
    if i22 is None: problems.append(f"{r['id']}: no draft 22 unit"); continue
    i23 = unit23(i22)
    if i23 is None: problems.append(f"{r['id']}: no draft 23 unit for '{U22[i22]['text'][:80]}'"); continue
    v = U23[i23]; r = dict(r)
    r.update({"section": v["section"], "subsection": v["subsection"], "paragraph": v["paragraph"], "cell": v.get("cell", ""), "sentence": v["text"]})
    if r["id"] in PRINTED: r["printed"] = PRINTED[r["id"]]
    r.update(FIELDS.get(r["id"], {}))
    src = r["source"].split("#")[0]
    if src in RED: r["source"] = RED[src] + r["source"][len(src):]
    if r["source"].endswith("ledger/category_counts_v2.tsv") and r["column"] == "after_48_11": r["column"] = "after_49"
    r["stored_value"] = ""
    out.append(r)

# new rows, located by a substring of their draft 23 unit
occ = collections.Counter()
def at(section, contains, cell=None):
    hit = [i for i, u in enumerate(U23) if u["section"] == section and contains in u["text"] and (cell is None or u.get("cell", "").endswith(cell))]
    if len(hit) != 1: raise SystemExit(f"'{contains}' in {section}: {len(hit)} units")
    return hit[0]
def A(i, printed, source, key="", col="", rule="round", note="", rid=None):
    u = U23[i]; toks = [t for t, a, b, w in nd.numbers(u["text"]) if not w]
    taken = sum(1 for r in out if r["sentence"] == u["text"] and r["section"] == u["section"] and r["printed"] == printed)
    k = taken + 1
    if toks.count(printed) < k: raise SystemExit(f"'{printed}' occurrence {k} not in {toks}: {u['text'][:100]}")
    rid = rid or f"e{len(out) + 1:04d}"
    out.append({"id": rid, "section": u["section"], "subsection": u["subsection"], "paragraph": u["paragraph"], "cell": u.get("cell", ""), "sentence": u["text"],
                "printed": printed, "occurrence": k, "source": source, "row_key": key, "column": col, "stored_value": "", "rule": rule, "note": note})
PLAN = "plan/ANALYSIS_PLAN.md"; E8 = A49 + "eight/eight_claims.tsv"; P8 = A49 + "eight/eight_pooled.tsv"; DV = A49 + "diversity/diversity_pooled.tsv"
# Methods, late analyses: the definition 1 - D
i = at("Methods", "Simpson evenness was computed as the inverse Simpson index")
A(i, "1", "formula", "", "1", "exact", "definition: the Simpson index 1 − D")
# Results, late analyses: the exploratory Simpson index
i = at("Results", "The Simpson index, computed before Amendment 49")
A(i, "−0.13", DV, "index == 'archaeal_simpson'", "r", note="Simpson index 1 − D, exploratory, outside the correction family (Amendment 49)")
# Fig. 4 legend: benchmark bands
i = at("Figures", "Shaded bands mark r = 0.15 to 0.30")
for p in ("0.15", "0.30", "0.30"): A(i, p, PLAN, r"^3\. r = 0.30 and r = 0.15 are called benchmarks", "", "plan", "benchmark band drawn in Fig. 4 (scripts/139, p4)")
# Table 4, T3 row
i = at("Tables", "Nelore 0.01 (−0.27 to 0.29)")
for p, c, col in (("0.01", "nelore", "r_clr"), ("−0.27", "nelore", "lo_clr"), ("0.29", "nelore", "hi_clr"),
                  ("−0.24", "charolais_mrna", "r_clr"), ("−0.56", "charolais_mrna", "lo_clr"), ("0.15", "charolais_mrna", "hi_clr")):
    A(i, p, E8, f"id == 'T3' and cohort == '{c}'", col, note="Table 4, T3 Chloroflexi (Amendment 49)")
i = at("Tables", "−0.08 (−0.92 to 0.90), 0.03")
for p, col in (("−0.08", "r_mkh"), ("−0.92", "lo_mkh"), ("0.90", "hi_mkh"), ("0.03", "tau_hat")):
    A(i, p, P8, "id == 'T3'", col, note="Table 4, T3 Chloroflexi, pooled with the modified Knapp-Hartung interval (Amendment 49)")

if problems: raise SystemExit("\n".join(problems))
ids = [r["id"] for r in out]; assert len(ids) == len(set(ids))
nd.write_manifest(out, OUT); print(f"wrote {OUT}: {len(out)} rows ({len(rows)} draft 22 rows, {len(DROP)} dropped, {len(out) - len(rows) + len(DROP)} added)")
