#!/usr/bin/env python3
"""150d: moves a number manifest from one manuscript draft to the next when no printed number and no source changes (wording edits, references
renumbered, a DOI or version string updated). Every row of OLD_MANIFEST is located in OLD.docx by the rules of 150 and paired with the most similar
unit of NEW.docx in the same section and subsection (a table cell keeps its row label and column header; two cells with the same key are told apart
by their text); section, subsection, paragraph, cell and sentence are then taken from NEW.docx. Sources, rules and printed values are copied as they
are, so a number that changed in the new draft shows up in 150 check as a mismatch or as a number without a row. Stored values are filled by 150 (fill).
Used for draft 23 -> draft 24 (wording only, one reference added) and for the final file with the release DOI.
Usage: python3 scripts/150d_number_manifest_relocate.py OLD.docx NEW.docx OLD_MANIFEST NEW_MANIFEST"""
import sys, os, difflib, importlib.util
H = os.path.dirname(os.path.abspath(__file__))
s = importlib.util.spec_from_file_location("nd", os.path.join(H, "150_number_diff.py")); nd = importlib.util.module_from_spec(s); s.loader.exec_module(nd)
OLD, NEW, MOLD, MNEW = sys.argv[1:5]
U0, U1 = nd.units(OLD), nd.units(NEW)
def ratio(a, b): return difflib.SequenceMatcher(None, a, b, autojunk=False).ratio()

def unit_old(r):
    if r["cell"]:
        hit = [i for i, u in enumerate(U0) if u["section"] == r["section"] and u["subsection"] == r["subsection"] and u.get("cell") == r["cell"]]
        if len(hit) > 1: hit = [max(hit, key=lambda i: ratio(r["sentence"], U0[i]["text"]))]
        return hit[0] if hit else None
    c = [(ratio(r["sentence"], u["text"]), i) for i, u in enumerate(U0) if u["section"] == r["section"] and u["subsection"] == r["subsection"]]
    c = [x for x in c if x[0] >= 0.6]
    return max(c)[1] if c else None

def unit_new(i0):
    u = U0[i0]
    if u.get("cell"):
        hit = [i for i, v in enumerate(U1) if v["section"] == u["section"] and v["subsection"] == u["subsection"] and v.get("cell") == u["cell"]]
        if len(hit) > 1: hit = [max(hit, key=lambda i: ratio(u["text"], U1[i]["text"]))]
        return hit[0] if hit else None
    c = [(ratio(u["text"], v["text"]), i) for i, v in enumerate(U1) if v["section"] == u["section"] and v["subsection"] == u["subsection"]]
    c = [x for x in c if x[0] >= 0.5]
    return max(c)[1] if c else None

rows = nd.read_manifest(MOLD); out, problems = [], []
for r in rows:
    i0 = unit_old(r)
    if i0 is None: problems.append(f"{r['id']}: not found in {os.path.basename(OLD)}"); continue
    i1 = unit_new(i0)
    if i1 is None: problems.append(f"{r['id']}: no unit in {os.path.basename(NEW)} for '{U0[i0]['text'][:80]}'"); continue
    v = U1[i1]; r = dict(r)
    r.update({"section": v["section"], "subsection": v["subsection"], "paragraph": v["paragraph"], "cell": v.get("cell", ""), "sentence": v["text"], "stored_value": ""})
    out.append(r)
if problems: raise SystemExit("\n".join(problems))
nd.write_manifest(out, MNEW); print(f"wrote {MNEW}: {len(out)} rows moved from {os.path.basename(MOLD)}")
