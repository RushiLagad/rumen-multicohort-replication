#!/usr/bin/env python3
"""161: Additional files 1 to 3 for draft 26 (reporting only, no fit, no number changed).

Takes the v1.0.8 files in results/additional_files_draft18/ and writes results/additional_files_draft26/; refuses to overwrite.
Additional file 4 is drawn by scripts/160_figures_draft26.py (af4_seven_claims.pdf) and Additional file 5 is built with the manuscript.

Changes, all asked for by the pre-submission review of 8 December 2026:
  Additional file 1  'Targets' gains 'Published value type' (q for the Nelore set, Supplementary Table 7 of Conteville et al. 2023; p for the
                     Li set; blank where no value was published). 'Notes' gains a reading guide at the top and rows explaining r_clr,
                     label_a47, label_primary_a37 and the mapping-confidence codes MC1 to MC4.
  Additional file 2  'Notes' gains a reading guide at the top with links to the current (Amendment 49) sheets. Sheets that were superseded by
                     an Amendment 49 sheet keep their content and gain ' (hist.)' in the name; 'Pooled results' and 'Per-cohort estimates'
                     keep their names (they hold every analysis version) and the guide says which T3 rows predate Amendment 49.
                     In 'A49 published effects' the column r_published becomes 'r_published (exploratory)' and the comparison wording
                     'published magnitude excluded (interval below it)' becomes 'interval below the converted published value (exploratory)'.
                     'A49 changes' is a record of a past file comparison and is left as it is.
  Additional file 3  A reading guide and a contents list come first (with links into the document); the section 'How to read this file'
                     moves to the front; the 'Where reported' column of the Part 0 table and two Part 0 notes are renumbered to the draft 26
                     figures and tables. References inside amendment texts describe the drafts of their own date and are not changed.
Usage: 161_additional_files_draft26.py [root]   (needs openpyxl)
"""
import os, re, sys, zipfile, shutil, html
import openpyxl
from openpyxl.styles import Font, Alignment

ROOT = sys.argv[1] if len(sys.argv) > 1 else "/data/rumen_multicohort"
SRC = os.path.join(ROOT, "results", "additional_files_draft18")
OD = os.path.join(ROOT, "results", "additional_files_draft26")
OUT = {1: "Additional_file_1_targets.xlsx", 2: "Additional_file_2_estimates.xlsx", 3: "Additional_file_3_analysis_plan.docx"}
os.makedirs(OD, exist_ok=True)
for f in OUT.values():
    assert not os.path.exists(os.path.join(OD, f)), f"output exists, never overwritten: {f}"

WRAP = Alignment(wrap_text=True, vertical="top")


def insert_note_rows(ws, rows, at=2):
    """insert (item, description) rows into a two-column Notes sheet below the header"""
    ws.insert_rows(at, amount=len(rows))
    for i, (a, b) in enumerate(rows):
        ws.cell(at + i, 1, a).font = Font(bold=True); ws.cell(at + i, 1).alignment = WRAP
        ws.cell(at + i, 2, b).alignment = WRAP


def append_note_rows(ws, rows):
    r0 = ws.max_row + 1
    for i, (a, b) in enumerate(rows):
        ws.cell(r0 + i, 1, a).alignment = WRAP; ws.cell(r0 + i, 2, b).alignment = WRAP


# ---------------------------------------------------------------------------------------------------- Additional file 1
wb = openpyxl.load_workbook(os.path.join(SRC, OUT[1]))
t = wb["Targets"]
head = {c.value: c.column for c in t[1]}
cq = head["Published q or p"]; cs = head["Set"]
t.insert_cols(cq + 1)
t.cell(1, cq + 1, "Published value type").font = Font(bold=True)
n_type = {"q": 0, "p": 0}
for r in range(2, t.max_row + 1):
    v = t.cell(r, cq).value; s = t.cell(r, cs).value
    if v in (None, ""):
        continue
    typ = {"Nelore": "q", "Li": "p"}.get(s)
    assert typ, (r, s, v)
    t.cell(r, cq + 1, typ); n_type[typ] += 1
assert n_type == {"q": sum(1 for r in range(2, t.max_row + 1) if t.cell(r, cs).value == "Nelore" and t.cell(r, cq).value not in (None, "")),
                  "p": sum(1 for r in range(2, t.max_row + 1) if t.cell(r, cs).value == "Li" and t.cell(r, cq).value not in (None, ""))}
n = wb["Notes"]
insert_note_rows(n, [
    ("How to read this file (draft 26)",
     "Start with 'Targets' (every pre-specified target, its published value and how it maps in each cohort) and 'Evidence ledger' (one row "
     "per testable target with the final estimate, interval and labels). Sheets marked '(historical)' are earlier versions kept for the record. "
     "Figure and table numbers in this file follow the draft 26 manuscript where they refer to it; the ledger's evidence categories are those "
     "of Table 2 of the manuscript."),
])
append_note_rows(n, [
    ("Published value type (Targets)", f"Draft 26: q for the Nelore set (q-values from Supplementary Table 7 of Conteville et al. 2023; {n_type['q']} targets), "
     f"p for the Li set (p-values reported by Li et al. 2019; {n_type['p']} targets); blank where the source gives no value."),
    ("r_clr (Evidence ledger)", "CLR partial correlation of the target with the trait given the cohort's covariates (Amendment 46.1): the "
     "single-cohort estimate when k = 1, the pooled REML estimate when k >= 2. lo_95 and hi_95 are the modified Knapp-Hartung interval "
     "(Amendment 47), or the cohort's Fisher-z interval when k = 1."),
    ("label_a47 (Evidence ledger)", "Replication label re-derived under the CLR estimand with modified Knapp-Hartung pooling (Amendment 47.2), "
     "after the Amendment 49 correction of T3. It sets no claim of its own; the primary label is label_primary_a37."),
    ("label_primary_a37 (Evidence ledger)", "Primary replication label: calibrated ANCOM-BC2 (W rescaled by its permutation-null SD), all "
     "Alberta animals (Amendments 37 and 39), after the Amendment 49 correction of T3."),
    ("MC1 to MC4 (Mapping confidence)", "Amendment 48.8, per target and cohort: MC1, one reference key with the exact genus name in that "
     "cohort's taxonomy; MC2, a GTDB-suffixed genus or several keys summed; MC3, a family or phylum aggregate, or the clade ratio; MC4, "
     "species level. mapping_lowest in 'Evidence ledger' is the lowest class over the cohorts that tested the target."),
])
wb.save(os.path.join(OD, OUT[1]))

# ---------------------------------------------------------------------------------------------------- Additional file 2
wb = openpyxl.load_workbook(os.path.join(SRC, OUT[2]))
HIST = {"A47 intervals": "A47 intervals (hist.)", "A47 exclusion counts": "A47 exclusion counts (hist.)", "A47 labels": "A47 labels (hist.)"}
for old, new in HIST.items():
    assert len(new) <= 31 and old in wb.sheetnames
    wb[old].title = new
# references to renamed sheets in Notes
n = wb["Notes"]
for row in n.iter_rows():
    for c in row:
        if isinstance(c.value, str):
            v = c.value
            for old, new in HIST.items():
                v = v.replace(f"'{old}'", f"'{new}'")
            c.value = v
pe = wb["A49 published effects"]
for row in pe.iter_rows():
    for c in row:
        if c.value == "r_published":
            c.value = "r_published (exploratory)"
        elif isinstance(c.value, str) and "published magnitude excluded (interval below it)" in c.value:
            c.value = c.value.replace("published magnitude excluded (interval below it)", "interval below the converted published value (exploratory)")
CURRENT = ["A49 eight claims, per cohort", "A49 eight claims, pooled", "A49 labels", "A49 A37 labels", "A49 intervals", "A49 exclusion counts",
           "A49 published effects", "A49 diversity"]
guide = [("How to read this file (draft 26)",
          "Current results are in the sheets that start 'A49' (links below). They take the published direction of T3 Chloroflexi as corrected "
          "by Amendment 49 (higher in low-RFI Charolais steers). 'Per-cohort estimates' and 'Pooled results' hold every analysis version and were "
          "made before Amendment 49: there T3 is recorded as a claim without a stated direction, so its label reads 'not replicated (direction not "
          "stated)'. Its estimates are unchanged; only the direction-dependent columns differ (see 'A49 changes'). Sheets marked '(hist.)' were "
          "superseded by the A49 sheet of the same name. 'A49 eight claims' means the seven matched claims plus the Sharpea transfer "
          "(Table 3 and Fig. 2 of the manuscript; Additional file 4).")]
for s in CURRENT:
    assert s in wb.sheetnames, s
    guide.append((f"Current: {s}", f"=HYPERLINK(\"#'{s}'!A1\",\"Go to '{s}'\")"))
insert_note_rows(n, guide)
for i in range(len(guide) - 1):
    n.cell(3 + i, 2).font = Font(underline="single")
append_note_rows(n, [
    ("r_published (A49 published effects)", "Draft 26: published effects converted to r are exploratory. The conversions are not on the CLR "
     "scale, so a cohort interval lying below the converted value is a comparison of different estimands, not an exclusion of the published effect."),
    ("Figure numbers (draft 26)", "Draft 26 renumbered the figures: the former Figure 4 (clade ratio) is Fig. 4a, the former Figure 5 (Wallace "
     "against Difford) is Fig. 4b and 4c, and the former Figure 3 (calibration) is Fig. 5. Notes above that name figures by their draft 18 "
     "numbers say so."),
])
wb.save(os.path.join(OD, OUT[2]))

# ---------------------------------------------------------------------------------------------------- Additional file 3
z = zipfile.ZipFile(os.path.join(SRC, OUT[3]))
x = z.read("word/document.xml").decode()
a = x.index("<w:body>") + 8; b = x.rindex("<w:sectPr")
B = re.findall(r'<w:p[ >](?:(?!</w:p>).)*?</w:p>|<w:p/>|<w:tbl>.*?</w:tbl>', x[a:b], flags=re.S)
txt = lambda p: html.unescape("".join(re.findall(r"<w:t(?: [^>]*)?>([^<]*)</w:t>", p)))
idx = {txt(p): i for i, p in enumerate(B) if not p.startswith("<w:tbl")}
i_how = idx["How to read this file"]; i_part1 = next(i for i, p in enumerate(B) if txt(p).startswith("Part 1. "))
i_part0 = 0; assert txt(B[0]).startswith("Part 0.")
i_part2 = next(i for i, p in enumerate(B) if txt(p).startswith("Part 2. "))
# Part 0 table: renumber the Where reported column
REF = re.compile(r"Fig\. (\d)([ab]?)|Tables? (\d)")
FIGMAP = {("1", "b"): "Fig. 1c", ("2", ""): "Fig. 3", ("2", "a"): "Fig. 3a", ("2", "b"): "Fig. 3b", ("3", ""): "Fig. 5", ("3", "a"): "Fig. 5a",
          ("3", "b"): "Fig. 5b", ("4", ""): "Fig. 4a", ("5", ""): "Fig. 4b, c"}
TABMAP = {"1": "Table 1", "2": "Additional file 5: Table S1", "3": "Additional file 5: Table S2", "4": "Fig. 2; Table 3", "5": "Table 2"}


def renum(s):
    def f(m):
        if m.group(3):
            return TABMAP[m.group(3)]
        return FIGMAP[(m.group(1), m.group(2))]
    s = REF.sub(f, s)
    s = s.replace("Additional file 5: Table S2 versions", "Additional file 5: Table S2")
    return s


ADD5 = {"15", "21", "22", "23", "24", "25", "30", "31"}   # rows whose detail moved to Additional file 5 in draft 26
i_tab = next(i for i, p in enumerate(B[:i_how]) if p.startswith("<w:tbl"))
rows = re.findall(r"<w:tr[ >].*?</w:tr>", B[i_tab], flags=re.S)
newrows = []; changed = 0
for r in rows:
    cells = re.findall(r"<w:tc>.*?</w:tc>", r, flags=re.S)
    num = txt(cells[0])
    if num.isdigit():
        c = cells[2]; old = txt(c); new = renum(old)
        if num in ADD5 and "Additional file 5" not in new:
            new = new + "; Additional file 5"
        new = (new.replace("Table 3; Table 2; Fig. 3", "Fig. 3; Tables 2 and 3").replace("Additional files 1 and 2; Additional file 5", "Additional files 1, 2 and 5")
               .replace("Additional file 2; Additional file 5", "Additional files 2 and 5"))
        if new != old:
            ts = re.findall(r"<w:t(?: [^>]*)?>[^<]*</w:t>", c)
            assert len(ts) == 1, (num, len(ts))
            c2 = c.replace(ts[0], '<w:t xml:space="preserve">' + html.escape(new, quote=False) + "</w:t>")
            r = r.replace(c, c2); changed += 1
    newrows.append(r)
tab = B[i_tab]
for o, nn in zip(rows, newrows):
    tab = tab.replace(o, nn, 1)
B[i_tab] = tab
assert changed >= 25, changed


def edit_par(i, old, new):
    p = B[i]; ts = re.findall(r"<w:t(?: [^>]*)?>([^<]*)</w:t>", p)
    hit = [t for t in ts if html.escape(old, quote=False) in t or old in html.unescape(t)]
    assert len(hit) == 1, (i, old, len(hit))
    t0 = hit[0]; t1 = html.escape(html.unescape(t0).replace(old, new), quote=False)
    B[i] = p.replace(">" + t0 + "<", ">" + t1 + "<", 1)


i_n11 = next(i for i, p in enumerate(B[:i_how]) if txt(p).startswith("Two post hoc amendments"))
edit_par(i_n11, "(Table 3)", "(Additional file 5: Table S2)")
i_n13 = next(i for i, p in enumerate(B[:i_how]) if txt(p).startswith("Rows 35 and 36"))
edit_par(i_n13, "holds eight claims after row 35", "holds eight claims after row 35 (the seven matched claims plus the Sharpea transfer)")

# bookmarks at the amendments named in the contents list
MARK = {"am19": "Amendment 19 (", "am37": "Amendment 37 (", "am39": "Amendment 39 (", "am46": "Amendment 46 (", "am47": "Amendment 47 (",
        "am48": "Amendment 48 (", "am49": "Amendment 49 (", "part0": "Part 0. ", "part1": "Part 1. ", "part2": "Part 2. "}
for k, (name, start) in enumerate(MARK.items()):
    i = next(i for i, p in enumerate(B) if not p.startswith("<w:tbl") and txt(p).startswith(start))
    p = B[i]; j = p.index("</w:pPr>") + 8 if "</w:pPr>" in p else p.index(">") + 1
    B[i] = p[:j] + f'<w:bookmarkStart w:id="{9000 + k}" w:name="{name}"/><w:bookmarkEnd w:id="{9000 + k}"/>' + p[j:]

STY = lambda s: f'<w:pPr><w:pStyle w:val="{s}"/></w:pPr>'
R = lambda s, bold=False: f'<w:r>{"<w:rPr><w:b/></w:rPr>" if bold else ""}<w:t xml:space="preserve">{html.escape(s, quote=False)}</w:t></w:r>'
LINK = lambda anchor, s: f'<w:hyperlink w:anchor="{anchor}" w:history="1"><w:r><w:rPr><w:u w:val="single"/></w:rPr><w:t xml:space="preserve">{html.escape(s, quote=False)}</w:t></w:r></w:hyperlink>'
front = [f'<w:p>{STY("Heading1")}{R("Additional file 3. Analysis plan, amendments and analysis classification")}</w:p>',
         f'<w:p>{STY("FirstParagraph")}{R("This file has three parts. Part 0 classes every analysis reported in the paper as confirmatory, planned sensitivity or post hoc, and says where it is reported in the draft 26 manuscript. Part 1 lists every change to the analysis plan after version 1.0, with its date and its timing relative to the results. Part 2 is the full plan with all amendments, reproduced unedited from the project repository. References inside the amendment texts name figures and tables of the drafts of their own date; the current numbering is in the Part 0 table.")}</w:p>',
         f'<w:p>{STY("BodyText")}{R("Contents", True)}</w:p>']
for anchor, label in [("part0", "Part 0. Analysis classification (Amendment 48.10)"), ("part1", "Part 1. Deviation table"),
                      ("part2", "Part 2. Analysis plan with all amendments"),
                      ("am19", "Amendment 19: expansion to a multi-cohort study (3 November 2026)"),
                      ("am37", "Amendment 37: permutation calibration of ANCOM-BC2 (6 November 2026)"),
                      ("am39", "Amendment 39: all Alberta animals become the primary analysis (9 November 2026)"),
                      ("am46", "Amendment 46: CLR effect sizes and late analyses (12 November 2026)"),
                      ("am47", "Amendment 47: interval coverage and the modified Knapp-Hartung rule (13 November 2026)"),
                      ("am48", "Amendment 48: claims testable in two cohorts, ANCOM-BC2 audit, dairy comparison (17 November 2026)"),
                      ("am49", "Amendment 49: corrections of T3 and the archaeal diversity endpoint (29 November 2026)")]:
    front.append(f'<w:p>{STY("Compact")}{LINK(anchor, label)}</w:p>')
how = B[i_how:i_part1]
NB = front + how + B[i_part0:i_how] + B[i_part1:]
assert len(NB) == len(B) + len(front)
x2 = x[:a] + "".join(NB) + x[b:]
zo = zipfile.ZipFile(os.path.join(OD, OUT[3]), "w", zipfile.ZIP_DEFLATED)
for it in z.infolist():
    if it.filename.endswith("/"):
        continue
    d = z.read(it.filename)
    if it.filename == "word/document.xml":
        d = x2.encode()
    zo.writestr(it.filename, d)
zo.close()
print("Additional file 1:", n_type, "| Additional file 2: renamed", list(HIST.values()), "| Additional file 3: Part 0 cells renumbered", changed)
