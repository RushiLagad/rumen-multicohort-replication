#!/usr/bin/env python3
"""150: scripted diff of every number printed in the manuscript against the archived outputs (DRAFT22_NOTES item 1; DRAFT23_NOTES item 7).
Reporting only: no result is changed to match the text.

Usage
  150_number_diff.py fill  MANIFEST [root]        compute stored_value for every manifest row from its source (rows are never edited otherwise)
  150_number_diff.py check MANIFEST DOCX [root] [REPORT]   diff the manuscript against the manifest; exit 1 if any list is non-empty

The manuscript is read with python-docx: body paragraphs of Abstract, Background, Methods, Results, Discussion, Conclusions, the figure legends
(section Figures) and Tables 1 to 5 with their notes (section Tables), split into sentences (table cells are units of their own). Every number is
extracted; numbers are excluded by rule (printed in the report): reference numbers in brackets, figure, table, file, section, item, row and amendment
numbers, dates and years, software names and versions, accessions, DOIs and URLs, and digits attached to letters (16S, CH4, IDs such as N15).
Spelled-out numbers are not extracted.

Manifest columns (results/manifest/draft*_all_numbers.tsv): id, section, subsection, paragraph, sentence, printed, occurrence, source, row_key,
column, stored_value, rule, note.
  source    a file relative to the root (results/..., plan/..., docs/..., scripts/...; a workbook sheet as path.xlsx#Sheet), 'same' (row_key = id
            of another row) or 'formula'
  row_key   a pandas query selecting rows of the file (empty: all rows); for plan or doc sources a regular expression that a line must match
  column    a column, or an aggregate: count, sum(c), mean(c), median(c), min(c), max(c), nunique(c), absmax(c); for formula, a Python
            expression over v('id') (the stored value of another row)
  rule      how the printed value is recomputed from the stored one: a comma list of transformations (x100, neg, abs, divk:N) and a check:
            round (default: the printed value is the stored value rounded to the printed decimals; a tie may round either way),
            exact (equal as numbers), plan or line (the printed number appears in the matched line of the source document, e.g. the plan or a
            summary.txt output; stored_value gives the line). column may also be expr:<Python> over the selected rows x (a pandas DataFrame).
Location matching: each manifest row is matched to a unit with the same section and subsection and the most similar sentence (difflib ratio
>= 0.6), or, for a table cell, the cell with the same row label and column header (column cell); then to the occurrence-th instance of its
printed token in that unit.
"""
import sys, os, re, csv, difflib, math, collections
import pandas as pd
import zipfile, xml.etree.ElementTree as ET

SCOPE_H1 = ["Abstract", "Background", "Methods", "Results", "Discussion", "Conclusions", "Figures", "Tables"]
MONTHS = "January|February|March|April|May|June|July|August|September|October|November|December|Jan|Feb|Mar|Apr|Jun|Jul|Aug|Sep|Sept|Oct|Nov|Dec"
NUM = re.compile(r"(?<![\w.\-−/])([−-]?\d+(?:,\d{3})*(?:\.\d+)?)(%?)")
SEQ = r"\d+[a-z]?(?:\s*(?:,|and|to|–|-|or)\s*\d+[a-z]?)*"
EXCL = [   # (name, regex over the unit text; every number inside a match is excluded)
    ("reference", r"\[[\d,\s–\-]+\]"),
    ("figure/table/file/amendment number", r"\b(?:Figs?\.|Figures?|Tables?|Additional files?|Amendments?|Sections?|items?|Parts?|addend(?:um|a)|Rows?|rows?|steps?|reference)\s+" + SEQ),
    ("software name or version", r"\b(?:MicrobiomeStat|DADA2|metafor|Bracken|Kraken|fastp|minimap2|cutadapt|pandas|Python|ANCOMBC|SILVA|GTDB r)\s+\d+(?:\.\d+)*"),
    ("date", r"\b\d{1,2}(?:\s*(?:,|and|to|–)\s*\d{1,2})?\s+(?:" + MONTHS + r")(?:\s+\d{4})?\b|\b(?:" + MONTHS + r")\s+\d{4}\b"),
    ("year", r"(?<![\d,.])(?:19|20)\d{2}(?![\d,.%])"),
    ("version or release", r"\b(?:version|release|v|R|r)\s?\d+(?:\.\d+)+\b|\b\d+\.\d+\.\d+\b|\brelease\s+\d+\b|\bv\d+(?:\.\d+)*(?:-\w+)?"),
    ("accession, DOI or URL", r"\b(?:PRJ[A-Z]{2}\d+|SRR\d+|ERR\d+|10\.\d{4,}/\S+|doi:\S+|https?://\S+|zenodo\.\d+)"),
    ("unit attached (16S, CH4, 1/D)", r"\b\d+(?=[A-Za-z])|(?<=[A-Za-z])\d+"),
    ("affiliation or footnote mark", r"\^\(?[\d,*]+\)?"),
]
EXCL_RE = [(n, re.compile(p)) for n, p in EXCL]

def norm_sent(s): return re.sub(r"\s+", " ", s.replace(" ", " ")).strip()

def split_sentences(text):
    t = norm_sent(text)
    # protect common abbreviations
    prot = {"et al.": "et al\u0001", "e.g.": "e\u0001g\u0001", "i.e.": "i\u0001e\u0001", "Fig.": "Fig\u0001", "Figs.": "Figs\u0001", "vs.": "vs\u0001", "approx.": "approx\u0001", "No.": "No\u0001", "spp.": "spp\u0001", " sp.": " sp\u0001", "M.": "M\u0001", "P.": "P\u0001", "S.": "S\u0001", "B.": "B\u0001", "R.": "R\u0001", "E.": "E\u0001", "Ref.": "Ref\u0001"}
    for k, v in prot.items(): t = t.replace(k, v)
    parts = re.split(r"(?<=[.!?])\s+(?=[A-Z(“\"])", t)
    return [p.replace("\u0001", ".") for p in parts if p.strip()]

W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
def _ptext(p):
    """paragraph text as python-docx gives it: w:t in document order (deleted text skipped), tabs and breaks kept"""
    out = []
    for el in p.iter():
        if el.tag == W + "t": out.append(el.text or "")
        elif el.tag == W + "tab": out.append("\t")
        elif el.tag in (W + "br", W + "cr"): out.append("\n")
    return "".join(out)

def _body(path):
    z = zipfile.ZipFile(path)
    styles = {}
    try:
        for st in ET.fromstring(z.read("word/styles.xml")).iter(W + "style"):
            nm = st.find(W + "name"); styles[st.get(W + "styleId")] = nm.get(W + "val") if nm is not None else st.get(W + "styleId")
    except KeyError: pass
    body = ET.fromstring(z.read("word/document.xml")).find(W + "body")
    for ch in body:
        if ch.tag == W + "p":
            ps = ch.find(W + "pPr/" + W + "pStyle"); sid = ps.get(W + "val") if ps is not None else "Normal"
            yield "p", styles.get(sid, sid), _ptext(ch)
        elif ch.tag == W + "tbl":
            rows = []
            for tr in ch.findall(W + "tr"):
                rows.append(["\n".join(_ptext(p) for p in tc.findall(W + "p")) for tc in tr.findall(W + "tc")])
            yield "t", None, rows

def units(path):
    """the manuscript as units: sentences of in-scope body paragraphs, and table cells (read from the .docx XML; no python-docx needed)"""
    out = []; h1 = h2 = None; para = 0; tabno = 0
    for kind, st, x in _body(path):
        if kind == "p":
            st = (st or "").replace("heading", "Heading")
            if st.startswith("Heading 1"): h1 = x.strip(); h2 = None; para = 0; continue
            if st.startswith("Heading 2"): h2 = x.strip(); para = 0; continue
            if h1 not in SCOPE_H1 or not x.strip(): continue
            para += 1
            for i, s in enumerate(split_sentences(x), 1):
                out.append({"section": h1, "subsection": h2 or "", "paragraph": para, "unit": f"s{i}", "text": s})
        elif kind == "t" and h1 == "Tables":
            tabno += 1; rows = x
            head = [norm_sent(c) for c in rows[0]] if rows else []
            for r, row in enumerate(rows):
                texts = [norm_sent(c) for c in row]
                rowkey = " | ".join(t for t in texts if not re.search(r"\d", t))     # the row's label cells (no digits)
                for c, t in enumerate(texts):
                    out.append({"section": "Tables", "subsection": f"Table {tabno}", "paragraph": r, "unit": f"c{c}", "text": t,
                                "cell": f"{rowkey} || {head[c] if c < len(head) else ''}" if r > 0 else f"header || {t}"})
    return out

def numbers(text):
    """(printed, start, end, excluded_reason or '') for every number token"""
    ex = []
    for n, rx in EXCL_RE:
        for m in rx.finditer(text): ex.append((m.start(), m.end(), n))
    res = []
    for m in NUM.finditer(text):
        tok = m.group(1) + m.group(2); a, b = m.start(), m.end()
        why = next((n for s, e, n in ex if s <= a and b <= e + (1 if m.group(2) else 0)), "")
        if not why and re.match(r"[−-]?\d+\.\d+\.\d", text[a:a + 12]): why = "version or release"
        res.append((tok, a, b, why))
    return res

def to_float(tok):
    t = tok.replace("−", "-").replace(",", "").rstrip("%")
    return float(t)


# ---------------------------------------------------------------- stored values
_cache = {}
def read_table(root, rel):
    if rel not in _cache:
        if ".xlsx#" in rel:   # a sheet of a workbook: path.xlsx#Sheet name
            f, sh = rel.split("#", 1)
            _cache[rel] = pd.read_excel(os.path.join(root, f), sheet_name=sh, dtype={"id": str})
        else:
            p = os.path.join(root, rel)
            sep = "," if rel.endswith(".csv") else "\t"
            _cache[rel] = pd.read_csv(p, sep=sep, dtype={"id": str}, keep_default_na=True, low_memory=False)
    return _cache[rel]

AGG = re.compile(r"^(count|sum|mean|median|min|max|nunique|absmax)(?:\((.*)\))?$")
def _binom_cdf(k, n, p):
    k, n = int(k), int(n)
    return sum(math.comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(0, k + 1))
def _bisect(f, lo=0.0, hi=1.0):
    for _ in range(100):
        mid = (lo + hi) / 2
        if f(mid): hi = mid
        else: lo = mid
    return (lo + hi) / 2
def cp_lo(x, n, a=0.05):
    """Clopper-Pearson lower bound"""
    x, n = int(x), int(n)
    return 0.0 if x == 0 else _bisect(lambda p: 1 - _binom_cdf(x - 1, n, p) >= a / 2)
def cp_hi(x, n, a=0.05):
    """Clopper-Pearson upper bound"""
    x, n = int(x), int(n)
    return 1.0 if x == n else _bisect(lambda p: _binom_cdf(x, n, p) <= a / 2)

def stored(root, row, rows_by_id, depth=0):
    src, key, col, rule = row["source"], row["row_key"], row["column"], row["rule"]
    if depth > 20: raise ValueError("formula depth")
    if src == "same":
        return stored(root, rows_by_id[key], rows_by_id, depth + 1)
    if src == "formula":
        v = lambda i: float(stored(root, rows_by_id[i], rows_by_id, depth + 1))
        return eval(col, {"v": v, "math": math, "abs": abs, "min": min, "max": max, "round": round, "cp_lo": cp_lo, "cp_hi": cp_hi})
    if {"plan", "line"} & set(rule.split(",")):
        lines = open(os.path.join(root, src), encoding="utf-8").read().split("\n")
        hits = [i for i, l in enumerate(lines, 1) if re.search(key, l)]
        if not hits: raise ValueError(f"no line matches /{key}/ in {src}")
        tok = row["printed"]; ntok = tok.replace(",", "").replace("−", "-").rstrip("%")
        if tok.endswith("%"):   # a percentage may be written as a proportion in the source (93% for 0.93)
            alt = f"{float(ntok) / 100:g}"
            good = [i for i in hits if re.search(r"(?<![\d.])" + re.escape(alt) + r"(?![\d])", lines[i - 1])]
            if good: return f"line {good[0]}"
        good = [i for i in hits if tok in lines[i - 1] or re.search(r"(?<![\d.])" + re.escape(ntok) + r"(?![\d])", lines[i - 1].replace(",", "").replace("−", "-"))]
        if not good: raise ValueError(f"/{key}/ matches line {hits[0]} of {src} but the number {tok} is not on it")
        return f"line {good[0]}"
    d = read_table(root, src)
    x = d.query(key, engine="python") if key.strip() else d
    if col.startswith("expr:"):   # T(path) reads another table, for a quantity spread over two files
        return eval(col[5:], {"x": x, "pd": pd, "math": math, "abs": abs, "T": lambda p: read_table(root, p)})
    m = AGG.match(col)
    if m:
        f, c = m.group(1), m.group(2)
        if f == "count": return len(x)
        s = pd.to_numeric(x[c], errors="coerce") if f != "nunique" else x[c]
        return {"sum": s.sum, "mean": s.mean, "median": s.median, "min": s.min, "max": s.max, "nunique": s.nunique, "absmax": lambda: s.abs().max()}[f]()
    if len(x) != 1: raise ValueError(f"{src}: query {key!r} selects {len(x)} rows, not 1")
    return x.iloc[0][col]

def recompute(row, value):
    """(ok, expected text) for the printed token under the row's rule"""
    rule = [r.strip() for r in row["rule"].split(",") if r.strip()]
    tok = row["printed"]
    if "plan" in rule or "line" in rule: return (str(value).startswith("line "), str(value))
    try: v = float(str(value).replace("−", "-"))
    except ValueError:
        return (False, f"not a number: {value}")
    for r in rule:
        if r == "x100": v *= 100
        elif r == "neg": v = -v
        elif r == "abs": v = abs(v)
        elif r.startswith("divk:"): v /= float(r[5:])
        elif r.startswith("nearest:"): n = float(r[8:]); v = math.floor(v / n + 0.5) * n
    p = to_float(tok); dec = len(tok.rstrip("%").split(".")[1]) if "." in tok else 0
    if "exact" in rule: return (abs(p - v) < 1e-9, fmt(v, dec))
    ok = abs(p - v) <= 0.5 * 10 ** -dec + 1e-9
    if ok and p == 0 and tok.startswith(("-", "−")): ok = v < 0   # a printed negative zero must come from a negative value
    return (ok, fmt(v, dec))

def fmt(v, dec): return f"{v:.{dec}f}".replace("-", "−")

# ---------------------------------------------------------------- manifest I/O
COLS = ["id", "section", "subsection", "paragraph", "cell", "sentence", "printed", "occurrence", "source", "row_key", "column", "stored_value", "rule", "note"]
def read_manifest(p):
    rows = list(csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"))
    for r in rows:
        for c in COLS: r.setdefault(c, "")
        r["occurrence"] = int(r["occurrence"] or 1)
    return rows

def write_manifest(rows, p):
    with open(p, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, COLS, delimiter="\t", lineterminator="\n", extrasaction="ignore"); w.writeheader(); w.writerows(rows)

def fill(manifest, root):
    rows = read_manifest(manifest); by = {r["id"]: r for r in rows}; bad = 0
    for r in rows:
        try:
            v = stored(root, r, by); r["stored_value"] = f"{v:.10g}" if isinstance(v, float) else str(v)
        except Exception as e:
            r["stored_value"] = ""; bad += 1; print(f"  {r['id']}: {e}")
    write_manifest(rows, manifest); print(f"filled {len(rows) - bad} of {len(rows)} rows" + (f"; {bad} failed" if bad else ""))
    return bad

# ---------------------------------------------------------------- check
def check(manifest, docx_path, root, report=None):
    rows = read_manifest(manifest); by = {r["id"]: r for r in rows}
    U = units(docx_path)
    toks = []                       # every included number in the text
    excluded = collections.Counter(); excl_list = []
    for ui, u in enumerate(U):
        occ = collections.Counter()
        for tok, a, b, why in numbers(u["text"]):
            if why: excluded[why] += 1; excl_list.append((why, tok, u["section"], u["text"][max(0, a - 30):b + 15])); continue
            occ[tok] += 1; toks.append({"u": ui, "tok": tok, "occ": occ[tok], "used": None})
    tok_index = {(t["u"], t["tok"], t["occ"]): t for t in toks}
    best = {}
    def find_unit(r):
        k = (r["section"], r["subsection"], r["sentence"], r.get("cell", ""))
        if k in best: return best[k]
        if r.get("cell"):   # a table cell: matched by its row label and column header, not by its text
            hit = [i for i, u in enumerate(U) if u["section"] == r["section"] and u["subsection"] == r["subsection"] and u.get("cell") == r["cell"]]
            if len(hit) > 1:   # two rows with the same label cells (e.g. two Table 4 rows with the same patterns): the cell whose text is closest
                sc = sorted(((difflib.SequenceMatcher(None, r["sentence"], U[i]["text"], autojunk=False).ratio(), i) for i in hit), reverse=True)
                hit = [sc[0][1]] if sc[0][0] >= 0.6 and (len(sc) == 1 or sc[0][0] > sc[1][0]) else []
            best[k] = hit[0] if len(hit) == 1 else None
            return best[k]
        cands = [(i, u) for i, u in enumerate(U) if u["section"] == r["section"] and u["subsection"] == r["subsection"]]
        sc = [(difflib.SequenceMatcher(None, r["sentence"], u["text"], autojunk=False).ratio(), i) for i, u in cands]
        sc = [s for s in sc if s[0] >= 0.6]
        best[k] = max(sc)[1] if sc else None
        return best[k]
    mism, gone, ok = [], [], 0
    for r in rows:
        ui = find_unit(r)
        t = tok_index.get((ui, r["printed"], r["occurrence"])) if ui is not None else None
        if t is None or t["used"]:
            gone.append(r); continue
        t["used"] = r["id"]
        try: v = stored(root, r, by)
        except Exception as e: mism.append((r, f"source error: {e}")); continue
        good, exp = recompute(r, v)
        if good: ok += 1
        else: mism.append((r, f"stored {v} gives {exp}"))
    orphan = [t for t in toks if not t["used"]]
    out = []
    P = out.append
    import hashlib
    md5 = hashlib.md5(open(docx_path, "rb").read()).hexdigest()
    try: commit = os.popen(f"git -C '{root}' rev-parse --short=8 HEAD 2>/dev/null").read().strip()
    except Exception: commit = ""
    P(f"# Number diff: {os.path.basename(docx_path)} (MD5 {md5}) against {os.path.relpath(manifest, root) if manifest.startswith(root) else manifest}" + (f", outputs at commit {commit}" if commit else ""))
    P(f"numbers in the text: {len(toks)}; excluded by rule: {sum(excluded.values())}; manifest rows: {len(rows)}; matched and recomputed: {ok}")
    P(f"mismatches: {len(mism)}; numbers with no manifest row: {len(orphan)}; manifest rows no longer in the text: {len(gone)}")
    sec = collections.Counter(U[t['u']]['section'] for t in toks); secok = collections.Counter(U[t['u']]['section'] for t in toks if t['used'])
    P("\n## Per section (numbers in text / matched to a manifest row)")
    for s in SCOPE_H1:
        if sec[s]: P(f"{s}: {sec[s]} / {secok[s]}")
    P("\n## Mismatches")
    for r, why in mism: P(f"{r['id']}\t{r['section']} | {r['subsection']} | p{r['paragraph']}\tprinted {r['printed']}\t{why}\t{r['source']} [{r['row_key']}] {r['column']}\t{r['sentence'][:160]}")
    P("\n## Numbers with no manifest row")
    for t in orphan:
        u = U[t["u"]]; P(f"{u['section']} | {u['subsection']} | p{u['paragraph']} {u['unit']}\t{t['tok']} (occurrence {t['occ']})\t{u['text'][:200]}")
    P("\n## Manifest rows no longer in the text")
    for r in gone: P(f"{r['id']}\t{r['section']} | {r['subsection']} | p{r['paragraph']}\t{r['printed']} (occurrence {r['occurrence']})\t{r['sentence'][:160]}")
    P("\n## Spelled-out numbers (not extracted, so not checked by this script; listed for a reading check)")
    WORDS = r"\b(zero|one|two|three|four|five|six|seven|eight|nine|ten|eleven|twelve|thirteen|fourteen|fifteen|sixteen|seventeen|eighteen|nineteen|twenty|thirty|forty|fifty|sixty|hundred|half|twice)\b"
    for u in U:
        for m in re.finditer(WORDS, u["text"], flags=re.I):
            P(f"{u['section']} | {u['subsection'][:40]} | p{u['paragraph']} {u['unit']}\t{m.group(1)}\t{u['text'][max(0, m.start() - 40):m.end() + 40]}")
    P("\n## Excluded by rule (counts, then every excluded number)")
    for k, n in excluded.most_common(): P(f"{k}: {n}")
    for why, tok, s, ctx in excl_list: P(f"{why}\t{tok}\t{s}\t{ctx}")
    txt = "\n".join(out) + "\n"
    if report: open(report, "w", encoding="utf-8").write(txt)
    print("\n".join(out[:4 + len(SCOPE_H1) + 2]))
    return 1 if (mism or orphan or gone) else 0

if __name__ == "__main__":
    a = sys.argv[1:]
    if not a or a[0] not in ("fill", "check"): sys.exit(__doc__)
    if a[0] == "fill":
        root = a[2] if len(a) > 2 else os.environ.get("RUMEN_ROOT", "/data/rumen_multicohort")
        sys.exit(1 if fill(a[1], root) else 0)
    root = a[3] if len(a) > 3 else os.environ.get("RUMEN_ROOT", "/data/rumen_multicohort")
    sys.exit(check(a[1], a[2], root, a[4] if len(a) > 4 else None))
