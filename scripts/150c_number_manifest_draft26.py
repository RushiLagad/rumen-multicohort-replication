"""Migrate the draft 25 number manifest to draft 26 (main text and Additional file 5), then run the check.
Usage: python3 150c_number_manifest_draft26.py [root]   run in a folder that holds d26_clean.docx and AF5.docx (the draft 26 manuscript and
Additional file 5); writes draft26_all_numbers.tsv, draft26_af5_numbers.tsv, pairs26.txt and the two number-check reports there."""
import importlib.util, difflib, collections, csv, sys, shutil, zipfile, re, os
ROOT = sys.argv[1] if len(sys.argv) > 1 else '/data/rumen_multicohort'
spec = importlib.util.spec_from_file_location('nd', ROOT + '/scripts/150_number_diff.py'); nd = importlib.util.module_from_spec(spec); spec.loader.exec_module(nd)
OLD = nd.read_manifest(ROOT + '/results/manifest/draft25_all_numbers.tsv')
BYID = {r['id']: r for r in OLD}
def base(r, depth=0):
    return base(BYID[r['row_key']], depth + 1) if r['source'] == 'same' and depth < 20 else r
for r in OLD:      # every "same" row carries its base row's source, so that each manifest stands alone
    b = base(r)
    if b is not r:
        for k in ('source', 'row_key', 'column', 'stored_value', 'rule'): r[k] = b[k]
        r['note'] = (r.get('note', '') + f" [same value as {b['id']}]").strip()
# pairings that the similarity rule gets wrong: (token, occurrence, start of the new sentence) -> draft 25 row id or a new source
OVERRIDE = {
    ('35', 1, 'Three sets of Wallace genera'): 'd0430',
    ('19', 1, 'No target was labelled replicated in any of the 19'): 'd0129',
    ('0', 1, 'Interval coverage was evaluated'): 'd0082',
    ('0.30', 1, 'Interval coverage was evaluated'): 'd0083',
    ('0.30', 2, 'Interval coverage was evaluated'): 'd0088',
    ('5%', 1, 'In the spike-in scenarios'): 'd0591',
    ('0.05', 1, 'd The replication criterion'): 'd0063',
    ('82', 1, 'c From the 82'): {'source': 'results/manifest/headline_numbers.tsv', 'row_key': "key == 'targets_prespecified'", 'column': 'value', 'stored_value': '82', 'rule': 'exact', 'note': 'published targets, all sets'},
}
MAIN = 'd26_clean.docx'
# AF5 copy whose table heading is "Tables" so that the checker reads its tables
z = zipfile.ZipFile('AF5.docx'); zo = zipfile.ZipFile('AF5_check.docx', 'w', zipfile.ZIP_DEFLATED)
for it in z.infolist():
    d = z.read(it.filename)
    if it.filename == 'word/document.xml':
        d = d.decode().replace('>Supplementary tables<', '>Tables<').encode()
    zo.writestr(it.filename, d)
zo.close()
AFSC = ['Supplementary methods', 'Supplementary results', 'Tables']
Um = nd.units(MAIN)
nd.SCOPE_H1 = AFSC; Ua = nd.units('AF5_check.docx'); nd.SCOPE_H1 = ["Abstract", "Background", "Methods", "Results", "Discussion", "Conclusions", "Figures", "Tables"]
TABMAP = {'Table 1': ('m', 'Table 1'), 'Table 5': ('m', 'Table 2'), 'Table 4': ('m', 'Table 3'), 'Table 2': ('a', 'Table 1'), 'Table 3': ('a', 'Table 2')}


def toks(u):
    occ = collections.Counter(); out = set()
    for tok, a, b, why in nd.numbers(u['text']):
        if why: continue
        occ[tok] += 1; out.add((tok, occ[tok]))
    return out


TK = {('m', i): toks(u) for i, u in enumerate(Um)}; TK.update({('a', i): toks(u) for i, u in enumerate(Ua)})
ALL = [('m', i, u) for i, u in enumerate(Um) if not u.get('cell')] + [('a', i, u) for i, u in enumerate(Ua) if not u.get('cell')]
EXACT = collections.defaultdict(list)
for d, i, u in ALL: EXACT[u['text']].append((d, i))
used = set(); rows = {'m': [], 'a': []}; lost = []
for r in OLD:
    r = dict(r)
    if r.get('cell'):
        d, sub = TABMAP[r['subsection']]; r['subsection'] = sub; rows[d].append(r); continue
    want = (r['printed'], r['occurrence'])
    cands = [c for c in EXACT.get(r['sentence'], []) if want in TK[c] and (c, want) not in used]
    if not cands:
        sc = []
        for d, i, u in ALL:
            if want not in TK[(d, i)] or ((d, i), want) in used: continue
            ratio = difflib.SequenceMatcher(None, r['sentence'], u['text'], autojunk=False).ratio()
            if ratio >= 0.6: sc.append((ratio + (0.05 if u['section'] == r['section'] else 0), d, i))
        if sc:
            _, d, i = max(sc); cands = [(d, i)]
    if not cands:
        lost.append(r); continue
    # prefer the same section, then document order
    cands.sort(key=lambda c: ((Um if c[0] == 'm' else Ua)[c[1]]['section'] != r['section'], c[0], c[1]))
    d, i = cands[0]; u = (Um if d == 'm' else Ua)[i]
    used.add(((d, i), want))
    r['section'] = u['section']; r['subsection'] = u['subsection']; r['paragraph'] = u['paragraph']; r['sentence'] = u['text']
    rows[d].append(r)

# numbers in the new text with no row: pair each with the most similar draft 25 row that printed the same token
extra = {'m': [], 'a': []}; unpaired = []; MISS = {}
have = {d: collections.Counter() for d in 'ma'}
taken = {d: {(r['section'], r['subsection'], r['sentence'], r['printed'], r['occurrence']) for r in rows[d] if not r.get('cell')} for d in 'ma'}
PAIR = []
for d, U in (('m', Um), ('a', Ua)):
    for i, u in enumerate(U):
        if u.get('cell'): continue
        for tok, occ in sorted(TK[(d, i)]):
            if (u['section'], u['subsection'], u['text'], tok, occ) in taken[d]: continue
            sc = sorted(((difflib.SequenceMatcher(None, r['sentence'], u['text'], autojunk=False).ratio(), k) for k, r in enumerate(OLD) if r['printed'] == tok and not r.get('cell')), reverse=True)
            if not sc:
                unpaired.append((d, u['section'], u['subsection'], tok, u['text'][:200])); continue
            ratio, k = sc[0]; src = OLD[k]
            same = sorted((r for r in OLD if r['sentence'] == src['sentence'] and r['printed'] == tok and not r.get('cell')), key=lambda r: int(r['occurrence']))
            if len(same) > 1 and int(occ) <= len(same): src = same[int(occ) - 1]      # n-th occurrence in the new sentence takes the n-th in the old one
            ov = next((v for (t, o, st), v in OVERRIDE.items() if t == tok and o == int(occ) and st in u['text']), None)
            if isinstance(ov, str): src = BYID[ov]; ratio = 9
            n = dict(src); n['id'] = f"d26_{d}{len(extra[d]) + 1:03d}"; n['section'] = u['section']; n['subsection'] = u['subsection']; n['paragraph'] = u['paragraph']
            n['sentence'] = u['text']; n['occurrence'] = occ; n['note'] = (src.get('note', '') + f" [draft 26: same value as {src['id']}]").strip()
            if isinstance(ov, dict): n.update(ov); ratio = 9
            extra[d].append(n); PAIR.append((d, tok, occ, round(ratio, 2), src['id'], u['text'], src['sentence']))
for d in 'ma':
    ids = {r['id'] for r in rows[d] + extra[d]}
    need = set()
    for r in rows[d] + extra[d]:
        if r['source'] == 'formula': need |= set(re.findall(r"v\('([^']+)'\)", r['column']))
    miss = need - ids
    print('formula references missing from manifest', d, sorted(miss))
    MISS[d] = miss
for d, name in (('m', 'draft26_all_numbers.tsv'), ('a', 'draft26_af5_numbers.tsv')):
    nd.write_manifest(rows[d] + extra[d], name)
with open('pairs26.txt', 'w') as f:
    for p in PAIR: f.write(f"{p[0]}\t{p[1]} (occ {p[2]})\tsim {p[3]}\tfrom {p[4]}\n   NEW: {p[5][:260]}\n   OLD: {p[6][:260]}\n")
    f.write('\nUNPAIRED\n'); [f.write('\t'.join(map(str, x)) + '\n') for x in unpaired]
    f.write('\nLOST (draft 25 rows with no home)\n'); [f.write(f"{r['id']}\t{r['printed']}\t{r['section']}|{r['subsection']}\t{r['sentence'][:200]}\n") for r in lost]
print('rows main', len(rows['m']), '+', len(extra['m']), '| AF5', len(rows['a']), '+', len(extra['a']), '| unpaired', len(unpaired), '| lost', len(lost))
print('--- main check'); nd.check('draft26_all_numbers.tsv', MAIN, ROOT, 'Number_check_draft26_main.txt')
nd.SCOPE_H1 = AFSC
print('--- AF5 check'); nd.check('draft26_af5_numbers.tsv', 'AF5_check.docx', ROOT, 'Number_check_draft26_AF5.txt')
