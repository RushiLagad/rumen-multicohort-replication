#!/usr/bin/env python3
"""Post hoc (written 10 December 2026, after all results and an internal review): the Li et al. phylum targets in Alberta.

Plan Section 4 says that targets reported at phylum rank (T2 Firmicutes, T3 Chloroflexi) are tested at that rank by summing
counts to it. That was done for Nelore and Charolais, but the Alberta scripts (65) built only genus and family tables, so
T2 and T3 were never tested in Alberta. This script fills the gap with the CLR estimand only (no R or ANCOM-BC2 here):
the same animals (all 567, Amendment 39), design (management group + breed + RFI_z, groups under five animals excluded),
prevalence filter (10%), pseudocount (0.5) and CLR reference (all retained features) as lib_clr.R and lib_a46.R, with
Freedman-Lane permutations within management group (9,999, as Amendment 46 for 16S tables). Phyla are summed from the
SILVA 138.1 lineage of the cohort, as script 65 sums families. The genus-level N15 Selenomonas estimate is reproduced first
as a check against results/clr/alberta_genus_all_clr_targets.tsv.
Usage: 163_alberta_phylum_posthoc.py <repo root> <output dir>
"""
import sys, os
import numpy as np, pandas as pd

root, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
rd = lambda f: pd.read_csv(os.path.join(root, f), sep="\t", dtype=str, keep_default_na=False)

X = pd.read_csv(os.path.join(root, "profiles_16s/alberta/alberta_genus_counts.tsv"), sep="\t", index_col=0)
runs, an = rd("harmonized/alberta_runs.tsv"), rd("harmonized/alberta_animals.tsv")
aid = runs.set_index("run_accession").animal_id.reindex(X.columns)
assert aid.notna().all() and not aid.duplicated().any()
X.columns = aid.values
an = an[an.has_rfi.isin(["TRUE", "True"]) & an.animal_id.isin(X.columns)].copy()
an["group"] = an.diet + "|" + an.sex + "|" + an.collection_date
gs = an.group.value_counts()
an = an[an.group.map(gs) >= 5]
X = X[an.animal_id.values]
rfi = an.rfi.astype(float).values
rfi_z = (rfi - rfi.mean()) / rfi.std(ddof=1)

# design: intercept + group dummies + breed dummies (treatment coding as R's model.matrix) ; trait last
def dummies(s):
    lv = sorted(s.unique())
    return np.column_stack([(s.values == l).astype(float) for l in lv[1:]]) if len(lv) > 1 else np.empty((len(s), 0))
Z = np.column_stack([np.ones(len(an)), dummies(an.group), dummies(an.breed)])
assert np.linalg.matrix_rank(np.column_stack([Z, rfi_z])) == Z.shape[1] + 1
n, df = len(an), len(an) - Z.shape[1] - 1
Q, _ = np.linalg.qr(Z)
resid = lambda M: M - Q @ (Q.T @ M)          # residualise columns of M on Z
rx = resid(rfi_z[:, None])[:, 0]

def clr(A):
    B = A[(A > 0).mean(axis=1) >= 0.10]
    L = np.log(B + 0.5)
    return L - L.mean(axis=0)

def partial_r(C):                               # rows: features; partial r with the trait given Z
    E = resid(C.T.values).T
    return E, (E @ rx) / (np.sqrt((E ** 2).sum(axis=1)) * np.sqrt((rx ** 2).sum()))

def fl(E, B=9999, seed=20261210, batch=1000):   # Freedman-Lane within management group, (b + 1)/(B + 1)
    rng = np.random.default_rng(seed); g = an.group.values; idx = {lv: np.where(g == lv)[0] for lv in np.unique(g)}
    nE = np.sqrt((E ** 2).sum(axis=1)); r0 = (E @ rx) / (nE * np.sqrt((rx ** 2).sum())); b = np.zeros(len(E)); done = 0
    while done < B:
        k = min(batch, B - done); P = np.tile(np.arange(n), (k, 1))
        for i in idx.values():
            P[:, i] = i[np.argsort(rng.random((k, len(i))), axis=1)]
        U = resid(rx[P].T); U /= np.sqrt((U ** 2).sum(axis=0))
        R = (E @ U) / nE[:, None]; b += (np.abs(R) >= np.abs(r0)[:, None] - 1e-12).sum(axis=1); done += k
    return (b + 1) / (B + 1)

ci = lambda r: (np.tanh(np.arctanh(r) - 1.96 / np.sqrt(df - 1)), np.tanh(np.arctanh(r) + 1.96 / np.sqrt(df - 1)))

def aggregate(A, rank, keymap=None):
    """Script 65 convention: each mapped RFI target at this rank replaces its keys by one summed TGT_<id> row;
    TGT_ rows are left out of the CLR reference (lib_clr.R)."""
    t = tk[(tk.target_rank == rank) & (tk.status == "mapped") & (tk.n_keys.astype(int) > 0) & tk.phenotype.str.startswith("RFI")]
    A = A.copy()
    for _, row in t.iterrows():
        ks = keymap[row.id] if keymap else sorted({k.strip() for k in row.gtdb_keys.split(";") if k.strip()})
        ks = [k for k in ks if k in A.index]
        if not ks: continue
        A = pd.concat([A.drop(index=ks), A.loc[ks].sum().to_frame("TGT_" + row.id).T])
    B = A.loc[(A > 0).mean(axis=1) >= 0.10]; L = np.log(B + 0.5)
    return A, L - L.loc[~L.index.str.startswith("TGT_")].mean(axis=0)

# check: reproduce the stored genus-level N15 Selenomonas CLR estimate with the full script 65 aggregation
tk = rd("plan/target_keys.tsv")
_, Cg = aggregate(X, "genus")
_, rg = partial_r(Cg)
ref = pd.read_csv(os.path.join(root, "results/clr/alberta_genus_all_clr_targets.tsv"), sep="\t").set_index("id").loc["N15"]
r_ref = ref.W / np.sqrt(ref.W ** 2 + ref.df)
r_n15 = rg[list(Cg.index).index("TGT_N15")]
print(f"check N15: n {n}, df {df} (stored {int(ref.df)}), features {Cg.shape[0]}, r {r_n15:.6f} (stored {r_ref:.6f})")
assert df == int(ref.df) and abs(r_n15 - r_ref) < 1e-6

# phylum table from the cohort's SILVA lineage; T2 and T3 keys are the SILVA 138.1 names of the GTDB phyla in target_keys
# (GTDB Firmicutes and its suffixed phyla = SILVA Firmicutes; GTDB Chloroflexota = SILVA Chloroflexi)
lin = pd.read_csv(os.path.join(root, "results/16s/alberta/genus_lineage_silva.tsv"), sep="\t").set_index("genus")
ph = lin.phylum.reindex(X.index).fillna("unassigned_phylum")
P0 = X.groupby(ph.values).sum()
P, C = aggregate(P0, "phylum", keymap={"T2": ["Firmicutes"], "T3": ["Chloroflexi"]})
E, r = partial_r(C)
p = fl(E)
rows = []
for tid, silva, pub in [("T2", "Firmicutes", -1), ("T3", "Chloroflexi", -1)]:
    name = "TGT_" + tid; prev = float((P.loc[name] > 0).mean())
    if name not in C.index:
        rows.append(dict(id=tid, target=silva, rank="phylum", n=n, df=df, prevalence=round(prev, 3), status="filtered")); continue
    i = list(C.index).index(name); lo, hi = ci(r[i]); ro = pub * r[i]; lo_o, hi_o = sorted([pub * lo, pub * hi])
    rows.append(dict(id=tid, target=silva, rank="phylum", n=n, df=df, prevalence=round(prev, 3), features=C.shape[0], share_of_reads=round(float((P.loc[name] / P.sum()).median()), 4),
                     r=r[i], lo=lo, hi=hi, published_dir=pub, r_oriented=ro, lo_oriented=lo_o, hi_oriented=hi_o,
                     p_fl=p[i], B=9999, excl0_pub=lo_o > 0, excl_against=hi_o < 0, excl_15_pub=hi_o < 0.15, excl_30_pub=hi_o < 0.30,
                     status="ok", analysis="post hoc (10 December 2026): plan Section 4 phylum rank, omitted for Alberta in script 65"))
res = pd.DataFrame(rows)
res.to_csv(os.path.join(out, "alberta_phylum_li_targets.tsv"), sep="\t", index=False)
pd.DataFrame(dict(phylum=C.index, r=r, p_fl=p)).to_csv(os.path.join(out, "alberta_phylum_all.tsv"), sep="\t", index=False)
print(res.to_string())
