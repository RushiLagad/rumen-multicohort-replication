"""Amendment 49 (2026-11-29), a correction made after all results were seen: published direction of T3 Chloroflexi. Python side of lib_a49.R.
With A49=1 a script reads the corrected plan/target_keys.tsv, takes the inputs listed in scripts/a49_redirect.tsv from results/late_a49/ (A49_OUT overrides the
base, for the reproduction check only) and writes there; without A49 nothing changes. The originals are never overwritten."""
import os
import pandas as pd

LABEL = "correction made after all results were seen (Amendment 49): published direction of T3 Chloroflexi; no model refitted"


def on():
    return os.environ.get("A49") == "1"


def base(root):
    return os.environ.get("A49_OUT") or os.path.join(root, "results", "late_a49")


def redirect(root):
    m = pd.read_csv(os.path.join(root, "scripts", "a49_redirect.tsv"), sep="\t")
    return dict(zip(m.original, m.replacement))


def path_in(root, rel):
    """the Amendment 49 replacement of an input (path relative to the root) when A49=1 and one is listed, else the original"""
    m = redirect(root)
    if on() and rel in m:
        f = os.path.join(base(root), m[rel])
        if not os.path.exists(f):
            raise SystemExit(f"Amendment 49 input missing (run the earlier Amendment 49 step first): {f}")
        return f
    return os.path.join(root, rel)


def path_out(root, rel):
    """where an output listed in the redirect table goes under A49=1"""
    return os.path.join(base(root), redirect(root)[rel])


def gate(root):
    plan = open(os.path.join(root, "plan", "ANALYSIS_PLAN.md"), encoding="utf-8").read()
    assert any(l.startswith("**Amendment 49 (") for l in plan.splitlines()), "commit Amendment 49 first"
    a = pd.read_csv(os.path.join(root, "plan", "target_keys_a48.tsv"), sep="\t", dtype=str, keep_default_na=False)
    b = pd.read_csv(os.path.join(root, "plan", "target_keys.tsv"), sep="\t", dtype=str, keep_default_na=False)
    assert a.shape == b.shape and list(a.columns) == list(b.columns) and list(a.id) == list(b.id), "target keys differ in shape"
    d = [(i, c) for c in a.columns for i in a.index if a.at[i, c] != b.at[i, c]]
    assert len(d) == 1 and a.at[d[0][0], "id"] == "T3" and d[0][1] == "direction", f"Amendment 49 changes only the direction of T3: {d}"
    assert a.loc[a.id == "T3", "direction"].item() == "not stated (CHAR)" and b.loc[b.id == "T3", "direction"].item() == "higher in L-RFI (CHAR)"
