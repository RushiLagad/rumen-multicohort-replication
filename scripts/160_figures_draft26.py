#!/usr/bin/env python3
"""Draft 26 figure set (black and white, Arial or its metric clone Liberation Sans, 170 mm wide).

Run:  RUMEN_ROOT=/data/rumen_multicohort python3 scripts/160_figures_draft26.py [outdir]
Writes fig1_design, fig2_seven_claims, fig3_forest_pooled, fig4_dairy, fig5_calibration as PDF and 600 dpi PNG.
Reporting only: every number drawn is read from the stored outputs named in each function; nothing is refitted.

Inputs
  fig1  counts stated in the text (82 published targets, 38 testable, 21 matched claims, 7 testable in two cohorts), checked
        against results/late_a49/intervals/pooled_intervals.tsv and results/figures_draft18/table4_eight_claims.tsv
  fig2  results/figures_draft18/table4_eight_claims.tsv (per-cohort CLR partial r, Amendments 48 and 49)
  fig3  results/late_a49/intervals/pooled_intervals.tsv (version == primary; modified Knapp-Hartung intervals)
  fig4  results/methane_pooled*/estimates_calibrated.tsv (clade ratio, id M1); results/late_a48/dairy/genera.tsv, agreement.tsv
  fig5  results/scan_null and results/methane_dryrun per-seed ANCOM-BC2 fits when present (as scripts/103_figures_2to4.R),
        otherwise results/late_a48/ancombc2/null_per_shuffle.tsv; results/denovo_scan/scan_summary.tsv (largest q < 0.05 count);
        results/methane_dryrun and results/clr per-seed target fits (null SD of W)
"""
import os, re, sys, glob
import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.patches import FancyBboxPatch, Rectangle

ROOT = os.environ.get("RUMEN_ROOT", "/data/rumen_multicohort")
FONT = "Arial" if any(f.name == "Arial" for f in fm.fontManager.ttflist) else "Liberation Sans"
W170 = 170 / 25.4
K, G1, G2, G3 = "#000000", "#4d4d4d", "#8c8c8c", "#bdbdbd"      # black and three greys
BAND1, BAND2 = "#ececec", "#d4d4d4"                                # r = 0.15 to 0.30; r >= 0.30
S9, S8, S7 = 9, 8, 7


def style():
    plt.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": [FONT, "Arial", "Liberation Sans", "DejaVu Sans"],
        "mathtext.fontset": "custom", "mathtext.rm": FONT, "mathtext.it": FONT + ":italic", "mathtext.bf": FONT + ":bold", "mathtext.cal": FONT, "mathtext.sf": FONT, "mathtext.tt": FONT,
        "font.size": S9, "axes.labelsize": S8, "xtick.labelsize": S7, "ytick.labelsize": S7, "legend.fontsize": S7,
        "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.direction": "out", "ytick.direction": "out",
        "axes.spines.top": False, "axes.spines.right": False, "figure.facecolor": "white", "axes.facecolor": "white",
        "savefig.facecolor": "white", "pdf.fonttype": 42, "ps.fonttype": 42, "legend.frameon": False,
    })


def rd(*p, **k):
    return pd.read_csv(os.path.join(ROOT, *p), sep="\t", quoting=3, **k)


def num(v, d=2):
    v = 0.0 if abs(float(v)) < 1e-12 else float(v)      # exact zero has no sign; a small negative value keeps its sign
    return f"{v:.{d}f}".replace("-", "−")


ROMAN = {"unclassified", "total", "archaea", "clade", "vs", "to", "ratio", "group", "and"}


def tax(name):
    """mathtext label with Latin names in italics and the rest roman"""
    out = []
    for w in name.split(" "):
        if w in ROMAN or not re.match(r"^[A-Za-z.]+$", w):
            out.append(w.replace("_", r"\_"))
        else:
            out.append(r"$\mathit{" + w + "}$")
    return " ".join(out)


def letter(fig, x, y, s):
    fig.text(x, y, s, fontsize=10, fontweight="bold", ha="left", va="top")


# ------------------------------------------------------------------------------------------------ Fig. 1
def fig1():
    p = rd("results", "late_a49", "intervals", "pooled_intervals.tsv"); p = p[p.version == "primary"]
    e = rd("results", "figures_draft18", "table4_eight_claims.tsv")
    assert len(p) == 38 and (p.arm == "RFI").sum() == 27 and len(e) == 8 and (e.id != "S1").sum() == 7
    Wm, Hm = 170.0, 116.0
    fig = plt.figure(figsize=(W170, Hm / 25.4)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, Wm); ax.set_ylim(0, Hm); ax.axis("off")

    def box(x, y, w, h, head, body, fc="white"):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.2", fc=fc, ec=K, lw=0.7))
        ax.text(x + w / 2, y + h - 3.2, head, ha="center", va="top", fontsize=S8, fontweight="bold")
        ax.text(x + w / 2, y + h - 8.0, body, ha="center", va="top", fontsize=S7, linespacing=1.25)

    def arrow(x0, x1, y):
        ax.annotate("", xy=(x1, y), xytext=(x0, y), arrowprops=dict(arrowstyle="-|>", lw=0.8, color=K, shrinkA=0, shrinkB=0, mutation_scale=7))

    # a
    ax.text(2, Hm - 1.5, "a", fontsize=10, fontweight="bold", va="top")
    ax.text(8, Hm - 1.9, "A published claim is tested in cohorts that had no part in its discovery", fontsize=S9, va="top")
    yb, hb = Hm - 27.0, 18.5
    box(4, yb, 48, hb, "Discovery herd", "A rumen taxon is associated\nwith feed efficiency or methane,\nwith a stated direction")
    box(61, yb, 48, hb, "Independent test cohorts", "Same sampling site, trait\nand direction as the claim;\nno discovery animals")
    box(118, yb, 48, hb, "Replication criterion (d)", "Does the association recur\nwithout relying on a\nsingle cohort?")
    arrow(52.6, 60.4, yb + hb / 2); arrow(109.6, 117.4, yb + hb / 2)
    ax.text(4, yb - 3.0, "Not separated by this design: breed, diet, production system, sequencing assay and trait measurement differ between cohorts.",
            fontsize=S7, va="top", color=G1)
    # b
    yt = Hm - 38.5
    ax.text(2, yt, "b", fontsize=10, fontweight="bold", va="top"); ax.text(8, yt - 0.4, "Five public cohorts", fontsize=S9, va="top")
    cols = [(8, "Cohort"), (30, "Country"), (70, "Animals"), (86, "Data"), (119, "n"), (130, "Trait")]
    rows = [("Nelore", "Brazil", "beef", "shotgun metagenome", "52", "RFI"),
            ("Charolais", "France", "beef", "metatranscriptome", "30", "RFI class (extreme groups)"),
            ("Alberta", "Canada", "beef", "16S rRNA gene", "567", "RFI"),
            ("Difford", "Denmark", "dairy", "16S rRNA gene", "749", r"CH$_4$, g per day"),
            ("Wallace", "UK, Italy, Sweden, Finland", "dairy", "16S rRNA gene", "1,009", r"CH$_4$, g per day")]
    y0 = yt - 7.0
    for x, h in cols:
        ax.text(x + (5 if h == "n" else 0), y0, h, fontsize=S7, fontweight="bold", va="center", ha="right" if h == "n" else "left")
    ax.plot([8, 166], [y0 - 2.3, y0 - 2.3], color=K, lw=0.6)
    for i, r in enumerate(rows):
        y = y0 - 5.0 - 4.4 * i
        for (x, h), v in zip(cols, r):
            ax.text(x + (5 if h == "n" else 0), y, v, fontsize=S7, va="center", ha="right" if h == "n" else "left")
    ax.plot([8, 166], [y - 2.6, y - 2.6], color=K, lw=0.6)
    # c
    yt = y - 8.0
    ax.text(2, yt, "c", fontsize=10, fontweight="bold", va="top"); ax.text(8, yt - 0.4, "From published targets to claims tested twice", fontsize=S9, va="top")
    steps = [(82, "published targets"), (38, "testable in at least one independent cohort"), (21, "matched claims (same trait, stated direction)"),
             (7, "testable in two independent cohorts"), (0, "met the replication criterion")]
    for i, (n, lab) in enumerate(steps):
        yy = yt - 9.0 - 5.6 * i; w = 0.50 * n
        if n:
            ax.add_patch(Rectangle((16, yy - 1.9), w, 3.8, fc=[G3, G3, G2, G1, K][i], ec=K, lw=0.5))
        else:
            ax.plot([16, 16], [yy - 1.9, yy + 1.9], color=K, lw=0.8)
        ax.text(14.5, yy, str(n), fontsize=S8, fontweight="bold", ha="right", va="center")
        ax.text(16 + w + 1.5, yy, lab, fontsize=S7, va="center")
    # d
    ax.text(100, yt, "d", fontsize=10, fontweight="bold", va="top"); ax.text(106, yt - 0.4, "Replication criterion", fontsize=S9, va="top")
    ax.add_patch(FancyBboxPatch((100, yt - 36.0), 66, 29.0, boxstyle="round,pad=0,rounding_size=1.2", fc="white", ec=K, lw=0.7))
    ax.text(103, yt - 9.6, "A target is labelled replicated only if", fontsize=S7, fontweight="bold", va="top")
    for i, t in enumerate(["pooled Benjamini-Hochberg q < 0.05", "pooled sign matches the published direction", "both hold when each cohort is left out in turn"]):
        ax.text(103, yt - 14.6 - 4.3 * i, f"{i + 1}", fontsize=S7, fontweight="bold", va="top"); ax.text(107, yt - 14.6 - 4.3 * i, t, fontsize=S7, va="top")
    ax.text(103, yt - 28.2, "With two cohorts, each must carry the\nassociation on its own.", fontsize=S7, va="top", fontstyle="italic", linespacing=1.2)
    return fig


# ------------------------------------------------------------------------------------------------ Fig. 2
COH = {"Nelore": dict(marker="o", mfc=K), "Charolais": dict(marker="s", mfc="white"), "Alberta": dict(marker="^", mfc=G2),
       "Difford": dict(marker="D", mfc="white"), "Wallace": dict(marker="v", mfc=K)}
PATTERN = {"D": "Cohort signs differ", "B": "Against the published\ndirection in both cohorts", "E": "Published sign in both,\nimprecise",
           "C": "Both cohorts exclude\nr ≥ 0.15", "A": "Support in one cohort only"}
SHORT = {"M1": "M. gottschalkii to M. ruminantium clade ratio"}


def fig2():
    e = rd("results", "figures_draft18", "table4_eight_claims.tsv").set_index("id")
    order = ["T2", "T3", "T5", "N15", "T4", "T6", "M1", "S1"]; assert set(order) == set(e.index)
    fig = plt.figure(figsize=(W170, 4.15)); ax = fig.add_axes([0.375, 0.13, 0.36, 0.71])
    ax.axvspan(0.15, 0.30, color=BAND1, lw=0); ax.axvspan(0.30, 0.72, color=BAND2, lw=0); ax.axvline(0, color=K, lw=0.6, ls=(0, (3, 2)))
    ys = {}
    for i, cid in enumerate(order):
        y = len(order) - 1 - i - (0.45 if cid == "S1" else 0); ys[cid] = y
        r = e.loc[cid]; sgn = -1 if r.published_direction == "lower" else 1
        trait = "RFI" if r.arm == "RFI" else "methane"
        parts = list(re.finditer(r"(\w+) ([−\-\d.]+) \(([−\-\d.]+) to ([−\-\d.]+); n (\d+)\)", r.per_cohort_clr)); assert len(parts) == 2, r.per_cohort_clr
        for j, m in enumerate(parts):
            c = m.group(1); v, lo, hi = [sgn * float(x.replace("−", "-")) for x in m.group(2, 3, 4)]; lo, hi = min(lo, hi), max(lo, hi)
            yy = y + (0.17 if j == 0 else -0.17)
            ax.plot([lo, hi], [yy, yy], color=K, lw=0.9, solid_capstyle="butt", zorder=2)
            ax.plot([v], [yy], ls="none", ms=4.6, mec=K, mew=0.8, zorder=3, **COH[c])
        name = SHORT.get(cid, r.target)
        tr = ax.get_yaxis_transform()
        ax.text(-1.02, y + 0.16, f"{cid}  " + tax(name), transform=tr, fontsize=S8, ha="left", va="center", clip_on=False)
        sub = f"published: {r.published_direction} with higher {trait}" + (" yield (sheep); transfer" if cid == "S1" else "")
        ax.text(-1.02, y - 0.22, sub, transform=tr, fontsize=S7, color=G1, ha="left", va="center", clip_on=False)
        ax.text(1.04, y, PATTERN[r.pattern_clr[0]], transform=tr, fontsize=S7, ha="left", va="center", linespacing=1.15, clip_on=False)
    ysep = (ys["M1"] + ys["S1"]) / 2
    ax.plot([-1.02, 1.62], [ysep, ysep], transform=ax.get_yaxis_transform(), color=K, lw=0.5, ls=(0, (1, 2)), clip_on=False)
    ax.set_ylim(ys["S1"] - 0.6, len(order) - 0.4); ax.set_xlim(-0.82, 0.72); ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xticks([-0.6, -0.3, 0, 0.3, 0.6]); ax.set_xticklabels([num(t, 1) for t in [-0.6, -0.3, 0, 0.3, 0.6]])
    ax.set_xlabel("CLR partial r in each test cohort (95% CI)\npositive = the published direction")
    top = ax.get_xaxis_transform()
    ax.text(0.225, 1.012, "0.15 to\n0.30", transform=top, fontsize=S7, ha="center", va="bottom", linespacing=1.0)
    ax.text(0.51, 1.012, "r ≥ 0.30", transform=top, fontsize=S7, ha="center", va="bottom")
    ax.text(1.04, 1.012, "Pattern", transform=ax.transAxes, fontsize=S7, fontweight="bold", ha="left", va="bottom")
    ax.text(-1.02, 1.012, "Claim", transform=ax.transAxes, fontsize=S7, fontweight="bold", ha="left", va="bottom")
    hs = [plt.Line2D([], [], ls="none", ms=4.6, mec=K, mew=0.8, label=c, **COH[c]) for c in COH]
    fig.legend(handles=hs, loc="upper center", bbox_to_anchor=(0.5, 0.995), ncol=5, handletextpad=0.2, columnspacing=1.6, fontsize=S7)
    return fig


# ------------------------------------------------------------------------------------------------ Fig. 3
SEVEN = {"T2", "T3", "T4", "T5", "T6", "N15", "M1"}
FILL = {"e15": K, "e30": G2, "none": "white"}


def fig3():
    p = rd("results", "late_a49", "intervals", "pooled_intervals.tsv"); p = p[p.version == "primary"].copy()
    assert (p.arm == "RFI").sum() == 27 and (p.arm == "Methane").sum() == 11
    p["directional"] = p.published_dir.notna(); p["dir"] = p.published_dir.fillna(1)
    p["x"] = p.r * p.dir; p["xl"] = np.minimum(p.lo_mkh * p.dir, p.hi_mkh * p.dir); p["xh"] = np.maximum(p.lo_mkh * p.dir, p.hi_mkh * p.dir)
    tf = lambda s: s.astype(str).str.upper().eq("TRUE")
    e15, e30 = tf(p.excl_15_mkh), tf(p.excl_30_mkh)
    p["against"] = p.directional & (p.xh < 0)
    p["cat"] = np.where(e15, "e15", np.where(e30, "e30", "none"))
    assert ((p.arm == "RFI") & (p.cat != "none")).sum() == 8 and ((p.arm == "RFI") & (p.cat == "e15")).sum() == 5
    assert ((p.arm == "Methane") & (p.cat == "e15")).sum() == 6 and not (p.against & (p.cat != "e15")).any()
    desc = (p.k >= 2) & (p.statement != "validated"); assert list(p.id[desc]) == ["C1"]
    XL = 0.6
    fig = plt.figure(figsize=(W170, 7.55))
    H = {"RFI": 27, "Methane": 11}; unit = 0.765 / (38 + 3.2); bottom = 0.072
    axes = {}
    axes["Methane"] = fig.add_axes([0.335, bottom, 0.33, unit * (11 + 0.8)])
    axes["RFI"] = fig.add_axes([0.335, bottom + unit * (11 + 0.8) + 0.072, 0.33, unit * (27 + 0.8)])
    for arm, ax in axes.items():
        s = p[p.arm == arm].sort_values(["xh", "x"], ascending=[True, True]).reset_index(drop=True)
        trait = "RFI" if arm == "RFI" else r"CH$_4$"
        ax.axvspan(0.15, 0.30, color=BAND1, lw=0); ax.axvspan(0.30, XL, color=BAND2, lw=0); ax.axvline(0, color=K, lw=0.6, ls=(0, (3, 2)))
        tr = ax.get_yaxis_transform()
        for y, r in s.iterrows():
            lo, hi = max(r.xl, -XL), min(r.xh, XL)
            ax.plot([lo, hi], [y, y], color=K, lw=0.8, solid_capstyle="butt", zorder=2)
            if r.xh > XL: ax.plot([XL - 0.012], [y], marker=">", ms=3.6, color=K, ls="none", zorder=2, clip_on=False)
            if r.xl < -XL: ax.plot([-XL + 0.012], [y], marker="<", ms=3.6, color=K, ls="none", zorder=2, clip_on=False)
            mk = "D" if not r.directional else ("s" if r.against else "o")
            ax.plot([r.x], [y], marker=mk, ms=3.9 if mk != "D" else 3.6, mfc=FILL[r["cat"]], mec=K, mew=0.7, ls="none", zorder=3)
            ax.text(-0.985, y, r.id, transform=tr, fontsize=S7, ha="left", va="center", clip_on=False, fontweight="bold" if r.id in SEVEN else "normal")
            ax.text(-0.875, y, tax(SHORT.get(r.id, r.target)) + ("†" if r.id == "C1" else ""), transform=tr, fontsize=S7, ha="left", va="center", clip_on=False)
            pub = "not stated" if not r.directional else ("higher " if r.published_dir > 0 else "lower ") + trait
            ax.text(1.035, y, pub, transform=tr, fontsize=S7, ha="left", va="center", clip_on=False)
            ax.text(1.345, y, str(int(r.k)), transform=tr, fontsize=S7, ha="right", va="center", clip_on=False)
            ax.text(1.40, y, f"{num(r.x)} ({num(r.xl)} to {num(r.xh)})", transform=tr, fontsize=S7, ha="left", va="center", clip_on=False)
        ax.set_ylim(-0.7, len(s) - 0.3); ax.set_xlim(-XL, XL); ax.set_yticks([]); ax.spines["left"].set_visible(False)
        ax.set_xticks([-0.6, -0.3, 0, 0.3, 0.6]); ax.set_xticklabels([num(t, 1) for t in [-0.6, -0.3, 0, 0.3, 0.6]])
        ta = ax.transAxes
        for x, t, ha in [(1.035, "Published", "left"), (1.345, "k", "right"), (1.40, "r (95% CI)", "left"), (-0.985, "Target", "left")]:
            ax.text(x, 1.004, t, transform=ta, fontsize=S7, fontweight="bold", ha=ha, va="bottom")
        ttl = ("a   Feed efficiency (RFI): 27 targets, three beef cohorts, 649 animals" if arm == "RFI"
               else "b   Methane (g per day): 11 targets, two dairy cohorts, 1,758 cows")
        ax.text(-0.985, 1.0 + (0.052 if arm == "RFI" else 0.125), ttl, transform=ta, fontsize=S9, ha="left", va="bottom")
        if arm == "RFI": ax.tick_params(axis="x", length=0)
    axes["Methane"].set_xlabel("CLR partial r (single cohort or pooled), oriented so positive = the published direction")
    axes["RFI"].set_xticklabels([])
    top = axes["RFI"].get_xaxis_transform()
    mk = lambda m, fc, lab, ms=4: plt.Line2D([], [], ls="none", marker=m, ms=ms, mfc=fc, mec=K, mew=0.7, label=lab)
    h1 = [mk("o", K, "excludes r ≥ 0.15"), mk("o", G2, "excludes r ≥ 0.30 only"), mk("o", "white", "not resolved (r = 0.30 inside the interval)"),
          mk("s", K, "wholly against the published direction")]
    h2 = [mk("D", "white", "no published direction (fill as for circles)", 3.7), plt.Rectangle((0, 0), 1, 1, fc=BAND1, ec="none", label="benchmark r = 0.15 to 0.30"),
          plt.Rectangle((0, 0), 1, 1, fc=BAND2, ec="none", label="benchmark r ≥ 0.30"), plt.Line2D([], [], color="none", label="bold code: claim shown in Fig. 2")]
    kw = dict(loc="upper left", handletextpad=0.4, columnspacing=1.3, fontsize=S7, borderaxespad=0)
    fig.legend(handles=h1, bbox_to_anchor=(0.012, 0.992), ncol=4, **kw)
    fig.legend(handles=h2, bbox_to_anchor=(0.012, 0.970), ncol=4, **kw)
    return fig


# ------------------------------------------------------------------------------------------------ Fig. 4
def fig4():
    p = rd("results", "late_a49", "intervals", "pooled_intervals.tsv"); m1 = p[(p.version == "primary") & (p.id == "M1")]; assert len(m1) == 1
    m1 = m1.iloc[0]; assert m1.k == 2 and m1.statement == "validated"

    def coh(dirn, cohort):
        x = rd("results", dirn, "estimates_calibrated.tsv"); x = x[(x.id == "M1") & (x.cohort == cohort)]; assert len(x) == 1; x = x.iloc[0]
        return dict(r=x.r, lo=x.lo, hi=x.hi, p=(round(x.p_perm * x.k_null) + 1) / (x.k_null + 1))
    rows = [("Difford", coh("methane_pooled", "difford"), "o", K), ("Wallace", coh("methane_pooled", "wallace"), "o", K),
            ("Wallace without the Swedish farm", coh("methane_pooled_noSE1", "wallace"), "o", K),
            ("Wallace, depth-adjusted", coh("methane_pooled_depth", "wallace"), "o", K),
            ("Pooled, Difford and Wallace", dict(r=m1.r, lo=m1.lo_mkh, hi=m1.hi_mkh, p=None), "D", K),
            ("Wallace", coh("methane_pooled_ch4_dmi", "wallace"), "o", "white")]
    FH = 6.1
    fig = plt.figure(figsize=(W170, FH))
    ax = fig.add_axes([0.325, 0.722, 0.385, 0.205])
    ax.axvspan(0.15, 0.30, color=BAND1, lw=0); ax.axvspan(0.30, 0.40, color=BAND2, lw=0); ax.axvline(0, color=K, lw=0.6, ls=(0, (3, 2)))
    ypos = [6.2, 5.2, 4.2, 3.2, 2.2, 0.4]; tr = ax.get_yaxis_transform()
    for y, (lab, d, mk, fc) in zip(ypos, rows):
        ax.plot([d["lo"], d["hi"]], [y, y], color=K, lw=0.9, solid_capstyle="butt", zorder=2)
        ax.plot([d["r"]], [y], marker=mk, ms=4.8 if mk == "o" else 4.4, mfc=fc, mec=K, mew=0.8, ls="none", zorder=3)
        ax.text(-0.76, y, lab, transform=tr, fontsize=S7, ha="left", va="center", clip_on=False)
        ax.text(1.03, y, f"{num(d['r'])} ({num(d['lo'])} to {num(d['hi'])})", transform=tr, fontsize=S7, ha="left", va="center", clip_on=False)
        if d["p"] is not None:
            ax.text(1.70, y, num(d["p"], 3), transform=tr, fontsize=S7, ha="right", va="center", clip_on=False)
    ax.text(-0.80, 7.15, "Methane, g per day", transform=tr, fontsize=S7, fontweight="bold", ha="left", va="center", clip_on=False)
    ax.text(-0.80, 1.3, "g methane per kg dry matter intake", transform=tr, fontsize=S7, fontweight="bold", ha="left", va="center", clip_on=False)
    ax.text(1.03, 7.15, "r (95% CI)", transform=tr, fontsize=S7, fontweight="bold", ha="left", va="center", clip_on=False)
    ax.text(1.70, 7.15, "Permutation p", transform=tr, fontsize=S7, fontweight="bold", ha="right", va="center", clip_on=False)
    ax.set_ylim(-0.3, 7.7); ax.set_xlim(-0.32, 0.40); ax.set_yticks([]); ax.spines["left"].set_visible(False)
    ax.set_xticks([-0.3, -0.15, 0, 0.15, 0.3]); ax.set_xticklabels([num(t) for t in [-0.3, -0.15, 0, 0.15, 0.3]])
    ax.set_xlabel("Partial r of the clade ratio with methane (positive = the published direction)")
    ax.text(0.225, 1.01, "0.15 to\n0.30", transform=ax.get_xaxis_transform(), fontsize=S7, ha="center", va="bottom", linespacing=1.0)
    ax.text(0.35, 1.01, "r ≥ 0.30", transform=ax.get_xaxis_transform(), fontsize=S7, ha="center", va="bottom")
    letter(fig, 0.008, 0.995, "a"); fig.text(0.045, 0.992, "Archaeal clade ratio and methane", fontsize=S9, va="top")

    G = rd("results", "late_a48", "dairy", "genera.tsv"); A = rd("results", "late_a48", "dairy", "agreement.tsv")
    G5 = G[G.variant.isin(["CH4", "days in milk (positive control)"])]
    lim = [np.floor(min(G5.lo_wallace.min(), G5.lo_difford.min()) * 20) / 20, np.ceil(max(G5.hi_wallace.max(), G5.hi_difford.max()) * 20) / 20]
    for j, (v, ttl, lab, L) in enumerate([("CH4", "Methane (g per day)", "methane", "b"), ("days in milk (positive control)", "Days in milk (positive control)", "days in milk", "c")]):
        s = G[G.variant == v].copy(); a = A[(A.variant == v) & (A.subset == "all shared genera")]; assert len(a) == 1 and len(s) == a.genera.iloc[0]
        a = a.iloc[0]; rob = s.farm_robust_wallace.astype(str).str.upper().eq("TRUE")
        x0 = 0.085 + j * 0.50
        bx = fig.add_axes([x0, 0.07, 0.385, 0.385 * W170 / FH])
        bx.plot(lim, lim, color=G3, lw=0.7, zorder=1); bx.axhline(0, color=K, lw=0.5, zorder=1); bx.axvline(0, color=K, lw=0.5, zorder=1)
        bx.errorbar(s.r_wallace, s.r_difford, xerr=[s.r_wallace - s.lo_wallace, s.hi_wallace - s.r_wallace],
                    yerr=[s.r_difford - s.lo_difford, s.hi_difford - s.r_difford], fmt="none", ecolor=G3, elinewidth=0.4, zorder=2)
        bx.plot(s.r_wallace[~rob], s.r_difford[~rob], "o", ms=3.3, mfc="white", mec=K, mew=0.6, zorder=3, label="Other shared genera")
        bx.plot(s.r_wallace[rob], s.r_difford[rob], "o", ms=3.3, mfc=K, mec=K, mew=0.6, zorder=4, label="Farm-robust in Wallace")
        bx.set_xlim(lim); bx.set_ylim(lim); bx.set_aspect("equal")
        tk = [t for t in np.arange(-0.4, 0.41, 0.1) if lim[0] - 1e-9 <= t <= lim[1] + 1e-9]
        bx.set_xticks(tk); bx.set_yticks(tk); bx.set_xticklabels([num(t, 1) for t in tk]); bx.set_yticklabels([num(t, 1) for t in tk])
        bx.set_xlabel(f"CLR partial r with {lab}, Wallace (95% CI)"); bx.set_ylabel(f"CLR partial r with {lab}, Difford (95% CI)")
        bx.text(0.0, 1.085, f"{len(s)} shared genera; same sign in {int(a.same_sign)} of {len(s)}", transform=bx.transAxes, fontsize=S7, va="bottom")
        bx.text(0.0, 1.025, f"Spearman ρ = {num(a.spearman_rho)}, descriptive", transform=bx.transAxes, fontsize=S7, va="bottom")
        yl = 0.07 + 0.385 * W170 / FH
        letter(fig, x0 - 0.077, yl + 0.118, L); fig.text(x0 - 0.04, yl + 0.115, ttl, fontsize=S9, va="top")
        if j == 0:
            bx.legend(loc="upper left", fontsize=S7, handletextpad=0.2, borderaxespad=0.4)
    return fig


# ------------------------------------------------------------------------------------------------ Fig. 5
TABS = [("nelore_genus", "Nelore\nshotgun\nRFI", "scan_null", 2001), ("charolais_mrna_genus", "Charolais\nmRNA\nRFI", "scan_null", 2001),
        ("alberta_genus", "Alberta\n16S rRNA\ngene, RFI", "scan_null", 2001), ("difford_bact", "Difford\n16S rRNA\n" + r"gene, CH$_4$", "methane_dryrun", 1001),
        ("wallace_prokaryotes", "Wallace\n16S rRNA\n" + r"gene, CH$_4$", "methane_dryrun", 1001)]


def null_shares():
    """share of genera at nominal p < 0.05 in each shuffle: per-seed fits when all are present (as in script 103), else the Amendment 48 audit table"""
    out = {}; src = "per-seed ANCOM-BC2 fits"
    for tab, _, d, s0 in TABS:
        fs = [os.path.join(ROOT, "results", d, f"{tab}_seed{s}_ancombc2.csv") for s in range(s0, s0 + 200)]
        if not all(os.path.exists(f) for f in fs): out = None; break
        v = []
        for f in fs:
            r = pd.read_csv(f); nm = r["taxon_name"] if "taxon_name" in r else r["taxon"]
            pc = [c for c in r.columns if re.match(r"^p_(RFI|CH4)", c)]; assert len(pc) == 1; pc = pc[0]
            w = r[pc.replace("p_", "lfc_", 1)] / r[pc.replace("p_", "se_", 1)]; keep = ~nm.astype(str).str.startswith("TGT_") & np.isfinite(w)
            v.append((r[pc][keep] < 0.05).mean())
        out[tab] = np.array(v)
    if out is None:
        src = "results/late_a48/ancombc2/null_per_shuffle.tsv"
        n = rd("results", "late_a48", "ancombc2", "null_per_shuffle.tsv"); out = {t: n.share_p05[n.table == t].to_numpy() for t, *_ in TABS}
    assert all(len(v) == 200 for v in out.values())
    return out, src


def null_sd():
    tk = rd("plan", "target_keys.tsv").set_index("id").target

    def nsd(d, fmt, tab, method):
        fs = [os.path.join(ROOT, "results", d, fmt % (tab, s)) for s in range(1001, 1201)]; assert all(os.path.exists(f) for f in fs), (d, tab)
        x = pd.concat([pd.read_csv(f, sep="\t", quoting=3).query("status == 'ok'")[["id", "W"]] for f in fs])
        a = x.groupby("id").W.std().rename("sd").reset_index(); a["table"] = tab; a["method"] = method; return a
    B = pd.concat([nsd("methane_dryrun", "%s_seed%d_targets.tsv", t, "ANCOM-BC2") for t in ("difford_bact", "wallace_prokaryotes")] +
                  [nsd("clr", "%s_seed%d_clr_targets.tsv", t, "CLR linear model") for t in ("difford_bact", "wallace_prokaryotes")])
    B = B[B.id != "M1"]; B["key"] = B.table + " " + B.id
    both = set(B.key[B.method == "ANCOM-BC2"]) & set(B.key[B.method == "CLR linear model"]); B = B[B.key.isin(both)]
    B["name"] = B.id.map(tk); B["cohort"] = np.where(B.table == "difford_bact", "Difford", "Wallace")
    return B


def fig5():
    sh, src = null_shares(); sm = rd("results", "denovo_scan", "scan_summary.tsv").set_index("table"); B = null_sd()
    assert B.key.nunique() == 15
    fig = plt.figure(figsize=(W170, 3.75))
    ax = fig.add_axes([0.085, 0.215, 0.455, 0.635]); rng = np.random.default_rng(1)
    for i, (tab, lab, *_) in enumerate(TABS):
        v = 100 * sh[tab]
        ax.plot(i + rng.uniform(-0.17, 0.17, len(v)), v, "o", ms=1.6, mfc=G3, mec="none", zorder=1)
        ax.boxplot([v], positions=[i], widths=0.46, showfliers=False, whis=(0, 100), showcaps=False, patch_artist=False,
                   boxprops=dict(color=K, lw=0.8), medianprops=dict(color=K, lw=1.3), whiskerprops=dict(color=K, lw=0.0), zorder=3)
        ax.text(i, 100 * sh[tab].max() + 2.2, f"{int(sm.null_max_n_q05[tab]):,}", fontsize=S7, ha="center", va="bottom")
    ax.axhline(5, color=K, lw=0.6, ls=(0, (3, 2)), zorder=2); ax.text(4.48, 5.8, "expected 5%", fontsize=S7, ha="right", va="bottom")
    ax.set_xticks(range(5)); ax.set_xticklabels([t[1] for t in TABS], linespacing=1.05); ax.set_xlim(-0.55, 4.55)
    ax.set_ylim(0, 62); ax.set_yticks(range(0, 61, 10)); ax.set_yticklabels([f"{t}%" for t in range(0, 61, 10)])
    ax.set_ylabel("Genera at nominal p < 0.05 in one shuffle")
    ax.text(0.0, 1.035, "Above each box: the largest number of genera at q < 0.05 in any one shuffle", transform=ax.transAxes, fontsize=S7, va="bottom")
    letter(fig, 0.008, 0.995, "a"); fig.text(0.045, 0.992, "False positives across 200 shuffles (ANCOM-BC2)", fontsize=S9, va="top")
    bx = fig.add_axes([0.80, 0.215, 0.185, 0.635])
    o = B[B.method == "ANCOM-BC2"].sort_values("sd").reset_index(drop=True)
    for y, r in o.iterrows():
        c = B[(B.key == r.key) & (B.method == "CLR linear model")].sd.iloc[0]
        bx.plot([min(c, r.sd), max(c, r.sd)], [y, y], color=G3, lw=1.2, zorder=1)
        bx.plot([r.sd], [y], "o", ms=4.2, mfc=K, mec=K, mew=0.7, zorder=3); bx.plot([c], [y], "o", ms=4.2, mfc="white", mec=K, mew=0.7, zorder=3)
        bx.text(-0.06, y, tax(r["name"]) + ", " + r.cohort, transform=bx.get_yaxis_transform(), fontsize=S7, ha="right", va="center", clip_on=False)
    bx.axvline(1, color=K, lw=0.6, ls=(0, (3, 2)), zorder=2); bx.set_yticks([]); bx.spines["left"].set_visible(False)
    bx.set_ylim(-0.7, len(o) - 0.3); bx.set_xlim(0.5, 5.6); bx.set_xticks([1, 2, 3, 4, 5]); bx.set_xlabel("SD of W across 200 shuffles\n(1 = nominal)")
    hs = [plt.Line2D([], [], ls="none", marker="o", ms=4.2, mfc=K, mec=K, mew=0.7, label="ANCOM-BC2"),
          plt.Line2D([], [], ls="none", marker="o", ms=4.2, mfc="white", mec=K, mew=0.7, label="CLR linear model")]
    bx.legend(handles=hs, loc="lower right", fontsize=S7, handletextpad=0.2, borderaxespad=0.2)
    letter(fig, 0.572, 0.995, "b"); fig.text(0.609, 0.992, "Null spread per methane target", fontsize=S9, va="top")
    fig._null_source = src
    return fig


FIGS = {"fig1_design": fig1, "fig2_seven_claims": fig2, "fig3_forest_pooled": fig3, "fig4_dairy": fig4, "fig5_calibration": fig5}


# ------------------------------------------------------------------------------------------------ Additional file 4
PAT_DEF = [("A", "one cohort: at least one cohort interval excludes 0 in the published direction and another does not"),
           ("B", "against: every cohort estimate is opposite to the published direction"),
           ("C", "bounded: every cohort interval excludes r = 0.15 in the published direction"),
           ("D", "discordant: cohort estimates differ in sign"),
           ("E", "inconclusive: all other cases")]
# wording from the Table 3 legend of the manuscript (rule fixed in Amendment 48)


def af4():
    """Additional file 4: the seven matched claims and the Sharpea transfer, both estimators and the pooled interval, one page"""
    e = rd("results", "figures_draft18", "table4_eight_claims.tsv").set_index("id")
    order = ["T2", "T3", "T5", "N15", "T4", "T6", "M1", "S1"]; assert set(order) == set(e.index)
    rx = r"(\w+) ([−\-\d.]+) \(([−\-\d.]+) to ([−\-\d.]+)[;)]"
    f = lambda v: float(v.replace("−", "-"))
    fig = plt.figure(figsize=(W170, 9.7)); ax = fig.add_axes([0.40, 0.205, 0.43, 0.745])
    ax.axvspan(0.15, 0.30, color=BAND1, lw=0); ax.axvspan(0.30, 1.0, color=BAND2, lw=0); ax.axvline(0, color=K, lw=0.6, ls=(0, (3, 2)))
    y = 0; tr = ax.get_yaxis_transform(); heads = []
    for cid in order:
        r = e.loc[cid]; sgn = -1 if r.published_direction == "lower" else 1
        clr = {m.group(1): m.groups()[1:] for m in re.finditer(rx, r.per_cohort_clr)}
        anc = {m.group(1): m.groups()[1:] for m in re.finditer(rx, r.per_cohort_ancombc2)}
        cohorts = [c.strip() for c in r.cohorts.replace(";", ",").split(",")] if isinstance(r.cohorts, str) else list(clr)
        cohorts = [c for c in clr]; assert len(cohorts) == 2 and set(cohorts) == set(anc), (cid, cohorts, list(anc))
        second = "log-ratio linear model" if cid == "M1" else "ANCOM-BC2"
        y -= 1.0; heads.append((cid, y)); y -= 1.2
        rows = []
        for c in cohorts:
            rows.append((f"{c}, CLR", clr[c], "o", K)); rows.append((f"{c}, {second}", anc[c], "s", "white"))
        lo, hi = [f(v) for v in r.pooled_ci_mkh.split(" to ")]
        rows.append(("Pooled, modified Knapp-Hartung (CLR)", (str(r.pooled_r_mkh), str(lo), str(hi)), "D", K))
        for lab, (v, l, h), mk, fc in rows:
            y -= 1; v, l, h = sgn * f(v), sgn * f(l), sgn * f(h); l, h = min(l, h), max(l, h)
            ax.plot([max(l, -1), min(h, 1)], [y, y], color=K, lw=0.8, solid_capstyle="butt", zorder=2)
            ax.plot([v], [y], marker=mk, ms=3.8, mfc=fc, mec=K, mew=0.7, ls="none", zorder=3)
            ax.text(-0.87, y, lab, transform=tr, fontsize=S7, ha="left", va="center", clip_on=False)
            ax.text(1.03, y, f"{num(v)} ({num(l)} to {num(h)})", transform=tr, fontsize=S7, ha="left", va="center", clip_on=False)
        pc, pa = r.pattern_clr.split(":")[0], r.pattern_ancombc2.split(":")[0]
        name = SHORT.get(cid, r.target)
        trait = "RFI" if r.arm == "RFI" else "methane"
        extra = "; cross-phenotype transfer, not a matched claim" if cid == "S1" else ""
        ax.text(-0.9, heads[-1][1], f"{cid}  " + tax(name), transform=tr, fontsize=S8, fontweight="bold", ha="left", va="center", clip_on=False)
        ax.text(-0.9, heads[-1][1] - 1.0, f"published: {r.published_direction} with higher {trait}{extra}; pattern CLR {pc}, {'linear model' if cid == 'M1' else 'ANCOM-BC2'} {pa}",
                transform=tr, fontsize=S7, color=G1, ha="left", va="center", clip_on=False)
        if cid == "M1":
            ysep = y - 0.42
    ax.plot([-0.93, 1.62], [ysep, ysep], transform=tr, color=K, lw=0.5, ls=(0, (1, 2)), clip_on=False)
    ax.set_ylim(y - 0.6, 0.2); ax.set_xlim(-1, 1); ax.set_yticks([]); ax.spines["left"].set_visible(False)
    ax.set_xticks([-1, -0.5, 0, 0.5, 1]); ax.set_xticklabels([num(t, 1) for t in [-1, -0.5, 0, 0.5, 1]])
    ax.set_xlabel("Partial r (95% CI), oriented so positive = the published direction")
    ax.text(1.03, 1.004, "r (95% CI)", transform=ax.transAxes, fontsize=S7, fontweight="bold", ha="left", va="bottom")
    hs = [plt.Line2D([], [], ls="none", marker="o", ms=4, mfc=K, mec=K, mew=0.7, label="CLR partial r, one cohort"),
          plt.Line2D([], [], ls="none", marker="s", ms=4, mfc="white", mec=K, mew=0.7, label="calibrated ANCOM-BC2 (M1: log-ratio linear model), one cohort"),
          plt.Line2D([], [], ls="none", marker="D", ms=4, mfc=K, mec=K, mew=0.7, label="pooled CLR, modified Knapp-Hartung interval"),
          plt.Rectangle((0, 0), 1, 1, fc=BAND1, ec="none", label="r = 0.15 to 0.30"), plt.Rectangle((0, 0), 1, 1, fc=BAND2, ec="none", label="r ≥ 0.30")]
    fig.legend(handles=hs, loc="upper left", bbox_to_anchor=(0.01, 0.998), ncol=3, fontsize=S7, handletextpad=0.3, columnspacing=1.2, borderaxespad=0)
    fig.text(0.012, 0.150, "Additional file 4. The seven matched claims testable in two independent cohorts, and the Sharpea transfer", fontsize=S8, fontweight="bold", va="top")
    defs = ("Shaded bands mark benchmark effects in the published direction. Charolais estimates compare extreme RFI groups.\n"
            "Pattern codes are those of Table 3 of the main text, applied to each estimator separately:")
    fig.text(0.012, 0.131, defs, fontsize=S7, va="top", wrap=True)
    for i, (c, d) in enumerate(PAT_DEF):
        fig.text(0.012, 0.100 - 0.0135 * i, f"{c}", fontsize=S7, fontweight="bold", va="top"); fig.text(0.032, 0.100 - 0.0135 * i, d, fontsize=S7, va="top")
    fig.text(0.012, 0.006, "Sharpea was reported for methane yield in sheep and is tested here against daily output. It is shown below the dotted line\nand is not one of the seven matched claims.",
             fontsize=S7, va="bottom", linespacing=1.2)
    return fig


FIGS["af4_seven_claims"] = af4

if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "results", "figures_draft26")
    os.makedirs(out, exist_ok=True); style()
    for name, f in FIGS.items():
        for ext in ("pdf", "png"):
            assert not os.path.exists(os.path.join(out, f"{name}.{ext}")), f"output exists, never overwritten: {name}.{ext}"
        fig = f(); fig.savefig(os.path.join(out, name + ".pdf")); fig.savefig(os.path.join(out, name + ".png"), dpi=600); plt.close(fig)
        print(name, "written", getattr(fig, "_null_source", ""))
