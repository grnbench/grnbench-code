"""Figures of the all-methods experiment EXP-20261202-GB-1, drawn only from its result files.

usage: python figures_allmethods.py RESULTS_DIR OUT_DIR [--png] [--arm baseline]

RESULTS_DIR is read as follows (every number plotted comes from these files; nothing is typed here but layout):

  tables/   (build_tables.py)   datasets.json, listing_<metric>_<arm>.json, table_<metric>_<arm>.csv (unit,method,score),
                                vs_control.csv (unit,arm,metric,method,score,control_score), seconds.csv
                                (unit,method,arm,seconds,errored)
  compare/  (grnbench compare)  one folder per family holding comparison.json (found by rglob; the family is the
                                <metric>_<arm> text in the folder path), pairs[].a,b,difference,winner
  jaccard/  (edge_jaccard.py)   jaccard_summary.csv (arm,method_a,method_b,n_datasets,mean,median)
  sizing/   (sizing_decision.py) decision.json (methods, too_slow, removed_for_budget, unresolved,
                                limit_hours_per_method_arm), runs.tsv (method,dataset,exit_status,wall_seconds,
                                limit_seconds) and <method>/ds<i>/rows/*.json (m_<method>_<arm>_seconds, n_cells_in)

Figures (one function each): A overview, B accuracy, C pairwise decisions, D runtime, E network similarity,
F accuracy against runtime, plus a family legend. A figure whose input is absent is skipped with a printed reason.
Run with the interpreter that has matplotlib, pandas, numpy and scipy.
"""
from __future__ import annotations

import argparse
import json
import math
import re
import sys
import traceback
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from matplotlib.ticker import MaxNLocator  # noqa: E402

MM = 1 / 25.4
W1, W2 = 89 * MM, 183 * MM
PRIMARY = ("auprc_ratio", "baseline")
FAMS4 = [("auprc_ratio", "baseline"), ("auprc_ratio", "auto"), ("epr", "baseline"), ("epr", "auto")]
CONTROL = "random_baseline"
DARK, GREY, LIGHT, MID = "#222222", "#6E6E6E", "#EEEEEE", "#BBBBBB"
STYLE = {"font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"], "font.size": 7, "axes.labelsize": 7,
         "axes.titlesize": 7, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
         "axes.linewidth": 0.6, "lines.linewidth": 1.0, "axes.grid": False, "axes.spines.top": False,
         "axes.spines.right": False, "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5,
         "ytick.major.size": 2.5, "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
         "savefig.bbox": "standard", "figure.dpi": 100}

# method families: one Okabe-Ito colour each, the same in every figure (docs/models_catalog.md, nm21 figure 2)
FAMILIES = [("cor", "Correlation", "#0072B2"), ("info", "Information theory", "#E69F00"),
            ("reg", "Regression", "#009E73"), ("tree", "Tree ensembles", "#D55E00"),
            ("deep", "Deep learning", "#CC79A7"), ("motif", "Motif / sequence prior", "#56B4E9"),
            ("cons", "Consensus", "#222222"), ("other", "Other", "#8C6D31")]
FAMILY_COLOUR = {k: c for k, _, c in FAMILIES}
FAMILY_NAME = {k: n for k, n, _ in FAMILIES}
FAMILY_OF = {}
for _k, _names in {"cor": "pearson_signed spearman_signed bicor wgcna_tom propr_rho ppcor pcnet",
                   "info": "mutual_info clr mrnet aracne_dpi aracne3", "reg": "lasso tigress bbsr",
                   "tree": "genie3 grnboost2 random_forest extra_trees gradient_boosting", "deep": "regdiffusion",
                   "motif": "motif_prior pearson_motif grnboost2_motif regdiffusion_motif pearson_cistarget "
                            "grnboost2_cistarget", "cons": "community"}.items():
    for _n in _names.split():
        FAMILY_OF[_n] = _k
PRETTY = {"pearson_signed": "Pearson", "spearman_signed": "Spearman", "bicor": "bicor", "wgcna_tom": "WGCNA TOM",
          "propr_rho": "proportionality", "ppcor": "partial correlation", "pcnet": "pcNet",
          "mutual_info": "mutual information", "clr": "CLR", "mrnet": "MRNET", "aracne_dpi": "ARACNe-style",
          "aracne3": "ARACNe3", "lasso": "lasso", "tigress": "TIGRESS-style", "bbsr": "BBSR-style",
          "genie3": "GENIE3", "grnboost2": "GRNBoost2", "random_forest": "random forest", "extra_trees": "Extra-Trees",
          "gradient_boosting": "gradient boosting", "regdiffusion": "RegDiffusion", "motif_prior": "motif prior alone",
          "pearson_motif": "Pearson + prior", "grnboost2_motif": "GRNBoost2 + prior",
          "regdiffusion_motif": "RegDiffusion + prior", "pearson_cistarget": "Pearson + motif pruning",
          "grnboost2_cistarget": "GRNBoost2 + motif pruning", "community": "mean-rank community",
          "random_baseline": "random ranking"}


class SkipFigure(Exception):
    pass


def family_of(m: str) -> str:
    if m in FAMILY_OF:
        return FAMILY_OF[m]
    return "motif" if (m.endswith("_motif") or m.endswith("_cistarget")) else "other"


def pretty(m: str) -> str:
    return PRETTY.get(m, m.replace("_", " "))


def colour(m: str) -> str:
    return FAMILY_COLOUR[family_of(m)]


def fin(x) -> bool:
    try:
        return math.isfinite(float(x))
    except (TypeError, ValueError):
        return False


def gmean(v):
    v = [x for x in v if fin(x) and x > 0]
    return float(np.exp(np.mean(np.log(v)))) if v else float("nan")


# ------------------------------------------------------------------------------------------------------ inputs
class Inputs:
    def __init__(self, res: Path, sim_arm: str = "baseline"):
        self.res = res
        self.notes = []
        t = res / "tables"
        self.datasets = self._json(t / "datasets.json")
        self.listing, self.tables = {}, {}
        for metric, arm in FAMS4:
            fam = f"{metric}_{arm}"
            self.listing[fam] = self._json(t / f"listing_{fam}.json")
            p = t / f"table_{fam}.csv"
            if p.exists():
                df = pd.read_csv(p, dtype={"unit": str, "method": str})
                self.tables[fam] = df.pivot(index="unit", columns="method", values="score")
        self.vs = self._csv(t / "vs_control.csv")
        self.secs = self._csv(t / "seconds.csv")
        self.compare = {}
        for p in sorted(res.rglob("comparison.json")):
            hit = re.search(r"(auprc_ratio|epr)_(baseline|auto)", "/".join(p.relative_to(res).parts[:-1]))
            if hit:
                self.compare[hit.group(0)] = json.loads(p.read_text(encoding="utf-8"))
        jp = res / "jaccard" / "jaccard_summary.csv"
        self.jac, self.jac_arm = None, None
        if jp.exists():
            j = pd.read_csv(jp)
            if len(j):
                arms = list(dict.fromkeys(j["arm"]))
                self.jac_arm = sim_arm if sim_arm in arms else arms[0]
                self.jac = j[j["arm"] == self.jac_arm]
        sz = res / "sizing"
        self.decision = self._json(sz / "decision.json")
        self.sizing, self.sizing_cells, self.limit = {}, {}, None
        if sz.is_dir():
            self._load_sizing(sz)

    @staticmethod
    def _json(p):
        return json.loads(p.read_text(encoding="utf-8")) if p.exists() else {}

    @staticmethod
    def _csv(p):
        return pd.read_csv(p, dtype={"unit": str, "method": str}) if p.exists() else None

    def _load_sizing(self, sz: Path):
        runs = {}
        rp = sz / "runs.tsv"
        if rp.exists():
            for line in rp.read_text(encoding="utf-8").splitlines()[1:]:
                f = line.split("\t")
                try:
                    lim = float(f[4]) if len(f) > 4 and f[4] != "" else None
                    runs[(f[0], int(f[1]))] = {"exit": int(f[2]), "wall": float(f[3]), "limit": lim}
                except (ValueError, IndexError):
                    continue
        lims = [r["limit"] for r in runs.values() if r["limit"]]
        self.limit = max(lims) if lims else None
        cells = {}
        for mdir in sorted(p for p in sz.iterdir() if p.is_dir()):
            m = mdir.name
            for ddir in sorted(mdir.glob("ds*")):
                try:
                    d = int(ddir.name[2:])
                except ValueError:
                    continue
                rec = {"sec": float("nan"), "limit_hit": False}
                files = sorted((ddir / "rows").glob("*.json"))
                if files:
                    row = json.loads(files[0].read_text(encoding="utf-8"))
                    v = [row.get(f"m_{m}_{a}_seconds") for a in ("baseline", "auto")]
                    if all(fin(x) for x in v):
                        rec["sec"] = float(sum(v))
                    if fin(row.get("n_cells_in")):
                        cells.setdefault(d, []).append(float(row["n_cells_in"]))
                r = runs.get((m, d))
                if r and (r["exit"] == 124 or (r["exit"] == 137 and r["limit"] and r["wall"] >= r["limit"])):
                    rec["limit_hit"], rec["limit"] = True, r["limit"]
                self.sizing.setdefault(m, {})[d] = rec
        for (m, d), r in runs.items():                       # a run that hit the limit may have no folder at all
            if m not in self.sizing or d not in self.sizing[m]:
                if r["exit"] == 124:
                    self.sizing.setdefault(m, {})[d] = {"sec": float("nan"), "limit_hit": True, "limit": r["limit"]}
        self.sizing_cells = {d: float(np.median(v)) for d, v in cells.items()}

    # ---- derived
    def methods(self):
        seen = []
        for src in (self.decision.get("methods", []), self.datasets.get("models", []),
                    [m for t in self.tables.values() for m in t.columns], list(self.sizing),
                    self.compare.get("auprc_ratio_baseline", {}).get("methods", []),
                    sorted(set(self.jac["method_a"]) | set(self.jac["method_b"])) if self.jac is not None else []):
            for m in src:
                if m != CONTROL and m not in seen:
                    seen.append(m)
        return seen

    def mean(self, metric, arm):
        t = self.tables.get(f"{metric}_{arm}")
        return t.mean(axis=0) if t is not None else pd.Series(dtype=float)

    def primary_table(self):
        t = self.tables.get(f"{PRIMARY[0]}_{PRIMARY[1]}")
        if t is None or t.shape[1] < 1:
            raise SkipFigure("table_auprc_ratio_baseline.csv missing or empty")
        return t

    def sizing_seconds(self, m):
        v = [r["sec"] for r in self.sizing.get(m, {}).values()]
        return v

    def as_run_median(self, m):
        s = self.secs
        if s is None:
            return float("nan")
        s = s[(s["method"] == m) & (s["errored"] == 0)]
        piv = s.pivot_table(index="unit", columns="arm", values="seconds", aggfunc="first")
        if piv.shape[1] < 1:
            return float("nan")
        tot = piv.sum(axis=1, min_count=piv.shape[1]).dropna()
        return float(tot.median()) if len(tot) else float("nan")

    def similarity(self):
        """{method: mean Jaccard to the other methods}, None when no input."""
        if self.jac is None:
            return None
        acc = {}
        for a, b, v in zip(self.jac["method_a"], self.jac["method_b"], self.jac["mean"]):
            acc.setdefault(a, []).append(v)
            acc.setdefault(b, []).append(v)
        return {m: float(np.mean(v)) for m, v in acc.items()}

    def too_slow(self):
        out = {}
        for d in self.decision.get("too_slow", []):
            out[d["method"]] = d
        return out

    def exclusion(self, m):
        """Reason a method is not in the primary family, or None."""
        ts = self.too_slow().get(m)
        if ts:
            r = ts["reason"]
            if r.startswith("its base"):
                return "not run: " + r
            if r == "over the limit":
                return "not run at default settings: too slow (over the limit)"
            return f"not run at default settings: too slow ({ts['seconds']:,.0f} s on one arm)" if ts.get("seconds") \
                else "not run at default settings: too slow"
        for d in self.decision.get("removed_for_budget", []):
            if d["method"] == m:
                return "not run: left out for the run budget"
        for d in self.decision.get("unresolved", []):
            if d["method"] == m:
                return "not run: no sizing result"
        info = self.listing.get(f"{PRIMARY[0]}_{PRIMARY[1]}", {})
        for d in info.get("methods_dropped", []):
            if d["method"] == m:
                if d["reason"].startswith("no column"):
                    return "left out: no result in any dataset"
                return f"left out: no score on {d['n_nonfinite']} of {info.get('n_scored', '?')} datasets"
        if m not in self.primary_table().columns:
            return "left out: not in the results"
        return None


# --------------------------------------------------------------------------------------------------- helpers
def new_fig(width, height_mm):
    return plt.figure(figsize=(width, height_mm * MM))


def save(fig, out: Path, name: str, png: bool):
    for ext in ("svg", "pdf") + (("png",) if png else ()):
        fig.savefig(out / f"{name}.{ext}", dpi=300 if ext == "png" else None)
    plt.close(fig)
    print("written", name)


def ordered_by_mean(inp: Inputs):
    t = inp.primary_table()
    return list(t.mean(axis=0).sort_values(ascending=False).index)


def family_strip(ax, ys, methods, x=-0.025, axis="y", size=3.2):
    for pos, m in zip(ys, methods):
        if axis == "y":
            ax.plot([x], [pos], marker="s", ms=size, color=colour(m), mec="none", clip_on=False,
                    transform=ax.get_yaxis_transform())
        else:
            ax.plot([pos], [x], marker="s", ms=size, color=colour(m), mec="none", clip_on=False,
                    transform=ax.get_xaxis_transform())


def nice_ticks(vmax, nb=2):
    t = [x for x in MaxNLocator(nbins=nb).tick_values(0, vmax) if x >= 0]
    return t


def tick_label(v):
    return f"{v:g}"


def log_label(e):
    return "1" if e == 0 else "10" if e == 1 else f"10$^{{{e}}}$"


# ------------------------------------------------------------------------------------------- A: overview
def fig_overview(inp: Inputs, out: Path, png: bool):
    t = inp.primary_table()
    kept = set(t.columns)
    methods = inp.methods()
    unit_mm, top_u = 3.5, 3.9
    sim = inp.similarity()
    means = {f"{a}_{b}": inp.mean(a, b) for a, b in FAMS4}
    prim = means[f"{PRIMARY[0]}_{PRIMARY[1]}"]
    rows = []
    for key, _, _ in FAMILIES:
        ms = [m for m in methods if family_of(m) == key]
        if not ms:
            continue
        ok = sorted([m for m in ms if m in kept], key=lambda m: -prim.get(m, -np.inf))
        rows.append(("fam", key))
        rows += [("m", m) for m in ok + [m for m in ms if m not in kept]]
    n = len(rows)
    H = (top_u + n + 3.4) * unit_mm
    fig = new_fig(W2, H)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 183)
    ax.set_ylim(top_u + n + 3.4, 0)
    ax.axis("off")
    cols = {"auprc_ratio_baseline": (45, 17), "auprc_ratio_auto": (64, 17), "epr_baseline": (84, 17),
            "epr_auto": (103, 17)}
    rt, ds, sm = (124.0, 18.0), (146.0, 12.0), (167.0, 14.0)
    # scales
    vmax = {}
    for metric in ("auprc_ratio", "epr"):
        vals = [means[f"{metric}_{a}"].reindex([r[1] for r in rows if r[0] == "m"]).max() for a in ("baseline", "auto")]
        vals = [v for v in vals if fin(v)]
        top = max(vals + [1.0])
        tk = nice_ticks(top)
        vmax[metric] = tk[-1] if tk[-1] >= top else tk[-1] + (tk[1] - tk[0])
    secs_all = [s for m in methods for s in inp.sizing_seconds(m) if fin(s) and s > 0]
    ts = inp.too_slow()
    has_rt = bool(secs_all)
    if has_rt:
        lo_e = int(np.floor(np.log10(min(secs_all))))
        hi_val = max(secs_all + ([inp.limit] if (inp.limit and any(v["reason"] == "over the limit" for v in ts.values()))
                                 else []))
        hi_e = int(np.ceil(np.log10(hi_val)))
        if hi_e <= lo_e:
            hi_e = lo_e + 1
    n_planned = inp.datasets.get("n_completed")
    cnt = {}
    if inp.vs is not None:
        v = inp.vs[(inp.vs.arm == PRIMARY[1]) & (inp.vs.metric == PRIMARY[0])]
        cnt = {m: int(g["score"].notna().sum()) for m, g in v.groupby("method")}
        if not n_planned:
            n_planned = int(v["unit"].nunique())
    simmax = None
    if sim:
        tk = nice_ticks(max(sim.values()))
        simmax = tk[-1] if tk[-1] >= max(sim.values()) else tk[-1] + (tk[1] - tk[0])

    def bar(x0, w, y, frac, c, h=0.62):
        ax.add_patch(Rectangle((x0, y - 0.36), w, 0.72, fc=LIGHT, ec="none", zorder=1))
        if fin(frac) and frac > 0:
            ax.add_patch(Rectangle((x0, y - h / 2), w * min(frac, 1.0), h, fc=c, ec="none", zorder=2))

    # headers
    ax.text(82.5, 0.6, "Accuracy, mean over datasets", ha="center", va="center", fontweight="bold")
    ax.plot([45, 120], [1.15, 1.15], color=DARK, lw=0.6)
    for x, lab in ((63, "AUPRC ratio"), (102, "EPR")):
        ax.text(x, 1.85, lab, ha="center", va="center")
    for key, (x0, w) in cols.items():
        ax.text(x0 + w / 2, 3.0, key.split("_")[-1], ha="center", va="center", color=GREY)
    if has_rt:
        ax.text(rt[0] + rt[1] / 2, 1.6, "Runtime", ha="center", va="center", fontweight="bold")
        ax.text(rt[0] + rt[1] / 2, 2.75, "s, one CPU", ha="center", va="center", color=GREY)
    ax.text(ds[0] + 12, 1.6, "Datasets", ha="center", va="center", fontweight="bold")
    ax.text(ds[0] + ds[1] / 2, 3.0, "scored", ha="center", va="center", color=GREY)
    ax.text(162.5, 3.0, "failed", ha="center", va="center", color=GREY)
    if sim:
        ax.text(sm[0] + sm[1] / 2, 1.6, "Network", ha="center", va="center", fontweight="bold")
        ax.text(sm[0] + sm[1] / 2, 2.75, "similarity", ha="center", va="center", color=GREY)

    y = top_u
    block_start, block_key = None, None
    for kind, val in rows:
        yc = y + 0.5
        if kind == "fam":
            if block_key is not None:
                ax.add_patch(Rectangle((0, block_start), 0.9, y - block_start, fc=FAMILY_COLOUR[block_key], ec="none"))
            block_key, block_start = val, y + 1.0
            ax.text(2.0, yc, FAMILY_NAME[val], ha="left", va="center", fontweight="bold", color=FAMILY_COLOUR[val])
            y += 1
            continue
        m = val
        grey = m not in kept
        c = MID if grey else colour(m)
        ax.text(42.5, yc, pretty(m), ha="right", va="center", color=GREY if grey else DARK)
        reason = inp.exclusion(m) if grey else None
        for fam, (x0, w) in cols.items():
            metric = fam.rsplit("_", 1)[0]
            ax.add_patch(Rectangle((x0, yc - 0.36), w, 0.72, fc=LIGHT, ec="none", zorder=1))
            val_m = means[fam].get(m, np.nan)
            if not grey and fin(val_m):
                bar(x0, w, yc, val_m / vmax[metric], c)
            elif not grey:
                ax.text(x0 + w / 2, yc, "–", ha="center", va="center", color=GREY)
            if 1 <= vmax[metric]:
                ax.plot([x0 + w / vmax[metric]] * 2, [yc - 0.36, yc + 0.36], color="white", lw=0.8, zorder=3)
        if grey and reason:
            ax.text(46, yc, reason, ha="left", va="center", color=GREY, style="italic", zorder=4)
        if has_rt:
            ax.add_patch(Rectangle((rt[0], yc - 0.36), rt[1], 0.72, fc=LIGHT, ec="none", zorder=1))
            vals = [s for s in inp.sizing_seconds(m) if fin(s) and s > 0]
            px = lambda s: rt[0] + rt[1] * (np.log10(s) - lo_e) / (hi_e - lo_e)  # noqa: E731
            if vals:
                ax.plot([px(min(vals)), px(max(vals))], [yc, yc], color=c, lw=1.0, zorder=2)
                ax.plot([px(gmean(vals))], [yc], "o", ms=3.2, color=c, mec="none", zorder=3)
            if m in ts and ts[m]["reason"] == "over the limit":
                ax.plot([rt[0] + rt[1] - 0.8], [yc], marker=">", ms=3.2, color=MID if grey else c, mec="none", zorder=3)
        ax.add_patch(Rectangle((ds[0], yc - 0.36), ds[1], 0.72, fc=LIGHT, ec="none", zorder=1))
        if m in cnt and n_planned:
            bar(ds[0], ds[1], yc, cnt[m] / n_planned, c)
            fails = n_planned - cnt[m]
            ax.text(162.5, yc, str(fails), ha="center", va="center", color=DARK if fails else GREY,
                    fontweight="bold" if fails else "normal")
        elif grey:
            ax.text(162.5, yc, "–", ha="center", va="center", color=GREY)
        if sim:
            ax.add_patch(Rectangle((sm[0], yc - 0.36), sm[1], 0.72, fc=LIGHT, ec="none", zorder=1))
            if m in sim:
                bar(sm[0], sm[1], yc, sim[m] / simmax, c)
        y += 1
    if block_key is not None:
        ax.add_patch(Rectangle((0, block_start), 0.9, y - block_start, fc=FAMILY_COLOUR[block_key], ec="none"))
    # axes at the bottom
    yb = y + 0.35

    def axis(x0, w, ticks, vmx, labels):
        ax.plot([x0, x0 + w], [yb, yb], color=DARK, lw=0.6)
        for k_, (tk, lab) in enumerate(zip(ticks, labels)):
            xx = x0 + w * tk / vmx
            ax.plot([xx, xx], [yb, yb + 0.25], color=DARK, lw=0.6)
            ax.text(xx, yb + 0.5, lab, ha=("left" if k_ == 0 else "right" if k_ == len(ticks) - 1 else "center"), va="top")

    for fam, (x0, w) in cols.items():
        metric = fam.rsplit("_", 1)[0]
        tks = [tk for tk in nice_ticks(vmax[metric]) if tk <= vmax[metric]]
        axis(x0, w, tks, vmax[metric], [tick_label(tk) for tk in tks])
    if has_rt:
        step = 2 if hi_e - lo_e > 3 else 1
        es = list(range(lo_e, hi_e + 1, step))
        ax.plot([rt[0], rt[0] + rt[1]], [yb, yb], color=DARK, lw=0.6)
        for k_, e in enumerate(es):
            xx = rt[0] + rt[1] * (e - lo_e) / (hi_e - lo_e)
            ax.plot([xx, xx], [yb, yb + 0.25], color=DARK, lw=0.6)
            ax.text(xx, yb + 0.5, log_label(e), ha=("left" if k_ == 0 else "right" if k_ == len(es) - 1 else "center"), va="top")
    if n_planned:
        axis(ds[0], ds[1], [0, n_planned], n_planned, ["0", str(int(n_planned))])
    if sim:
        tks = [tk for tk in nice_ticks(simmax) if tk <= simmax]
        axis(sm[0], sm[1], tks, simmax, [tick_label(tk) for tk in tks])
    save(fig, out, "figA_overview", png)


# ------------------------------------------------------------------------------------------- B: accuracy
def fig_accuracy(inp: Inputs, out: Path, png: bool):
    t = inp.primary_table()
    order = ordered_by_mean(inp)
    n = len(order)
    fig = new_fig(W1, n * 3.3 + 29)
    ax = fig.add_axes([0.46, 25.0 / (n * 3.3 + 29), 0.52, (n * 3.3 + 1) / (n * 3.3 + 29)])
    rng = np.random.default_rng(0)
    for i, m in enumerate(order):
        v = t[m].to_numpy(float)
        ax.scatter(v, i + rng.uniform(-0.27, 0.27, len(v)), s=3.5, color=colour(m), alpha=0.65, lw=0, zorder=2)
        q1, med, q3 = np.percentile(v, [25, 50, 75])
        ax.plot([q1, q3], [i, i], color=DARK, lw=1.6, solid_capstyle="butt", zorder=3)
        ax.plot([med, med], [i - 0.36, i + 0.36], color=DARK, lw=1.0, zorder=4)
    ax.axvline(1.0, color=GREY, lw=0.7, ls=(0, (3, 2)), zorder=1)
    ctl = None
    if inp.vs is not None:
        v = inp.vs[(inp.vs.arm == PRIMARY[1]) & (inp.vs.metric == PRIMARY[0]) & (inp.vs.unit.isin(t.index))]
        c = v.drop_duplicates("unit")["control_score"].dropna().to_numpy(float)
        if len(c):
            ctl = np.percentile(c, [25, 50, 75])
            ax.axvspan(ctl[0], ctl[2], color=MID, alpha=0.55, lw=0, zorder=0)
            ax.axvline(ctl[1], color=GREY, lw=0.7, zorder=1)
    ax.set_yticks(range(n), [pretty(m) for m in order])
    ax.set_ylim(n - 0.4, -0.7)
    lo = min(0.8, float(np.nanmin(t.to_numpy())) - 0.02)
    ax.set_xlim(lo, float(np.nanmax(t.to_numpy())) * 1.03)
    ax.set_xlabel("AUPRC ratio, baseline arm")
    ax.tick_params(axis="y", length=0)
    family_strip(ax, range(n), order, x=-0.03)
    ax.tick_params(axis="y", pad=6)
    handles = [Line2D([], [], color=GREY, lw=0.7, ls=(0, (3, 2)), label="random level (1)"),
               Line2D([], [], color=DARK, lw=1.6, label="median and quartiles")]
    if ctl is not None:
        handles.insert(1, matplotlib.patches.Patch(fc=MID, alpha=0.55, label="negative control (quartiles)"))
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.46, 0.0), frameon=False, handlelength=1.4,
               borderaxespad=0.2, labelspacing=0.25)
    save(fig, out, "figB_accuracy", png)


# ------------------------------------------------------------------------------------------- C: pairwise
DIV = LinearSegmentedColormap.from_list("div", ["#E69F00", "#FFFFFF", "#0072B2"])


def fig_pairwise(inp: Inputs, out: Path, png: bool):
    fam = f"{PRIMARY[0]}_{PRIMARY[1]}"
    cmp_ = inp.compare.get(fam)
    if not cmp_:
        raise SkipFigure(f"no comparison.json for {fam} under compare/")
    cm = list(cmp_["methods"])
    try:
        base = [m for m in ordered_by_mean(inp) if m in cm]
    except SkipFigure:
        base = []
    order = base + [m for m in cm if m not in base]
    idx = {m: i for i, m in enumerate(order)}
    n = len(order)
    M = np.full((n, n), np.nan)
    mark = np.zeros((n, n), bool)
    for p in cmp_["pairs"]:
        i, j = idx[p["a"]], idx[p["b"]]
        M[i, j], M[j, i] = p["difference"], -p["difference"]
        if p.get("winner"):
            mark[i, j] = mark[j, i] = True
    cell = min(4.4, (183 - 42) / n)
    left, topm, bot = 40.0, 48.0, 24.0
    Wm, Hm = 183.0, topm + n * cell + bot
    fig = new_fig(W2, Hm)
    ax = fig.add_axes([left / Wm, bot / Hm, n * cell / Wm, n * cell / Hm])
    lim = float(np.nanpercentile(np.abs(M), 98)) if np.isfinite(M).any() else 1.0
    lim = lim or 1.0
    ax.pcolormesh(np.ma.masked_invalid(M), cmap=DIV, vmin=-lim, vmax=lim, edgecolors="none", rasterized=False)
    ax.set_xlim(0, n)
    ax.set_ylim(n, 0)
    for s_ in ax.spines.values():
        s_.set_visible(False)
    for i, j in zip(*np.nonzero(mark)):
        rgba = DIV((M[i, j] + lim) / (2 * lim))
        lum = 0.2126 * rgba[0] + 0.7152 * rgba[1] + 0.0722 * rgba[2]
        ax.plot([j + 0.5], [i + 0.5], "o", ms=1.7, color=("white" if lum < 0.45 else DARK), mec="none")
    ax.set_xticks(np.arange(n) + 0.5, [pretty(m) for m in order], rotation=90, ha="center", va="bottom")
    ax.xaxis.tick_top()
    ax.set_yticks(np.arange(n) + 0.5, [pretty(m) for m in order])
    ax.tick_params(length=0)
    ax.tick_params(axis="x", pad=7)
    ax.tick_params(axis="y", pad=7)
    family_strip(ax, np.arange(n) + 0.5, order, x=-0.016)
    family_strip(ax, np.arange(n) + 0.5, order, x=1.016, axis="x")
    cax = fig.add_axes([left / Wm, 15.0 / Hm, n * cell * 0.4 / Wm, 2.4 / Hm])
    sm = matplotlib.cm.ScalarMappable(cmap=DIV, norm=matplotlib.colors.Normalize(-lim, lim))
    cb = fig.colorbar(sm, cax=cax, orientation="horizontal")
    cb.outline.set_linewidth(0.4)
    cb.ax.tick_params(length=2, width=0.5)
    cb.set_label("mean paired difference in AUPRC ratio (row minus column, baseline arm)", loc="left")
    cb.ax.xaxis.labelpad = 1
    fig.text(left / Wm, 2.5 / Hm, "●  Holm-adjusted p < "
             f"{cmp_.get('alpha', 0.05):g}: this direction is supported; no dot: unresolved (not equivalence)",
             fontsize=7, va="center", ha="left")
    save(fig, out, "figC_pairwise", png)


# ------------------------------------------------------------------------------------------- D: runtime
def fig_runtime(inp: Inputs, out: Path, png: bool):
    if not inp.sizing:
        raise SkipFigure("no sizing folder (sizing/<method>/ds<i>/rows)")
    methods = inp.methods()
    gm = {m: gmean(inp.sizing_seconds(m)) for m in methods}
    ts = inp.too_slow()
    hit = {m for m in methods if any(r.get("limit_hit") for r in inp.sizing.get(m, {}).values())}
    meas = sorted([m for m in methods if fin(gm[m]) and m not in hit], key=lambda m: gm[m])
    slow = [m for m in methods if m in hit]
    none = [m for m in methods if m not in meas and m not in hit]
    order = meas + slow + none
    n = len(order)
    if not n:
        raise SkipFigure("no method with a sizing result")
    ds_ids = sorted({d for r in inp.sizing.values() for d in r})
    mk = {d: ("o", "s", "^", "v")[k % 4] for k, d in enumerate(ds_ids)}
    allv = [s for m in methods for s in inp.sizing_seconds(m) if fin(s) and s > 0]
    asrun = {m: inp.as_run_median(m) for m in methods}
    allv += [v for v in asrun.values() if fin(v) and v > 0]
    if not allv:
        raise SkipFigure("no finite seconds in the sizing rows")
    lim = inp.limit
    hi = max(allv + ([lim] if (lim and hit) else []))
    xlo, xhi = 10 ** np.floor(np.log10(min(allv))), hi * (3.2 if hit else 1.6)
    H = n * 3.3 + 27
    fig = new_fig(W1, H)
    ax = fig.add_axes([0.46, 11.0 / H, 0.52, (n * 3.3 + 1) / H])
    ax.set_xscale("log")
    for i, m in enumerate(order):
        c = colour(m)
        ax.axhline(i, color=LIGHT, lw=0.5, zorder=0)
        if fin(asrun[m]):
            ax.plot([asrun[m]], [i], "D", ms=4.6, color=c, alpha=0.35, mec="none", zorder=2)
        for d, r in inp.sizing.get(m, {}).items():
            if fin(r["sec"]):
                ax.plot([r["sec"]], [i], mk[d], ms=3.4, color=c, mec="none", zorder=3)
            elif r.get("limit_hit"):
                x0 = r.get("limit") or lim or hi
                ax.plot([x0], [i], mk[d], ms=3.4, mfc="white", mec=c, mew=0.8, zorder=3)
                ax.annotate("", xy=(x0 * 2.4, i), xytext=(x0 * 1.12, i),
                            arrowprops=dict(arrowstyle="-|>", lw=0.7, color=c, shrinkA=0, shrinkB=0, mutation_scale=5))
        if m in none:
            ax.text(xlo * 1.3, i, "no sizing result", va="center", color=GREY, style="italic")
    th = inp.decision.get("limit_hours_per_method_arm")
    if th:
        ax.axvline(th * 3600, color=GREY, lw=0.7, ls=":", zorder=1)
    if lim and hit:
        ax.axvline(lim, color=GREY, lw=0.7, ls=(0, (3, 2)), zorder=1)
    ax.set_xlim(xlo, xhi)
    ax.set_yticks(range(n), [pretty(m) for m in order])
    ax.set_ylim(n - 0.4, -0.7)
    ax.tick_params(axis="y", length=0)
    ax.tick_params(axis="y", pad=2)
    ax.set_xlabel("seconds on one CPU, both arms summed", loc="right")
    handles = []
    for d in ds_ids:
        cells = inp.sizing_cells.get(d)
        handles.append(Line2D([], [], marker=mk[d], ls="", ms=3.4, color=DARK, mec="none",
                              label=f"sizing dataset {d + 1}" + (f" ({cells:,.0f} cells)" if cells else "")))
    handles.append(Line2D([], [], marker="D", ls="", ms=4.6, color=DARK, alpha=0.35, mec="none",
                          label="main run, median as run"))
    if hit:
        handles.append(Line2D([], [], marker=">", ls="", ms=3.4, color=DARK, mfc="white", label="hit the run limit"))
    if th:
        handles.append(Line2D([], [], color=GREY, lw=0.7, ls=":", label=f"{th:g} h (too-slow threshold)"))
    if lim and hit:
        handles.append(Line2D([], [], color=GREY, lw=0.7, ls=(0, (3, 2)), label=f"run limit ({lim / 3600:.1f} h)"))
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 1.0), frameon=False, ncol=2, fontsize=7,
               columnspacing=1.0, handletextpad=0.3, labelspacing=0.25)
    save(fig, out, "figD_runtime", png)


# ------------------------------------------------------------------------------------------- E: similarity
def fig_similarity(inp: Inputs, out: Path, png: bool):
    from scipy.cluster.hierarchy import dendrogram, linkage, optimal_leaf_ordering
    from scipy.spatial.distance import squareform

    if inp.jac is None:
        raise SkipFigure("no jaccard/jaccard_summary.csv")
    j = inp.jac
    ms = sorted(set(j["method_a"]) | set(j["method_b"]))
    if len(ms) < 3:
        raise SkipFigure("fewer than 3 methods in the Jaccard summary")
    ix = {m: i for i, m in enumerate(ms)}
    n = len(ms)
    J = np.full((n, n), np.nan)
    for a, b, v in zip(j["method_a"], j["method_b"], j["mean"]):
        J[ix[a], ix[b]] = J[ix[b], ix[a]] = v
    np.fill_diagonal(J, 1.0)
    D = 1.0 - np.where(np.isnan(J), np.nanmin(J), J)
    np.fill_diagonal(D, 0.0)
    cond = squareform(D, checks=False)
    Z = linkage(cond, "average")
    Z = optimal_leaf_ordering(Z, cond)
    dn = dendrogram(Z, no_plot=True)
    leaves = dn["leaves"]
    order = [ms[k] for k in leaves]
    P = J[np.ix_(leaves, leaves)].copy()
    off = P.copy()
    np.fill_diagonal(off, np.nan)
    vmax = nice_ticks(float(np.nanmax(off)))
    vmax = vmax[-1] if vmax[-1] >= np.nanmax(off) else vmax[-1] + vmax[1]
    cell = min(4.4, 112 / n)
    bottom = 50.0
    Wm, left, Hm = 183.0, 17.0, 6 + n * cell + bottom
    fig = new_fig(W2, Hm)
    ax = fig.add_axes([left / Wm, bottom / Hm, n * cell / Wm, n * cell / Hm])
    ax.set_facecolor("#DDDDDD")
    cmap = plt.get_cmap("viridis").copy()
    cmap.set_bad("#DDDDDD")
    q = ax.pcolormesh(np.ma.masked_invalid(P), cmap=cmap, vmin=0, vmax=vmax)
    for k in range(n):
        ax.add_patch(Rectangle((k, k), 1, 1, fc="white", ec="none"))
    ax.set_xlim(0, n)
    ax.set_ylim(n, 0)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.yaxis.tick_right()
    ax.set_yticks(np.arange(n) + 0.5, [pretty(m) for m in order])
    ax.set_xticks(np.arange(n) + 0.5, [pretty(m) for m in order], rotation=90, ha="center", va="top")
    ax.tick_params(length=0)
    ax.tick_params(axis="y", pad=7)
    ax.tick_params(axis="x", pad=7)
    family_strip(ax, np.arange(n) + 0.5, order, x=1.016)
    family_strip(ax, np.arange(n) + 0.5, order, x=-0.016, axis="x")
    dax = fig.add_axes([0.5 / Wm, bottom / Hm, (left - 1.5) / Wm, n * cell / Hm])
    dmax = max(max(d) for d in dn["dcoord"]) or 1.0
    for ic, dc in zip(dn["icoord"], dn["dcoord"]):
        dax.plot(dc, [v / 10.0 for v in ic], color=GREY, lw=0.6, solid_capstyle="butt")
    dax.set_xlim(dmax * 1.02, 0)
    dax.set_ylim(n, 0)
    dax.axis("off")
    cax = fig.add_axes([(left + n * cell * 0.62) / Wm, 10.0 / Hm, n * cell * 0.34 / Wm, 2.6 / Hm])
    cb = fig.colorbar(q, cax=cax, orientation="horizontal")
    cb.outline.set_linewidth(0.4)
    cb.ax.tick_params(length=2, width=0.5)
    cb.set_label(f"mean Jaccard index of the top-1,000 edges ({inp.jac_arm} arm)")
    save(fig, out, "figE_similarity", png)


# ------------------------------------------------------------------------------------------- F: scatter
def place_labels(fig, ax, anns, pts_xy):
    """Greedy placement: each label takes the first candidate offset (points) whose box hits no placed label, no data
    point and stays inside the axes. Returns the number of labels that found no free spot."""
    r = fig.canvas.get_renderer()
    pt = fig.dpi / 72.0
    from matplotlib.transforms import Bbox
    disp = ax.transData.transform(np.array(pts_xy))
    pbox = [Bbox.from_extents(x - 3 * pt, y - 3 * pt, x + 3 * pt, y + 3 * pt) for x, y in disp]
    axb = ax.get_window_extent(r)
    cands = []
    for rad in (4, 7, 11, 16, 23, 32):
        for dx, dy in ((1, 0), (-1, 0), (1, 1), (-1, 1), (1, -1), (-1, -1), (0, 1), (0, -1)):
            cands.append((dx, dy, rad))
    placed, bad = [], 0
    order = sorted(range(len(anns)), key=lambda i: -disp[i][1])
    size = {}
    for i, a in enumerate(anns):
        tmp = fig.text(0, 0, a.get_text(), fontsize=a.get_fontsize())
        bb = tmp.get_window_extent(r)
        size[i] = (bb.width, bb.height)
        tmp.remove()
    for i in order:
        a = anns[i]
        w, h = size[i]
        px, py = disp[i]
        pick = None
        for dx, dy, rad in cands:
            ox, oy = dx * rad * pt, (dy * rad * 0.7 if dx else dy * rad) * pt
            ax_, ay_ = px + ox, py + oy
            x0 = ax_ if dx > 0 else ax_ - w if dx < 0 else ax_ - w / 2
            y0 = ay_ - h / 2 if (dy == 0) else ay_ if dy > 0 else ay_ - h
            if dx == 0 and dy != 0:
                y0 = ay_ if dy > 0 else ay_ - h
            bb = Bbox.from_extents(x0, y0, x0 + w, y0 + h)
            if (bb.x0 < axb.x0 or bb.x1 > axb.x1 or bb.y0 < axb.y0 or bb.y1 > axb.y1
                    or any(bb.overlaps(q) for q in placed)
                    or any(bb.overlaps(q) for k, q in enumerate(pbox) if k != i)):
                continue
            pick = (dx, dy, rad, bb)
            break
        if pick is None:
            bad += 1
            dx, dy, rad = 1, 0, 4
            bb = Bbox.from_extents(px + 4 * pt, py - h / 2, px + 4 * pt + w, py + h / 2)
        else:
            dx, dy, rad, bb = pick
        placed.append(bb)
        a.set_ha("left" if dx > 0 else "right" if dx < 0 else "center")
        a.set_va("center" if dy == 0 else "bottom" if dy > 0 else "top")
        a.xyann = (dx * rad, dy * rad * 0.7 if dx else dy * rad)
    return bad


def fig_tradeoff(inp: Inputs, out: Path, png: bool):
    t = inp.primary_table()
    if not inp.sizing:
        raise SkipFigure("no sizing folder: no seconds for the x axis")
    mean = t.mean(axis=0)
    pts = []
    for m in mean.index:
        s = gmean([x for x in inp.sizing_seconds(m) if fin(x)])
        if fin(s):
            pts.append((m, s, float(mean[m])))
        else:
            print(f"  figF: {m} has no sizing seconds, not drawn")
    if len(pts) < 2:
        raise SkipFigure("fewer than 2 methods with both accuracy and sizing seconds")
    fig = new_fig(W2, 100)
    ax = fig.add_axes([0.075, 0.13, 0.905, 0.84])
    ax.set_xscale("log")
    xs = np.array([p[1] for p in pts])
    ys = np.array([p[2] for p in pts])
    ax.axhline(1.0, color=GREY, lw=0.7, ls=(0, (3, 2)), zorder=0)
    ax.scatter(xs, ys, s=14, c=[colour(p[0]) for p in pts], lw=0, zorder=3)
    xl = (xs.min() / 2.2, xs.max() * 2.2)
    ax.set_xlim(*xl)
    span = max(ys.max() - min(ys.min(), 1.0), 0.1)
    ax.set_ylim(min(ys.min(), 1.0) - 0.08 * span, ys.max() + 0.1 * span)
    ax.set_xlabel("seconds on one CPU (geometric mean of the sizing datasets, both arms summed)")
    ax.set_ylabel("mean AUPRC ratio, baseline arm (1 = random)")
    fig.canvas.draw()
    anns = []
    for (m, x, y) in pts:
        anns.append(ax.annotate(pretty(m), (x, y), xytext=(4, 0), textcoords="offset points", fontsize=7, va="center",
                                color=DARK, arrowprops=dict(arrowstyle="-", lw=0.4, color="#999999", shrinkA=0,
                                                            shrinkB=1.5)))
    bad = place_labels(fig, ax, anns, [(p[1], p[2]) for p in pts])
    if bad:
        print(f"  figF: {bad} label(s) found no free position")
    save(fig, out, "figF_accuracy_vs_runtime", png)


# ------------------------------------------------------------------------------------------- legend
def fig_legend(inp: Inputs, out: Path, png: bool):
    fams = []
    for m in inp.methods():
        f = family_of(m)
        if f not in fams:
            fams.append(f)
    fams = [k for k, _, _ in FAMILIES if k in fams]
    if not fams:
        raise SkipFigure("no methods")
    fig = new_fig(W1, 4.0 + 3.6 * len(fams))
    fig.legend(handles=[Line2D([], [], marker="s", ls="", ms=5, color=FAMILY_COLOUR[k], mec="none", label=FAMILY_NAME[k])
                        for k in fams], loc="center left", frameon=False, handletextpad=0.3, labelspacing=0.5,
               bbox_to_anchor=(0.02, 0.5), title="Method family", alignment="left")
    save(fig, out, "legend_families", png)


FIGURES = [("A overview", fig_overview), ("B accuracy", fig_accuracy), ("C pairwise", fig_pairwise),
           ("D runtime", fig_runtime), ("E similarity", fig_similarity), ("F accuracy vs runtime", fig_tradeoff),
           ("legend", fig_legend)]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("results_dir")
    ap.add_argument("out_dir")
    ap.add_argument("--png", action="store_true", help="also write 300 dpi PNG previews")
    ap.add_argument("--arm", default="baseline", help="arm of the Jaccard summary used for similarity")
    a = ap.parse_args(argv)
    res, out = Path(a.results_dir), Path(a.out_dir)
    if not res.is_dir():
        print(f"no such folder: {res}", file=sys.stderr)
        return 2
    out.mkdir(parents=True, exist_ok=True)
    failed = 0
    with plt.rc_context(STYLE):
        inp = Inputs(res, a.arm)
        for name, fn in FIGURES:
            try:
                fn(inp, out, a.png)
            except SkipFigure as e:
                print(f"skipped figure {name}: {e}")
            except Exception as e:  # noqa: BLE001  one broken figure must not stop the others
                failed += 1
                print(f"FAILED figure {name}: {type(e).__name__}: {e}")
                traceback.print_exc()
                plt.close("all")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
