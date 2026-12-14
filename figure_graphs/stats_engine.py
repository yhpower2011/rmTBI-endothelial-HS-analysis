"""Recompute every quantification panel of the rmTBI manuscript.

For each panel the script runs two analyses:
  as_run    - the test currently stored in the Prism file (raw scale), used to
              confirm the pipeline reproduces Prism exactly;
  corrected - the pre-specified analysis: transform chosen from the measurement
              type before looking at the data, the design honored, exact P,
              effect size and 95% CI.

Writes stats_results.json.
"""
import json, math, itertools
import numpy as np
from scipy import stats
from panels import PANELS, EPISTASIS, TRANSFORM, GROUP_DISPLAY

MASTER = json.load(open("prism_tables.json"))
V0930 = json.load(open("tables_1st_Publication_Paper_Data_093026.json"))
SRC = {"master": MASTER, "v0930": V0930}


# ----------------------------------------------------------------- data access
def get_table(name, src="master"):
    return SRC[src][name]


def columns(name, src="master"):
    """Return {column_title: np.array(values)} for a y_single table."""
    t = get_table(name, src)
    out = {}
    for i, c in enumerate(t["columns"]):
        vals = []
        for r in t["rows"]:
            if i < len(r) and r[i].strip() != "":
                vals.append(float(r[i]))
        out[c] = np.array(vals, float)
    return out


def fc_table(name, src="master"):
    """Fear-conditioning tables are y_replicates: row 0 of each data row is the
    group name, then blocks of replicates, one block per stage column."""
    t = get_table(name, src)
    stages = [c.strip() for c in t["columns"]]
    nstage = len(stages)
    out = {}
    for r in t["rows"]:
        gname = r[0].strip()
        vals = r[1:]
        per = len(vals) // nstage
        d = {}
        for si, s in enumerate(stages):
            blk = vals[si * per:(si + 1) * per]
            d[s] = np.array([float(x) for x in blk if x.strip() != ""], float)
        out[gname] = d
    return stages, out


# ----------------------------------------------------------------- transforms
def tf(x, how):
    x = np.asarray(x, float)
    if how == "log10":
        return np.log10(x)
    if how == "sqrt":
        return np.sqrt(x)
    if how == "logit":
        p = np.clip(x / 100.0, 1e-4, 1 - 1e-4)
        return np.log(p / (1 - p))
    return x


def tf_ok(x, how):
    x = np.asarray(x, float)
    if how == "log10":
        return bool(np.all(x > 0))
    if how == "sqrt":
        return bool(np.all(x >= 0))
    if how == "logit":
        return bool(np.all((x > 0) & (x < 100)))
    return True


# ----------------------------------------------------------------- basic tests
def describe(x):
    x = np.asarray(x, float)
    n = len(x)
    return dict(n=int(n), mean=float(np.mean(x)), sd=float(np.std(x, ddof=1)) if n > 1 else None,
                sem=float(np.std(x, ddof=1) / math.sqrt(n)) if n > 1 else None,
                min=float(np.min(x)), max=float(np.max(x)), median=float(np.median(x)))


def hedges_g(a, b):
    na, nb = len(a), len(b)
    if na < 2 or nb < 2:
        return None
    sp = math.sqrt(((na - 1) * np.var(a, ddof=1) + (nb - 1) * np.var(b, ddof=1)) / (na + nb - 2))
    if sp == 0:
        return None
    d = (np.mean(b) - np.mean(a)) / sp
    J = 1 - 3 / (4 * (na + nb) - 9)
    return float(d * J)


def welch(a, b):
    """Welch t test of b vs a (b - a)."""
    a = np.asarray(a, float); b = np.asarray(b, float)
    t, p = stats.ttest_ind(b, a, equal_var=False)
    na, nb = len(a), len(b)
    va, vb = np.var(a, ddof=1), np.var(b, ddof=1)
    se = math.sqrt(va / na + vb / nb)
    df = (va / na + vb / nb) ** 2 / ((va / na) ** 2 / (na - 1) + (vb / nb) ** 2 / (nb - 1))
    diff = float(np.mean(b) - np.mean(a))
    crit = stats.t.ppf(0.975, df)
    return dict(t=float(t), df=float(df), p=float(p), diff=diff,
                ci=[diff - crit * se, diff + crit * se], se=float(se),
                g=hedges_g(a, b))


def normality(resid):
    if len(resid) < 3:
        return None
    try:
        w, p = stats.shapiro(resid)
        return dict(W=float(w), p=float(p))
    except Exception:
        return None


def levene(groups):
    gs = [g for g in groups if len(g) > 1]
    if len(gs) < 2:
        return None
    try:
        s, p = stats.levene(*gs, center="median")
        return dict(stat=float(s), p=float(p))
    except Exception:
        return None


def holm_sidak(pvals):
    """Holm-Sidak step-down adjusted P values."""
    m = len(pvals)
    order = np.argsort(pvals)
    adj = np.empty(m, float)
    prev = 0.0
    for rank, idx in enumerate(order):
        a = 1 - (1 - pvals[idx]) ** (m - rank)
        prev = max(prev, a)
        adj[idx] = min(prev, 1.0)
    return [float(x) for x in adj]


def perm_test(a, b, n_perm=20000, seed=0):
    """Two-sided permutation test on the difference in means.
    Enumerates exactly when the number of splits is small."""
    import math as _m
    a = np.asarray(a, float); b = np.asarray(b, float)
    obs = abs(np.mean(b) - np.mean(a))
    pool = np.concatenate([a, b]); na, N = len(a), len(a) + len(b)
    total = _m.comb(N, na)
    if total <= n_perm:
        cnt = 0
        for idx in itertools.combinations(range(N), na):
            m = np.zeros(N, bool); m[list(idx)] = True
            if abs(np.mean(pool[~m]) - np.mean(pool[m])) >= obs - 1e-12:
                cnt += 1
        return dict(p=float(cnt / total), exact=True, n=int(total))
    rng = np.random.default_rng(seed); cnt = 0
    for _ in range(n_perm):
        idx = rng.permutation(N)
        if abs(np.mean(pool[idx[na:]]) - np.mean(pool[idx[:na]])) >= obs - 1e-12:
            cnt += 1
    return dict(p=float((cnt + 1) / (n_perm + 1)), exact=False, n=int(n_perm))


def kruskal(groups):
    try:
        h, p = stats.kruskal(*groups)
        return dict(H=float(h), p=float(p))
    except Exception:
        return None


def oneway(groups):
    f, p = stats.f_oneway(*groups)
    k = len(groups)
    N = sum(len(g) for g in groups)
    return dict(F=float(f), df1=k - 1, df2=N - k, p=float(p))


def dunnett(groups, names, control_idx):
    ctrl = groups[control_idx]
    others = [g for i, g in enumerate(groups) if i != control_idx]
    onames = [n for i, n in enumerate(names) if i != control_idx]
    res = stats.dunnett(*others, control=ctrl)
    out = []
    for nm, st, pv, g in zip(onames, np.atleast_1d(res.statistic), np.atleast_1d(res.pvalue), others):
        out.append(dict(vs=names[control_idx], group=nm, stat=float(st), padj=float(pv),
                        diff=float(np.mean(g) - np.mean(ctrl))))
    return out


def tukey(groups, names):
    """Tukey HSD across all pairs."""
    res = stats.tukey_hsd(*groups)
    out = []
    for i, j in itertools.combinations(range(len(groups)), 2):
        out.append(dict(a=names[i], b=names[j],
                        stat=float(res.statistic[i, j]), padj=float(res.pvalue[i, j]),
                        diff=float(np.mean(groups[j]) - np.mean(groups[i]))))
    return out


def two_way(y, gen, inj):
    """Two-way ANOVA, genotype x injury, via statsmodels OLS."""
    import pandas as pd
    import statsmodels.formula.api as smf
    import statsmodels.api as sm
    df = pd.DataFrame(dict(y=y, gen=gen, inj=inj))
    m = smf.ols("y ~ C(gen) * C(inj)", data=df).fit()
    a = sm.stats.anova_lm(m, typ=2)
    out = {}
    key = {"C(gen)": "genotype", "C(inj)": "injury", "C(gen):C(inj)": "interaction"}
    for k, nice in key.items():
        if k in a.index:
            out[nice] = dict(F=float(a.loc[k, "F"]), df1=float(a.loc[k, "df"]),
                             df2=float(a.loc["Residual", "df"]), p=float(a.loc[k, "PR(>F)"]))
    out["resid"] = [float(x) for x in m.resid]
    return out


# ----------------------------------------------------------------- per-design
def run_two(p):
    cols = columns(p["table"], p["src"])
    names = list(cols)
    a, b = cols[names[0]], cols[names[1]]
    how = TRANSFORM[p["dtype"]]
    ok = tf_ok(a, how) and tf_ok(b, how)
    res = dict(kind="two", groups=names, display=[GROUP_DISPLAY.get(n, n) for n in names],
               desc={n: describe(cols[n]) for n in names},
               transform=how if ok else "none", transform_ok=ok,
               raw_values={n: [float(v) for v in cols[n]] for n in names})
    res["as_run"] = welch(a, b)                       # raw scale, = Prism
    at, bt = tf(a, res["transform"]), tf(b, res["transform"])
    res["corrected"] = welch(at, bt)
    res["corrected"]["scale"] = res["transform"]
    if res["transform"] == "log10":
        d = res["corrected"]["diff"]; lo, hi = res["corrected"]["ci"]
        res["corrected"]["fold_change"] = float(10 ** d)
        res["corrected"]["fold_ci"] = [float(10 ** lo), float(10 ** hi)]
    resid = np.concatenate([at - np.mean(at), bt - np.mean(bt)])
    res["normality"] = normality(resid)
    res["variance"] = levene([at, bt])
    res["permutation"] = perm_test(a, b)
    try:
        u, pu = stats.mannwhitneyu(a, b, alternative="two-sided")
        res["mannwhitney"] = dict(U=float(u), p=float(pu))
    except Exception:
        res["mannwhitney"] = None
    res["p_display"] = res["corrected"]["p"]
    return res


def run_multi(p, all_pairs=False):
    cols = columns(p["table"], p["src"])
    names = p.get("groups") or list(cols)
    names = [n for n in names if n in cols]
    groups = [cols[n] for n in names]
    how = TRANSFORM[p["dtype"]]
    ok = all(tf_ok(g, how) for g in groups)
    how = how if ok else "none"
    tg = [tf(g, how) for g in groups]
    ctrl = p.get("control", names[0])
    ci = names.index(ctrl)
    res = dict(kind="multi", groups=names, display=[GROUP_DISPLAY.get(n, n) for n in names],
               desc={n: describe(cols[n]) for n in names}, transform=how, transform_ok=ok,
               control=ctrl, raw_values={n: [float(v) for v in cols[n]] for n in names})
    res["as_run"] = dict(anova=oneway(groups), dunnett=dunnett(groups, names, ci))
    corr = dict(anova=oneway(tg), dunnett=dunnett(tg, names, ci), scale=how)
    if all_pairs:
        corr["tukey"] = tukey(tg, names)
    res["corrected"] = corr
    resid = np.concatenate([g - np.mean(g) for g in tg])
    res["normality"] = normality(resid)
    res["variance"] = levene(tg)
    res["kruskal"] = kruskal(groups)
    return res


def run_fc(p):
    stages, data = fc_table(p["table"], p["src"])
    gnames = list(data)
    how = TRANSFORM[p["dtype"]]
    res = dict(kind="fc", stages=stages, groups=gnames,
               display=[GROUP_DISPLAY.get(n, n) for n in gnames], transform=how,
               desc={g: {s: describe(data[g][s]) for s in stages if len(data[g][s])} for g in gnames},
               raw_values={g: {s: [float(v) for v in data[g][s]] for s in stages} for g in gnames},
               per_stage={})
    ps = []
    keys = []
    for s in stages:
        a, b = data[gnames[0]][s], data[gnames[1]][s]
        if len(a) < 2 or len(b) < 2:
            continue
        ok = tf_ok(a, how) and tf_ok(b, how)
        h = how if ok else "none"
        r = welch(tf(a, h), tf(b, h))
        r["scale"] = h
        r["raw"] = welch(a, b)
        r["permutation"] = perm_test(a, b)
        res["per_stage"][s] = r
        if "Training" not in s:          # training is a baseline, not an outcome
            ps.append(r["p"]); keys.append(s)
    if ps:
        adj = holm_sidak(ps)
        for k, a in zip(keys, adj):
            res["per_stage"][k]["padj_holm_sidak"] = a
    # duplicate-value check (the audit flagged a duplicated value in one table)
    dups = {}
    for g in gnames:
        for s in stages:
            v = data[g][s]
            if len(v) != len(set(np.round(v, 6))):
                vals, cnt = np.unique(np.round(v, 6), return_counts=True)
                dups[f"{g} | {s}"] = [float(x) for x in vals[cnt > 1]]
    res["duplicate_values"] = dups
    return res


def run_epistasis(e):
    cw = columns(e["wt"]); cx = columns(e["cross"]); ck = columns(e["ko"])
    wt_sham = cw[list(cw)[0]]; wt_d3 = cw[list(cw)[1]]
    ec_sham = ck[list(ck)[0]]; ec_d3 = ck[list(ck)[1]]
    # consistency of the shared groups
    shared_wt = np.allclose(np.sort(wt_sham), np.sort(cx[list(cx)[0]]))
    shared_ec = np.allclose(np.sort(ec_sham), np.sort(cx[list(cx)[1]]))
    names = ["WT sham", "WT D3", "ecExt1+/- sham", "ecExt1+/- D3"]
    groups = [wt_sham, wt_d3, ec_sham, ec_d3]
    how = TRANSFORM[e["dtype"]]
    ok = all(tf_ok(g, how) for g in groups)
    how = how if ok else "none"
    tg = [tf(g, how) for g in groups]
    y = np.concatenate(tg)
    gen = ["WT"] * (len(tg[0]) + len(tg[1])) + ["ecExt1"] * (len(tg[2]) + len(tg[3]))
    inj = (["sham"] * len(tg[0]) + ["D3"] * len(tg[1]) +
           ["sham"] * len(tg[2]) + ["D3"] * len(tg[3]))
    aov = two_way(y, gen, inj)
    resid = aov.pop("resid")
    # four pre-specified contrasts
    contrasts = [("injury in WT", 0, 1), ("genotype at baseline", 0, 2),
                 ("injury in ecExt1", 2, 3), ("genotype after injury", 1, 3)]
    out = []
    for lbl, i, j in contrasts:
        r = welch(tg[i], tg[j]); r["label"] = lbl; r["a"] = names[i]; r["b"] = names[j]
        r["permutation"] = perm_test(groups[i], groups[j])
        out.append(r)
    adj = holm_sidak([r["p"] for r in out])
    for r, a in zip(out, adj):
        r["padj_holm_sidak"] = a
    return dict(kind="epistasis", groups=names,
                display=["WT sham", "WT D3", "ecExt1$^{+/-}$ sham", "ecExt1$^{+/-}$ D3"],
                desc={n: describe(g) for n, g in zip(names, groups)},
                raw_values={n: [float(v) for v in g] for n, g in zip(names, groups)},
                transform=how, transform_ok=ok, anova=aov, contrasts=out,
                tukey=tukey(tg, names),
                shared_groups_consistent=dict(wt_sham=bool(shared_wt), ec_sham=bool(shared_ec)),
                normality=normality(np.array(resid)), variance=levene(tg))


# ----------------------------------------------------------------- main
def main():
    out = {}
    for p in PANELS:
        try:
            if p["design"] == "two":
                r = run_two(p)
            elif p["design"] == "multi":
                r = run_multi(p, all_pairs=False)
            elif p["design"] == "multi_tukey":
                r = run_multi(p, all_pairs=True)
            elif p["design"] == "fc":
                r = run_fc(p)
            else:
                continue
            r["meta"] = {k: p[k] for k in ("id", "fig", "panel", "table", "dtype", "design", "title", "ylab")}
            out[p["id"]] = r
        except Exception as ex:
            out[p["id"]] = dict(error=f"{type(ex).__name__}: {ex}",
                                meta={k: p.get(k) for k in ("id", "fig", "panel", "table")})
    for e in EPISTASIS:
        try:
            r = run_epistasis(e)
            r["meta"] = {k: e[k] for k in ("id", "fig", "panel", "dtype", "title", "ylab")}
            r["meta"]["design"] = "epistasis"
            r["meta"]["table"] = f"{e['wt']} + {e['cross']} + {e['ko']}"
            out[e["id"]] = r
        except Exception as ex:
            out[e["id"]] = dict(error=f"{type(ex).__name__}: {ex}", meta=dict(id=e["id"]))
    json.dump(out, open("stats_results.json", "w"), indent=1)
    ok = sum(1 for v in out.values() if "error" not in v)
    print(f"panels computed: {ok}/{len(out)}")
    for k, v in out.items():
        if "error" in v:
            print("  ERROR", k, v["error"])


if __name__ == "__main__":
    main()
