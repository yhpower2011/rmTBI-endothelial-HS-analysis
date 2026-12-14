"""Shared functions for the Phase 2 statistics. Python 3.9, numpy and scipy only.
Reads GraphPad Prism .prism archives directly (zip, JSON, CSV); values are used as stored.
Nothing here writes into a source file."""
import csv, io, itertools, json, math, zipfile
import numpy as np
from scipy import stats

# ------------------------------------------------------------------ Prism reading
def read_prism(path):
    """Return {table title: dict(format, dataFormat, replicates, columns, rows)} for the data tables
    listed in the navigator. rows = list of lists of strings exactly as stored in data.csv."""
    z = zipfile.ZipFile(path)
    names = set(z.namelist())
    J = lambda n: json.loads(z.read(n))
    doc = J('document.json')
    out = {}
    for sid in doc['sheets'].get('data', []):
        sj = J('data/sheets/%s/sheet.json' % sid)
        t = sj.get('table') or {}
        cols = []
        for u in t.get('dataSets', []):
            n = 'data/sets/%s.json' % u
            ttl = J(n).get('title', '') if n in names else '?'
            cols.append(ttl.get('string', '') if isinstance(ttl, dict) else ttl)
        n = 'data/tables/%s/data.csv' % t.get('uid')
        rows = list(csv.reader(io.StringIO(z.read(n).decode('utf8', 'replace')))) if n in names else []
        title = sj.get('title')
        if title in out:
            raise ValueError('duplicate table title: %s' % title)
        out[title] = dict(format=t.get('format'), dataFormat=t.get('dataFormat'),
                          replicates=t.get('replicatesCount'), columns=cols, rows=rows)
    return out

def column_groups(t):
    """Column table (y_single): {column title: np.array}; blank cells skipped."""
    out = {}
    for i, c in enumerate(t['columns']):
        v = [float(r[i]) for r in t['rows'] if i < len(r) and r[i].strip() != '']
        out[c.strip()] = np.array(v, float)
    return out

def grouped_cells(t):
    """Grouped table (y_replicates): returns (stages, {group: {stage: list of float or None}}).
    The list keeps the subcolumn position (None = empty cell)."""
    stages = [c.strip() for c in t['columns']]
    rep = int(t['replicates'])
    out = {}
    for r in t['rows']:
        g = r[0].strip()
        if g == '':
            continue
        vals = r[1:]
        d = {}
        for si, s in enumerate(stages):
            blk = vals[si * rep:(si + 1) * rep]
            d[s] = [float(x) if x.strip() != '' else None for x in blk]
        out[g] = d
    return stages, out

def present(v):
    return np.array([x for x in v if x is not None], float)

# ------------------------------------------------------------------ transforms (analysis plan of 10/4/2026)
def tf(x, how):
    x = np.asarray(x, float)
    if how == 'log10': return np.log10(x)
    if how == 'sqrt': return np.sqrt(x)
    if how == 'logit':
        p = np.clip(x / 100.0, 1e-4, 1 - 1e-4)
        return np.log(p / (1 - p))
    return x

def tf_ok(x, how):
    x = np.asarray(x, float)
    if how == 'log10': return bool(np.all(x > 0))
    if how == 'sqrt': return bool(np.all(x >= 0))
    if how == 'logit': return bool(np.all((x > 0) & (x < 100)))
    return True

# ------------------------------------------------------------------ descriptive
def describe(x):
    x = np.asarray(x, float); n = len(x)
    sd = float(np.std(x, ddof=1)) if n > 1 else float('nan')
    return dict(n=int(n), mean=float(np.mean(x)), sd=sd, sem=sd / math.sqrt(n) if n > 1 else float('nan'),
                median=float(np.median(x)), min=float(np.min(x)), max=float(np.max(x)))

def hedges_g(a, b):
    na, nb = len(a), len(b)
    sp = math.sqrt(((na - 1) * np.var(a, ddof=1) + (nb - 1) * np.var(b, ddof=1)) / (na + nb - 2))
    if sp == 0: return float('nan')
    return float((np.mean(b) - np.mean(a)) / sp * (1 - 3 / (4 * (na + nb) - 9)))

# ------------------------------------------------------------------ tests
def welch(a, b):
    """Welch t test, difference = mean(b) - mean(a), two-sided."""
    a = np.asarray(a, float); b = np.asarray(b, float)
    na, nb = len(a), len(b); va, vb = np.var(a, ddof=1), np.var(b, ddof=1)
    se = math.sqrt(va / na + vb / nb)
    diff = float(np.mean(b) - np.mean(a))
    if se == 0:
        return dict(t=float('nan'), df=float('nan'), p=float('nan'), diff=diff, se=0.0, ci=[diff, diff], g=float('nan'))
    df = (va / na + vb / nb) ** 2 / ((va / na) ** 2 / (na - 1) + (vb / nb) ** 2 / (nb - 1))
    t = diff / se
    p = float(2 * stats.t.sf(abs(t), df))
    crit = stats.t.ppf(0.975, df)
    return dict(t=float(t), df=float(df), p=p, diff=diff, se=float(se), ci=[diff - crit * se, diff + crit * se], g=hedges_g(a, b))

def holm_sidak(pvals):
    p = np.asarray(pvals, float); m = len(p); order = np.argsort(p); adj = np.empty(m); prev = 0.0
    for rank, idx in enumerate(order):
        a = 1 - (1 - p[idx]) ** (m - rank); prev = max(prev, a); adj[idx] = min(prev, 1.0)
    return [float(x) for x in adj]

def oneway(groups):
    f, p = stats.f_oneway(*groups); k = len(groups); N = sum(len(g) for g in groups)
    grand = np.mean(np.concatenate(groups))
    ssb = sum(len(g) * (np.mean(g) - grand) ** 2 for g in groups)
    ssw = sum(np.sum((g - np.mean(g)) ** 2) for g in groups)
    return dict(F=float(f), df1=k - 1, df2=N - k, p=float(p), ss_between=float(ssb), ss_within=float(ssw),
                ms_within=float(ssw / (N - k)), r2=float(ssb / (ssb + ssw)))

def brown_forsythe(groups):
    s, p = stats.levene(*groups, center='median'); return dict(F=float(s), p=float(p))

def shapiro_resid(groups):
    r = np.concatenate([g - np.mean(g) for g in groups])
    if len(r) < 3 or np.allclose(r, 0): return dict(W=float('nan'), p=float('nan'))
    w, p = stats.shapiro(r); return dict(W=float(w), p=float(p))

_GL = {}
def _gl(n, lo, hi):
    """Gauss-Legendre nodes and weights on [lo, hi]."""
    if n not in _GL: _GL[n] = np.polynomial.legendre.leggauss(n)
    x, w = _GL[n]
    return 0.5 * (hi - lo) * x + 0.5 * (hi + lo), 0.5 * (hi - lo) * w

def dunnett_p(tabs, ns, n0, df, nodes=400):
    """Two-sided Dunnett adjusted P for |t| = tabs (scalar), group sizes ns, control size n0, error df.
    Deterministic numerical integration (no random numbers): T_i = (sqrt(1 - b_i^2) Z_i - b_i Z_0) / S with
    b_i = sqrt(n_i / (n_i + n_0)), Z independent standard normal, S = sqrt(chi2_df / df).
    P = 1 - E_S E_Z0 prod_i [Phi((t S + b_i Z0) / c_i) - Phi((-t S + b_i Z0) / c_i)], Gauss-Legendre on both axes."""
    b = np.sqrt(np.asarray(ns, float) / (np.asarray(ns, float) + n0)); c = np.sqrt(1 - b ** 2)
    z, wz = _gl(nodes, -9.0, 9.0)
    smax = 1.0 + 12.0 / math.sqrt(max(df, 1)); sv, ws = _gl(nodes, 1e-9, smax)
    fs = stats.chi.pdf(sv * math.sqrt(df), df) * math.sqrt(df)
    Zm, Sm = np.meshgrid(z, sv)
    prod = np.ones_like(Zm)
    for bi, ci in zip(b, c):
        prod *= stats.norm.cdf((tabs * Sm + bi * Zm) / ci) - stats.norm.cdf((-tabs * Sm + bi * Zm) / ci)
    inner = np.sum(prod * stats.norm.pdf(Zm) * wz, axis=1)      # plain sums (no BLAS call)
    return float(max(0.0, 1.0 - float(np.sum(inner * fs * ws))))

def dunnett(groups, names, control=0, seed=20261211):
    """Dunnett's test vs one control (two-sided). Statistic = pooled-variance t. padj = exact integration
    (dunnett_p); padj_scipy = scipy.stats.dunnett (randomized integration, seed fixed) kept as a cross-check;
    confidence intervals from scipy."""
    ctrl = groups[control]
    oth = [(n, g) for i, (n, g) in enumerate(zip(names, groups)) if i != control]
    res = stats.dunnett(*[g for _, g in oth], control=ctrl, random_state=np.random.default_rng(seed))
    N = sum(len(g) for g in groups); k = len(groups)
    msw = sum(np.sum((g - np.mean(g)) ** 2) for g in groups) / (N - k)
    ci = res.confidence_interval(0.95)
    ns = [len(g) for _, g in oth]
    out = []
    for j, (n, g) in enumerate(oth):
        se = math.sqrt(msw * (1 / len(g) + 1 / len(ctrl)))
        t = float(np.mean(g) - np.mean(ctrl)) / se
        out.append(dict(group=n, vs=names[control], diff=float(np.mean(g) - np.mean(ctrl)), se=float(se),
                        t=t, df=int(N - k), padj=dunnett_p(abs(t), ns, len(ctrl), N - k),
                        padj_scipy=float(np.atleast_1d(res.pvalue)[j]),
                        ci=[float(np.atleast_1d(ci.low)[j]), float(np.atleast_1d(ci.high)[j])]))
    return out

def tukey(groups, names):
    res = stats.tukey_hsd(*groups); out = []
    N = sum(len(g) for g in groups); k = len(groups)
    msw = sum(np.sum((g - np.mean(g)) ** 2) for g in groups) / (N - k)
    for i, j in itertools.combinations(range(k), 2):
        se = math.sqrt(msw / 2 * (1 / len(groups[i]) + 1 / len(groups[j])))
        d = float(np.mean(groups[i]) - np.mean(groups[j]))
        out.append(dict(a=names[i], b=names[j], diff=d, q=abs(d) / se, df=int(N - k), padj=float(res.pvalue[i, j])))
    return out

def perm_test(a, b, n_perm=20000, seed=0):
    """Two-sided permutation test on the difference in means; exact when the number of splits is small."""
    a = np.asarray(a, float); b = np.asarray(b, float)
    obs = abs(np.mean(b) - np.mean(a)); pool = np.concatenate([a, b]); na, N = len(a), len(a) + len(b)
    total = math.comb(N, na)
    if total <= n_perm:
        cnt = 0
        for idx in itertools.combinations(range(N), na):
            m = np.zeros(N, bool); m[list(idx)] = True
            if abs(np.mean(pool[~m]) - np.mean(pool[m])) >= obs - 1e-12: cnt += 1
        return dict(p=cnt / total, exact=True, n=int(total))
    rng = np.random.default_rng(seed); cnt = 0
    for _ in range(n_perm):
        idx = rng.permutation(N)
        if abs(np.mean(pool[idx[na:]]) - np.mean(pool[idx[:na]])) >= obs - 1e-12: cnt += 1
    return dict(p=(cnt + 1) / (n_perm + 1), exact=False, n=int(n_perm))

# ------------------------------------------------------------------ linear-model ANOVA (between subjects)
def _rss(X, y):
    beta, _, rank, _ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ beta
    return float(r @ r), int(rank)

def _dummies(labels):
    lv = sorted(set(labels), key=list(labels).index)
    return np.array([[1.0 if l == v else 0.0 for v in lv[1:]] for l in labels]).reshape(len(labels), len(lv) - 1), lv

def _effects(labels):
    """Sum-to-zero coding (needed for Type III)."""
    lv = sorted(set(labels), key=list(labels).index)
    M = np.zeros((len(labels), len(lv) - 1))
    for r, l in enumerate(labels):
        i = lv.index(l)
        if i < len(lv) - 1: M[r, i] = 1.0
        else: M[r, :] = -1.0
    return M

def two_way_between(y, A, B, ss_type=2):
    """Ordinary two-way ANOVA with interaction. ss_type 2 (as statsmodels typ=2) or 3 (marginal, effect coding).
    For a balanced design the two agree."""
    y = np.asarray(y, float); n = len(y); one = np.ones((n, 1))
    a = _effects(A); b = _effects(B)
    ab = np.column_stack([a[:, i] * b[:, j] for i in range(a.shape[1]) for j in range(b.shape[1])])
    full = np.column_stack([one, a, b, ab]); rss_f, rk = _rss(full, y); dfe = n - rk
    if ss_type == 2:
        rss_ab, _ = _rss(np.column_stack([one, a, b]), y)
        ssA = _rss(np.column_stack([one, b]), y)[0] - rss_ab
        ssB = _rss(np.column_stack([one, a]), y)[0] - rss_ab
        ssAB = rss_ab - rss_f
    else:
        ssA = _rss(np.column_stack([one, b, ab]), y)[0] - rss_f
        ssB = _rss(np.column_stack([one, a, ab]), y)[0] - rss_f
        ssAB = _rss(np.column_stack([one, a, b]), y)[0] - rss_f
    mse = rss_f / dfe; out = {}
    for nm, ss, df in (('A', ssA, a.shape[1]), ('B', ssB, b.shape[1]), ('AxB', ssAB, ab.shape[1])):
        F = ss / df / mse
        out[nm] = dict(ss=float(ss), df1=int(df), df2=int(dfe), F=float(F), p=float(stats.f.sf(F, df, dfe)))
    out['residual'] = dict(ss=float(rss_f), df=int(dfe), ms=float(mse))
    out['total_ss'] = float(np.sum((y - np.mean(y)) ** 2))
    return out

# ------------------------------------------------------------------ mixed design (between group x within stage)
def mixed_design(Ys, labels=None):
    """Split-plot ANOVA. Ys = list of arrays, one per group, each n_g x k (subjects x repeated levels),
    complete cases only. Between effect: one-way ANOVA on subject means. Within effects: univariate tests on
    orthonormal contrasts, Type III (unweighted group means) for the repeated factor, with Greenhouse-Geisser
    epsilon. For equal group sizes this equals the classical repeated-measures two-way ANOVA and a linear mixed
    model with a random intercept per subject."""
    Ys = [np.asarray(Y, float) for Y in Ys]; g = len(Ys); k = Ys[0].shape[1]; ns = [len(Y) for Y in Ys]; n = sum(ns)
    # between
    means = [Y.mean(axis=1) for Y in Ys]
    grand = np.mean(np.concatenate(means))
    ssg = k * sum(nn * (m.mean() - grand) ** 2 for nn, m in zip(ns, means))
    sss = k * sum(np.sum((m - m.mean()) ** 2) for m in means)
    Fg = (ssg / (g - 1)) / (sss / (n - g))
    # orthonormal contrasts (Helmert)
    C = np.zeros((k, k - 1))
    for j in range(k - 1):
        C[:j + 1, j] = 1.0; C[j + 1, j] = -(j + 1); C[:, j] /= np.linalg.norm(C[:, j])
    Zs = [Y @ C for Y in Ys]
    zb = [Z.mean(axis=0) for Z in Zs]
    E = sum((Z - m).T @ (Z - m) for Z, m in zip(Zs, zb)); dfe = n - g
    zall = np.concatenate(Zs).mean(axis=0)
    Hint = sum(nn * np.outer(m - zall, m - zall) for nn, m in zip(ns, zb))
    mbar = np.mean(zb, axis=0)
    Hst = np.outer(mbar, mbar) / (sum(1.0 / nn for nn in ns) / g ** 2)
    mse = np.trace(E) / (dfe * (k - 1))
    Fs = (np.trace(Hst) / (k - 1)) / mse
    Fi = (np.trace(Hint) / ((g - 1) * (k - 1))) / mse
    S = E / dfe
    eps = float(np.trace(S) ** 2 / ((k - 1) * np.trace(S @ S))) if k > 2 else 1.0
    def ft(F, d1, d2, e=1.0): return float(stats.f.sf(F, d1 * e, d2 * e))
    return dict(
        group=dict(ss=float(ssg), df1=g - 1, df2=n - g, F=float(Fg), p=ft(Fg, g - 1, n - g)),
        subjects=dict(ss=float(sss), df=n - g),
        stage=dict(ss=float(np.trace(Hst)), df1=k - 1, df2=dfe * (k - 1), F=float(Fs), p=ft(Fs, k - 1, dfe * (k - 1)),
                   p_gg=ft(Fs, k - 1, dfe * (k - 1), eps)),
        interaction=dict(ss=float(np.trace(Hint)), df1=(g - 1) * (k - 1), df2=dfe * (k - 1), F=float(Fi),
                         p=ft(Fi, (g - 1) * (k - 1), dfe * (k - 1)), p_gg=ft(Fi, (g - 1) * (k - 1), dfe * (k - 1), eps)),
        error_within=dict(ss=float(np.trace(E)), df=dfe * (k - 1), ms=float(mse)),
        gg_epsilon=eps, n_per_group=ns, levels=k)

def fmt_p(p):
    if p != p: return 'n/a'
    if p < 0.0001: return '< 0.0001'
    return ('%.4f' % p) if p < 0.001 else ('%.2g' % p if p < 0.01 else '%.2g' % p)
