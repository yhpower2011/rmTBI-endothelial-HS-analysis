#!/usr/bin/env python3
"""Statistics for the data added in `1st Paper Manuscript Part 2.prism` (SDC3 time course, treatment
FITC-dextran, ZO-1, CLDN5, treatment fear-conditioning totals).
For every table two analyses are computed:
  stored  = the analysis saved in the Prism file (untransformed), recomputed here and compared with the
            numbers saved in the Prism result sheets (hard-coded below from the read-only dump
            extracts/SEL_1st_Paper_Manuscript_Part_2.prism.txt);
  plan    = the analysis plan used for the P values printed in the current figures (10/4/2026):
            intensity -> log10; counts -> square root; freezing time -> no transform; two groups -> Welch t;
            more than two groups vs sham -> one-way ANOVA with Dunnett; fear conditioning -> Welch t in each
            stage, training reported but not part of the family, Holm-Sidak over context and cue.
Usage: stats_new_panels.py <1st Paper Manuscript Part 2.prism> <out_dir>"""
import sys, os, json, itertools, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy import stats
import statlib as S

src, outdir = sys.argv[1], sys.argv[2]
T = S.read_prism(src)
R = {}; checks = []; values = [['table', 'group', 'stage', 'position', 'value']]

def chk(label, mine, stored, tol):
    ok = abs(mine - stored) <= tol
    checks.append((label, mine, stored, tol, 'PASS' if ok else 'FAIL'))

# ---------------------------------------------------------------- SDC3 time course
STORED_SDC3 = {
 'SDC3 Total Intensity': dict(F=30.34, ms_within=0.007861, r2=0.9239, bf=0.4757, bf_p=0.7531,
                              dunnett={'D0': (7.679, None), 'D1': (7.657, None), 'D2': (7.646, None), 'D3': (1.181, 0.6034)}),
 'bEC-SDC3': dict(F=23.86, ms_within=7.598e-05, r2=0.9051, bf=0.8254, bf_p=0.5382,
                  dunnett={'D0': (6.037, 0.0004), 'D1': (7.769, None), 'D2': (8.050, None), 'D3': (2.836, 0.0546)}),
}
for name, st in STORED_SDC3.items():
    cols = S.column_groups(T[name]); names = list(cols); groups = [cols[n] for n in names]
    for n in names:
        for i, v in enumerate(cols[n]): values.append([name, n, '', i + 1, repr(float(v))])
    res = dict(kind='oneway_dunnett', groups=names, desc={n: S.describe(cols[n]) for n in names})
    a = S.oneway(groups); d = S.dunnett(groups, names, 0)
    res['stored'] = dict(scale='none', anova=a, dunnett=d, brown_forsythe=S.brown_forsythe(groups), shapiro=S.shapiro_resid(groups))
    chk(name + ': ANOVA F', a['F'], st['F'], 0.006); chk(name + ': MS within', a['ms_within'], st['ms_within'], st['ms_within'] * 6e-4)
    chk(name + ': R squared', a['r2'], st['r2'], 6e-5)
    chk(name + ': Brown-Forsythe F', res['stored']['brown_forsythe']['F'], st['bf'], 6e-5)
    chk(name + ': Brown-Forsythe P', res['stored']['brown_forsythe']['p'], st['bf_p'], 6e-5)
    for r in d:
        q, p = st['dunnett'][r['group']]
        chk('%s: Dunnett |t| SHAM vs %s' % (name, r['group']), abs(r['t']), q, 0.0006)
        if p is None: checks.append(('%s: Dunnett adjusted P SHAM vs %s (Prism shows < 0.0001)' % (name, r['group']), r['padj'], 0.0001, 0, 'PASS' if r['padj'] < 0.0001 else 'FAIL'))
        else: chk('%s: Dunnett adjusted P SHAM vs %s' % (name, r['group']), r['padj'], p, 6e-4)
    tg = [S.tf(g, 'log10') for g in groups]
    dl = S.dunnett(tg, names, 0)
    for r in dl:
        r['fold'] = 10 ** r['diff']; r['fold_ci'] = [10 ** r['ci'][0], 10 ** r['ci'][1]]
    res['plan'] = dict(scale='log10', anova=S.oneway(tg), dunnett=dl, brown_forsythe=S.brown_forsythe(tg), shapiro=S.shapiro_resid(tg))
    res['kruskal'] = dict(zip(('H', 'p'), map(float, stats.kruskal(*groups))))
    R[name] = res

# ---------------------------------------------------------------- treatment, two groups
STORED_T = {'ZO1 Treatment': (0.6967, 5.891, 0.5125, -0.4443, 0.6377), 'CLDN5 Treatment': (0.9511, 5.385, 0.3823, -1.511, 1.589),
            'FITC Cortex Treatment': (4.946, 2.109, 0.0346, -8.848, 1.789), 'FITC Hip Treatment': (0.2939, 2.169, 0.7946, -0.5368, 1.826)}
for name, (t0, df0, p0, d0, se0) in STORED_T.items():
    cols = S.column_groups(T[name]); names = list(cols); a, b = cols[names[0]], cols[names[1]]
    for n in names:
        for i, v in enumerate(cols[n]): values.append([name, n, '', i + 1, repr(float(v))])
    w = S.welch(a, b)
    chk(name + ': Welch |t|', abs(w['t']), t0, 0.0006 if t0 < 1 else 0.006); chk(name + ': Welch df', w['df'], df0, 0.0006)
    chk(name + ': Welch P', w['p'], p0, 6e-5); chk(name + ': difference', w['diff'], d0, abs(d0) * 6e-4); chk(name + ': SE of difference', w['se'], se0, se0 * 6e-4)
    wl = S.welch(S.tf(a, 'log10'), S.tf(b, 'log10'))
    wl['fold'] = 10 ** wl['diff']; wl['fold_ci'] = [10 ** wl['ci'][0], 10 ** wl['ci'][1]]
    u = stats.mannwhitneyu(a, b, alternative='two-sided')
    R[name] = dict(kind='two', groups=names, desc={n: S.describe(cols[n]) for n in names}, stored=dict(scale='none', welch=w),
                   plan=dict(scale='log10', welch=wl), permutation=S.perm_test(a, b), mannwhitney=dict(U=float(u.statistic), p=float(u.pvalue)),
                   percent_change_of_means=float((np.mean(b) / np.mean(a) - 1) * 100))
fam = ['FITC Cortex Treatment', 'FITC Hip Treatment', 'ZO1 Treatment', 'CLDN5 Treatment']
for n, a in zip(fam, S.holm_sidak([R[n]['plan']['welch']['p'] for n in fam])): R[n]['plan']['holm_sidak_within_four_new_BBB_measures'] = a

# ---------------------------------------------------------------- treatment fear conditioning (session totals)
STORED_FC = {
 'Treatment FC Freezing Times': dict(int=(0.4292, 0.6535), row=(0.4051, 0.5275), col=(6.511, 0.0031), ms=1341, tukey_min=('WT D21 Treatement:Day 1 Training', 'WT D21 Treatement:Day 2b Cue', 3.997, 0.0703)),
 'Treatment FC Freezing Episodes': dict(int=(0.5833, 0.5620), row=(0.02928, 0.8649), col=(7.634, 0.0013), ms=106.9, tukey_min=('WT D21 Treatement:Day 1 Training', 'WT D21 Treatement:Day 2b Cue', 4.578, 0.0251)),
}
for name, st in STORED_FC.items():
    stages, G = S.grouped_cells(T[name]); gn = list(G)
    for g in gn:
        for s in stages:
            for i, v in enumerate(G[g][s]):
                if v is not None: values.append([name, g, s, i + 1, repr(float(v))])
    y = []; A = []; B = []
    for g in gn:
        for s in stages:
            v = S.present(G[g][s]); y += list(v); A += [g] * len(v); B += [s] * len(v)
    tw = S.two_way_between(y, A, B, 3)
    chk(name + ': interaction F', tw['AxB']['F'], st['int'][0], 6e-4); chk(name + ': interaction P', tw['AxB']['p'], st['int'][1], 6e-5)
    chk(name + ': row (treatment) F', tw['A']['F'], st['row'][0], 6e-4 if st['row'][0] > 0.1 else 6e-5); chk(name + ': row (treatment) P', tw['A']['p'], st['row'][1], 6e-5)
    chk(name + ': column (stage) F', tw['B']['F'], st['col'][0], 6e-3); chk(name + ': column (stage) P', tw['B']['p'], st['col'][1], 6e-5)
    chk(name + ': residual MS', tw['residual']['ms'], st['ms'], st['ms'] * 6e-4)
    cells = {(g, s): S.present(G[g][s]) for g in gn for s in stages}; keys = list(cells); mse = tw['residual']['ms']; dfe = tw['residual']['df']
    tk = []
    for i, j in itertools.combinations(range(len(keys)), 2):
        a, b = cells[keys[i]], cells[keys[j]]; d = float(np.mean(a) - np.mean(b)); se = math.sqrt(mse / 2 * (1 / len(a) + 1 / len(b)))
        q = abs(d) / se; tk.append(dict(a='%s:%s' % keys[i], b='%s:%s' % keys[j], diff=d, q=q, padj=float(stats.studentized_range.sf(q, len(keys), dfe))))
    m = [r for r in tk if r['a'] == st['tukey_min'][0] and r['b'] == st['tukey_min'][1]][0]
    chk(name + ': Tukey q (treatment training vs treatment cue)', m['q'], st['tukey_min'][2], 6e-4); chk(name + ': Tukey adjusted P (same pair)', m['padj'], st['tukey_min'][3], 6e-5)
    how = 'none' if 'Times' in name else 'sqrt'
    per = {}
    for s in stages:
        a, b = S.present(G[gn[0]][s]), S.present(G[gn[1]][s])
        w = S.welch(S.tf(a, how), S.tf(b, how)); w['raw'] = S.welch(a, b); w['permutation'] = S.perm_test(a, b)
        u = stats.mannwhitneyu(a, b, alternative='two-sided'); w['mannwhitney_p'] = float(u.pvalue)
        w['desc'] = {gn[0]: S.describe(a), gn[1]: S.describe(b)}; per[s] = w
    fs = [s for s in stages if 'Training' not in s]
    for s, a in zip(fs, S.holm_sidak([per[s]['p'] for s in fs])): per[s]['padj_holm_sidak'] = a
    Ys = [np.column_stack([np.array(G[g][s], float) for s in stages]) for g in gn]
    md = S.mixed_design(Ys); mdt = S.mixed_design([S.tf(Y, how) for Y in Ys]) if how != 'none' else None
    R[name] = dict(kind='fc_totals', groups=gn, stages=stages, stored=dict(scale='none', two_way_ordinary=tw, tukey_all_15=tk),
                   plan=dict(scale=how, per_stage=per), mixed_design_if_position_is_animal=dict(scale='none', **md),
                   mixed_design_if_position_is_animal_transformed=(dict(scale=how, **mdt) if mdt else None))

os.makedirs(outdir, exist_ok=True)
json.dump(R, open(os.path.join(outdir, 'new_panels_stats.json'), 'w'), indent=1)
open(os.path.join(outdir, 'new_panels_values.csv'), 'w', encoding='utf-8').write('\n'.join(','.join('"%s"' % x if ',' in str(x) else str(x) for x in r) for r in values) + '\n')
with open(os.path.join(outdir, 'new_panels_prism_agreement.tsv'), 'w', encoding='utf-8') as f:
    f.write('quantity\trecomputed\tstored_in_prism\ttolerance\tresult\n')
    for c in checks: f.write('%s\t%.6g\t%.6g\t%.2g\t%s\n' % c)
npass = sum(1 for c in checks if c[4] == 'PASS')
print('agreement with the numbers stored in Prism: %d of %d' % (npass, len(checks)))
for c in checks:
    if c[4] != 'PASS': print('  FAIL', c)
