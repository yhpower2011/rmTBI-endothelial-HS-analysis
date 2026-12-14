#!/usr/bin/env python3
"""Independent recomputation of the statistics behind the P values printed in the current figures.
Panel definitions (table, data type, design) are imported read-only from the 10/4/2026 rebuild (panels.py).
Data are read directly from the Prism archives. Engine = statlib.py (numpy, scipy), written for this project.
Each result is compared with the value recorded in the earlier Statistics_Per_Panel.csv.
Usage: stats_existing_panels.py <dir with panels.py> <master.prism> <v0930.prism> <Statistics_Per_Panel.csv> <out_dir>"""
import sys, os, re, csv, json, importlib.util
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy import stats
import statlib as S

pdir, master, v0930, prev_csv, outdir = sys.argv[1:6]
spec = importlib.util.spec_from_file_location('panels_100426', os.path.join(pdir, 'panels.py'))
P = importlib.util.module_from_spec(spec); spec.loader.exec_module(P)
SRC = {'master': S.read_prism(master), 'v0930': S.read_prism(v0930)}
prev = {r['panel_id']: r for r in csv.DictReader(open(prev_csv, encoding='utf-8-sig'))}

def sig2(p):
    if p < 0.0001: return '< 0.0001'
    return '%.4f' % p if p < 0.001 else ('%.4f' % p if p < 0.01 else ('%.3f' % p if p < 0.1 else '%.2f' % p))
def round_like(p):
    """Rounding used in the figures and the earlier table: two significant digits (four decimals below 0.001)."""
    if p < 0.0001: return '< 0.0001'
    s = '%.2g' % p
    if 'e' in s: s = '%.4f' % p
    return s

rows = []; out = {}
def run_two(p):
    c = S.column_groups(SRC[p['src']][p['table']]); n = list(c); a, b = c[n[0]], c[n[1]]
    how = P.TRANSFORM[p['dtype']]; how = how if S.tf_ok(a, how) and S.tf_ok(b, how) else 'none'
    w = S.welch(S.tf(a, how), S.tf(b, how)); raw = S.welch(a, b)
    return dict(groups=n, n=[len(a), len(b)], scale=how, p=[('%s vs %s' % (n[1], n[0]), w['p'])], raw_p=raw['p'], welch=w, desc=[S.describe(a), S.describe(b)])
def run_multi(p, allp):
    c = S.column_groups(SRC[p['src']][p['table']]); n = [g for g in (p.get('groups') or list(c)) if g in c]; g = [c[x] for x in n]
    how = P.TRANSFORM[p['dtype']]; how = how if all(S.tf_ok(x, how) for x in g) else 'none'
    tg = [S.tf(x, how) for x in g]; ci = n.index(p.get('control', n[0]))
    d = S.dunnett(tg, n, ci); draw = S.dunnett(g, n, ci)
    r = dict(groups=n, n=[len(x) for x in g], scale=how, anova=S.oneway(tg), anova_raw=S.oneway(g),
             p=[('%s vs %s' % (x['group'], x['vs']), x['padj']) for x in d], p_raw_dunnett=[('%s vs %s' % (x['group'], x['vs']), x['padj']) for x in draw], desc=[S.describe(x) for x in g])
    if allp: r['tukey'] = [('%s vs %s' % (x['a'], x['b']), x['padj']) for x in S.tukey(tg, n)]
    return r
def run_fc(p):
    st, G = S.grouped_cells(SRC[p['src']][p['table']]); gn = list(G); how = P.TRANSFORM[p['dtype']]
    per = []; fam = []
    for s in st:
        a, b = S.present(G[gn[0]][s]), S.present(G[gn[1]][s])
        if len(a) < 2 or len(b) < 2: continue
        h = how if S.tf_ok(a, how) and S.tf_ok(b, how) else 'none'
        w = S.welch(S.tf(a, h), S.tf(b, h)); per.append([s, w['p'], None, len(a), len(b), float(np.mean(a)), float(np.mean(b))])
        if 'Training' not in s: fam.append(len(per) - 1)
    for i, a in zip(fam, S.holm_sidak([per[i][1] for i in fam])): per[i][2] = a
    return dict(groups=gn, scale=how, n=[[x[3], x[4]] for x in per], p=[(x[0], x[2] if x[2] is not None else x[1]) for x in per], unadjusted=[(x[0], x[1]) for x in per], means=[(x[0], x[5], x[6]) for x in per])
def run_epi(e):
    cw = S.column_groups(SRC['master'][e['wt']]); cx = S.column_groups(SRC['master'][e['cross']]); ck = S.column_groups(SRC['master'][e['ko']])
    g = [cw[list(cw)[0]], cw[list(cw)[1]], ck[list(ck)[0]], ck[list(ck)[1]]]
    shared = [bool(np.allclose(np.sort(g[0]), np.sort(cx[list(cx)[0]])) if len(g[0]) == len(cx[list(cx)[0]]) else False),
              bool(np.allclose(np.sort(g[2]), np.sort(cx[list(cx)[1]])) if len(g[2]) == len(cx[list(cx)[1]]) else False)]
    how = P.TRANSFORM[e['dtype']]; how = how if all(S.tf_ok(x, how) for x in g) else 'none'; tg = [S.tf(x, how) for x in g]
    y = np.concatenate(tg); gen = ['WT'] * (len(tg[0]) + len(tg[1])) + ['ec'] * (len(tg[2]) + len(tg[3]))
    inj = ['sham'] * len(tg[0]) + ['D3'] * len(tg[1]) + ['sham'] * len(tg[2]) + ['D3'] * len(tg[3])
    a2 = S.two_way_between(y, gen, inj, 2); a3 = S.two_way_between(y, gen, inj, 3)
    lab = [('injury in WT', 0, 1), ('genotype at baseline', 0, 2), ('injury in ecExt1', 2, 3), ('genotype after injury', 1, 3)]
    ps = [S.welch(tg[i], tg[j])['p'] for _, i, j in lab]; adj = S.holm_sidak(ps)
    return dict(groups=['WT sham', 'WT D3', 'ecExt1+/- sham', 'ecExt1+/- D3'], n=[len(x) for x in g], scale=how, interaction_p_type2=a2['AxB']['p'], interaction_p_type3=a3['AxB']['p'],
                genotype_p=a2['A']['p'], injury_p=a2['B']['p'], p=[(l[0], a) for l, a in zip(lab, adj)], shared_groups_identical=shared)

for p in P.PANELS:
    try:
        d = p['design']
        r = run_two(p) if d == 'two' else run_multi(p, False) if d == 'multi' else run_multi(p, True) if d == 'multi_tukey' else run_fc(p) if d == 'fc' else None
        if r is None: continue
        r['meta'] = dict(id=p['id'], fig=p['fig'], panel=p['panel'], table=p['table'], dtype=p['dtype'], design=d, title=p['title']); out[p['id']] = r
    except Exception as ex:
        out[p['id']] = dict(error='%s: %s' % (type(ex).__name__, ex), meta=dict(id=p['id'], fig=p['fig'], panel=p['panel'], table=p.get('table')))
for e in P.EPISTASIS:
    try:
        r = run_epi(e); r['meta'] = dict(id=e['id'], fig=e['fig'], panel=e['panel'], table='%s + %s + %s' % (e['wt'], e['cross'], e['ko']), dtype=e['dtype'], design='epistasis', title=e['title']); out[e['id']] = r
    except Exception as ex:
        out[e['id']] = dict(error='%s: %s' % (type(ex).__name__, ex), meta=dict(id=e['id'], fig=e['fig'], panel=e['panel']))

# ---- comparison with the earlier table
num = re.compile(r'(< ?)?(\d*\.\d+|\d+)(?![\d.]*\))')
def earlier_ps(r):
    """P values listed in the earlier table for the pre-specified test (P_corrected, then the per-comparison
    values in 'effect' for multi-group panels)."""
    txt = r.get('P_corrected', '') + ' || ' + r.get('effect', '')
    return txt
agree = disagree = nocomp = 0
hdr = ['panel_id', 'earlier_figure', 'earlier_panel', 'measure', 'prism_table', 'design', 'scale', 'n', 'comparison', 'P_recomputed', 'P_recomputed_rounded', 'found_in_earlier_table', 'note']
for pid, r in out.items():
    m = r['meta']
    if 'error' in r:
        rows.append([pid, m.get('fig'), m.get('panel'), '', m.get('table'), '', '', '', '', '', '', 'ERROR', r['error']]); continue
    et = earlier_ps(prev[pid]) if pid in prev else None
    comps = list(r['p'])
    if m['design'] == 'epistasis': comps = [('interaction (type II)', r['interaction_p_type2'])] + comps
    if 'tukey' in r: comps += [('Tukey ' + a, b) for a, b in r['tukey']]
    for name, pv in comps:
        rr = round_like(pv)
        if et is None: f = 'no earlier row'; nocomp += 1
        else:
            cand = set(re.findall(r'< 0\.0001|\d+\.\d+(?:e-?\d+)?', et))
            alt = {rr, rr.rstrip('0') if '.' in rr else rr, ('%.2f' % pv), ('%.3f' % pv), ('%.4f' % pv), ('%.1f' % pv) + '0'}
            ok = bool(cand & alt)
            f = 'yes' if ok else 'NO'; agree += ok; disagree += (not ok)
        rows.append([pid, m['fig'], m['panel'], m['title'], m['table'], m['design'], r['scale'], json.dumps(r['n']), name, '%.6g' % pv, rr, f,
                     ('' if f != 'NO' else 'earlier table: ' + et[:160])])
os.makedirs(outdir, exist_ok=True)
json.dump(out, open(os.path.join(outdir, 'existing_panels_stats.json'), 'w'), indent=1)
with open(os.path.join(outdir, 'existing_panels_recomputed.csv'), 'w', newline='', encoding='utf-8') as f:
    w = csv.writer(f); w.writerow(hdr); w.writerows(rows)
print('panels: %d computed, %d errors' % (sum(1 for v in out.values() if 'error' not in v), sum(1 for v in out.values() if 'error' in v)))
print('comparisons: %d | same rounded value present in the earlier table: %d | not found: %d | no earlier row: %d' % (len(rows), agree, disagree, nocomp))
for r in rows:
    if r[11] in ('NO', 'ERROR'): print('  ', r[0], '|', r[8], '|', r[10], '|', r[12][:200])
