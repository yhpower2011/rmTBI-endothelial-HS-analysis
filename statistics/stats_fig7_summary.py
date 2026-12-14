#!/usr/bin/env python3
"""Fig. 7b (genotype x injury interaction, seven measures) and Fig. 7e (vehicle vs GW280264X, Holm-Sidak over
seven measures): recomputation from the Prism tables. No script that produced the printed values was found in the
project, so each measure is computed on the plan scale and on the untransformed scale, with type II and type III
sums of squares, and the result is compared with the value printed in the artwork (read from the render of
final_100726/Figures_illustrator files_editable/Fig 7.ai on 12/11/2026).
Usage: stats_fig7_summary.py <Manuscript Data 093026.prism> <out_dir>"""
import sys, os, json, csv
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import statlib as S
T = S.read_prism(sys.argv[1]); outdir = sys.argv[2]
def tab(name):
    k = [t for t in T if t.strip() == name.strip()]
    if len(k) != 1: raise KeyError(name)
    return T[k[0]]
def col(name, group):
    c = S.column_groups(tab(name)); k = [g for g in c if g.strip().lower() == group.strip().lower()]
    if len(k) != 1: raise KeyError('%s / %s in %s' % (name, group, list(c)))
    return c[k[0]]
def fc(name, group, stage):
    st, G = S.grouped_cells(tab(name)); g = [x for x in G if x.strip().lower() == group.lower()][0]; s = [x for x in st if stage.lower() in x.lower()][0]
    return S.present(G[g][s])
def r2(p): return '< 0.0001' if p < 1e-4 else ('%.2g' % p if '%.2g' % p != '1e-04' else '0.0001')

rows = [['figure_panel', 'measure', 'groups_and_n', 'scale', 'ss_type_or_test', 'P', 'P_rounded', 'printed_in_artwork', 'equals_printed']]
B = [  # measure, printed, plan scale, [four arrays: WT sham, WT D3 (or D21), ec sham, ec D3 (or D21)]
 ('Vascular density', '0.0005', 'sqrt', lambda: [col('WT Branches Density', 'WT Sham'), col('WT Branches Density', 'WT D3'), col('EXT1 Sham & EXT1 D3 Vascular Density', 'ecEXT1+/- Sham'), col('EXT1 Sham & EXT1 D3 Vascular Density', 'ecEXT1+/- D3')]),
 ('BBB leakage (FITC-dextran, cortex)', '0.0032', 'log10', lambda: [col('WT Cortex FITC Dextran', 'WT Sham'), col('WT Cortex FITC Dextran', 'WT D3'), col('EXT1 Sham & EXT1 D3 Cortex FITC Dextran', 'ecEXT1+/- Sham'), col('EXT1 Sham & EXT1 D3 Cortex FITC Dextran', 'ecEXT1+/- D3')]),
 ('SMI32 (cortex)', '0.064', 'log10', lambda: [col('WT SMI32 Intensity Cortex', 'WT Sham'), col('WT SMI32 Intensity Cortex', 'WT D3'), col('EXT1 Sham & EXT1 D3 SMI32 Intensity Cortex', 'ecEXT1+/- Sham'), col('EXT1 Sham & EXT1 D3 SMI32 Intensity Cortex', 'ecEXT1+/- D3')]),
 ('Iba1+ cells', '0.14', 'sqrt', lambda: [col('WT DAPI+ IBA1 Counts', 'Sham'), col('WT DAPI+ IBA1 Counts', 'D3'), col('EXT1 DAPI+ IBA1 Counts', 'Sham'), col('EXT1 DAPI+ IBA1 Counts', 'D3')]),
 ('GFAP+ cells', '0.19', 'sqrt', lambda: [col('WT DAPI+ GFAP Counts', 'Sham'), col('WT DAPI+ GFAP Counts', 'D3'), col('EXT1 DAPI+ GFAP Counts', 'Sham'), col('EXT1 DAPI+ GFAP Counts', 'D3')]),
 ('Hanging wire (D3)', '0.80', 'log10', lambda: [col('WT HW', 'Sham'), col('WT HW', 'D3'), col('EXT1 HW', 'Sham'), col('EXT1 HW', 'D3')]),
]
for stage in ('Context', 'Cue'):
    for kind, tW, tE, sc in (('freezing time', 'WT Male Freezing Time', 'EXT1 sham & EXT1 D21 FC Time', 'none'), ('freezing episodes', 'WT Male Freezing Episode', 'EXT1 sham & EXT1 D21 FC Episode', 'sqrt')):
        B.append(('Fear conditioning: %s, %s (sham vs D21)' % (kind, stage.lower()), '0.053', sc,
                  (lambda tW=tW, tE=tE, stage=stage: [fc(tW, 'Sham', stage), fc(tW, 'D21', stage), fc(tE, 'Sham ecExt1+/-', stage), fc(tE, 'D21 ecExt1+/-', stage)])))
res_b = []
for name, printed, plan, get in B:
    try: g = get()
    except Exception as ex:
        rows.append(['Fig. 7b', name, '', '', '', '', '', printed, 'ERROR %s' % ex]); continue
    n = [len(x) for x in g]
    for sc in dict.fromkeys([plan, 'none']):
        if not all(S.tf_ok(x, sc) for x in g): continue
        tg = [S.tf(x, sc) for x in g]; y = np.concatenate(tg)
        gen = ['WT'] * (n[0] + n[1]) + ['ec'] * (n[2] + n[3]); inj = ['a'] * n[0] + ['b'] * n[1] + ['a'] * n[2] + ['b'] * n[3]
        for ty in (2, 3):
            a = S.two_way_between(y, gen, inj, ty); p = a['AxB']['p']
            rows.append(['Fig. 7b', name, 'WT sham %d; WT injured %d; ecExt1+/- sham %d; ecExt1+/- injured %d' % tuple(n), sc, 'interaction, type %s' % ('II' if ty == 2 else 'III'), '%.6g' % p, r2(p), printed, 'yes' if r2(p) == printed else 'no'])
            res_b.append(dict(measure=name, scale=sc, ss_type=ty, n=n, interaction_p=p, genotype_p=a['A']['p'], injury_p=a['B']['p']))
E = [  # measure, printed Holm-Sidak value, plan scale, per-panel value printed in Supp. Fig. 8, vehicle array, treated array
 ('Total HS', '0.0012', 'log10', lambda: (col('HS Total Treatment', 'WT D3 Vehicle'), col('HS Total Treatment', 'WT D3 Treatment'))),
 ('bEC-HS', '0.031', 'log10', lambda: (col('bEC-HS Treatment', 'WT D3 Vehicle'), col('bEC-HS Treatment', 'WT D3 Treatment'))),
 ('Vascular AQP4', '0.065', 'log10', lambda: (col('AQP4 Vessel Expression Treatment', 'WT D3 Vehicle'), col('AQP4 Vessel Expression Treatment', 'WT D3 Treatment'))),
 ('Pericyte coverage', '0.086', 'logit', lambda: (col('Pericytes Coverage Treatment', 'WT D3 Vehicle'), col('Pericytes Coverage Treatment', 'WT D3 Treatment'))),
 ('SMI32 (cortex)', '0.0007', 'log10', lambda: (col('SMI32 Intensity Cortex Treatment', 'WT D3 Vehicle'), col('SMI32 Intensity Cortex Treatment', 'WT D3 Treatment'))),
 ('MAP2 (cortex)', '0.75', 'log10', lambda: (col('MAP2 Intensity Cortex Treatment', 'WT D3 Vehicle'), col('MAP2 Intensity Cortex Treatment', 'WT D3 Treatment'))),
 ('Hanging wire', '0.0058', 'log10', lambda: (S.column_groups(tab('WT Treatment HW'))[list(S.column_groups(tab('WT Treatment HW')))[0]], S.column_groups(tab('WT Treatment HW'))[list(S.column_groups(tab('WT Treatment HW')))[1]])),
]
res_e = {}
for variant in ('plan', 'log10 for all', 'none'):
    ps = []; meta = []
    for name, printed, plan, get in E:
        a, b = get(); sc = plan if variant == 'plan' else ('log10' if variant == 'log10 for all' else 'none')
        w = S.welch(S.tf(a, sc), S.tf(b, sc)); ps.append(w['p']); meta.append((name, printed, sc, len(a), len(b)))
    adj = S.holm_sidak(ps)
    for (name, printed, sc, na, nb), p, q in zip(meta, ps, adj):
        rows.append(['Fig. 7e', name, 'vehicle %d; GX %d' % (na, nb), sc + ' (variant: %s)' % variant, 'Welch t, unadjusted', '%.6g' % p, r2(p), '', ''])
        rows.append(['Fig. 7e', name, 'vehicle %d; GX %d' % (na, nb), sc + ' (variant: %s)' % variant, 'Holm-Sidak over 7 measures', '%.6g' % q, r2(q), printed, 'yes' if r2(q) == printed else 'no'])
    res_e[variant] = [dict(measure=m[0], scale=m[2], n=[m[3], m[4]], p=p, padj=q, printed=m[1]) for m, p, q in zip(meta, ps, adj)]
with open(os.path.join(outdir, 'fig7_summary_recomputed.csv'), 'w', newline='', encoding='utf-8') as f: csv.writer(f).writerows(rows)
json.dump(dict(fig7b=res_b, fig7e=res_e), open(os.path.join(outdir, 'fig7_summary_stats.json'), 'w'), indent=1)
for r in rows[1:]:
    if r[7]: print(' | '.join(str(x) for x in r))
