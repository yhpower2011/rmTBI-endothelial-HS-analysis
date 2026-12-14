#!/usr/bin/env python3
"""Graphs for the new panels in the style of the current figures. The drawing functions are imported read-only
from the 10/4/2026 figure pipeline (plot_nc.py), so point size, fonts, rules, and P-value format are identical
to the existing panels. Values come from stats/new_panels_values.csv and P values from stats/new_panels_stats.json
(plan analysis). Output: vector PDF with live Arial text, one file per graph, plus PNG previews.
Run with the Python that has matplotlib (3.15). Usage: plot_new_panels.py <dir with plot_nc.py> <stats_dir> <out_dir>"""
import sys, os, csv, json, importlib.util
pdir, sdir, outdir = sys.argv[1:4]
spec = importlib.util.spec_from_file_location('plot_nc_100426', os.path.join(pdir, 'plot_nc.py'))
PN = importlib.util.module_from_spec(spec); spec.loader.exec_module(PN)
import matplotlib.pyplot as plt
S = json.load(open(os.path.join(sdir, 'new_panels_stats.json')))
V = {}
for r in csv.DictReader(open(os.path.join(sdir, 'new_panels_values.csv'), encoding='utf-8')):
    V.setdefault(r['table'], {}).setdefault(r['group'], {}).setdefault(r['stage'], []).append(float(r['value']))
os.makedirs(outdir, exist_ok=True)
made = []
def save(fn, path):
    fn(path)
    made.append(os.path.basename(path))

# --- SDC3 time course: five groups, Dunnett vs sham
for table, ylab, name in (('SDC3 Total Intensity', 'SDC3 relative intensity', 'Fig2_SDC3_total_timecourse'), ('bEC-SDC3', 'bEC-SDC3 relative intensity', 'Fig2_bEC_SDC3_timecourse')):
    g = list(V[table]); disp = ['Sham' if x.upper() == 'SHAM' else x for x in g]
    res = dict(groups=g, display=disp, control=g[0], raw_values={x: V[table][x][''] for x in g},
               corrected=dict(dunnett=[dict(group=d['group'], padj=d['padj']) for d in S[table]['plan']['dunnett']]), meta=dict(ylab=ylab))
    save(lambda p, res=res: PN.panel_multi(res, p), os.path.join(outdir, name + '.pdf'))

# --- treatment, two groups
for table, ylab, name in (('FITC Cortex Treatment', 'FITC relative intensity', 'SuppFig8_FITC_cortex_treatment'), ('FITC Hip Treatment', 'FITC relative intensity', 'SuppFig8_FITC_hippocampus_treatment'),
                          ('ZO1 Treatment', 'ZO-1 relative intensity', 'SuppFig8_ZO1_treatment'), ('CLDN5 Treatment', 'CLDN5 relative intensity', 'SuppFig8_CLDN5_treatment')):
    g = list(V[table])
    res = dict(groups=g, display=['Vehicle', 'GX'], raw_values={x: V[table][x][''] for x in g}, corrected=dict(p=S[table]['plan']['welch']['p']), meta=dict(ylab=ylab))
    save(lambda p, res=res: PN.panel_two(res, p), os.path.join(outdir, name + '.pdf'))

# --- treatment fear conditioning, session totals (draft; final form depends on the per-animal 60-s data)
REN = {'Day 1 Training': 'Day 1 Training', 'Day 2a Context': 'Day 2 Context', 'Day 2b Cue': 'Day 2 Cue'}
for table, ylab, name in (('Treatment FC Freezing Times', 'Freezing time (s)', 'SuppFig8_FC_time_treatment'), ('Treatment FC Freezing Episodes', 'Freezing episodes', 'SuppFig8_FC_episodes_treatment')):
    g0 = list(V[table]); g = ['WT D21 Vehicle', 'WT D21 Treatment']          # second name: spelling corrected for display
    for variant, stages0 in (('three_tests', list(REN)), ('context_cue', [s for s in REN if 'Training' not in s])):
        res = dict(stages=[REN[s] for s in stages0], groups=g, display=['Vehicle', 'GX'],
                   raw_values={gn: {REN[s]: V[table][go][s] for s in stages0} for gn, go in zip(g, g0)},
                   per_stage={REN[s]: {k: v for k, v in S[table]['plan']['per_stage'][s].items() if k in ('p', 'padj_holm_sidak')} for s in stages0}, meta=dict(ylab=ylab))
        save(lambda p, res=res: PN.panel_fc(res, p), os.path.join(outdir, '%s_%s.pdf' % (name, variant)))
print('graphs written:', len(made))
for m in made: print('  ', m)
