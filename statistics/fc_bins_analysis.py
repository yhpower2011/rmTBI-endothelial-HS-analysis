#!/usr/bin/env python3
"""Fear conditioning in 60-s bins: mixed-design ANOVA per session and comparison, and acquisition/retention curves.
The analysis plan was fixed before the tests were run.
Usage: fc_bins_analysis.py <project root> <plot_nc.py dir> <results dir> <graph dir>
Writes: fc_bins_stats.json, fc_bins_values.csv (results dir); one PDF + PNG per session and comparison (graph dir)."""
import sys, os, json, csv, importlib.util
import numpy as np
import statlib, fc_bins_load as F

root, pdir, rdir, gdir = sys.argv[1:5]
os.makedirs(rdir, exist_ok=True); os.makedirs(gdir, exist_ok=True)
D = F.load(root)
NB = {'Training': 6, 'Context': 5, 'Cue': 6}

def get(coh, g, s):
    v = D[coh][(g, s)]; k = NB[s]
    return v['sec'][:, :k] / 60.0 * 100.0, v['ep'][:, :k]

COMP = [('Fig1d', 'geno', 'WT Sham', 'WT D21'),
        ('Fig6ij', 'geno', 'WT Sham', 'ecExt1 Sham'),
        ('SuppFig7k', 'geno', 'ecExt1 Sham', 'ecExt1 D21'),
        ('Treatment_D21', 'treat', 'Vehicle', 'GW280264X')]

out = {'plan': 'stats/FC_BINS_ANALYSIS_PLAN.md', 'units': 'time: percent of 60-s bin, untransformed; episodes: count per bin, sqrt for the test', 'results': {}}
rows = []
for tag, coh, a, b in COMP:
    for s in ['Training', 'Context', 'Cue']:
        ta, ea = get(coh, a, s); tb, eb = get(coh, b, s)
        rt = statlib.mixed_design([ta, tb]); re_ = statlib.mixed_design([np.sqrt(ea), np.sqrt(eb)])
        out['results']['%s|%s' % (tag, s)] = dict(groups=[a, b], n=[len(ta), len(tb)], bins=NB[s],
            time_pct=rt, episodes_sqrt=re_,
            mean_time_pct={a: ta.mean(0).round(3).tolist(), b: tb.mean(0).round(3).tolist()},
            sem_time_pct={a: (ta.std(0, ddof=1) / np.sqrt(len(ta))).round(3).tolist(), b: (tb.std(0, ddof=1) / np.sqrt(len(tb))).round(3).tolist()})
for coh in D:
    for (g, s), v in D[coh].items():
        k = NB[s]
        for i in range(len(v['sec'])):
            for j in range(k):
                rows.append([coh, g, s, i + 1, int(v['X'][j]), round(v['sec'][i, j], 4), round(v['sec'][i, j] / 0.6, 4), v['ep'][i, j]])
json.dump(out, open(os.path.join(rdir, 'fc_bins_stats.json'), 'w'), indent=1)
with open(os.path.join(rdir, 'fc_bins_values.csv'), 'w', newline='', encoding='utf-8') as f:
    w = csv.writer(f); w.writerow(['cohort', 'group', 'session', 'position_in_session', 'bin_end_s', 'freezing_s', 'freezing_pct_of_bin', 'episodes']); w.writerows(rows)

# ---- graphs
spec = importlib.util.spec_from_file_location('plot_nc', os.path.join(pdir, 'plot_nc.py'))
PN = importlib.util.module_from_spec(spec); spec.loader.exec_module(PN)
import matplotlib.pyplot as plt
COL = {'WT Sham': PN.GRAY, 'WT D21': PN.TEAL, 'ecExt1 Sham': PN.VIOLET, 'ecExt1 D21': PN.TEAL, 'Vehicle': PN.GRAY, 'GW280264X': PN.AMBER}
EDGE = PN.EDGE
LAB = {'WT Sham': 'WT sham', 'WT D21': 'WT D21', 'ecExt1 Sham': 'ecExt1$^{+/-}$ sham', 'ecExt1 D21': 'ecExt1$^{+/-}$ D21', 'Vehicle': 'Vehicle', 'GW280264X': 'GX'}
TITLE = {'Training': 'Training', 'Context': 'Context', 'Cue': 'Cue'}
MM = 1 / 25.4
def pstr(p): return PN.fmt_p(p).replace('$P$', 'P')

def curve(tag, coh, a, b, s, path):
    W, H, L, B, w, h = 72, 34, 12.2, 7.0, 30.0, 20.0
    fig = plt.figure(figsize=(W * MM, H * MM)); ax = fig.add_axes([L / W, B / H, w / W, h / H])
    k = NB[s]; x = np.arange(1, k + 1)
    for g, mk, filled in ((a, 'o', False), (b, 'o', True)):
        t, _ = get(coh, g, s); m = t.mean(0); se = t.std(0, ddof=1) / np.sqrt(len(t))
        c = COL[g]
        ax.errorbar(x, m, yerr=se, color=c, ecolor=EDGE.get(c, c), lw=1.0, elinewidth=0.6, capsize=1.2, capthick=0.6,
                    marker=mk, ms=2.6, mfc=(c if filled else 'white'), mec=EDGE.get(c, c), mew=0.6, zorder=3,
                    label='%s (n = %d)' % (LAB[g], len(t)))
    ax.set_xlim(0.5, k + 0.5); ax.set_xticks(x); ax.set_xlabel('Time (min)', labelpad=1.5)
    ax.set_ylabel('Freezing time\n(% of 1-min bin)', labelpad=1.5)
    top = max(ax.get_ylim()[1], 10); ax.set_ylim(0, top * 1.05)
    for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
    r = out['results']['%s|%s' % (tag, s)]['time_pct']
    ax.set_title(TITLE[s], fontsize=PN.FS_LAB, pad=2)
    txt = 'Group %s\nGroup × time %s' % (pstr(r['group']['p']), pstr(r['interaction']['p_gg']))
    ax.text(1.02, 1.0, txt, transform=ax.transAxes, fontsize=PN.FS_P - 0.6, va='top', ha='left')
    ax.legend(loc='upper left', bbox_to_anchor=(1.0, 0.55), frameon=False, fontsize=PN.FS_P - 0.6, handlelength=1.2, borderaxespad=0)
    fig.savefig(path, transparent=True); fig.savefig(path[:-4] + '.png', dpi=300, transparent=False, facecolor='white'); plt.close(fig)

made = []
for tag, coh, a, b in COMP:
    for s in ['Training', 'Context', 'Cue']:
        p = os.path.join(gdir, 'FC_curve_%s_%s.pdf' % (tag, s)); curve(tag, coh, a, b, s, p); made.append(os.path.basename(p))
print('graphs:', len(made))
for k, r in out['results'].items():
    t = r['time_pct']; e = r['episodes_sqrt']
    print('%-24s n=%s  TIME group P=%.4g  time(bin) P_gg=%.4g  inter P_gg=%.4g eps=%.2f | EP group P=%.4g inter P_gg=%.4g'
          % (k, r['n'], t['group']['p'], t['stage']['p_gg'], t['interaction']['p_gg'], t['gg_epsilon'], e['group']['p'], e['interaction']['p_gg']))
