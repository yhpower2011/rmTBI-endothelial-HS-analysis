"""Load the per-animal 60-s fear-conditioning bins (new files of 12/12/2026) and compare bin sums with the
session totals that the current figures use. Read-only. Python 3.9 + numpy.

Units as stored:
  FC Data.prism (genotype cohort): "time" = freezing seconds / 60 x 100 (percent of the 60-s bin);
      "episode" = episodes x 2.5. Converted back here to seconds and counts.
  Treatment Behavior Test.prism: seconds and counts per bin.
Usage: fc_bins_load.py <project root>   (prints the reconciliation; returns nothing else)
"""
import os, sys
import numpy as np
import statlib

GENO_GROUPS = ['WT Sham', 'WT D21', 'ecExt1 Sham', 'ecExt1 D21']
SESS = ['Training', 'Context', 'Cue']

def _grouped(t, ngroups, rep):
    """rows: X, then ngroups x rep values. Returns {group index: array animals x bins} (bins = rows with X)."""
    rows = [r for r in t['rows'] if r and r[0].strip() != '']
    X = [float(r[0]) for r in rows]
    out = {}
    for g in range(ngroups):
        cols = []
        for j in range(rep):
            c = [r[1 + g * rep + j].strip() if 1 + g * rep + j < len(r) else '' for r in rows]
            if all(v == '' for v in c):
                continue
            if any(v == '' for v in c):
                raise ValueError('partial animal column in %s group %d pos %d' % (t, g, j))
            cols.append([float(v) for v in c])
        out[g] = np.array(cols, float)
    return X, out

def load(root):
    nu = os.path.join(root, 'rmTBI_Nature_Communications_Final_Submission', 'new update', 'EXTRA-selected')
    G = statlib.read_prism(os.path.join(nu, 'FC Data.prism'))
    T = statlib.read_prism(os.path.join(nu, 'Treatment Behavior Test.prism'))
    data = {'geno': {}, 'treat': {}}
    for s, tt, te in [('Training', 'Training time', 'Training episode'),
                      ('Context', 'Day 2a Context time', 'Day 2a Context episode'),
                      ('Cue', 'Day 2b Cue time', 'Day 2b Cue episode')]:
        X, tm = _grouped(G[tt], 4, 16)
        X2, ep = _grouped(G[te], 4, 16)
        assert X == X2
        for g, name in enumerate(GENO_GROUPS):
            data['geno'][(name, s)] = dict(X=X, sec=tm[g] * 0.6, ep=ep[g] / 2.5)
    for s, tt, te in [('Training', 'Day 1 Training Times 60sec', 'Day 1 Training Episodes 60sec'),
                      ('Context', 'Day 2a Context Times 60sec', 'Day 2a Context Episodes 60sec'),
                      ('Cue', 'Day 2b Cue Times 60sec', 'Day 2b Cue Episodes 60sec')]:
        X, tm = _grouped(T[tt], 2, 9)
        X2, ep = _grouped(T[te], 2, 9)
        assert X == X2
        for g, name in enumerate(['Vehicle', 'GW280264X']):
            data['treat'][(name, s)] = dict(X=X, sec=tm[g], ep=ep[g])
    return data

if __name__ == '__main__':
    root = sys.argv[1]
    d = load(root)
    for coh in d:
        for (g, s), v in d[coh].items():
            print(coh, g, s, 'n=%d' % len(v['sec']), 'bins=%s' % [int(x) for x in v['X']],
                  'last-bin all zero=%s' % bool(np.all(v['sec'][:, -1] == 0)))
