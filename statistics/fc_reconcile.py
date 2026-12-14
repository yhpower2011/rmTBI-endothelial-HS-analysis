#!/usr/bin/env python3
"""Fear conditioning: reconcile the per-animal session totals in the Prism tables with the raw workbook.
For each Prism value (group, stage, subcolumn position) the script looks for workbook animals whose freezing
time AND freezing episodes in that stage equal the Prism pair. It then reports, per group, which animal sits in
each subcolumn position in each stage, so that one can see whether a position is the same animal across stages.
Usage: fc_reconcile.py <Manuscript Data 093026.prism> <Raw Total Value.xlsx> <out.tsv> <out.md>"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import statlib as S
import xlsx_dump as X

prism, xlsx, out_tsv, out_md = sys.argv[1:5]
T = S.read_prism(prism)
sheets, rows = X.load(xlsx)
tgt = [t for n, t in sheets if n == 'Fear Conditioning'][0]
animals = []          # dict(row, id, genotype, group, ep[3], tm[3])
cur_geno = cur_grp = ''
for r, c in rows(tgt):
    if r < 4 or r > 58 or 1 not in c: continue
    try:
        ep = [float(c[4]), float(c[7]), float(c[10])]; tm = [float(c[5]), float(c[8]), float(c[11])]
    except (KeyError, ValueError):
        continue
    if r >= 40:
        cur_geno = c.get(2, cur_geno); cur_grp = c.get(3, cur_grp)
        animals.append(dict(row=r, id=c[1], genotype=cur_geno, group=cur_grp + ' (label carried down)' if 3 not in c else c[3], ep=ep, tm=tm))
    else:
        animals.append(dict(row=r, id=c[1], genotype='', group='(rows 4-37: no label)', ep=ep, tm=tm))
print('workbook animals with complete totals:', len(animals))

PAIRS = [('WT Male Freezing Time', 'WT Male Freezing Episode'),
         ('WT & EXT1 sham FC Time', 'WT & EXT1 sham FC Episode'),
         ('EXT1 sham & EXT1 D21 FC Time', 'EXT1 sham & EXT1 D21 FC Episode')]
lines = ['prism_time_table\tgroup\tstage\tposition\tprism_time_s\tprism_episodes_same_position\tworkbook_match_time_and_episodes\tworkbook_match_time_only\tnote']
md = ['# Fear conditioning: Prism session totals vs raw workbook', '',
      'Source 1: `Manuscript Data 093026.prism` (tables named below). Source 2: `Supplementary Data/Raw Data/Raw Value/Raw Total Value.xlsx`, sheet `Fear Conditioning`, rows 4 to 58 (%d animals with totals).' % len(animals),
      'A match means that the freezing time (and, where stated, the number of episodes) of one workbook animal in that stage equals the Prism value. Position = subcolumn in the Prism table.', '']
summary = []
for tt, te in PAIRS:
    st_t, Gt = S.grouped_cells(T[tt]); st_e, Ge = S.grouped_cells(T[te])
    for g in Gt:
        md += ['## %s, group "%s"' % (tt, g), '', '| Position | ' + ' | '.join(st_t) + ' | Same animal in all three stages? |', '|---|' + '---|' * (len(st_t) + 1)]
        npos = max(len(Gt[g][s]) for s in st_t)
        ids_by_stage = {s: [] for s in st_t}
        for pos in range(npos):
            cells = []; ids = []
            for si, s in enumerate(st_t):
                tv = Gt[g][s][pos] if pos < len(Gt[g][s]) else None
                ev = Ge[g][st_e[si]][pos] if g in Ge and pos < len(Ge[g][st_e[si]]) else None
                if tv is None and ev is None:
                    cells.append(''); ids.append(None); continue
                both = [a for a in animals if tv is not None and abs(a['tm'][si] - tv) < 0.051 and ev is not None and abs(a['ep'][si] - ev) < 0.01]
                tonly = [a for a in animals if tv is not None and abs(a['tm'][si] - tv) < 0.051]
                note = ''
                if both: who = '/'.join(a['id'] for a in both)
                elif tonly: who = '/'.join(a['id'] for a in tonly) + ' (time only; episodes differ)'; note = 'episodes at this position belong to another animal or differ'
                else: who = 'NOT IN WORKBOOK'; note = 'no workbook animal has this time in this stage'
                ids.append(tuple(a['id'] for a in (both or tonly)) or None)
                ids_by_stage[s].append(tuple(a['id'] for a in (both or tonly)) or ('?',))
                cells.append('%s s, %s ep: %s' % ('' if tv is None else ('%g' % tv), '' if ev is None else ('%g' % ev), who))
                lines.append('\t'.join([tt, g, s, str(pos + 1), '' if tv is None else '%g' % tv, '' if ev is None else '%g' % ev,
                                        '/'.join(a['id'] for a in both), '/'.join(a['id'] for a in tonly), note]))
            if all(c == '' for c in cells): continue
            real = [i for i in ids if i]
            same = 'yes' if len(real) == len(st_t) and set(real[0]) & set(real[1]) & set(real[2]) else ('no' if len(real) == len(st_t) else 'incomplete')
            md.append('| %d | %s | %s |' % (pos + 1, ' | '.join(cells), same))
        sets = {s: set(i for tup in ids_by_stage[s] for i in tup) for s in st_t}
        common = set.intersection(*sets.values())
        md += ['', 'Animals matched per stage: ' + '; '.join('%s: %d values' % (s.strip(), len(ids_by_stage[s])) for s in st_t) + '.',
               'Animals found in every stage: %d. Animals found in some stages only: %s.' % (len(common - {'?'}), ', '.join(sorted(set.union(*sets.values()) - common)) or 'none'), '']
        summary.append((tt, g, {s: len(ids_by_stage[s]) for s in st_t}, sorted(set.union(*sets.values()) - common)))
open(out_tsv, 'w', encoding='utf-8').write('\n'.join(lines) + '\n')
open(out_md, 'w', encoding='utf-8').write('\n'.join(md) + '\n')
for s in summary: print(s)
