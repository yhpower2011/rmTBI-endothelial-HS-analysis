#!/usr/bin/env python3
"""Source Data workbook: one sheet per figure, one block per panel, individual values exactly as stored in the Prism files.
Panel-to-table assignments follow FIGURE_PANEL_MAPPING.csv and the legends of the baseline manuscript.
No value is typed by hand; every number is read from a Prism archive at run time.
The workbook is written directly as Office Open XML (no spreadsheet library is needed).
Usage: build_source_data.py <panels_dir> <Manuscript Data 093026.prism> <1st Publication Paper Data 093026.prism>
                            <1st Paper Manuscript Part 2.prism> <out.xlsx> <out_long.csv>"""
import sys, os, csv, zipfile, datetime, importlib.util
from xml.sax.saxutils import escape
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import statlib as S

pdir, f_master, f_v0930, f_part2, out_xlsx, out_csv = sys.argv[1:7]
spec = importlib.util.spec_from_file_location('panels_100426', os.path.join(pdir, 'panels.py'))
P = importlib.util.module_from_spec(spec); spec.loader.exec_module(P)
SRC = {'master': S.read_prism(f_master), 'v0930': S.read_prism(f_v0930), 'part2': S.read_prism(f_part2)}
FILE = {'master': os.path.basename(f_master), 'v0930': os.path.basename(f_v0930), 'part2': os.path.basename(f_part2)}
PID = {p['id']: p for p in P.PANELS}; EID = {e['id']: e for e in P.EPISTASIS}

def tab(src, name):
    k = [t for t in SRC[src] if t.strip() == name.strip()]
    if len(k) != 1: raise KeyError('%s: %s' % (src, name))
    return SRC[src][k[0]], k[0]
def cols(src, name, groups=None):
    t, real = tab(src, name); c = S.column_groups(t)
    names = [g for g in (groups or list(c)) if g in c]
    if groups and len(names) != len(groups): raise KeyError('groups %s not all in %s' % (groups, list(c)))
    return [(g.strip(), [float(v) for v in c[g]]) for g in names], '%s: %s' % (FILE[src], real.strip())
def one(src, name, group):
    t, real = tab(src, name); c = S.column_groups(t); k = [g for g in c if g.strip().lower() == group.strip().lower()]
    if len(k) != 1: raise KeyError('%s / %s in %s' % (name, group, list(c)))
    return [float(v) for v in c[k[0]]]
def grouped(src, name):
    t, real = tab(src, name); st, G = S.grouped_cells(t)
    return [('%s | %s' % (g.strip(), s.strip()), [float(v) for v in S.present(G[g][s])]) for g in G for s in st], '%s: %s' % (FILE[src], real.strip())
def by_id(pid):
    p = PID[pid]
    return grouped(p['src'], p['table']) if p['design'] == 'fc' else cols(p['src'], p['table'], p.get('groups'))
def epi(eid):
    e = EID[eid]; (w, sw) = cols('master', e['wt']); (k, sk) = cols('master', e['ko'])
    return [('WT sham', w[0][1]), ('WT D3', w[1][1]), ('ecExt1+/- sham', k[0][1]), ('ecExt1+/- D3', k[1][1])], '%s + %s' % (sw, sk.split(': ', 1)[1]), [w[0][0], w[1][0], k[0][0], k[1][0]]

BLOCKS = []   # sheet, panel, measure, columns [(header, values)], source, note
def add(sheet, panel, measure, data, note=''):
    c, src = data[0], data[1]
    BLOCKS.append(dict(sheet=sheet, panel=panel, measure=measure, cols=c, source=src, note=note))
def add_epi(sheet, panel, measure, eid, note=''):
    c, src, orig = epi(eid)
    BLOCKS.append(dict(sheet=sheet, panel=panel, measure=measure, cols=c, source=src, note=(note + ' ' if note else '') + 'Column names in the source tables: ' + '; '.join(orig)))

# ---- Fig. 1
add('Fig 1', 'b', 'Hanging wire, impulse (s x g)', by_id('F1_B'))
add('Fig 1', 'c', 'Rotarod, latency to fall (s)', by_id('F1_C'))
add('Fig 1', 'd', 'Fear conditioning, freezing episodes (session totals)', by_id('F1_D2'), 'Session totals. Per-animal 60-s values are not in the project.')
add('Fig 1', 'd', 'Fear conditioning, freezing time (s; session totals)', by_id('F1_D1'), 'Session totals. Per-animal 60-s values are not in the project.')
add('Fig 1', 'f', 'Total HS, relative intensity', by_id('F1_F'))
add('Fig 1', 'g', 'bEC-HS, relative intensity', by_id('F1_G'))
# ---- Fig. 2
add('Fig 2', 'd (current artwork)', 'SDC3, relative intensity: sham vs D3', by_id('F2_F'), 'Data set of the current artwork. The updated presentation replaces it with the five-group data set below.')
add('Fig 2', 'd (revised, provisional letter)', 'SDC3 total, relative intensity: sham, D0, D1, D2, D3', cols('part2', 'SDC3 Total Intensity'), 'New data set. Not yet in the artwork.')
add('Fig 2', 'd (revised, provisional letter)', 'bEC-SDC3, relative intensity: sham, D0, D1, D2, D3', cols('part2', 'bEC-SDC3'), 'New data set. Not yet in the artwork.')
# ---- Fig. 3
for pan, pid, m in (('b', 'F3_B', 'Vessel branches (number)'), ('c', 'F3_C', 'Vascular density'), ('d', 'F3_D', 'Vascular area (%)'), ('e', 'F3_E', 'AQP4, relative intensity'),
                    ('f', 'F3_F', 'AQP4 on vessels, intensity'), ('h', 'F3_H', 'Pericyte coverage (%)'), ('j', 'F3_J1', 'FITC-dextran, relative intensity, cortex'),
                    ('j', 'F3_J2', 'FITC-dextran, relative intensity, hippocampus'), ('l', 'F3_L', 'ZO-1, relative intensity'), ('m', 'F3_M', 'CLDN5, relative intensity')):
    add('Fig 3', pan, m, by_id(pid))
# ---- Fig. 4
for pan, pid, m in (('b', 'F4_B1', 'SMI32, relative intensity, cortex'), ('b', 'F4_B2', 'SMI32, relative intensity, hippocampus'), ('c', 'F4_C1', 'MAP2, relative intensity, cortex'),
                    ('c', 'F4_C2', 'MAP2, relative intensity, hippocampus'), ('e', 'F4_E', 'Iba1+ cells (per DAPI)'), ('g', 'F4_G', 'GFAP+ cells (per DAPI)')):
    add('Fig 4', pan, m, by_id(pid))
# ---- Fig. 5
for pan, pid, m in (('c', 'F5_C', 'bEC-HS, intensity'), ('e', 'F5_F', 'Vascular density'), ('f', 'F5_G', 'Vascular area (%)'), ('g', 'F5_H', 'AQP4, relative intensity'),
                    ('h', 'F5_I', 'AQP4 on vessels, intensity'), ('j', 'F5_K', 'Pericyte coverage (%)'), ('l', 'F5_M1', 'FITC-dextran, relative intensity, cortex'), ('l', 'F5_M2', 'FITC-dextran, relative intensity, hippocampus')):
    add('Fig 5', pan, m, by_id(pid))
# ---- Fig. 6
for pan, pid, m in (('b', 'F6_E1', 'SMI32, relative intensity, cortex'), ('b', 'F6_E2', 'SMI32, relative intensity, hippocampus'), ('c', 'F6_F1', 'MAP2, relative intensity, cortex'),
                    ('c', 'F6_F2', 'MAP2, relative intensity, hippocampus'), ('f', 'F6_H', 'Iba1+ cells (per DAPI)'), ('g', 'F6_J', 'GFAP+ cells (per DAPI)'), ('h', 'F6_A', 'Hanging wire, impulse (s x g)')):
    add('Fig 6', pan, m, by_id(pid))
add('Fig 6', 'i', 'Fear conditioning, freezing time (s; session totals)', by_id('F6_B'), 'Session totals. Per-animal 60-s values are not in the project.')
add('Fig 6', 'j', 'Fear conditioning, freezing episodes (session totals)', by_id('F6_C'), 'Session totals. Per-animal 60-s values are not in the project.')
# ---- Fig. 7b (plotted as percent of the WT sham mean) and 7e (percent of the vehicle mean)
N7b = 'The panel plots these values as percent of the WT sham mean.'
add_epi('Fig 7', 'b', 'Vascular density', 'F7A_D2', N7b)
add_epi('Fig 7', 'b', 'FITC-dextran, cortex', 'F7A_G1', N7b)
add_epi('Fig 7', 'b', 'SMI32, cortex', 'F7A_I1', N7b)
for m, tw, te in (('Iba1+ cells (per DAPI)', 'WT DAPI+ IBA1 Counts', 'EXT1 DAPI+ IBA1 Counts'), ('GFAP+ cells (per DAPI)', 'WT DAPI+ GFAP Counts', 'EXT1 DAPI+ GFAP Counts'), ('Hanging wire, impulse (s x g), D3', 'WT HW', 'EXT1 HW')):
    BLOCKS.append(dict(sheet='Fig 7', panel='b', measure=m, cols=[('WT sham', one('master', tw, 'Sham')), ('WT D3', one('master', tw, 'D3')), ('ecExt1+/- sham', one('master', te, 'Sham')), ('ecExt1+/- D3', one('master', te, 'D3'))],
                       source='%s: %s (columns Sham, D3) + %s (columns Sham, D3)' % (FILE['master'], tw, te), note=N7b))
for m, tw, te in (('Fear conditioning, freezing time (s; session totals), sham vs D21', 'WT Male Freezing Time', 'EXT1 sham & EXT1 D21 FC Time'),):
    a, sa = grouped('master', tw); b, sb = grouped('master', te)
    BLOCKS.append(dict(sheet='Fig 7', panel='b', measure=m, cols=[('WT ' + h, v) for h, v in a] + b, source='%s + %s' % (sa, sb.split(': ', 1)[1]),
                       note=N7b + ' Which test and measure the panel uses for its fear-conditioning column is not documented (open item).'))
N7e = 'The panel plots these values as percent of the vehicle mean.'
for m, tname in (('Total HS, relative intensity', 'HS Total Treatment'), ('bEC-HS, relative intensity', 'bEC-HS Treatment'), ('AQP4 on vessels', 'AQP4 Vessel Expression Treatment'), ('Pericyte coverage (%)', 'Pericytes Coverage Treatment'),
                 ('SMI32, cortex', 'SMI32 Intensity Cortex Treatment'), ('MAP2, cortex', 'MAP2 Intensity Cortex Treatment')):
    BLOCKS.append(dict(sheet='Fig 7', panel='e', measure=m, cols=[('Vehicle', one('master', tname, 'WT D3 Vehicle')), ('GW280264X', one('master', tname, 'WT D3 Treatment'))], source='%s: %s' % (FILE['master'], tname), note=N7e))
add('Fig 7', 'e', 'Hanging wire, impulse (s x g)', by_id('F7B_C'), N7e)
# ---- Supplementary Fig. 2
add('Supp Fig 2', 'c', 'Vessel branches (number)', by_id('F5_E'))
add('Supp Fig 2', 'e', 'ZO-1, relative intensity', by_id('F5_O1'))
add('Supp Fig 2', 'e', 'CLDN5, relative intensity', by_id('F5_O2'))
# ---- Supplementary Fig. 7
for pan, eid, m in (('a', 'F7A_D1', 'Vessel branches (number)'), ('a', 'F7A_D2', 'Vascular density'), ('a', 'F7A_D3', 'Vascular area (%)'), ('b', 'F7A_F', 'Pericyte coverage (%)'),
                    ('c', 'F7A_E1', 'AQP4, relative intensity'), ('c', 'F7A_E2', 'AQP4 on vessels, intensity'), ('d', 'F7A_G1', 'FITC-dextran, cortex'), ('d', 'F7A_G2', 'FITC-dextran, hippocampus'),
                    ('e', 'F7A_H1', 'ZO-1, relative intensity'), ('e', 'F7A_H2', 'CLDN5, relative intensity'), ('g', 'F7A_I1', 'SMI32, cortex'), ('g', 'F7A_I2', 'SMI32, hippocampus'),
                    ('g', 'F7A_I3', 'MAP2, cortex'), ('g', 'F7A_I4', 'MAP2, hippocampus')):
    add_epi('Supp Fig 7', pan, m, eid)
for pan, pid, m in (('f', 'F7A_J', 'Iba1+ cells (per DAPI), ecExt1+/- time course'), ('h', 'F7A_K', 'GFAP+ cells (per DAPI), ecExt1+/- time course'), ('i', 'F7A_B', 'Hanging wire, impulse (s x g), ecExt1+/- time course'),
                    ('j', 'F7A_A', 'Rotarod, latency to fall (s), ecExt1+/- time course')):
    add('Supp Fig 7', pan, m, by_id(pid))
add('Supp Fig 7', 'k', 'Fear conditioning, freezing time (s; session totals), ecExt1+/- sham vs D21', by_id('F7A_C1'), 'Session totals. Per-animal 60-s values are not in the project.')
add('Supp Fig 7', 'k', 'Fear conditioning, freezing episodes (session totals), ecExt1+/- sham vs D21', by_id('F7A_C2'), 'Session totals. Per-animal 60-s values are not in the project.')
# ---- Supplementary Fig. 8
for pan, pid, m in (('a', 'F7B_E', 'Total HS, relative intensity'), ('b', 'F7B_F', 'bEC-HS, relative intensity'), ('c', 'F7B_H1', 'AQP4, relative intensity'), ('c', 'F7B_H2', 'AQP4 on vessels'),
                    ('d', 'F7B_J', 'Pericyte coverage (%)'), ('e', 'F7B_L1', 'SMI32, cortex'), ('e', 'F7B_L2', 'SMI32, hippocampus'), ('f', 'F7B_M1', 'MAP2, cortex'), ('f', 'F7B_M2', 'MAP2, hippocampus'),
                    ('g', 'F7B_C', 'Hanging wire, impulse (s x g)'), ('h', 'F7B_B', 'Rotarod, latency to fall (s)')):
    add('Supp Fig 8', pan, m, by_id(pid))
NEW = 'New data set from the updated presentation. Panel letter not assigned; placement awaits the author.'
for m, tname in (('FITC-dextran, relative intensity, cortex: vehicle vs GW280264X', 'FITC Cortex Treatment'), ('FITC-dextran, relative intensity, hippocampus: vehicle vs GW280264X', 'FITC Hip Treatment'),
                 ('ZO-1, relative intensity: vehicle vs GW280264X', 'ZO1 Treatment'), ('CLDN5, relative intensity: vehicle vs GW280264X', 'CLDN5 Treatment')):
    add('Supp Fig 8', 'new', m, cols('part2', tname), NEW)
add('Supp Fig 8', 'new', 'Fear conditioning, freezing time (s; session totals): vehicle vs GW280264X, D21', grouped('part2', 'Treatment FC Freezing Times'), NEW + ' Session totals only.')
add('Supp Fig 8', 'new', 'Fear conditioning, freezing episodes (session totals): vehicle vs GW280264X, D21', grouped('part2', 'Treatment FC Freezing Episodes'), NEW + ' Session totals only.')

# ---------------------------------------------------------------- write
today = datetime.date.today(); stamp = '%d/%d/%d' % (today.month, today.day, today.year)
README = [
 ['Source Data, draft of %s' % stamp],
 ['Repetitive mild traumatic brain injury manuscript (Zoungrana et al.)'],
 [''],
 ['Content', 'Individual values behind every graph that is drawn from the Prism files. One sheet per figure, one block per panel. Each value is one animal, as stored in the source table.'],
 ['Sources', '%s; %s (Fig. 1f, g); %s (new data sets).' % (FILE['master'], FILE['v0930'], FILE['part2'])],
 ['Summary rows', 'n, mean, and SEM under each block are computed from the listed values.'],
 ['Order of values', 'The row position within a column is the position in the source table. It does not identify an animal across columns or tables.'],
 ['Not in this file', 'Single-cell panels (Fig. 2a, b; Supplementary Figs. 3 to 5): Supplementary Data 1 to 3. Uncropped genotyping gels (Supplementary Fig. 9). Per-animal 60-s fear-conditioning values (not in the project).'],
 ['Status', 'Draft. Panel letters follow the current artwork and legends and will be updated after the figures are revised. Blocks marked new or provisional are not yet in the artwork.'],
 [''],
 ['Sheet', 'Blocks'],
]
order = []
for b in BLOCKS:
    if b['sheet'] not in order: order.append(b['sheet'])
for s in order: README.append([s, len([b for b in BLOCKS if b['sheet'] == s])])

def sheet_rows(name):
    rows = []
    for b in [x for x in BLOCKS if x['sheet'] == name]:
        fig = name.replace('Supp Fig', 'Supplementary Fig.').replace('Fig ', 'Fig. ') if not name.startswith('Supp') else name.replace('Supp Fig', 'Supplementary Fig.')
        rows.append([('T', '%s, panel %s: %s' % (fig, b['panel'], b['measure']))])
        rows.append([('S', 'Source'), ('S', b['source'])])
        if b['note']: rows.append([('S', 'Note'), ('S', b['note'])])
        rows.append([('H', 'Group')] + [('H', h) for h, _ in b['cols']])
        m = max(len(v) for _, v in b['cols'])
        for i in range(m): rows.append([('S', i + 1)] + [('N', v[i]) if i < len(v) else ('E', '') for _, v in b['cols']])
        rows.append([('H', 'n')] + [('N', len(v)) for _, v in b['cols']])
        rows.append([('H', 'Mean')] + [('N', float(np.mean(v))) if len(v) else ('E', '') for _, v in b['cols']])
        rows.append([('H', 'SEM')] + [('N', float(np.std(v, ddof=1) / np.sqrt(len(v)))) if len(v) > 1 else ('E', '') for _, v in b['cols']])
        rows.append([]); rows.append([])
    return rows
def colname(i):
    s = ''
    while True:
        s = chr(65 + i % 26) + s; i = i // 26 - 1
        if i < 0: return s
def sheet_xml(rows, widths):
    out = ['<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"><cols>']
    for i, w in enumerate(widths): out.append('<col min="%d" max="%d" width="%s" customWidth="1"/>' % (i + 1, i + 1, w))
    out.append('</cols><sheetData>')
    for r, row in enumerate(rows, 1):
        if not row: continue
        out.append('<row r="%d">' % r)
        for c, (kind, v) in enumerate(row):
            ref = '%s%d' % (colname(c), r)
            if kind == 'E': continue
            if kind == 'N' or (kind == 'S' and isinstance(v, (int, float))): out.append('<c r="%s"><v>%s</v></c>' % (ref, repr(float(v)) if isinstance(v, float) else v))
            else: out.append('<c r="%s" t="inlineStr"%s><is><t xml:space="preserve">%s</t></is></c>' % (ref, ' s="1"' if kind in 'TH' else '', escape(str(v))))
        out.append('</row>')
    out.append('</sheetData></worksheet>')
    return ''.join(out)

names = ['README'] + order
sheets = [sheet_xml([[('T' if i == 0 else 'H' if (len(r) > 1 and j == 0) else 'S', v) for j, v in enumerate(r)] if r != [''] else [] for i, r in enumerate(README)], [18, 120])]
for s in order: sheets.append(sheet_xml(sheet_rows(s), [10] + [22] * 12))
ct = ['<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types"><Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/><Default Extension="xml" ContentType="application/xml"/>',
      '<Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/><Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>',
      '<Override PartName="/docProps/core.xml" ContentType="application/vnd.openxmlformats-package.core-properties+xml"/><Override PartName="/docProps/app.xml" ContentType="application/vnd.openxmlformats-officedocument.extended-properties+xml"/>']
for i in range(len(names)): ct.append('<Override PartName="/xl/worksheets/sheet%d.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>' % (i + 1))
ct.append('</Types>')
wb = ['<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"><sheets>']
rel = ['<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">']
for i, n in enumerate(names, 1):
    wb.append('<sheet name="%s" sheetId="%d" r:id="rId%d"/>' % (escape(n), i, i)); rel.append('<Relationship Id="rId%d" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet%d.xml"/>' % (i, i))
wb.append('</sheets></workbook>')
rel.append('<Relationship Id="rId%d" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/></Relationships>' % (len(names) + 1))
styles = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n<styleSheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"><fonts count="2"><font><sz val="11"/><name val="Arial"/></font><font><b/><sz val="11"/><name val="Arial"/></font></fonts>'
          '<fills count="2"><fill><patternFill patternType="none"/></fill><fill><patternFill patternType="gray125"/></fill></fills><borders count="1"><border><left/><right/><top/><bottom/><diagonal/></border></borders>'
          '<cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs><cellXfs count="2"><xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/><xf numFmtId="0" fontId="1" fillId="0" borderId="0" xfId="0" applyFont="1"/></cellXfs>'
          '<cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles></styleSheet>')
iso = datetime.datetime.utcnow().strftime('%Y-%m-%dT%H:%M:%SZ')
core = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n<cp:coreProperties xmlns:cp="http://schemas.openxmlformats.org/package/2006/metadata/core-properties" xmlns:dc="http://purl.org/dc/elements/1.1/" xmlns:dcterms="http://purl.org/dc/terms/" xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance">'
        '<dc:title>Source Data</dc:title><dc:creator>Huquan Yin</dc:creator><cp:lastModifiedBy>Huquan Yin</cp:lastModifiedBy><dcterms:created xsi:type="dcterms:W3CDTF">%s</dcterms:created><dcterms:modified xsi:type="dcterms:W3CDTF">%s</dcterms:modified></cp:coreProperties>' % (iso, iso))
app = '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n<Properties xmlns="http://schemas.openxmlformats.org/officeDocument/2006/extended-properties"><Application>Microsoft Excel</Application></Properties>'
root = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships"><Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/>'
        '<Relationship Id="rId2" Type="http://schemas.openxmlformats.org/package/2006/relationships/metadata/core-properties" Target="docProps/core.xml"/><Relationship Id="rId3" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/extended-properties" Target="docProps/app.xml"/></Relationships>')
os.makedirs(os.path.dirname(out_xlsx), exist_ok=True)
with zipfile.ZipFile(out_xlsx, 'w', zipfile.ZIP_DEFLATED) as z:
    z.writestr('[Content_Types].xml', ''.join(ct)); z.writestr('_rels/.rels', root); z.writestr('xl/workbook.xml', ''.join(wb)); z.writestr('xl/_rels/workbook.xml.rels', ''.join(rel))
    z.writestr('xl/styles.xml', styles); z.writestr('docProps/core.xml', core); z.writestr('docProps/app.xml', app)
    for i, x in enumerate(sheets, 1): z.writestr('xl/worksheets/sheet%d.xml' % i, x)
with open(out_csv, 'w', newline='', encoding='utf-8') as f:
    w = csv.writer(f); w.writerow(['sheet', 'panel', 'measure', 'group', 'position', 'value', 'source'])
    for b in BLOCKS:
        for h, v in b['cols']:
            for i, x in enumerate(v, 1): w.writerow([b['sheet'], b['panel'], b['measure'], h, i, repr(x), b['source']])
print('sheets:', names)
print('blocks:', len(BLOCKS), '| values:', sum(len(v) for b in BLOCKS for _, v in b['cols']))
for s in order: print('  %-12s %2d blocks' % (s, len([b for b in BLOCKS if b['sheet'] == s])))
