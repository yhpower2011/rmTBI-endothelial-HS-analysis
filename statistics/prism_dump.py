#!/usr/bin/env python3
"""Read-only dump of a GraphPad Prism .prism archive (zip + JSON + CSV), standard library only.
Writes: every data table (titles + raw values as stored), every analysis (class, parameters,
results JSON) and every result table. Nothing is recomputed here; values are copied as stored.
Usage: prism_dump.py <in.prism> <out.txt>
"""
import sys, zipfile, json

def main(src, dst):
    z = zipfile.ZipFile(src)
    names = set(z.namelist())
    J = lambda n: json.loads(z.read(n))
    doc = J("document.json")
    def set_title(uid):
        n = f"data/sets/{uid}.json"
        return J(n).get("title", "") if n in names else "?"
    def dump_table(f, sj):
        t = sj.get("table") or {}
        f.write(f"  format={t.get('format')} dataFormat={t.get('dataFormat')} replicates={t.get('replicatesCount')}\n")
        cols = [set_title(u) for u in t.get("dataSets", [])]
        f.write(f"  column titles: {cols}\n")
        if t.get("xDataSet"): f.write(f"  X title: {set_title(t['xDataSet'])}\n")
        n = f"data/tables/{t.get('uid')}/data.csv"
        if n in names:
            c = J(f"data/tables/{t.get('uid')}/content.json")
            f.write(f"  stored rows={c.get('numberOfRows')} cols={c.get('numberOfColumns')}\n")
            for line in z.read(n).decode("utf8", "replace").splitlines():
                f.write("    " + line + "\n")
        else:
            f.write("  (no data.csv)\n")
    with open(dst, "w", encoding="utf8") as f:
        f.write(f"FILE: {src}\ncreated {doc.get('creationDate')} by {doc.get('createdBy')}\nmodified {doc.get('modificationDate')} by {doc.get('modifiedBy')}\n")
        f.write(f"listed sheets: data={len(doc['sheets'].get('data', []))} analyses={len(doc['sheets'].get('analyses', []))} graphs={len(doc['sheets'].get('graphs', []))} layouts={len(doc['sheets'].get('layouts', []))}\n\n")
        listed = doc["sheets"].get("data", [])
        f.write("################ DATA TABLES (as listed in the navigator) ################\n")
        for sid in listed:
            sj = J(f"data/sheets/{sid}/sheet.json")
            f.write(f"\n=== DATA: {sj.get('title')}  [{sid[:8]}]\n")
            dump_table(f, sj)
        f.write("\n################ ANALYSES ################\n")
        for aid in doc["sheets"].get("analyses", []):
            sj = J(f"analyses/{aid}/sheet.json")
            f.write(f"\n=== ANALYSIS: {sj.get('title')}  [{aid[:8]}] class={sj.get('analysisClass')} calculated={sj.get('isCalculated')}\n")
            f.write(f"  input sheets: {[s.get('title') for s in sj.get('inputSheets', [])]}\n")
            f.write(f"  input data sets: {[s.get('title') for s in sj.get('inputDataSets', [])]}\n")
            for part in ("parameters.json", "results.json"):
                n = f"analyses/{aid}/{part}"
                if n in names:
                    f.write(f"  --- {part}\n")
                    f.write(json.dumps(J(n).get("content", J(n)), indent=1, ensure_ascii=False) + "\n")
        f.write("\n################ RESULT / OTHER TABLES (stored, not in navigator list) ################\n")
        allsheets = sorted(n.split("/")[2] for n in names if n.startswith("data/sheets/") and n.endswith("/sheet.json"))
        for sid in allsheets:
            if sid in listed: continue
            sj = J(f"data/sheets/{sid}/sheet.json")
            f.write(f"\n=== TABLE: {sj.get('title')}  [{sid[:8]}]\n")
            dump_table(f, sj)
        f.write("\n################ GRAPHS / LAYOUTS ################\n")
        for kind in ("graphs", "layouts"):
            for gid in doc["sheets"].get(kind, []):
                n = f"{kind}/{gid}/sheet.json"
                title = J(n).get("title") if n in names else doc.get("sheetAttributesMap", {}).get(gid, {}).get("title")
                f.write(f"  {kind[:-1]}: {title} [{gid[:8]}]\n")
    print("dumped ->", dst)

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
