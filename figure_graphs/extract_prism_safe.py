import json, os, csv, re, sys

ROOT = sys.argv[1] if len(sys.argv)>1 else "prism"

def load(p):
    with open(p, encoding="utf-8", errors="replace") as f: return json.load(f)

sets={}
for fn in os.listdir(f"{ROOT}/data/sets"):
    j=load(f"{ROOT}/data/sets/{fn}")
    t=j.get("title")
    if isinstance(t,dict): t=t.get("string","")
    sets[j["uid"]]=t or ""

tables={}
for uid in os.listdir(f"{ROOT}/data/sheets"):
    p=f"{ROOT}/data/sheets/{uid}/sheet.json"
    if not os.path.exists(p): continue
    j=load(p)
    tbl=j.get("table",{})
    tuid=tbl.get("uid")
    if not tuid: continue
    csvp=f"{ROOT}/data/tables/{tuid}/data.csv"
    if not os.path.exists(csvp): continue
    cols=[sets.get(d,"") for d in tbl.get("dataSets",[])]
    rows=[]
    with open(csvp) as f:
        for line in f:
            line=line.rstrip("\n")
            if line=="": continue
            rows.append(line.split(","))
    fmt=tbl.get("dataFormat","")
    tables[j.get("title","")] = {
        "sheet_uid": uid, "table_uid": tuid, "format": fmt,
        "columns": cols, "rows": rows,
        "subcols": tbl.get("valuesStorageData",{}).get("last rows"),
    }
json.dump(tables, open("prism_tables.json","w"), indent=1)
print("tables:", len(tables))
