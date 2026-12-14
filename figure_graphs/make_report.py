"""Build the statistics report, the per-panel table and the Source Data workbook."""
import json, math, os, csv
import numpy as np
from panels import PANELS, EPISTASIS

R = json.load(open("stats_results.json"))


def pf(p, nd=None):
    if p is None:
        return ""
    if p < 1e-4:
        return "< 0.0001"
    if p >= 0.1:
        return f"{p:.2f}"
    if p >= 0.01:
        return f"{p:.3f}"
    return f"{p:.4f}"


def ci(lo, hi, nd=3):
    return f"[{lo:.{nd}g}, {hi:.{nd}g}]"


TRANSFORM_NAME = {"log10": "log10", "sqrt": "square root", "logit": "logit", "none": "none"}

# --------------------------------------------------------------- per-panel table
rows = []
for pid, v in R.items():
    if "error" in v:
        continue
    m = v["meta"]
    base = dict(panel_id=pid, figure=m["fig"], panel=m["panel"], measure=m["title"],
                data_type=m["dtype"], prism_table=m["table"],
                transform=TRANSFORM_NAME.get(v.get("transform", "none"), v.get("transform")))
    if v["kind"] == "two":
        g = v["groups"]
        base.update(
            design="2 groups",
            n="; ".join(f"{k}: {v['desc'][k]['n']}" for k in g),
            summary="; ".join(f"{k}: {v['desc'][k]['mean']:.4g} ± {v['desc'][k]['sem']:.3g}" for k in g),
            test_prism="Welch t, untransformed",
            P_prism=pf(v["as_run"]["p"]),
            test_corrected=f"Welch t on {base['transform']} scale",
            P_corrected=pf(v["corrected"]["p"]),
            effect=(f"×{v['corrected']['fold_change']:.3g} "
                    f"{ci(*v['corrected']['fold_ci'])}" if "fold_change" in v["corrected"]
                    else f"Δ {v['corrected']['diff']:.3g} {ci(*v['corrected']['ci'])}"),
            hedges_g=f"{v['corrected']['g']:.2f}" if v["corrected"].get("g") is not None else "",
            P_permutation=pf(v["permutation"]["p"]) + (" (exact)" if v["permutation"]["exact"] else ""),
            normality_P=pf((v.get("normality") or {}).get("p")),
            variance_P=pf((v.get("variance") or {}).get("p")),
        )
    elif v["kind"] == "multi":
        g = v["groups"]
        a, c = v["as_run"]["anova"], v["corrected"]["anova"]
        dun = "; ".join(f"{d['group']} vs {v['control']}: {pf(d['padj'])}" for d in v["corrected"]["dunnett"])
        tk = ""
        if "tukey" in v["corrected"]:
            tk = " | Tukey: " + "; ".join(f"{d['a']} vs {d['b']}: {pf(d['padj'])}" for d in v["corrected"]["tukey"])
        base.update(
            design=f"{len(g)} groups, one-way ANOVA",
            n="; ".join(f"{k}: {v['desc'][k]['n']}" for k in g),
            summary="; ".join(f"{k}: {v['desc'][k]['mean']:.4g} ± {v['desc'][k]['sem']:.3g}" for k in g),
            test_prism="one-way ANOVA, untransformed",
            P_prism=f"F({a['df1']},{a['df2']})={a['F']:.2f}, P={pf(a['p'])}",
            test_corrected=f"one-way ANOVA on {base['transform']} scale",
            P_corrected=f"F({c['df1']},{c['df2']})={c['F']:.2f}, P={pf(c['p'])}",
            effect=dun + tk,
            P_permutation=f"Kruskal-Wallis P={pf((v.get('kruskal') or {}).get('p'))}",
            normality_P=pf((v.get("normality") or {}).get("p")),
            variance_P=pf((v.get("variance") or {}).get("p")),
        )
    elif v["kind"] == "epistasis":
        aov = v["anova"]
        cons = "; ".join(f"{c['label']}: padj={pf(c['padj_holm_sidak'])}" for c in v["contrasts"])
        base.update(
            design="2×2 genotype × injury, two-way ANOVA",
            n="; ".join(f"{k}: {v['desc'][k]['n']}" for k in v["groups"]),
            summary="; ".join(f"{k}: {v['desc'][k]['mean']:.4g} ± {v['desc'][k]['sem']:.3g}" for k in v["groups"]),
            test_prism="(not present in the Prism file — only 2-group Welch t)",
            P_prism="",
            test_corrected=f"two-way ANOVA on {base['transform']} scale + 4 planned contrasts (Holm-Šidák)",
            P_corrected=(f"genotype P={pf(aov['genotype']['p'])}; injury P={pf(aov['injury']['p'])}; "
                         f"interaction F({aov['interaction']['df1']:.0f},{aov['interaction']['df2']:.0f})"
                         f"={aov['interaction']['F']:.2f}, P={pf(aov['interaction']['p'])}"),
            effect=cons,
            P_permutation="; ".join(f"{c['label']}: {pf(c['permutation']['p'])}" for c in v["contrasts"]),
            normality_P=pf((v.get("normality") or {}).get("p")),
            variance_P=pf((v.get("variance") or {}).get("p")),
        )
    elif v["kind"] == "fc":
        per = v["per_stage"]
        base.update(
            design="fear conditioning, analyzed per stage",
            n="; ".join(f"{g}/{s.strip()}: {len(v['raw_values'][g][s])}" for g in v["groups"] for s in v["stages"]),
            summary="; ".join(f"{g}/{s.strip()}: {np.mean(v['raw_values'][g][s]):.4g}"
                              for g in v["groups"] for s in v["stages"] if v["raw_values"][g][s]),
            test_prism="two-way ANOVA with stage as a between-subject factor + Tukey",
            P_prism="(stage is within-subject — design not valid)",
            test_corrected="Welch t within each stage; training treated as baseline; Holm-Šidák over context and cue",
            P_corrected="; ".join(f"{s.strip()}: {pf(r.get('padj_holm_sidak', r['p']))}" for s, r in per.items()),
            effect="; ".join(f"{s.strip()}: Δ {r['diff']:.3g}" for s, r in per.items()),
            P_permutation="; ".join(f"{s.strip()}: {pf(r['permutation']['p'])}" for s, r in per.items()),
            normality_P="", variance_P="",
        )
    rows.append(base)

FIELDS = ["figure", "panel", "panel_id", "measure", "data_type", "design", "prism_table", "n",
          "summary", "transform", "test_prism", "P_prism", "test_corrected", "P_corrected",
          "effect", "hedges_g", "P_permutation", "normality_P", "variance_P"]
order = {f: i for i, f in enumerate(["Fig1", "Fig2", "Fig3", "Fig4", "Fig5", "Fig6", "Fig7A", "Fig7B"])}
rows.sort(key=lambda r: (order.get(r["figure"], 99), r["panel"], r["panel_id"]))
with open("Statistics_Per_Panel.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=FIELDS, extrasaction="ignore")
    w.writeheader()
    for r in rows:
        w.writerow(r)
print("wrote Statistics_Per_Panel.csv", len(rows), "panels")

# --------------------------------------------------------------- source data (long form)
with open("Source_Data_values.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["figure", "panel", "measure", "group", "stage", "replicate", "value", "units_note"])
    for pid, v in R.items():
        if "error" in v:
            continue
        m = v["meta"]
        if v["kind"] == "fc":
            for g, d in v["raw_values"].items():
                for s, vals in d.items():
                    for i, x in enumerate(vals, 1):
                        w.writerow([m["fig"], m["panel"], m["title"], g, s.strip(), i, x, m["ylab"]])
        else:
            for g, vals in v["raw_values"].items():
                for i, x in enumerate(vals, 1):
                    w.writerow([m["fig"], m["panel"], m["title"], g, "", i, x, m["ylab"]])
print("wrote Source_Data_values.csv")
