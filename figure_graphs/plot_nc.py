"""Nature Communications-style quantification panels for the rmTBI manuscript.

Every panel shows each mouse as one point, the group mean as a horizontal rule,
SEM as whiskers, and the exact P value of the pre-specified test. Output is
vector PDF with live text, laid out on a FIXED axes geometry in millimetres so
panels of the same class are interchangeable and align straight away in
Illustrator.

Style follows the exemplar Nature Communications article supplied by the author
(s41467-025-65487-4): points + mean rule, exact italic P over a thin bracket,
left/bottom spines only, Arial throughout, no chart junk.
"""
import json, math, os, re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Nature sets a 5 pt floor on every character. matplotlib renders a mathtext
# superscript at SHRINK_FACTOR x the base size, and the default 0.7 put the
# "+/-" of ecExt1+/- at 4.1-4.2 pt against bases of 5.8 and 6.0 pt. 0.87 lifts
# the smallest of them to 5.05 pt. It touches only sub- and superscripts; the
# italic P of "$P$ = ..." carries neither and is unchanged.
import matplotlib._mathtext as _mathtext
_mathtext.SHRINK_FACTOR = 0.87

MM = 1 / 25.4

# ----------------------------------------------------------------- style
INK = "#1A1A1A"
GRAY = "#9AA3AD"       # sham / control / vehicle (neutral by design)
TEAL = "#0E7C66"       # rmTBI injury
VIOLET = "#9B4FD0"     # ecExt1+/- genotype
AMBER = "#D96A1F"      # GW280264X treatment
EDGE = {GRAY: "#5F6873", TEAL: "#07483B", VIOLET: "#5E2F80", AMBER: "#8C4312"}

FS_TICK = 6.0
FS_LAB = 6.5
FS_P = 5.8

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial", "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold",
    "pdf.fonttype": 42,          # live, editable text in Illustrator
    "ps.fonttype": 42,
    "axes.linewidth": 0.5, "axes.edgecolor": INK,
    "xtick.major.width": 0.5, "ytick.major.width": 0.5,
    "xtick.major.size": 1.8, "ytick.major.size": 1.8,
    "xtick.color": INK, "ytick.color": INK,
    "text.color": INK, "axes.labelcolor": INK,
    "xtick.labelsize": FS_TICK, "ytick.labelsize": FS_TICK,
    "axes.labelsize": FS_LAB,
    "savefig.transparent": True,
    "figure.dpi": 300,
})

# Fixed geometry, millimetres. Every panel of a class gets the same plot box.
# A two-line rotated axis title sits left of the tick numbers, so a panel whose
# ticks are wide (1000, 200) can push its own title off the page: seven graphs
# did, worst at -1.54 mm. The left margin is 12.2 mm throughout and each page is
# widened to match, so the plot box keeps its size and panels of a class still
# align with one another.
GEOM = {
    #            fig W   fig H   left  bottom  box W  box H
    "two":       dict(W=32, H=31, L=12.2, B=5.6,  w=18.5, h=18.5),
    "two_wide":  dict(W=38, H=34, L=12.2, B=7.8,  w=24.0, h=18.5),
    "three":     dict(W=36, H=36, L=12.2, B=6.6,  w=22.0, h=20.0),
    "multi5":    dict(W=61, H=33, L=12.2, B=5.6,  w=46.8, h=19.5),
    "epistasis": dict(W=44, H=42, L=12.2, B=10.5, w=30.0, h=21.0),
    "fc":        dict(W=51, H=35, L=12.2, B=5.6,  w=37.0, h=20.0),
}


def new_panel(kind):
    g = GEOM[kind]
    fig = plt.figure(figsize=(g["W"] * MM, g["H"] * MM))
    ax = fig.add_axes([g["L"] / g["W"], g["B"] / g["H"], g["w"] / g["W"], g["h"] / g["H"]])
    return fig, ax, g


def fmt_p(p):
    """Exact P value, Nature style."""
    if p is None or (isinstance(p, float) and math.isnan(p)):
        return ""
    if p < 1e-4:
        return "$P$ < 0.0001"
    if p >= 0.1:
        return f"$P$ = {p:.2f}"
    if p >= 0.01:
        return f"$P$ = {p:.3f}"
    return f"$P$ = {p:.4f}"


def _g(p):
    if p < 1e-4:
        return "< 0.0001"
    return f"{p:.3f}" if p >= 0.01 else f"{p:.4f}"


def color_for(group_name):
    g = group_name.lower().replace(" ", "")
    if "treatment" in g or g == "gx":
        return AMBER
    if "vehicle" in g:
        return GRAY
    if "ecext1" in g:
        return VIOLET
    if "sham" in g or g == "wt":
        return GRAY
    return TEAL


def beeswarm(vals, ylim, ms_pt, box_h_mm, max_w=0.30):
    """Offsets that pack points into a swarm instead of a straight line, the way
    the exemplar sets them. Points that would overlap step sideways."""
    vals = np.asarray(vals, float)
    n = len(vals)
    if n == 1:
        return np.zeros(1)
    span = (ylim[1] - ylim[0]) or 1.0
    # point diameter expressed in data units of y, then in category units of x
    d_y = (ms_pt / (box_h_mm * 72 / 25.4)) * span
    step = max_w / 3.2
    order = np.argsort(vals)
    placed, out = [], np.zeros(n)
    for i in order:
        y = vals[i]
        k = 0
        while True:
            for off in ([0.0] if k == 0 else [k * step, -k * step]):
                if all(abs(y - py) > d_y * 0.92 or abs(off - px) > step * 0.92
                       for px, py in placed):
                    placed.append((off, y)); out[i] = off
                    break
            else:
                k += 1
                continue
            break
    return np.clip(out, -max_w, max_w)


def draw_group(ax, x, vals, color, filled=True, ms=3.0, jw=0.30, box_h=None):
    vals = np.asarray(vals, float)
    n = len(vals)
    ec = EDGE.get(color, INK)
    off = beeswarm(vals, ax.get_ylim(), ms, box_h or 20.0, jw)
    ax.plot(x + off, vals, "o", ms=ms, mfc=color if filled else "white",
            mec=ec if not filled else "white", mew=0.3 if filled else 0.5,
            ls="none", zorder=3, clip_on=False)
    m = float(np.mean(vals))
    if n > 1:
        sem = float(np.std(vals, ddof=1) / math.sqrt(n))
        ax.plot([x, x], [m - sem, m + sem], "-", color=INK, lw=0.45, zorder=4,
                clip_on=False, solid_capstyle="butt")
    hw = 0.30
    ax.plot([x - hw, x + hw], [m, m], "-", color=INK, lw=1.15, zorder=5,
            solid_capstyle="butt", clip_on=False)
    return m


def bracket(ax, x1, x2, y, text, dy):
    ax.plot([x1, x2], [y, y], "-", color=INK, lw=0.4, zorder=5, clip_on=False,
            solid_capstyle="butt")
    ax.text((x1 + x2) / 2, y + dy * 1.6, text, ha="center", va="bottom",
            fontsize=FS_P, color=INK, clip_on=False)


from matplotlib.textpath import TextPath
from matplotlib.font_manager import FontProperties

_FP = {}


def text_w(s, size):
    """Rendered width of a string in points - measured, not guessed."""
    if not s:
        return 0.0
    key = round(size, 2)
    if key not in _FP:
        _FP[key] = FontProperties(family="Arial", size=key)
    w = 0.0
    for line in str(s).split("\n"):
        line = line.replace("$^{+/-}$", "+/-").replace("$", "")
        if not line:
            continue
        w = max(w, TextPath((0, 0), line, prop=_FP[key]).get_extents().width)
    return w


def smart_break(s):
    """Break a label at its most balanced space."""
    parts = s.split(" ")
    if len(parts) < 2:
        return s
    best, bd = None, 1e9
    for i in range(1, len(parts)):
        a, b = " ".join(parts[:i]), " ".join(parts[i:])
        d = abs(len(a) - len(b))
        if d < bd:
            bd, best = d, (a, b)
    return best[0] + "\n" + best[1]


def fit_labels(labels, slot_pt, base=FS_TICK, floor=5.0):
    """Make the category labels fit their slot: break them first, then step the
    size down to the 5 pt floor, and only rotate if they still will not fit."""
    lab = list(labels)
    if max(text_w(s, base) for s in lab) <= slot_pt:
        return lab, base, 0
    broken = [smart_break(s) if "\n" not in s else s for s in lab]
    if max(text_w(s, base) for s in broken) <= slot_pt:
        return broken, base, 0
    size = base
    while size > floor:
        size -= 0.25
        if max(text_w(s, size) for s in broken) <= slot_pt:
            return broken, size, 0
    return broken, floor, 30


def wrap_labels(labels, limit=9):
    """Break long group labels onto a second line so neighbours never collide."""
    out = []
    for s in labels:
        plain = s.replace("$^{+/-}$", "+/-")
        if len(plain) > limit and " " in s.strip():
            i = s.rfind(" ")
            out.append(s[:i] + "\n" + s[i + 1:])
        else:
            out.append(s)
    return out


def disp_name(t):
    """Marker names as they are written on the figures.

    The micrograph channel headers read SMI32, so the graphs beside them must
    not read SMI-32. SMI-312 is a different clone and is left alone.
    """
    return _re_smi.sub("SMI32", str(t))


_re_smi = __import__("re").compile(r"SMI-32(?!\d)")


def finish(ax, ylab, xlabels, top, bottom, rotate=0, tickfs=None, box_w=None, **kwargs):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["bottom"].set_visible(True)
    slot = ((box_w or 20.0) * 72 / 25.4) / max(len(xlabels), 1) - 1.0
    xlabels, fs, rot = fit_labels(xlabels, slot, tickfs or FS_TICK)
    ax.set_xticks(range(len(xlabels)))
    ax.set_xticklabels(xlabels, rotation=rot,
                       ha="right" if rot else "center",
                       rotation_mode="anchor" if rot else None,
                       fontsize=fs)
    ax.set_xlim(-0.6, len(xlabels) - 0.4)
    ax.set_ylim(bottom, top)
    ylab = disp_name(ylab)
    ax.set_ylabel(ylab, labelpad=2)
    ax.tick_params(axis="x", length=1.8, pad=2.0)
    ax.tick_params(axis="y", pad=1.5)
    loc = plt.MaxNLocator(nbins=4, steps=[1, 2, 2.5, 5, 10])
    data_top = kwargs.get("data_top", top)
    cand = [t for t in loc.tick_values(bottom, data_top) if t >= bottom - 1e-9]
    ticks = [t for t in cand if t <= data_top * 1.001]
    # The axis has to reach its own data. Dropping every tick above data_top
    # ended the spine below the highest point, so the points looked as though
    # they had escaped the axis: AQP4 on vessels ran to 55 against a spine that
    # stopped at 40. Take the first tick at or above the data instead, and lift
    # the axis top if that tick needs the room; the annotation rows sit in data
    # coordinates above the data, so they keep their clearance.
    above = [t for t in cand if t > data_top * 1.001]
    if above:
        ticks.append(above[0])
        if above[0] > top:
            top = above[0]
            ax.set_ylim(bottom, top)
    if len(ticks) >= 2:
        ax.set_yticks(ticks)
        # the spine stops at the last tick instead of running up into the
        # headroom the P values live in
        ax.spines["left"].set_bounds(ticks[0], ticks[-1])
    n = len(ax.get_xticks())
    if n:
        ax.spines["bottom"].set_bounds(-0.5, n - 0.5)

    # The axis title may not be longer than the axis it names, and it is centred
    # on the drawn part of the spine, not on the whole box.
    box_h_pt = (kwargs.get("box_h") or 20.0) * 72 / 25.4
    if len(ticks) >= 2 and top > bottom:
        lo = (ticks[0] - bottom) / (top - bottom)
        hi = (ticks[-1] - bottom) / (top - bottom)
    else:
        lo, hi = 0.0, 1.0
    axis_pt = (hi - lo) * box_h_pt
    lab, lfs = ylab, FS_LAB
    if text_w(lab, lfs) > axis_pt and "\n" not in lab:
        lab = smart_break(lab)
    while lfs > 5.0 and text_w(lab, lfs) > axis_pt:
        lfs -= 0.25
    ax.set_ylabel(lab, labelpad=2.5, fontsize=lfs, linespacing=1.05)
    # centred on the drawn part of the spine; the horizontal offset stays with
    # matplotlib so the label always clears the tick numbers
    ax.yaxis.label.set_y((lo + hi) / 2)


LEVEL_PT = 9.3          # vertical room one annotation row needs, in points


def layout_y(vals, n_levels, box_h_mm, lead_pt=3.0, level_pt=None):
    """Choose y limits so n_levels of annotation sit above the data without
    colliding. Returns (bottom, top, level_ys, text_offset)."""
    allv = np.concatenate([np.asarray(v, float) for v in vals])
    vmax, vmin = float(np.max(allv)), float(np.min(allv))
    bottom = 0.0 if vmin >= 0 else vmin - 0.08 * (vmax - vmin or 1.0)
    data = vmax - bottom if vmax > bottom else (abs(vmax) or 1.0)
    H_pt = box_h_mm * 72 / 25.4
    lp = LEVEL_PT if level_pt is None else level_pt
    frac = min(0.60, (lead_pt + n_levels * lp) / H_pt)
    total = data / (1 - frac)
    top = bottom + total
    unit = total / H_pt                      # data units per point
    ys = [vmax + (lead_pt + i * lp) * unit for i in range(n_levels)]
    return bottom, top, ys, 0.9 * unit


# ----------------------------------------------------------------- panel types
def panel_two(res, path):
    groups, disp = res["groups"], res["display"]
    vals = [np.array(res["raw_values"][g], float) for g in groups]
    longest = max(len(d.replace("$^{+/-}$", "+/-")) for d in disp)
    fig, ax, g = new_panel("two_wide" if longest > 8 else "two")
    bot, top, ys, dy = layout_y(vals, 1, g["h"])
    ax.set_ylim(bot, top)
    for i, (gn, v) in enumerate(zip(groups, vals)):
        draw_group(ax, i, v, color_for(gn), box_h=g["h"])
    bracket(ax, 0, 1, ys[0], fmt_p(res["corrected"]["p"]), dy)
    finish(ax, res["meta"]["ylab"], disp, top, bot, box_w=g["w"], box_h=g["h"],
           data_top=float(max(np.max(v) for v in vals)))
    fig.savefig(path); plt.close(fig)


def panel_multi(res, path):
    """Dunnett against a control group.

    Each P value gets a rule running from the control group to the group it
    compares, stacked shortest-span first, exactly as panel_three does for
    Tukey. Previously these panels printed the P values as bare text above each
    group, so nothing on the panel said what was being compared.
    """
    groups, disp = res["groups"], res["display"]
    vals = [np.array(res["raw_values"][g], float) for g in groups]
    fig, ax, g = new_panel("multi5")
    padj = {d["group"]: d["padj"] for d in res["corrected"]["dunnett"]}
    ctrl = groups.index(res["control"])
    comps = [(ctrl, groups.index(gn), padj[gn]) for gn in groups if gn != res["control"]]
    comps.sort(key=lambda c: abs(c[1] - c[0]))
    # Four stacked brackets at the default row height leave the spine too
    # short for its axis title, which then breaks onto two lines and runs
    # off the left edge of the panel. 8.0 pt still clears the 5.8 pt text.
    bot, top, ys, dy = layout_y(vals, len(comps), g["h"], level_pt=8.0)
    ax.set_ylim(bot, top)
    for i, (gn, v) in enumerate(zip(groups, vals)):
        draw_group(ax, i, v, color_for(gn), jw=0.30, box_h=g["h"])
    for lvl, (i, j, p) in enumerate(comps):
        bracket(ax, i, j, ys[lvl], fmt_p(p), dy)
    finish(ax, res["meta"]["ylab"], disp, top, bot, box_w=g["w"], box_h=g["h"],
           data_top=float(max(np.max(v) for v in vals)))
    fig.savefig(path); plt.close(fig)


def panel_three(res, path):
    groups, disp = res["groups"], res["display"]
    vals = [np.array(res["raw_values"][g], float) for g in groups]
    fig, ax, g = new_panel("three")
    tk = res["corrected"]["tukey"]
    order = sorted(tk, key=lambda d: abs(groups.index(d["b"]) - groups.index(d["a"])))
    bot, top, ys, dy = layout_y(vals, len(order), g["h"])
    ax.set_ylim(bot, top)
    for i, (gn, v) in enumerate(zip(groups, vals)):
        draw_group(ax, i, v, color_for(gn), box_h=g["h"])
    for lvl, d in enumerate(order):
        i, j = groups.index(d["a"]), groups.index(d["b"])
        bracket(ax, i, j, ys[lvl], fmt_p(d["padj"]), dy)
    finish(ax, res["meta"]["ylab"], disp, top, bot, box_w=g["w"], box_h=g["h"],
           data_top=float(max(np.max(v) for v in vals)))
    fig.savefig(path); plt.close(fig)


def genotype_axis(ax, g, bot, labels=("WT", "ecExt1$^{+/-}$")):
    """A second axis row: the injury state on the ticks, the genotype bracketed
    underneath, so 'ecExt1+/-' is written once instead of twice."""
    span = ax.get_ylim()[1] - ax.get_ylim()[0]
    H = span / (g["h"] * 72 / 25.4)          # one point, in data units
    y1 = bot - 9.5 * H
    y2 = bot - 11.5 * H
    for (a, b), lab in zip(((0, 1), (2, 3)), labels):
        ax.plot([a - 0.34, a - 0.34, b + 0.34, b + 0.34], [y1 + 1.6 * H, y1, y1, y1 + 1.6 * H],
                "-", color=INK, lw=0.4, clip_on=False, zorder=5)
        ax.text((a + b) / 2, y2, lab, ha="center", va="top", fontsize=FS_TICK,
                color=INK, clip_on=False)


def panel_epistasis(res, path):
    groups = res["groups"]
    disp = ["Sham", "D3", "Sham", "D3"]
    vals = [np.array(res["raw_values"][g], float) for g in groups]
    fig, ax, g = new_panel("epistasis")
    spec = [(GRAY, False), (GRAY, True), (VIOLET, False), (VIOLET, True)]
    pairs = [(0, 1), (2, 3), (0, 2), (1, 3)]
    ordered = [res["contrasts"][k] for k in (0, 2, 1, 3)]
    bot, top, ys, dy = layout_y(vals, 5, g["h"])
    ax.set_ylim(bot, top)
    for i, (v, (c, fill)) in enumerate(zip(vals, spec)):
        draw_group(ax, i, v, c, filled=fill, box_h=g["h"])
    for lvl, ((i, j), c) in enumerate(zip(pairs, ordered)):
        bracket(ax, i, j, ys[lvl], fmt_p(c["padj_holm_sidak"]), dy)
    finish(ax, res["meta"]["ylab"], disp, top, bot, box_w=g["w"], box_h=g["h"],
           data_top=float(max(np.max(v) for v in vals)))
    genotype_axis(ax, g, bot)
    ia = res["anova"]["interaction"]
    ax.text(1.5, ys[4], f"genotype \u00d7 injury $P$ = {_g(ia['p'])}", ha="center",
            va="bottom", fontsize=FS_P - 0.3, color="#555555", clip_on=False)
    fig.savefig(path); plt.close(fig)


SHORT_STAGE = {"Day 1 Training": "Training", "Day 2 Context": "Context", "Day 2 Cue": "Cue"}


def key_labels(display, groups, raw):
    """Legend labels for the group key.

    When every plotted group carries the same genotype, repeating it in each
    entry only makes the key wider than the panel; the second entry ran off the
    page and lost its final character. The genotype is stated in the figure
    legend, so the shared token comes off here.
    """
    idx = [i for i, g in enumerate(groups)
           if any(len(v) for v in raw.get(g, {}).values())] if raw else list(range(len(groups)))
    lab = {i: str(display[i]) for i in idx}
    tails = {l.split()[-1] for l in lab.values() if l.split()}
    if len(tails) == 1 and len(lab) > 1:
        tail = tails.pop()
        if any(c in tail for c in "+-\u2212") or tail.lower().startswith(("wt", "ecext1")):
            for i in lab:
                parts = lab[i].split()
                if len(parts) > 1:
                    lab[i] = " ".join(parts[:-1])
    return lab


def panel_fc(res, path):
    stages, groups = res["stages"], res["groups"]
    fig, ax, g = new_panel("fc")
    off = 0.19
    allv = [np.array(res["raw_values"][gn][s], float)
            for s in stages for gn in groups if len(res["raw_values"][gn][s])]
    bot0, top0, _, _ = layout_y(allv, 1, g["h"])
    ax.set_ylim(bot0, top0)
    allv = []
    for si, s in enumerate(stages):
        for gi, gn in enumerate(groups):
            v = np.array(res["raw_values"][gn][s], float)
            if len(v) == 0:
                continue
            allv.append(v)
            draw_group(ax, si + (gi - (len(groups) - 1) / 2) * 2 * off, v,
                       color_for(gn), filled=(gi > 0), ms=2.5, jw=0.16, box_h=g["h"])
    bot, top, ys, dy = layout_y(allv, 1, g["h"])
    for si, s in enumerate(stages):
        r = res["per_stage"].get(s)
        if not r:
            continue
        p = r.get("padj_holm_sidak", r["p"])
        bracket(ax, si - off, si + off, ys[0], fmt_p(p), dy)
    labels = [SHORT_STAGE.get(s.strip(), s.strip()) for s in stages]
    finish(ax, res["meta"]["ylab"], labels, top, bot, box_w=g["w"], box_h=g["h"],
           data_top=float(max(np.max(v) for v in allv)))
    # group key, drawn once at the top left
    klab = key_labels(res["display"], groups, res.get("raw_values"))
    for gi, gn in enumerate(groups):
        if gi not in klab:
            continue
        ax.plot([], [], "o", ms=2.4, mfc=color_for(gn) if gi else "white",
                mec=EDGE.get(color_for(gn), INK), mew=0.45, label=klab[gi])
    leg = ax.legend(loc="upper left", bbox_to_anchor=(0, 1.26), frameon=False,
                    fontsize=FS_P, handletextpad=0.3, borderpad=0, labelspacing=0.15,
                    ncol=2, columnspacing=0.8)
    fig.savefig(path); plt.close(fig)


# ----------------------------------------------------------------- driver
def slug(s):
    s = s.replace("$^{+}$", "").replace("$^{+/-}$", "")
    return re.sub(r"[^A-Za-z0-9]+", "_", s).strip("_")


# Figures whose legend now carries "All mice were wild-type (WT)."; repeating the
# genotype on every category label is redundant there, and it left Fig. 4 saying
# "WT sham" on one axis and plain "Sham" on the next.
STRIP_WT = {"Fig2", "Fig3", "Fig4"}


def drop_wt(s):
    parts = [w for w in str(s).split() if w != "WT"]
    if not parts:
        return s
    out = " ".join(parts)
    return out[0].upper() + out[1:]


def main(outdir="nc_graphs"):
    os.makedirs(outdir, exist_ok=True)
    res = json.load(open("stats_results.json"))
    made = []
    for pid, v in res.items():
        if "error" in v:
            continue
        m = v["meta"]
        if m["fig"] in STRIP_WT and not any("ecExt1" in str(d) for d in v.get("display", [])):
            v["display"] = [drop_wt(d) for d in v["display"]]
        name = f"{m['fig']}_{m['panel']}_{slug(m['title'])}_{pid}.pdf"
        path = os.path.join(outdir, name)
        try:
            if v["kind"] == "two":
                panel_two(v, path)
            elif v["kind"] == "multi":
                panel_three(v, path) if "tukey" in v["corrected"] else panel_multi(v, path)
            elif v["kind"] == "epistasis":
                panel_epistasis(v, path)
            elif v["kind"] == "fc":
                panel_fc(v, path)
            else:
                continue
            made.append((pid, name))
        except Exception as ex:
            print("  FAIL", pid, type(ex).__name__, ex)
    print(f"graphs written: {len(made)} -> {outdir}/")
    json.dump({p: n for p, n in made}, open(os.path.join(outdir, "_index.json"), "w"), indent=1)
    return made


if __name__ == "__main__":
    main()
