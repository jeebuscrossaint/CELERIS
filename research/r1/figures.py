#!/usr/bin/env python3
"""R1 paper figures (static PDF + PNG) from the R1 outputs and the model scripts.

    python research/r1/figures.py            # all figures that have data
    python research/r1/figures.py --only fig1

Writes research/r1/out/figs/ (gitignored; the paper copies what it uses), plus
out/figs/captions.md: per figure, what is plotted, the data files read and the caption notes, with every
number filled in from the run. No number is typed in here except labels and layout. Figure set after mock
review #4 (memory/r1-referee-review-4.md):

Main text
  fig1  fig1_bloch_vs_rcwa: Bloch-model span vs RCWA library span; development libraries faded, every
        registered held-out span prediction as a star (#57, #62, #63 T1 and #65 when its libraries exist;
        loaders in tables.py -> model/heldout_split.py); headline = all held-out RMS, split prop vs PB
  fig2  fig2_ng_and_span: (a) Bloch-mode group index vs fill, TiO2 square pillars on SiO2, with the per-atom
        RCWA n_g of the stored H = 1 um libraries and a span strip; (b) model span per um vs period for
        w = 40-100 nm with the measured H = 1 um libraries and the SiO2 substrate-diffraction cutoff
  fig3  fig3_aperture: Strehl-0.8 aperture D_S vs D_pred = D(span + tau_tol) on the same axes,
        (a) PB libraries at f (the 4 registered #63 T2 libraries as stars), (b) propagation-phase libraries
        at f and 2f
  fig4  fig4_lens_fullwave_vs_lpa: band-resolved focal Strehl of whole 1D TiO2 ridge lenses, full-wave RCWA
        vs LPA, TE over TM (night 4, out/lens1d-M8.json)
Supplement
  figS1 figS1_lpa_check: per-atom delay inside 1D supercells vs periodic (night 3, out/lpa-M12-cut.json)
  figS2 figS2_bulk: as fig1 for the bulk group index (Khalilian), with bulk held-out stars
  figS3 figS3_pb_focal: PB D_S vs D_pred at f/2, f and 2f (the sqrt(f) transfer; old fig 5a)
  figS4 figS4_prop_oracle: per-site oracle vs picker D_S, propagation phase (old fig 5b(b))

Data: every figure reads the 13-band-point builds (out/*-B13, out/coverage-*-B13), per the headline data
rule fixed on 2026-12-07 (DEVIATIONS.md). Set B13 = False to redraw the 7-point sensitivity versions.

Colours: validated categorical slots 1-3 (dataviz skill palette; orange/aqua are below 3:1 on white, so
each material also has its own marker and a legend). Sequential encoding for period / w uses one blue ramp,
ordinal steps >= 250.
"""
import argparse
import json
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.colors as mcolors  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "model"))
sys.path.insert(0, str(HERE))
OUT = HERE / "out"
FIGS = OUT / "figs"
B13 = True  # 2026-12-07 rule: figures use the 13-band-point builds
CAPTIONS = {}  # figure file name -> markdown lines for out/figs/captions.md


def res(name):
    """Result directory for a config name, following the B13 switch."""
    return OUT / (f"{name}-B13" if B13 else name)


def rel(p):
    """Path relative to the repo root, for captions.md."""
    return str(Path(p).resolve().relative_to(HERE.parent.parent))


_VIEW = None


def analyze_view():
    """Point analyze.OUT at a view whose full/full-M10/control/pw/shapes are the B13 builds
    (as model/stats_b13.py does), so g1_baselines.records() reads the 13-point data."""
    global _VIEW
    import tempfile
    import analyze as A
    if not B13:
        return
    if _VIEW is None:
        _VIEW = tempfile.TemporaryDirectory()
        for a in ("full", "full-M10", "control", "pw", "shapes"):
            (Path(_VIEW.name) / a).symlink_to(OUT / f"{a}-B13")
    A.OUT = Path(_VIEW.name)


MAT = {  # material -> (label, colour, marker)
    "tio2": ("TiO$_2$/SiO$_2$", "#257de0", "o"),
    "si3n4": ("Si$_3$N$_4$/SiO$_2$", "#f47230", "s"),
    "gan": ("GaN/Al$_2$O$_3$", "#00b894", "^"),
}
MATL = {"tio2": "TiO$_2$", "si3n4": "Si$_3$N$_4$", "gan": "GaN"}
BLUE = ["#84b9f3", "#519ced", "#257de0", "#1b64be", "#0f4a96"]  # ordinal, light -> dark
INK, INK2, GRID = "#1a1a1a", "#5c5c5c", "#e6e6e6"
RESGREY = "#c8c8c8"

plt.rcParams.update({
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8, "legend.fontsize": 7,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.edgecolor": INK2, "axes.labelcolor": INK,
    "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.6, "axes.axisbelow": True, "lines.linewidth": 1.5,
    "savefig.bbox": "tight", "savefig.dpi": 300, "pdf.fonttype": 42,
})


def save(fig, name, caption=None):
    FIGS.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(FIGS / f"{name}.{ext}")
    plt.close(fig)
    if caption is not None:
        CAPTIONS[name] = caption
    print(f"wrote {FIGS / name}.pdf/.png")


def write_captions():
    """Merge this run's caption sections into out/figs/captions.md (sections keyed by '## <figure name>')."""
    f = FIGS / "captions.md"
    sec = {}
    if f.exists():
        cur = None
        for ln in f.read_text().splitlines():
            m = re.match(r"## (\S+)", ln)
            if m:
                cur = m.group(1); sec[cur] = []
            elif cur is not None:
                sec[cur].append(ln)
    for k, v in CAPTIONS.items():
        sec[k] = [""] + v + [""]
    order = ["fig1_bloch_vs_rcwa", "fig2_ng_and_span", "fig3_aperture", "fig4_lens_fullwave_vs_lpa",
             "figS1_lpa_check", "figS2_bulk", "figS3_pb_focal", "figS4_prop_oracle"]
    keys = [k for k in order if k in sec] + sorted(k for k in sec if k not in order)
    txt = ["# R1 figure caption notes", "",
           "Generated by research/r1/figures.py (every number below is computed in the run that drew the figure).",
           "These are notes for the author's captions, not caption text.", ""]
    for k in keys:
        txt.append(f"## {k}")
        body = sec[k]
        while body and not body[-1].strip():
            body = body[:-1]
        txt += body + [""]
    f.write_text("\n".join(txt))
    print(f"wrote {f}")


# ------------------------------------------------------------------ fig1 / figS2: span estimates vs RCWA
HELD = (("prop", "held out: prop. pillars", INK, INK, "*"),
        ("shape", "held out: cross, holes (#57)", INK2, INK2, "*"),
        ("pb", "held out: PB", "white", INK, "*"))


def _held_group(r):
    return "pb" if r["mech"] == "pb" else ("prop" if r["mech"] == "prop" else "shape")


def _span_panel(devcol, heldcol, name, title, short):
    """One span-vs-RCWA panel: development libraries faded, every registered held-out prediction a star."""
    import g1_baselines as G
    import tables as TB
    held = TB.held_out()  # imports heldout_stats, which repoints analyze.OUT: set the view afterwards
    analyze_view()
    rec = G.records()
    lim = (0, 11.5)
    fig, ax = plt.subplots(figsize=(3.4, 3.4))
    x = np.linspace(*lim, 2)
    ax.fill_between(x, 0.9 * x, 1.1 * x, color=GRID, lw=0, zorder=0)
    ax.plot(x, x, color=INK2, lw=0.8, zorder=1)
    for r in rec:  # development set: faded, so the held-out stars read first
        lab, c, mk = MAT[r["mat"]]
        filled = r["kind"] == "prop"
        swap = r["cfg"] != "full"
        ax.scatter(r["meas"], r[devcol], s=16, marker=mk,
                   facecolor=mcolors.to_rgba(c, 0.25) if filled else "white",
                   edgecolor=mcolors.to_rgba(INK if swap else c, 0.45 if swap else 0.35),
                   linewidth=1.0 if swap else 0.8, zorder=3)
    for g, _, fc, ec, mk in HELD:
        sel = [r for r in held if _held_group(r) == g and np.isfinite(r[heldcol])]
        if sel:
            ax.scatter([r["rcwa"] for r in sel], [r[heldcol] for r in sel], marker=mk, s=60, facecolor=fc,
                       edgecolor="white" if fc != "white" else ec, linewidth=0.5 if fc != "white" else 0.9,
                       zorder=6)
    full = [r for r in rec if r["cfg"] == "full"]
    e = np.array([r[devcol] - r["meas"] for r in full])
    dev_rms = float(np.sqrt(np.mean(e ** 2)))
    sa = TB.held_stats(held, heldcol)
    sp = TB.held_stats(held, heldcol, lambda r: r["mech"] == "prop")
    sb = TB.held_stats(held, heldcol, lambda r: r["mech"] == "pb")
    sn = TB.held_stats(held, heldcol, lambda r: r["mech"] != "pb")
    rounds = sorted({r["round"] for r in held if np.isfinite(r[heldcol])})
    nohole = " except holes" if sa["n"] < len(held) else ""
    txt = (f"held out, all registered{nohole} (n {sa['n']}):\nRMS {sa['rms']:.2f} fs, {sa['npass']}/{sa['n']} in window\n"
           f"  prop. pillars (n {sp['n']}): {sp['rms']:.2f} fs, {sp['npass']}/{sp['n']}\n"
           f"  PB (n {sb['n']}): {sb['rms']:.2f} fs, {sb['npass']}/{sb['n']}\n"
           f"development (n {len(full)}): RMS {dev_rms:.2f} fs")
    ax.text(0.04, 0.97, txt, transform=ax.transAxes, va="top", ha="left", color=INK, fontsize=6.5, linespacing=1.15)
    ax.set_title(title, color=INK)
    ax.set_xlim(lim); ax.set_ylim(lim); ax.set_aspect("equal")
    ax.set_xlabel("RCWA library span (fs)")
    ax.set_ylabel(f"{short} span (fs)")
    hs = [plt.Line2D([], [], ls="", marker=mk, ms=8, mfc=fc, mec="white" if fc != "white" else ec,
                     mew=0.5 if fc != "white" else 0.9, label=lab) for _, lab, fc, ec, mk in HELD]
    from matplotlib.patches import Patch
    hs += [Patch(facecolor=GRID, edgecolor="none", label="$\\pm$10 % (registered window)")]
    hs += [plt.Line2D([], [], ls="", marker=MAT[m][2], color=MAT[m][1], alpha=0.6, label=MAT[m][0] + " (dev.)")
           for m in MAT]
    hs += [plt.Line2D([], [], ls="", marker="o", color=INK2, alpha=0.6, label="propagation phase (dev.)"),
           plt.Line2D([], [], ls="", marker="o", mfc="white", mec=INK2, label="PB (dev.)"),
           plt.Line2D([], [], ls="", marker="o", mfc="none", mec=INK, mew=1.0, label="substrate swap (dev.)")]
    fig.legend(handles=hs, loc="upper center", ncol=3, frameon=False, bbox_to_anchor=(0.5, 0.02),
               columnspacing=0.8, handletextpad=0.3, fontsize=6)
    ids = {g: [r["id"] for r in held if _held_group(r) == g and np.isfinite(r[heldcol])] for g, *_ in HELD}
    print(f"{name}: held out n {sa['n']} (rounds {', '.join(rounds)}): RMS {sa['rms']:.3f}; prop pillars "
          f"{sp['rms']:.3f} (n {sp['n']}); PB {sb['rms']:.3f} (n {sb['n']}); dev {dev_rms:.3f}")
    pend = [r["id"] for r in TB.round4_rows(built_only=False) + TB.round5_rows(built_only=False) if not r["built"]]
    cap = [f"- Plotted: x = RCWA library span (13 band points, amplitude threshold 0.30); y = {short} span. "
           f"Faded: the {len(full)} development libraries + {len(rec) - len(full)} substrate-swap controls "
           "(filled = propagation phase, open = PB, dark edge = substrate swap; colour/marker = material).",
           f"- Stars: every registered span prediction with a built library, n {sa['n']} (rounds "
           f"{', '.join(rounds)}): black = propagation-phase pillars (n {len(ids['prop'])}), grey = #57 cross "
           f"{'and holes ' if len(ids['shape']) > 1 else '(holes have no estimate) '}(n {len(ids['shape'])}), open = PB (n {len(ids['pb'])}: {', '.join(ids['pb'])}).",
           f"- Held out (y - RCWA): all n {sa['n']} RMS {sa['rms']:.2f} fs, bias {sa['bias']:+.2f} fs, "
           f"{sa['under']}/{sa['n']} under-predicted, {sa['npass']}/{sa['n']} inside their registered window; "
           f"prop pillars n {sp['n']} RMS {sp['rms']:.2f} fs ({sp['npass']}/{sp['n']}); non-PB n {sn['n']} RMS "
           f"{sn['rms']:.2f} fs ({sn['npass']}/{sn['n']}); PB n {sb['n']} RMS {sb['rms']:.2f} fs, bias "
           f"{sb['bias']:+.2f} fs ({sb['npass']}/{sb['n']}). Development RMS {dev_rms:.2f} fs (n {len(full)}).",
           "- Grey band = +/-10 % (pred/RCWA in [0.90, 1.10]), the registered window of #62, #63, #65 and #66. #57's "
           "registered window was [0.85, 1.05] (asymmetric); its verdicts use that window.",
           "- Bootstrap CIs and sign tests for these subsets: model/heldout_split.txt (n 20; exploratory, "
           "mock review #4), model/heldout_r4.txt (n 26 with #65) and model/period_bias_r5.txt + "
           "model/review6_checks.txt (n 34 with #66: library and round-cluster bootstrap); all exploratory."
           + (f" #65/#66 libraries not yet built when drawn: {', '.join(pend)}." if pend else ""),
           "- Data: out/{full,full-M10,control}-B13/*.json (development, via g1_baselines.records()); "
           "held-out list: tables.held_out() = model/heldout_split.held_out() + out/round4-B13/*.json + out/round5-B13/*.json."]
    return fig, cap


def fig1():
    fig, cap = _span_panel("BLOCHf", "pred", "fig1", "Bloch-mode group index (zero parameters)", "Bloch-model")
    cap.insert(0, "- Main-text figure 1 (single panel, Bloch model). The bulk-n_g panel moved to figS2_bulk and "
                  "Table 2.")
    save(fig, "fig1_bloch_vs_rcwa", cap)


def figS2():
    fig, cap = _span_panel("KHAL", "bulk", "figS2", "Bulk group index [Khalilian 2026]", "bulk-$n_g$")
    cap = [c.replace("$n_g$", "n_g") for c in cap]
    cap.insert(0, "- Supplement: bulk estimate span = H (n_g,bulk - 1)/c (g1_baselines KHAL; held out: "
                  "heldout_stats.bulk, as model/oos_baselines.py). Holes have no bulk class (no star). The bulk "
                  "estimate cannot see P or w, so all TiO2 H = 1 um pillar libraries share one value.")
    save(fig, "figS2_bulk", cap)


# ------------------------------------------------------------------ fig2: n_g vs fill | span/H vs P
# Stored H = 1 um TiO2/SiO2 propagation-phase libraries, 13 band points, M = 10, w = 60 nm, one per period.
FIG2_LIBS = {0.20: ("pw", "prop-tio2-on-sio2-H1.00-P200-w60"),
             0.25: ("round2m10", "prop-tio2-on-sio2-H1.00-P250-w60"),
             0.30: ("full-M10", "prop-tio2-on-sio2-H1.00")}
FIT_CUT = 0.45  # rad: phase-fit RMS above which an atom's delay is not a clean linear-phase delay


def fig2():
    """(a) Bloch n_g vs fill, TiO2 square pillars on SiO2, with RCWA atoms and a span strip (squares only, as
    the curves); (b) design chart, span per um of height vs P for w = 40-100 nm (squares + circles, the
    predict.py set the registered predictions use), with the measured H = 1 um libraries."""
    import predict as Pm
    C = Pm.C
    w = 0.06
    fig = plt.figure(figsize=(6.9, 2.75))
    gs = fig.add_gridspec(1, 4, width_ratios=[3.0, 0.55, 0.5, 3.0], wspace=0.0)
    ax = fig.add_subplot(gs[0]); sx = fig.add_subplot(gs[1], sharey=ax); bx = fig.add_subplot(gs[3])
    arrows, used = {}, []
    for i, P in enumerate((0.20, 0.25, 0.30)):
        f, g = Pm.curve("tio2", P, "rect")
        ok = (f >= w / P - 1e-9) & (f <= 1 - w / P + 1e-9)
        col = BLUE[2 * i]
        ax.plot(f, g, color=col, lw=0.8, ls=":", zorder=2)
        ax.plot(f[ok], g[ok], color=col, lw=1.8, zorder=3, label=f"P = {P*1000:.0f} nm")
        cfg, stem = FIG2_LIBS[P]
        lf = res(cfg) / f"{stem}.json"
        if lf.exists():  # per-atom RCWA group index of the stored library's square pillars: n_g = c tau / H
            d = json.loads(lf.read_text())
            H = d["height_um"]
            at = [a for a in d["atoms"] if a["shape"] == "Rectangle" and a["amp"] >= 0.30]
            fx = np.array([a["fill_x"] for a in at]); ngr = np.array([C * a["gd_fs"] / H for a in at])
            bad = np.array([a["fit_rms_rad"] > FIT_CUT for a in at])
            ax.scatter(fx[~bad], ngr[~bad], s=13, marker="o", facecolor=col, edgecolor="white", linewidth=0.4, zorder=4)
            ax.scatter(fx[bad], ngr[bad], s=13, marker="o", facecolor="white", edgecolor=col, linewidth=1.0, zorder=4)
            used.append(lf)
        else:
            print(f"fig2: {lf} missing -- no RCWA atoms for P {P}")
        lo, hi = Pm.rng("tio2", P, [("rect", (w / P, 1 - w / P))])
        arrows[P] = (hi - lo) / C
        xs = 0.25 + 0.27 * i
        sx.annotate("", xy=(xs, hi), xytext=(xs, lo), annotation_clip=False,
                    arrowprops=dict(arrowstyle="<->", color=col, lw=1.1, shrinkA=0, shrinkB=0))
        sx.text(xs, hi + 0.04, f"{arrows[P]:.1f}", color=INK, fontsize=6.5, ha="center", va="bottom")
    sx.set_xlim(0, 1)
    sx.text(0.52, 3.72, "span/H\n(fs/$\\mu$m)", color=INK2, fontsize=6.5, linespacing=1.0, ha="center", va="top")
    sx.axis("off")
    lams = Pm.LAMS
    om = 2 * np.pi * C / np.array(lams)
    ph = 2 * np.pi / np.array(lams) * np.array([Pm.MAT["tio2"][f"{l:.6f}"][0] for l in lams])
    x = om - om.mean()
    ngb = float(np.dot(x, ph - ph.mean()) / np.dot(x, x)) * C
    ax.axhline(ngb, color=INK2, lw=1.0, ls="--", zorder=1)
    ax.text(0.11, ngb + 0.04, f"bulk TiO$_2$ $n_g$ = {ngb:.2f}", color=INK2, fontsize=7, va="bottom")
    ax.set_xlabel("fill factor $w_\\mathrm{pillar}/P$ (square side / period)")
    ax.set_ylabel("group index $n_g$")
    ax.set_xlim(0.08, 0.92)
    ax.set_xticks([0.2, 0.4, 0.6, 0.8])
    ax.set_ylim(0.9, 3.75)
    ax.set_title("(a) TiO$_2$ square pillars on SiO$_2$, H = 1 $\\mu$m", color=INK, loc="left")
    h, _ = ax.get_legend_handles_labels()
    h.append(plt.Line2D([], [], color=INK2, lw=0.8, ls=":", label="outside 60 nm feature/gap"))
    h.append(plt.Line2D([], [], color=INK2, lw=1.8, label="Bloch model"))
    h.append(plt.Line2D([], [], ls="", marker="o", ms=4, mfc=INK2, mec="white", label=r"RCWA atom, $c\tau/H$"))
    h.append(plt.Line2D([], [], ls="", marker="o", ms=4, mfc="white", mec=INK2,
                        label=f"RCWA atom, fit RMS > {FIT_CUT} rad"))
    ax.legend(handles=h, frameon=False, loc="upper center", fontsize=6, ncol=2, bbox_to_anchor=(0.6, -0.2),
              columnspacing=1.0, handletextpad=0.4)

    # (b) design chart
    Ps = np.array([0.20, 0.25, 0.30])
    ws = (0.04, 0.06, 0.08, 0.10)
    line = {}
    for i, wv in enumerate(ws):
        sp = []
        for P in Ps:
            lo, hi = wv / P, 1 - wv / P
            a, b = Pm.rng("tio2", P, [("rect", (max(lo, .1), min(hi, .9))), ("ellipse", (max(lo, .1), min(hi, .9)))])
            sp.append((b - a) / C)
        line[round(wv * 1000)] = sp
        bx.plot(Ps * 1000, sp, color=BLUE[i + 1], marker="o", ms=4, label=f"{wv*1000:.0f} nm")
    meas = []
    ref = res("full-M10") / "prop-tio2-on-sio2-H1.00.json"
    if ref.exists():
        meas.append((300, 60, json.loads(ref.read_text()), ref))
    for f in sorted(res("pw").glob("*.json")) + [res("round2m10") / "prop-tio2-on-sio2-H1.00-P250-w60.json"]:
        if f.exists():
            d = json.loads(f.read_text())
            meas.append((round(d["period_um"] * 1000), round(d["min_feature_um"] * 1000), d, f))
    pts = [(P, wv, d["curve"][0]["span_fs"] / d["height_um"]) for P, wv, d, _ in meas]
    for P, wv, y in pts:
        bx.scatter(P, y, marker="D", s=26, facecolor="white", edgecolor=INK, linewidth=1.2, zorder=4)
    # labels: points at the same period closer than 0.25 fs/um share one label
    done, labs = set(), []
    for P, wv, y in sorted(pts, key=lambda t: (t[0], -t[2])):
        if (P, wv) in done:
            continue
        grp = [(w2, y2) for P2, w2, y2 in pts if P2 == P and abs(y2 - y) < 0.25 and (P2, w2) not in done]
        done |= {(P, w2) for w2, _ in grp}
        labs.append((P, float(np.mean([y2 for _, y2 in grp])), ", ".join(f"w{w2}" for w2, _ in sorted(grp)), len(grp)))
    for P, yy, txt, n in labs:  # placement: away from the model lines, which rise to the right
        top_at_P = yy >= max(y2 for P2, y2, *_ in labs if P2 == P)
        if n > 1:
            xy, ha = (0, 7), "center"          # merged label: above the pair
        elif P == min(Ps * 1000):
            xy, ha = (6, -10), "left"          # first period: below right
        elif not top_at_P and P < max(Ps * 1000):
            xy, ha = (-6, -11), "right"        # lower of a pair: below left, between the model lines
        else:
            xy, ha = (-6, -3), "right"
        bx.annotate(txt, (P, yy), textcoords="offset points", xytext=xy, fontsize=6, color=INK2, ha=ha)
    nsub = json.loads((HERE / "model" / "materials_band.json").read_text())["sio2"][f"{Pm.LAMS[0]:.6f}"][0]
    pcut = 1000 * Pm.LAMS[0] / nsub
    bx.axvline(pcut, color=INK2, lw=0.9, ls="--", zorder=1)
    bx.text(pcut - 2, 7.45, f"$\\lambda_\\mathrm{{min}}/n_\\mathrm{{SiO_2}}$ = {pcut:.0f} nm", rotation=90,
            fontsize=6, color=INK2, ha="right", va="top")
    bx.set_xlabel("lattice period P (nm)")
    bx.set_ylabel(r"span per height (fs/$\mu$m)")
    bx.set_xticks(Ps * 1000)
    bx.set_xlim(185, pcut + 12); bx.set_ylim(0, 7.6)
    bx.set_title("(b) TiO$_2$ propagation phase on SiO$_2$", color=INK, loc="left")
    hb, _ = bx.get_legend_handles_labels()
    hb.append(plt.Line2D([], [], ls="", marker="D", mfc="white", mec=INK, label=r"RCWA library, H = 1 $\mu$m"))
    bx.legend(handles=hb, frameon=False, loc="lower right", fontsize=6.5, title="w = min. feature/gap",
              title_fontsize=6.5, bbox_to_anchor=(0.93, 0.0))
    cap = ["- (a) Bloch-mode group index n_g (fundamental Gamma-point mode, model/grid_cache_M6.json via "
           "predict.curve) vs fill = square side / period, TiO2 square pillars on SiO2 at P = 200/250/300 nm; "
           "solid = fills allowed by the 60 nm minimum feature/gap rule. Dots: per-atom RCWA n_g = c tau / H of "
           "the stored H = 1 um libraries (square pillars, amplitude >= 0.30; open = phase-fit RMS > "
           f"{FIT_CUT} rad). Dashed: bulk TiO2 group index {ngb:.2f} (materials_band.json, LS slope over the band).",
           "- (a) strip: span per height = (max n_g - min n_g)/c over the allowed fills, SQUARES ONLY (as the "
           "curves): " + ", ".join(f"P {P*1000:.0f}: {v:.2f}" for P, v in arrows.items()) + " fs/um.",
           "- (b) model span per height vs P for w (minimum feature/gap) = 40-100 nm, SQUARES + CIRCLES (the "
           "predict.py set behind the registered predictions; fills clipped to the 0.10-0.90 model grid). w = 60 "
           "line: " + ", ".join(f"P {P*1000:.0f}: {v:.2f}" for P, v in zip(Ps, line[60])) + " fs/um. The (a) "
           "strip and the (b) w60 line differ only by the circular pillars; state it in the caption.",
           "- (b) diamonds: measured span/H of the H = 1 um TiO2/SiO2 libraries: "
           + ", ".join(f"P{P} w{wv} {y:.2f}" for P, wv, y in pts) + " fs/um. Points at one P within "
           "0.25 fs/um share one label.",
           f"- (b) dashed vertical: substrate-diffraction cutoff P = lambda_min / n_SiO2 = {Pm.LAMS[0]*1000:.0f} nm "
           f"/ {nsub:.4f} = {pcut:.1f} nm (n_SiO2 at {Pm.LAMS[0]*1000:.0f} nm from model/materials_band.json); "
           "at larger P the SiO2 substrate carries diffraction orders at the blue band edge.",
           "- Physics note for the text (r1-g3-freeze.md): n_g,Bloch above bulk at intermediate fill is waveguide "
           "dispersion; the turnover at high fill is the mode becoming bulk-like.",
           "- Data: " + ", ".join(rel(p) for p in used) + "; (b) diamonds: "
           + ", ".join(rel(p) for *_, p in meas) + "."]
    print("fig2: (a) strip " + ", ".join(f"{v:.2f}" for v in arrows.values()) + " fs/um; (b) w60 "
          + ", ".join(f"{v:.2f}" for v in line[60]) + f"; cutoff {pcut:.1f} nm")
    save(fig, "fig2_ng_and_span", cap)


# ------------------------------------------------------------------ supplement S1: LPA per atom
def figS1():
    """Supplement: LPA check (R1.6), supercell vs periodic delay per atom, TE and TM."""
    src = next((OUT / n for n in ("lpa-M12-cut.json", "lpa-M16.json", "lpa-M12.json")
                if (OUT / n).exists()), None)
    if src is None:
        print("figS1: no out/lpa-M16.json or lpa-M12.json yet (night1) -- skipped")
        return
    d = json.loads(src.read_text())
    groups = {"sorted": ("sorted (lens-like ramp)", "#257de0", "o"),
              "alternating": ("alternating extremes", "#f47230", "s"),
              "random": ("random orders", "#00b894", "^")}
    fig, axs = plt.subplots(1, 2, figsize=(6.0, 2.6), sharex=False, sharey=False)
    fig.subplots_adjust(wspace=0.35)
    cap = []
    for k, (ax, pol) in enumerate(zip(axs, ("TE", "TM"))):
        rr = d["results"][pol]
        lpa = np.array(rr["lpa_fs"])
        lo, hi = lpa.min() - 1, lpa.max() + 1
        ax.plot([lo, hi], [lo, hi], color=INK2, lw=0.8)
        scs, errs = [], []
        for name, r in rr.items():
            if not isinstance(r, dict):
                continue
            key = "random" if name.startswith("random") else name
            lab, c, mk = groups[key]
            ax.scatter(lpa, r["sc_fs"], s=14, marker=mk, facecolor="white", edgecolor=c,
                       linewidth=0.9, label=lab if name in ("sorted", "alternating", "random0") else None)
            scs.append(r["span_fs"]); errs.append(r["rms_err_fs"])
        ax.set_title(f"({'ab'[k]}) {pol}: periodic span {rr['lpa_span_fs']:.2f} fs\nin-supercell span "
                     f"{min(scs):.2f}-{max(scs):.2f} fs", color=INK, linespacing=1.2)
        ax.set_xlabel("periodic (LPA) delay (fs)")
        ax.set_ylabel("delay inside supercell (fs)")
        cap.append(f"- {pol}: periodic (LPA) span {rr['lpa_span_fs']:.2f} fs; in-supercell span over the "
                   f"{len(scs)} arrangements {min(scs):.2f}-{max(scs):.2f} fs; per-atom RMS error "
                   f"{min(errs):.2f}-{max(errs):.2f} fs.")
    axs[0].legend(frameon=False, fontsize=6.5, loc="upper left")
    matl = {"tio2": "TiO$_2$", "si3n4": "Si$_3$N$_4$", "gan": "GaN"}.get(d["material"], d["material"])
    fig.suptitle(f"{matl} ridges, P = {d['period_um']*1000:.0f} nm, H = {d['height_um']} $\\mu$m, "
                 f"{d['n_atoms']} atoms, M = {d['M_cell']}/cell", fontsize=7, color=INK2, y=1.07)
    cap = [f"- Supplement: per-atom group delay inside 1D supercells (cell-averaged local zero order, a "
           f"definition) vs the periodic (LPA) delay; {d['material']} ridges, P {d['period_um']*1000:.0f} nm, "
           f"H {d['height_um']} um, {d['n_atoms']} atoms, M {d['M_cell']} per cell, {d['n_band']} band points."] + cap
    cap.append(f"- Data: {rel(src)}.")
    save(fig, "figS1_lpa_check", cap)


# ------------------------------------------------------------------ fig4: lens full wave vs LPA
def fig4():
    """Lens-level LPA check (night 4, lens1d_check.py): band-resolved focal Strehl of a whole 1D TiO2 ridge lens
    solved as one RCWA supercell (full wave) vs the local periodic approximation of the same design, TE over
    TM, D = 12/18/24 um, M = 8 per cell (out/lens1d-M6.json gives the M = 6 check)."""
    src = OUT / "lens1d-M8.json"
    if not src.exists():
        print("fig4: no out/lens1d-M8.json (night 4) -- skipped")
        return
    d = json.loads(src.read_text())
    from lpa_check import band
    lams = 1000 * np.array(band(0.470, 0.670, d["n_band"]))
    fig, axs = plt.subplots(2, 1, figsize=(3.4, 4.9), sharex=True, sharey=True)
    mins = []
    for k, (ax, pol) in enumerate(zip(axs, ("TE", "TM"))):
        ap = d["results"][pol]["apertures"]
        for i, (D, r) in enumerate(sorted(ap.items(), key=lambda kv: float(kv[0]))):
            col = BLUE[2 * i]
            ax.plot(lams, r["S_lpa"], color=col, lw=1.0, ls="--", zorder=2)
            ax.plot(lams, r["S_full"], color=col, lw=1.6, marker="o", ms=2.5, zorder=3,
                    label=f"D = {float(D):.0f} $\\mu$m, band min: full {r['S_min_full']:.2f} / LPA {r['S_min_lpa']:.2f}")
            mins.append((pol, float(D), r["S_min_full"], r["S_min_lpa"]))
        ax.axhline(0.8, color=INK2, lw=0.8, ls=":", zorder=1)
        ax.set_title(f"({'ab'[k]}) {pol}", color=INK, loc="left")
        ax.set_xlim(lams[0], lams[-1])
        ax.set_ylabel("focal Strehl ratio")
        ax.legend(frameon=False, fontsize=6, loc="lower left")
    axs[1].set_xlabel("wavelength (nm)")
    axs[0].set_ylim(0.08, 1.02)
    hs = [plt.Line2D([], [], color=INK2, lw=1.6, marker="o", ms=2.5, label="full-wave RCWA (whole lens)"),
          plt.Line2D([], [], color=INK2, lw=1.0, ls="--", label="LPA (periodic atoms)")]
    fig.legend(handles=hs, loc="upper center", ncol=2, frameon=False, bbox_to_anchor=(0.5, 0.02), fontsize=6.5)
    fig.subplots_adjust(hspace=0.22)
    cap = [f"- Whole 1D lenses of {d['material']} ridges on SiO2 (substrate fixed in lens1d_check.py; propagation phase), P {d['period_um']*1000:.0f} nm, "
           f"H {d['height_um']} um, f {d['focal_um']:.2f} um, {d['n_band']} band points. The design is an LPA "
           "design (atoms picked from the periodic library); solid = the same lens solved full-wave as one RCWA "
           "supercell, dashed = the LPA prediction. The test is the full-wave - LPA difference, not the Strehl "
           "level itself. Dotted line: Strehl 0.8.",
           "- Band-minimum Strehl (full / LPA): " + "; ".join(f"{p} D {D:.0f} um {a:.2f} / {b:.2f}"
                                                            for p, D, a, b in mins) + "."]
    m6 = OUT / "lens1d-M6.json"
    if m6.exists():
        e = json.loads(m6.read_text())
        diffs = []
        for pol, rr in e["results"].items():
            for D, r in rr["apertures"].items():
                r8 = d["results"][pol]["apertures"].get(D)
                if r8 is not None:
                    diffs.append((pol, float(D), float(np.max(np.abs(np.array(r["S_full"]) - np.array(r8["S_full"]))))))
        cap.append(f"- Resolution: M {d['M_cell']} harmonics per cell; the M {e['M_cell']} run "
                   f"({rel(m6)}) agrees to max |dStrehl| "
                   + ", ".join(f"{x:.4f} ({p}, D {D:.0f} um)" for p, D, x in diffs)
                   + f" over the band (state as: M {e['M_cell']} = M {d['M_cell']} to "
                     f"{max(x for *_, x in diffs):.3f} in Strehl). figS1 uses M 12 per cell (per-atom delays, "
                     "a different quantity).")
    cap.append(f"- Data: {rel(src)}.")
    save(fig, "fig4_lens_fullwave_vs_lpa", cap)


# ------------------------------------------------------------------ fig3 / figS3 / figS4: apertures
FMARK = {"f/2": BLUE[0], "f": BLUE[2], "2f": BLUE[4]}  # ordinal blue ramp, light -> dark
COV_SETS = ("full-M10", "full", "control", "pw", "shapes", "round2m10", "round2m6", "round3m10", "round3m6")


def _lib_json(stem, M=None):
    """The library build (13-point) for a coverage stem, preferring the run with resolution M."""
    for s in COV_SETS:
        f = OUT / f"{s}-B13" / f"{stem}.json"
        if f.exists():
            d = json.loads(f.read_text())
            if M is None or d["M"] == M:
                return d
    return None


def _cov(stem, M=None, suffix=""):
    """coverage.py result for a stem at f (suffix '') or f/2 (suffix '-f0.5')."""
    for s in COV_SETS:
        f = OUT / f"coverage-{s}-B13{suffix}" / f"{stem}.json"
        if f.exists():
            d = json.loads(f.read_text())
            if M is None or d["M"] == M:
                return d
    return None


def _maxrms(stem, M):
    lib = _lib_json(stem, M)
    return max(x["fit_rms_rad"] for x in lib["atoms"] if x["amp"] >= 0.30)


def _diag(ax, lo, top, band):
    if band:
        ax.fill_between([lo, top], [lo - band, top - band], [lo + band, top + band], color=GRID, lw=0, zorder=0)
    ax.plot([lo, top], [lo, top], color=INK2, lw=0.8, zorder=1)
    ax.set_xlim(lo, top); ax.set_ylim(lo, top); ax.set_aspect("equal")


def _pb_points(DM):
    """PB libraries: (focal tag, material, D_pred, D_S, resonant, capped, stem, tau_tol).
    D_pred = d_of_tau(RCWA span + tau_tol, f'), tau_tol = tau_req(standard-picker D_S at f, f) (each library's
    own tolerance at f, taken as f-independent, as registered for #63 T4); unfloored."""
    pts, FL = [], {}
    for s in COV_SETS:
        for f in sorted((OUT / f"coverage-{s}-B13").glob("pb-*.json")):
            d = json.loads(f.read_text())
            F, stem = d["focal_um"], f.stem
            tol = DM.tau_req(d["designs"]["standard"]["d_s_contig_um"], F)
            rz = _maxrms(stem, d["M"]) > DM.RES_RMS
            FL["f"] = F
            std = d["designs"]["standard"]["d_s_contig_um"]
            pts.append(("f", d["material"], DM.d_of_tau(d["span_fs"] + tol, F),
                        d["designs"]["achromat"]["d_s_contig_um"], rz, False, stem, tol, std))
            h = _cov(stem, d["M"], "-f0.5")
            if h is not None:
                assert abs(h["span_fs"] - d["span_fs"]) < 1e-9 and abs(2 * h["focal_um"] - F) < 1e-6
                FL["f/2"] = h["focal_um"]
                pts.append(("f/2", d["material"], DM.d_of_tau(d["span_fs"] + tol, h["focal_um"]),
                            h["designs"]["achromat"]["d_s_contig_um"], rz, False, stem, tol, std))
    pl = OUT / "prop-limit.json"  # night 4: the only PB results at 2f (H 1.0 GaN, Si3N4)
    if pl.exists():
        dd = json.loads(pl.read_text())
        F1, F2 = dd["focal_um"]
        FL["2f"] = F2
        for L in dd["libraries"]:
            if not L["key"].startswith("pb-"):
                continue
            c = _cov(L["key"], L["M"])
            assert c["designs"]["achromat"]["d_s_contig_um"] == L["runs"]["picker-f1"]["d_s_um"]
            tol = DM.tau_req(c["designs"]["standard"]["d_s_contig_um"], F1)
            r2 = L["runs"]["picker-f2"]
            capped = r2["d_s_um"] >= max(x["D"] for x in r2["rows"])
            pts.append(("2f", c["material"], DM.d_of_tau(L["span_fs"] + tol, F2), r2["d_s_um"],
                        _maxrms(L["key"], L["M"]) > DM.RES_RMS, capped, L["key"], tol,
                        c["designs"]["standard"]["d_s_contig_um"]))
    return pts, FL


def _prop_points(DM):
    """Propagation-phase libraries (out/prop-limit-all.json, night 6): (tag, material, D_pred, picker D_S,
    oracle D_S, tau_tol, key), D_pred as _pb_points with the RCWA span and the library's own tau_tol at f."""
    src = OUT / "prop-limit-all.json"
    if not src.exists():
        return None, None, src
    dd = json.loads(src.read_text())
    F = dict(zip(("f", "2f"), dd["focal_um"]))
    pts = []
    for L in dd["libraries"]:
        c = _cov(L["key"], L["M"])
        assert c is not None and abs(c["span_fs"] - L["span_fs"]) < 1e-6, L["key"]
        assert c["designs"]["achromat"]["d_s_contig_um"] == L["runs"]["picker-f1"]["d_s_um"], L["key"]
        tol = DM.tau_req(c["designs"]["standard"]["d_s_contig_um"], F["f"])
        for tag, k in (("f", "1"), ("2f", "2")):
            pk, orc = L["runs"][f"picker-f{k}"], L["runs"][f"oracle-f{k}"]
            pts.append((tag, c["material"], DM.d_of_tau(L["span_fs"] + tol, F[tag]), pk["d_s_um"], orc["d_s_um"],
                        tol, L["key"], c["designs"]["standard"]["d_s_contig_um"]))
    return pts, F, src


def _t2_points():
    """The 4 registered #63 T2 libraries: (id, material, registered D_pred, measured D_S, stem)."""
    import test_round3 as T3
    r3, _ = T3.registered()
    out = []
    for i, (cfg, stem) in T3.STEM.items():
        if r3[i]["kind"] != "pb":
            continue
        cf = OUT / f"coverage-{cfg}-B13" / f"{stem}.json"
        if cf.exists():
            d = json.loads(cf.read_text())
            out.append((i, d["material"], r3[i]["d_pred"], d["designs"]["achromat"]["d_s_contig_um"], stem))
    return out, T3.DWIN


def fig3():
    """Main-text aperture figure (mock review #4): (a) PB libraries at f, (b) propagation-phase libraries at f
    and 2f, same axes. Old fig5a f/2 + 2f points -> figS3, the oracle panel -> figS4."""
    if not B13:
        print("fig3: drawn from the 13-point coverage runs only -- skipped")
        return
    import ds_model as DM
    pb, FL = _pb_points(DM)
    t2, dwin = _t2_points()
    t2stems = {s for *_, s in t2}
    pp, F, psrc = _prop_points(DM)
    sel = [p for p in pb if p[0] == "f" and p[6] not in t2stems]
    allxy = [v for p in sel for v in p[2:4]] + [v for p in t2 for v in p[2:4]] + \
        ([v for p in pp for v in p[2:4]] if pp is not None else [])
    lo, top = 8, max(56, 4 * int(np.ceil(max(allxy) / 4 + 0.1)))  # 8-56 um unless a point lies beyond
    assert min(allxy) >= lo
    fig, axs = plt.subplots(1, 2, figsize=(6.9, 3.75), sharex=True, sharey=True)
    ax = axs[0]
    _diag(ax, lo, top, dwin)
    for _, mat, x, y, rz, cap, *_ in sel:
        c, mk = MAT[mat][1], MAT[mat][2]
        ax.scatter(x, y, marker=mk, s=24, facecolor=RESGREY if rz else c, edgecolor=c if rz else "white",
                   linewidth=0.9 if rz else 0.5, zorder=3)
    ax.scatter([x for _, _, x, _, _ in t2], [y for _, _, _, y, _ in t2], marker="*", s=80, facecolor=INK,
               edgecolor="white", linewidth=0.5, zorder=5)
    tols = sorted({round(p[7], 3) for p in sel})
    tol_pb = tols[0] if len(tols) == 1 else None
    ax.text(lo + 1, top - 1, f"$\\pm${dwin:.0f} $\\mu$m", color=INK2, fontsize=6.5, va="top")
    ax.set_title("(a) PB libraries", color=INK, loc="left")
    ax.set_ylabel(r"achromat Strehl $\geq$ 0.8 aperture $D_S$ ($\mu$m)")
    tl = f"$\\tau_\\mathrm{{tol}}$ = {tol_pb:.2f} fs" if tol_pb is not None else r"$\tau_\mathrm{tol}$ per library"
    ax.set_xlabel(r"$D_\mathrm{pred} = D(\mathrm{span} + \tau_\mathrm{tol})$, " + tl + r" ($\mu$m)")
    ok = [(x, y) for _, _, x, y, rz, *_ in sel if not rz]
    e = np.array([y - x for x, y in ok])
    ax = axs[1]
    _diag(ax, lo, top, 0)
    cap_b = []
    if pp is not None:
        for tag, mat, x, y, *_ in pp:
            c, mk = MAT[mat][1], MAT[mat][2]
            ax.scatter(x, y, marker=mk, s=24, facecolor=c if tag == "f" else "white",
                       edgecolor="white" if tag == "f" else c, linewidth=0.5 if tag == "f" else 1.0, zorder=3)
        ptol = [p[5] for p in pp]
        ax.set_xlabel(r"$D_\mathrm{pred} = D(\mathrm{span} + \tau_\mathrm{tol})$, $\tau_\mathrm{tol}$ = "
                      f"{min(ptol):.2f}-{max(ptol):.2f} fs" + r" ($\mu$m)")
        for tag in ("f", "2f"):
            r = np.array([y / x for t, _, x, y, *_ in pp if t == tag])
            eo = np.array([o - y for t, _, _, y, o, *_ in pp if t == tag])
            cap_b.append(f"{tag} = {F[tag]:.2f} um: n {len(r)}, D_S / D_pred median {np.median(r):.2f} "
                         f"[{r.min():.2f}, {r.max():.2f}], oracle - picker within 2 um in "
                         f"{int(np.sum(np.abs(eo) <= 2))}/{len(eo)}")
        pstd = sorted({p[7] for p in pp})
    else:
        print("fig3: no out/prop-limit-all.json (night 6) -- panel (b) empty")
    ax.set_title("(b) propagation-phase libraries", color=INK, loc="left")
    ax.tick_params(labelleft=True)
    hs = [plt.Line2D([], [], ls="", marker="*", ms=9, mfc=INK, mec="white", label="registered #63 T2 (a priori)")]
    hs += [plt.Line2D([], [], ls="", marker=MAT[m][2], mfc=MAT[m][1], mec="white", label=MATL[m]) for m in MAT]
    hs += [plt.Line2D([], [], ls="", marker="o", mfc=RESGREY, mec=INK2, label=f"(a) atom fit RMS > {DM.RES_RMS} rad")]
    if F is not None:
        hs += [plt.Line2D([], [], ls="", marker="o", mfc=INK2, mec="white", label=f"(b) f = {F['f']:.1f} $\\mu$m"),
               plt.Line2D([], [], ls="", marker="o", mfc="white", mec=INK2, mew=1.0,
                          label=f"(b) 2f = {F['2f']:.1f} $\\mu$m")]
    fig.legend(handles=hs, frameon=False, fontsize=6.5, ncol=4, loc="upper center", bbox_to_anchor=(0.5, 0.04),
               columnspacing=1.0, handletextpad=0.3)
    fig.subplots_adjust(wspace=0.18)
    print(f"fig3: (a) PB at f non-resonant n {len(ok)}: D_S - D_pred RMS {np.sqrt(np.mean(e**2)):.1f} um, "
          f"range [{e.min():+.1f}, {e.max():+.1f}], median {np.median(e):+.1f}; T2 " +
          ", ".join(f"{i} {x:.0f}->{y:.0f}" for i, _, x, y, _ in t2) + "; (b) " + "; ".join(cap_b))
    nres = sum(1 for p in sel if p[4])
    print(f"fig3: axes {lo}-{top} um (data range {min(allxy):.1f}-{max(allxy):.1f})")
    import statistics
    from ds_b13 import rows as cov_rows, ds
    devpb = [d for d in cov_rows() if d["kind"] == "pb"]
    constD = statistics.median(ds(d, "achromat") for d in devpb)
    nconst = sum(abs(y - constD) <= dwin for _, _, _, y, _ in t2)
    stds = sorted({p[8] for p in sel})
    cap = [f"- Same axes ({lo}-{top} um) in both panels; diagonal = D_S = D_pred. D_pred = D(span + tau_tol) with "
           "c tau_req(D) = sqrt((D/2)^2 + f^2) - f (ds_model.d_of_tau, exact, unfloored); span = the library's "
           "13-point RCWA span; tau_tol = tau_req(D_S,std, f), the delay the standard picker (no delay "
           "engineering) tolerates at Strehl 0.8 on that library.",
           f"- (a) PB libraries at f = {FL['f']:.2f} um: {len(sel)} libraries (every PB library with a coverage run at "
           f"f except the 4 T2 libraries, which are the stars; {nres} with an atom phase-fit RMS > {DM.RES_RMS} rad drawn grey, post-hoc threshold), tau_tol = "
           + (f"{tol_pb:.3f} fs for all (D_S,std = {', '.join(f'{v:g}' for v in stds)} um)" if tol_pb is not None
              else "per library")
           + f". Non-resonant: D_S - D_pred RMS {np.sqrt(np.mean(e**2)):.1f} um, range [{e.min():+.1f}, "
           f"{e.max():+.1f}] um, median {np.median(e):+.1f} um.",
           f"- (a) stars: the 4 registered #63 T2 libraries at their REGISTERED D_pred (model span, not RCWA span; "
           f"floored to the 2 um grid): " + ", ".join(f"{i} D_pred {x:.0f} / D_S {y:.0f}" for i, _, x, y, _ in t2)
           + f" um; all within the registered +/-{dwin:.0f} um band (grey). Not discriminating: a constant D = "
           f"{constD:g} um (median dev PB D_S at f, n {len(devpb)}) also passes {nconst}/{len(t2)} "
           "(model/t2t4_baselines.txt). D ~ sqrt(delta tau) is known (Presutti-Monticone, "
           "Shrestha; Buisine Eq. 15); only the additive measured tau_tol is new.",
           "- (b) propagation-phase libraries, picker D_S vs the same D_pred: filled = f, open = 2f; "
           + "; ".join(cap_b) + f". tau_tol here is each library's own (D_S,std {min(pstd):g}-{max(pstd):g} um), so "
           "it is smaller than PB's: the x label states the range. D_S stays below D_pred: the library's coverage, "
           "not its span, binds (per-site oracle vs picker: figS4_prop_oracle). Text: coverage is an inference "
           "consistent with Buisine/Shrestha.",
           "- f/2 and 2f PB points: figS3_pb_focal (the sqrt(f) transfer, #63 T4).",
           _pb_eff_line(),
           f"- Data: out/coverage-{{{','.join(COV_SETS)}}}-B13/pb-*.json; {rel(psrc)}; "
           "model/predict3.txt via test_round3.registered() (T2 D_pred)."]
    save(fig, "fig3_aperture", cap)


def _pb_eff_line():
    """Caption line: PB unit-cell conversion efficiency of the fig3 (a) libraries (model/pb_efficiency.py)."""
    sys.path.insert(0, str(HERE / "model"))
    import pb_efficiency as PE
    m = sorted(r[3] for r in PE.rows())
    return (f"- PB unit-cell conversion efficiency |a_cross|^2 (band mean, atoms with amp >= {PE.THR}) of the (a) "
            f"libraries: library means {m[0]:.2f}-{m[-1]:.2f}, median {np.median(m):.2f} (n {len(m)}; "
            "model/pb_efficiency.txt). Periodic-cell value, not a lens focusing efficiency.")


def figS3():
    """Supplement: PB D_S vs D_pred at f/2, f and 2f (old fig 5a), every PB library incl. the T2 ones."""
    if not B13:
        return
    import ds_model as DM
    pts, FL = _pb_points(DM)
    fig, ax = plt.subplots(figsize=(3.4, 3.5))
    lo, top = 8, 56
    _diag(ax, lo, top, 4)
    for tag, mat, x, y, rz, cap, *_ in pts:
        c, mk = FMARK[tag], MAT[mat][2]
        ax.scatter(x, y, marker=mk, s=22, facecolor="white" if rz else c, edgecolor=c if rz else INK2,
                   linewidth=1.1 if rz else 0.4, zorder=3)
        if cap:
            ax.annotate("", xy=(x, y + 4), xytext=(x, y), arrowprops=dict(arrowstyle="-|>", color=c, lw=0.9))
    lines = []
    for tag in FMARK:
        sel = [(x, y) for t, _, x, y, rz, cap, *_ in pts if t == tag and not rz and not cap]
        if sel:
            e = np.array([y - x for x, y in sel])
            nx = sum(1 for t, _, _, _, rz, cap, *_ in pts if t == tag and (rz or cap))
            lines.append(f"{tag}: n {len(sel)} (+{nx} resonant/capped), D_S - D_pred RMS "
                         f"{np.sqrt(np.mean(e**2)):.1f} um, range [{e.min():+.1f}, {e.max():+.1f}]")
            print("figS3: " + lines[-1])
    ax.text(lo + 1, top - 1, r"$\pm$4 $\mu$m", color=INK2, fontsize=6.5, va="top")
    ax.set_xlabel(r"$D_\mathrm{pred} = D(\mathrm{span} + \tau_\mathrm{tol})$ ($\mu$m)")
    ax.set_ylabel(r"Strehl $\geq$ 0.8 aperture $D_S$ ($\mu$m)")
    ax.set_title("PB libraries at f/2, f and 2f", color=INK)
    from matplotlib.patches import Patch
    hs = [Patch(facecolor=FMARK[t], edgecolor=INK2, lw=0.4, label=f"{t} = {FL[t]:.1f} $\\mu$m")
          for t in FMARK if t in FL]
    hs += [plt.Line2D([], [], ls="", marker=r"$\uparrow$", color=INK2, label="at grid cap (lower bound)")]
    hs += [plt.Line2D([], [], ls="", marker=MAT[m][2], mfc=INK2, mec="white", label=MATL[m]) for m in MAT]
    hs += [plt.Line2D([], [], ls="", marker="o", mfc="white", mec=INK2, mew=1.1,
                      label=f"atom fit RMS > {DM.RES_RMS} rad")]
    ax.legend(handles=hs, frameon=False, fontsize=6, ncol=2, loc="upper center",
              bbox_to_anchor=(0.5, -0.16), columnspacing=0.8, handletextpad=0.3)
    import tables as TB
    import test_round3 as T3
    t4 = TB.line(TB.run_main(T3), r"T4: \d")
    cap = ["- Supplement (old fig 5a): every PB library, D_S vs D_pred at f/2, f and 2f (colour = focal length, "
           f"marker = material, open = atom fit RMS > {DM.RES_RMS} rad, arrow = D_S at the grid cap). D_pred uses "
           "each library's RCWA span and its own tau_tol at f (taken as f-independent, as registered for #63 T4).",
           "- " + "; ".join(lines) + ". n counts libraries neither resonant nor at the grid cap. At f the set is "
           "fig3 (a)'s 22 libraries plus the 4 #63 T2 libraries (here at their RCWA span, not the registered D_pred), "
           "so its n differs from fig3 (a)'s non-resonant n.",
           "- The f/2 points are the #63 T4 test; they show the sqrt(f) transfer only. Scorer (test_round3.py): '"
           + t4 + "' (see also model/t2t4_baselines.txt).",
           "- Data: out/coverage-*-B13/pb-*.json, out/coverage-*-B13-f0.5/pb-*.json, out/prop-limit.json (2f)."]
    save(fig, "figS3_pb_focal", cap)


def figS4():
    """Supplement: per-site oracle vs picker D_S, propagation-phase libraries, f and 2f (old fig 5b panel b)."""
    if not B13:
        return
    import ds_model as DM
    pp, F, src = _prop_points(DM)
    if pp is None:
        print("figS4: no out/prop-limit-all.json (night 6) -- skipped")
        return
    fig, ax = plt.subplots(figsize=(3.2, 3.3))
    lo2, top2 = 8, 34
    _diag(ax, lo2, top2, 2)
    for tag, mat, _, y, o, *_ in pp:
        c, mk = MAT[mat][1], MAT[mat][2]
        ax.scatter(y, o, marker=mk, s=24, facecolor=c if tag == "f" else "white",
                   edgecolor="white" if tag == "f" else c, linewidth=0.5 if tag == "f" else 1.0, zorder=3)
    ax.text(lo2 + 0.6, top2 - 0.6, r"$\pm$2 $\mu$m (one grid step)", color=INK2, fontsize=6, va="top")
    ax.set_xlabel(r"picker $D_S$ ($\mu$m)")
    ax.set_ylabel(r"per-site oracle $D_S$ ($\mu$m)")
    ax.set_title("Propagation phase: oracle vs picker", color=INK)
    lines = []
    for tag in ("f", "2f"):
        e = np.array([o - y for t, _, _, y, o, *_ in pp if t == tag])
        lines.append(f"{tag} = {F[tag]:.2f} um: n {len(e)}, oracle - picker [{e.min():+.1f}, {e.max():+.1f}] um, "
                     f"{int(np.sum(np.abs(e) <= 2))}/{len(e)} within one grid step")
        print("figS4: " + lines[-1])
    hs = [plt.Line2D([], [], ls="", marker="o", mfc=INK2, mec="white", label=f"f = {F['f']:.1f} $\\mu$m"),
          plt.Line2D([], [], ls="", marker="o", mfc="white", mec=INK2, mew=1.0, label=f"2f = {F['2f']:.1f} $\\mu$m")]
    hs += [plt.Line2D([], [], ls="", marker=MAT[m][2], mfc=MAT[m][1], mec="white", label=MATL[m]) for m in MAT]
    ax.legend(handles=hs, frameon=False, fontsize=6, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.16),
              columnspacing=0.8, handletextpad=0.3)
    cap = ["- Supplement (old fig 5b(b)): per-site oracle (best atom per lens site, no picker heuristics) vs the "
           "achromat picker's D_S, propagation-phase libraries; filled = f, open = 2f; grey band = one 2 um "
           "grid step.", "- " + "; ".join(lines) + ".", f"- Data: {rel(src)}."]
    save(fig, "figS4_prop_oracle", cap)


FIGURES = {"fig1": fig1, "fig2": fig2, "fig3": fig3, "fig4": fig4,
           "figS1": figS1, "figS2": figS2, "figS3": figS3, "figS4": figS4}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--only", choices=sorted(FIGURES), default=None)
    a = ap.parse_args()
    for name, fn in FIGURES.items():
        if a.only in (None, name):
            fn()
    write_captions()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
