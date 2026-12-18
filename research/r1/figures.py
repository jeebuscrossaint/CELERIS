#!/usr/bin/env python3
"""R1 paper figures (static PDF + PNG) from the R1 outputs and the model scripts.

    python research/r1/figures.py            # all figures that have data
    python research/r1/figures.py --only fig1

Writes research/r1/out/figs/ (gitignored; the paper copies what it uses). Every figure
is regenerated from data: no number is typed in here except labels.

  fig1  span estimates vs measured RCWA span: Bloch model (development libraries faded, every
        pre-registered held-out test as a star: #57, #62, #63 T1) and the Khalilian bulk-n_g
        estimate (the Ren phase-index panel was dropped after mock review #3)
  fig2  Bloch-mode group index vs fill, TiO2 square pillars, P = 200/250/300 nm, with the
        per-atom RCWA n_g = c tau / H of the stored H = 1 um libraries, the bulk group index,
        and a span arrow per period (model n_g range over the 60 nm-rule fills)
  fig3  design chart: model span per um of height vs period for w = 40-100 nm (TiO2 prop),
        with the measured H = 1 um libraries (full-M10 P300 w60, #57 pw, #62 P250 w60)
  fig4  lens-level check: band-resolved focal Strehl of a whole 1D TiO2 ridge lens, full-wave
        RCWA vs LPA, TE and TM, D = 12/18/24 um (night 4, out/lens1d-M8.json)
  figS1 supplement: per-atom delay inside 1D supercells vs periodic (night 1/3 LPA check)
  fig5a PB libraries: D_S vs the aperture span + tolerance allows, at f/2, f and 2f
  fig5b propagation-phase libraries: D_S vs the same prediction at f and 2f (far below it),
        and the per-site oracle vs the picker (equal: the library's coverage binds)

Data: every figure reads the 13-band-point builds (out/*-B13, out/coverage-*-B13), per the
headline data rule fixed on 2026-12-07 (DEVIATIONS.md). Set B13 = False to redraw the 7-point
sensitivity versions.

Colours: validated categorical slots 1-3 (dataviz skill palette; orange/aqua are below
3:1 on white, so each material also has its own marker and a legend). Sequential
encoding for period / w uses one blue ramp, ordinal steps >= 250.
"""
import argparse
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "model"))
OUT = HERE / "out"
FIGS = OUT / "figs"
B13 = True  # 2026-12-07 rule: figures use the 13-band-point builds


def res(name):
    """Result directory for a config name, following the B13 switch."""
    return OUT / (f"{name}-B13" if B13 else name)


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
BLUE = ["#84b9f3", "#519ced", "#257de0", "#1b64be", "#0f4a96"]  # ordinal, light -> dark
INK, INK2, GRID = "#1a1a1a", "#5c5c5c", "#e6e6e6"

plt.rcParams.update({
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8, "legend.fontsize": 7,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.edgecolor": INK2, "axes.labelcolor": INK,
    "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.6, "axes.axisbelow": True, "lines.linewidth": 1.5,
    "savefig.bbox": "tight", "savefig.dpi": 300, "pdf.fonttype": 42,
})


def save(fig, name):
    FIGS.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(FIGS / f"{name}.{ext}")
    plt.close(fig)
    print(f"wrote {FIGS / name}.pdf/.png")


def _held_out():
    """Every pre-registered span prediction with a built library: (RCWA span, registered prediction).
    #57 (test57.py) and round 2 #62 (test_round2.py) and round 3 #63 T1 (test_round3.py, predict3.txt):
    predictions from the scorers (the single source), spans from the 13-point builds."""
    import test57 as T
    import test_round2 as T2
    import test_round3 as T3
    held = []
    for (P, w), (ps, _) in T.PW.items():
        f = res("pw") / f"prop-tio2-on-sio2-H1.00-P{P}-w{w}.json"
        if f.exists():
            held.append(("#57", json.loads(f.read_text())["curve"][0]["span_fs"], ps))
    for fam, ps in T.SHAPES.items():
        f = res("shapes") / f"{fam}-tio2-on-sio2-H1.00-P300-w60.json"
        if f.exists():
            held.append(("#57", json.loads(f.read_text())["curve"][0]["span_fs"], ps))
    for dname, stem, ps in T2.PRED.values():
        f = OUT / dname / f"{stem}.json"
        if f.exists():
            held.append(("#62", json.loads(f.read_text())["curve"][0]["span_fs"], ps))
    r3, _ = T3.registered()
    for i, (cfg, stem) in T3.STEM.items():
        f = OUT / f"{cfg}-B13" / f"{stem}.json"
        if f.exists() and i in r3:
            held.append(("#63", json.loads(f.read_text())["curve"][0]["span_fs"], r3[i]["span"]))
    return held


def fig1():
    import g1_baselines as G
    analyze_view()
    rec = G.records()
    panels = [("BLOCHf", "Bloch group index (this work)"),
              ("KHAL", "Bulk group index [Khalilian 2026]")]
    lim = (0, 11.5)
    held = _held_out()
    fig, axs = plt.subplots(1, 2, figsize=(5.4, 2.9), sharex=True, sharey=True)
    for ax, (col, title) in zip(axs, panels):
        x = np.linspace(*lim, 2)
        ax.fill_between(x, 0.9 * x, 1.1 * x, color=GRID, lw=0, zorder=0)
        ax.plot(x, x, color=INK2, lw=0.8, zorder=1)
        for r in rec:  # development set: faded, so the held-out stars read first
            lab, c, mk = MAT[r["mat"]]
            filled = r["kind"] == "prop"
            swap = r["cfg"] != "full"
            ax.scatter(r["meas"], r[col], s=18, marker=mk,
                       facecolor=mcolors.to_rgba(c, 0.35) if filled else "white",
                       edgecolor=mcolors.to_rgba(INK if swap else c, 0.8 if swap else 0.55),
                       linewidth=1.1 if swap else 0.8, zorder=3)
        y = np.array([r["meas"] for r in rec if r["cfg"] == "full"])
        p = np.array([r[col] for r in rec if r["cfg"] == "full"])
        rms = np.sqrt(np.mean((p - y) ** 2)); mape = 100 * np.mean(np.abs(p - y) / y)
        txt = f"development (n = {len(y)}):\nRMS {rms:.2f} fs, MAPE {mape:.0f} %"
        if col == "BLOCHf" and held:
            def hstat(sel):
                m = np.array([a for _, a, _ in sel]); q = np.array([b for _, _, b in sel])
                return len(sel), np.sqrt(np.mean((q - m) ** 2)), 100 * np.mean(np.abs(q - m) / m)
            early = [h for h in held if h[0] != "#63"]  # #57 + #62: the held-out row of the G3 freeze
            lines = []
            if early:
                lines.append("held out, #57 + #62 (n = %d):\nRMS %.2f fs, MAPE %.0f %%" % hstat(early))
            if len(early) < len(held):
                lines.append("all held out, + #63 (n = %d):\nRMS %.2f fs, MAPE %.0f %%" % hstat(held))
            txt = "\n".join(lines + [txt])
            for tag in ("#57", "#62", "#63"):
                sel = [h for h in held if h[0] == tag]
                if sel:
                    print(f"fig1: held-out {tag}: n %d, RMS %.3f fs, MAPE %.1f %%" % hstat(sel))
            for tag, fc, ec in (("#57", INK, "white"), ("#62", INK, "white"), ("#63", "white", INK)):
                sel = [h for h in held if h[0] == tag]
                if sel:
                    ax.scatter([a for _, a, _ in sel], [b for _, _, b in sel], marker="*", s=95,
                               facecolor=fc, edgecolor=ec, linewidth=0.6 if fc == INK else 0.9, zorder=6)
        ax.text(0.04, 0.97, txt, transform=ax.transAxes, va="top", ha="left", color=INK, fontsize=6.5,
                linespacing=1.15)
        ax.set_title(title, color=INK)
        ax.set_xlim(lim); ax.set_ylim(lim); ax.set_aspect("equal")
        ax.set_xlabel("RCWA library span (fs)")
    axs[0].set_ylabel("estimated span (fs)")
    hs = [plt.Line2D([], [], ls="", marker="*", ms=10, mfc=INK, mec="white",
                     label="pre-registered test, #57 / #62"),
          plt.Line2D([], [], ls="", marker="*", ms=10, mfc="white", mec=INK, mew=0.9,
                     label="pre-registered test, #63 T1")]
    hs += [plt.Line2D([], [], ls="", marker=MAT[m][2], color=MAT[m][1], label=MAT[m][0]) for m in MAT]
    hs += [plt.Line2D([], [], ls="", marker="o", color=INK2, label="propagation phase"),
           plt.Line2D([], [], ls="", marker="o", mfc="white", color=INK2, label="PB"),
           plt.Line2D([], [], ls="", marker="o", mfc="none", mec=INK, mew=1.1, label="substrate swap")]
    fig.legend(handles=hs, loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(0.5, -0.14),
               columnspacing=1.0, handletextpad=0.3)
    save(fig, "fig1_estimates_vs_rcwa")


# Stored H = 1 um TiO2/SiO2 propagation-phase libraries, 13 band points, M = 10, w = 60 nm, one per period.
FIG2_LIBS = {0.20: ("pw", "prop-tio2-on-sio2-H1.00-P200-w60"),
             0.25: ("round2m10", "prop-tio2-on-sio2-H1.00-P250-w60"),
             0.30: ("full-M10", "prop-tio2-on-sio2-H1.00")}
FIT_CUT = 0.45  # rad: phase-fit RMS above which an atom's delay is not a clean linear-phase delay


def fig2():
    import predict as Pm
    C = Pm.C
    w = 0.06
    fig, ax = plt.subplots(figsize=(3.4, 2.6))
    xa = {0.20: 0.955, 0.25: 1.005, 0.30: 1.055}  # span-arrow positions, right of the fill axis
    for i, P in enumerate((0.20, 0.25, 0.30)):
        f, g = Pm.curve("tio2", P, "rect")
        ok = (f >= w / P - 1e-9) & (f <= 1 - w / P + 1e-9)
        col = BLUE[2 * i]
        ax.plot(f, g, color=col, lw=0.8, ls=":", zorder=2)
        ax.plot(f[ok], g[ok], color=col, lw=1.8, zorder=3, label=f"P = {P*1000:.0f} nm")
        # per-atom RCWA group index of the stored library's square pillars: n_g = c tau / H
        cfg, stem = FIG2_LIBS[P]
        lf = res(cfg) / f"{stem}.json"
        if lf.exists():
            d = json.loads(lf.read_text())
            H = d["height_um"]
            at = [a for a in d["atoms"] if a["shape"] == "Rectangle" and a["amp"] >= 0.30]
            fx = np.array([a["fill_x"] for a in at]); ngr = np.array([C * a["gd_fs"] / H for a in at])
            bad = np.array([a["fit_rms_rad"] > FIT_CUT for a in at])
            ax.scatter(fx[~bad], ngr[~bad], s=13, marker="o", facecolor=col, edgecolor="white",
                       linewidth=0.4, zorder=4)
            ax.scatter(fx[bad], ngr[bad], s=13, marker="o", facecolor="white", edgecolor=col,
                       linewidth=1.0, zorder=4)
        else:
            print(f"fig2: {lf} missing -- no RCWA atoms for P {P}")
        lo, hi = Pm.rng("tio2", P, [("rect", (w / P, 1 - w / P))])
        ax.annotate("", xy=(xa[P], hi), xytext=(xa[P], lo), annotation_clip=False,
                    arrowprops=dict(arrowstyle="<->", color=col, lw=1.1, shrinkA=0, shrinkB=0))
        ax.text(xa[P] + 0.008, hi + 0.03, f"{(hi - lo) / C:.1f}", color=INK, fontsize=6.5,
                ha="center", va="bottom")
    ax.text(xa[0.25], 3.42, "span/H\n(fs/$\\mu$m)", color=INK2, fontsize=6, ha="center", va="bottom",
            linespacing=1.0)
    lams = Pm.LAMS
    om = 2 * np.pi * C / np.array(lams)
    ph = 2 * np.pi / np.array(lams) * np.array([Pm.MAT["tio2"][f"{l:.6f}"][0] for l in lams])
    x = om - om.mean()
    ngb = float(np.dot(x, ph - ph.mean()) / np.dot(x, x)) * C
    ax.plot([0.08, 0.92], [ngb, ngb], color=INK2, lw=1.0, ls="--", zorder=1)  # stops before the arrows
    ax.text(0.11, ngb + 0.04, f"bulk TiO$_2$ $n_g$ = {ngb:.2f}", color=INK2, fontsize=7, va="bottom")
    ax.set_xlabel("fill factor (square pillar)")
    ax.set_ylabel("group index $n_g$")
    ax.set_xlim(0.08, 1.08)
    ax.set_xticks([0.2, 0.4, 0.6, 0.8])
    ax.set_ylim(0.9, 3.75)
    h, _ = ax.get_legend_handles_labels()
    h.append(plt.Line2D([], [], color=INK2, lw=0.8, ls=":", label="outside 60 nm feature/gap"))
    h.append(plt.Line2D([], [], color=INK2, lw=1.8, label="Bloch model"))
    h.append(plt.Line2D([], [], ls="", marker="o", ms=4, mfc=INK2, mec="white", label=r"RCWA atom, $c\tau/H$"))
    h.append(plt.Line2D([], [], ls="", marker="o", ms=4, mfc="white", mec=INK2,
                        label=f"RCWA atom, fit RMS > {FIT_CUT} rad"))
    ax.legend(handles=h, frameon=False, loc="upper center", fontsize=6, ncol=2, bbox_to_anchor=(0.5, -0.2),
              columnspacing=1.0, handletextpad=0.4)
    save(fig, "fig2_ng_vs_fill")


def fig3():
    """Design chart, y = span per um of height (fs/um): span = H (n_g,max - n_g,min) / c over the
    fabricable fills (square + circular pillars, as predict.py), the quantity the model predicts and
    fig 1 tests. D_max is not used: it depends on f and on the picker's tolerance, and for these
    propagation-phase libraries the aperture is coverage-bound, not span-bound (fig 5b)."""
    import predict as Pm
    C = Pm.C
    Ps = np.array([0.20, 0.25, 0.30])
    fig, ax = plt.subplots(figsize=(3.4, 2.5))
    ws = (0.04, 0.06, 0.08, 0.10)
    for i, w in enumerate(ws):
        sp = []
        for P in Ps:
            lo, hi = w / P, 1 - w / P
            a, b = Pm.rng("tio2", P, [("rect", (max(lo, .1), min(hi, .9))),
                                       ("ellipse", (max(lo, .1), min(hi, .9)))])
            sp.append((b - a) / C)
        ax.plot(Ps * 1000, sp, color=BLUE[i + 1], marker="o", ms=4, label=f"w = {w*1000:.0f} nm")
    meas = []
    ref = res("full-M10") / "prop-tio2-on-sio2-H1.00.json"
    if ref.exists():
        meas.append((300, 60, json.loads(ref.read_text())))
    for f in sorted(res("pw").glob("*.json")) + [res("round2m10") / "prop-tio2-on-sio2-H1.00-P250-w60.json"]:
        if f.exists():
            d = json.loads(f.read_text())
            meas.append((round(d["period_um"] * 1000), round(d["min_feature_um"] * 1000), d))
    yv = {id(d): d["curve"][0]["span_fs"] / d["height_um"] for _, _, d in meas}
    for P, w, d in meas:
        y = yv[id(d)]
        ax.scatter(P, y, marker="D", s=26, facecolor="white", edgecolor=INK, linewidth=1.2, zorder=4)
        # Points closer than 0.25 fs/um at the same period: the upper label goes up, the lower one down.
        near = [yv[id(d2)] for P2, w2, d2 in meas if P2 == P and w2 != w and abs(yv[id(d2)] - y) < 0.25]
        dy = -3 if not near else (2 if y >= max(near) else -9)
        ax.annotate(f"w{w}", (P, y), textcoords="offset points", xytext=(5, dy), fontsize=6, color=INK2)
    ax.set_xlabel("lattice period P (nm)")
    ax.set_ylabel(r"span per height (fs/$\mu$m)")
    ax.set_xticks(Ps * 1000)
    ax.set_xlim(190, 318); ax.set_ylim(0, 7.6)
    h, l = ax.get_legend_handles_labels()
    h.append(plt.Line2D([], [], ls="", marker="D", mfc="white", mec=INK, label=r"RCWA library, H = 1 $\mu$m"))
    ax.legend(handles=h, frameon=False, loc="lower right", fontsize=6.5)
    save(fig, "fig3_design_chart")


def figS1():
    """Supplement (was fig 4): LPA check (R1.6), supercell vs periodic delay per atom, TE and TM."""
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
    for ax, pol in zip(axs, ("TE", "TM")):
        res = d["results"][pol]
        lpa = np.array(res["lpa_fs"])
        lo, hi = lpa.min() - 1, lpa.max() + 1
        ax.plot([lo, hi], [lo, hi], color=INK2, lw=0.8)
        for name, r in res.items():
            if not isinstance(r, dict):
                continue
            key = "random" if name.startswith("random") else name
            lab, c, mk = groups[key]
            ax.scatter(lpa, r["sc_fs"], s=14, marker=mk, facecolor="white", edgecolor=c,
                       linewidth=0.9, label=lab if name in ("sorted", "alternating", "random0") else None)
        ax.set_title(f"{pol}: LPA span {res['lpa_span_fs']:.2f} fs", color=INK)
        ax.set_xlabel("periodic (LPA) delay (fs)")
        ax.set_ylabel("delay inside supercell (fs)")
    axs[0].legend(frameon=False, fontsize=6.5, loc="upper left")
    matl = {"tio2": "TiO$_2$", "si3n4": "Si$_3$N$_4$", "gan": "GaN"}.get(d["material"], d["material"])
    fig.suptitle(f"{matl} ridges, P = {d['period_um']*1000:.0f} nm, H = {d['height_um']} $\\mu$m, "
                 f"{d['n_atoms']} atoms, M = {d['M_cell']}/cell", fontsize=7, color=INK2, y=1.02)
    save(fig, "figS1_lpa_check")


def fig4():
    """Lens-level LPA check (night 4, lens1d_check.py): band-resolved focal Strehl of a whole 1D TiO2
    ridge lens solved as one RCWA supercell (full wave) vs the local periodic approximation of the same
    design, TE and TM, D = 12/18/24 um. M = 8 per cell (M = 6 agrees to 0.001 at D = 12 um)."""
    src = OUT / "lens1d-M8.json"
    if not src.exists():
        print("fig4: no out/lens1d-M8.json (night 4) -- skipped")
        return
    d = json.loads(src.read_text())
    from lpa_check import band
    lams = 1000 * np.array(band(0.470, 0.670, d["n_band"]))
    fig, axs = plt.subplots(1, 2, figsize=(6.0, 2.7), sharey=True)
    for ax, pol in zip(axs, ("TE", "TM")):
        ap = d["results"][pol]["apertures"]
        for i, (D, r) in enumerate(sorted(ap.items(), key=lambda kv: float(kv[0]))):
            col = BLUE[2 * i]
            ax.plot(lams, r["S_lpa"], color=col, lw=1.0, ls="--", zorder=2)
            ax.plot(lams, r["S_full"], color=col, lw=1.6, marker="o", ms=2.5, zorder=3,
                    label=f"D = {float(D):.0f} $\\mu$m: min {r['S_min_full']:.2f} vs {r['S_min_lpa']:.2f}")
        ax.axhline(0.8, color=INK2, lw=0.8, ls=":", zorder=1)
        ax.set_title(f"{pol}", color=INK)
        ax.set_xlabel("wavelength (nm)")
        ax.set_xlim(lams[0], lams[-1])
        ax.legend(frameon=False, fontsize=6, loc="lower left", title="full wave vs LPA, band min",
                  title_fontsize=6)
    axs[0].set_ylabel("focal Strehl ratio")
    axs[0].set_ylim(0.08, 1.02)
    hs = [plt.Line2D([], [], color=INK2, lw=1.6, marker="o", ms=2.5, label="full-wave RCWA (whole lens)"),
          plt.Line2D([], [], color=INK2, lw=1.0, ls="--", label="LPA (periodic atoms)")]
    fig.legend(handles=hs, loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(0.5, -0.13))
    matl = {"tio2": "TiO$_2$", "si3n4": "Si$_3$N$_4$", "gan": "GaN"}.get(d["material"], d["material"])
    fig.suptitle(f"{matl} ridges on SiO$_2$, P = {d['period_um']*1000:.0f} nm, H = {d['height_um']} $\\mu$m, "
                 f"f = {d['focal_um']:.1f} $\\mu$m, M = {d['M_cell']}/cell", fontsize=7, color=INK2, y=1.02)
    save(fig, "fig4_lens_fullwave_vs_lpa")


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


def _fig5_axes(ax, lo, top, band):
    ax.fill_between([lo, top], [lo - band, top - band], [lo + band, top + band], color=GRID, lw=0, zorder=0)
    ax.plot([lo, top], [lo, top], color=INK2, lw=0.8, zorder=1)
    ax.set_xlim(lo, top); ax.set_ylim(lo, top); ax.set_aspect("equal")


def fig5():
    """Fig 5 split (mock review #3): (a) PB libraries, span + tolerance -> D_S at f/2, f, 2f; (b) prop
    libraries, the same prediction at f and 2f (D_S far below it) and oracle vs picker (coverage binds).
    D_pred = d_of_tau(span + tau_tol, f'), tau_tol = tau_req(D_S,std(f), f) (each library's own
    standard-picker tolerance at f, taken as f-independent, as registered for #63 T4); unfloored."""
    if not B13:
        print("fig5: drawn from the 13-point coverage runs only -- skipped")
        return
    import ds_model as DM
    fig5a(DM)
    fig5b(DM)


def fig5a(DM):
    MATL = {"tio2": "TiO$_2$", "si3n4": "Si$_3$N$_4$", "gan": "GaN"}
    pts = []  # (focal tag, material, D_pred, D_S, resonant, lower bound)
    FL = {}  # focal tag -> focal length (um), from the result files
    for s in COV_SETS:
        for f in sorted((OUT / f"coverage-{s}-B13").glob("pb-*.json")):
            d = json.loads(f.read_text())
            F, stem = d["focal_um"], f.stem
            tol = DM.tau_req(d["designs"]["standard"]["d_s_contig_um"], F)
            rz = _maxrms(stem, d["M"]) > DM.RES_RMS
            FL["f"] = F
            pts.append(("f", d["material"], DM.d_of_tau(d["span_fs"] + tol, F),
                        d["designs"]["achromat"]["d_s_contig_um"], rz, False))
            h = _cov(stem, d["M"], "-f0.5")
            if h is not None:
                assert abs(h["span_fs"] - d["span_fs"]) < 1e-9 and abs(2 * h["focal_um"] - F) < 1e-6
                FL["f/2"] = h["focal_um"]
                pts.append(("f/2", d["material"], DM.d_of_tau(d["span_fs"] + tol, h["focal_um"]),
                            h["designs"]["achromat"]["d_s_contig_um"], rz, False))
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
                        _maxrms(L["key"], L["M"]) > DM.RES_RMS, capped))
    fig, ax = plt.subplots(figsize=(3.4, 3.5))
    lo, top = 8, 56
    _fig5_axes(ax, lo, top, 4)
    for tag, mat, x, y, rz, cap in pts:
        c, mk = FMARK[tag], MAT[mat][2]
        ax.scatter(x, y, marker=mk, s=22, facecolor="white" if rz else c,
                   edgecolor=c if rz else (BLUE[2] if tag == "f/2" else "white"),
                   linewidth=1.1 if rz else 0.5, zorder=3)
        if cap:
            ax.annotate("", xy=(x, y + 4), xytext=(x, y), arrowprops=dict(arrowstyle="-|>", color=c, lw=0.9))
    for tag in FMARK:
        sel = [(x, y) for t, _, x, y, rz, cap in pts if t == tag and not rz and not cap]
        if sel:
            e = np.array([y - x for x, y in sel])
            print(f"fig5a: {tag}: n {len(sel)} (+{sum(1 for t, *_, rz, cap in pts if t == tag and (rz or cap))} "
                  f"resonant/capped), D_S - D_pred RMS {np.sqrt(np.mean(e**2)):.1f} um, "
                  f"range [{e.min():+.1f}, {e.max():+.1f}]")
    ax.text(lo + 1, top - 1, r"$\pm$4 $\mu$m (registered window)", color=INK2, fontsize=6, va="top")
    ax.set_xlabel(r"aperture allowed by span + tolerance ($\mu$m)")
    ax.set_ylabel(r"Strehl $\geq$ 0.8 aperture $D_S$ ($\mu$m)")
    ax.set_title("PB libraries", color=INK)
    hs = [plt.Line2D([], [], ls="", marker="s", ms=5, mfc=FMARK[t], mec=BLUE[2] if t == "f/2" else "white",
                     label=f"{t} = {FL[t]:.1f} $\\mu$m") for t in FMARK if t in FL]
    hs += [plt.Line2D([], [], ls="", marker=r"$\uparrow$", color=INK2, label="at grid cap (lower bound)")]
    hs += [plt.Line2D([], [], ls="", marker=MAT[m][2], mfc=INK2, mec="white", label=MATL[m]) for m in MAT]
    hs += [plt.Line2D([], [], ls="", marker="o", mfc="white", mec=INK2, mew=1.1,
                      label=f"atom fit RMS > {DM.RES_RMS} rad")]
    ax.legend(handles=hs, frameon=False, fontsize=6, ncol=2, loc="upper center",
              bbox_to_anchor=(0.5, -0.16), columnspacing=0.8, handletextpad=0.3)
    save(fig, "fig5a_pb_aperture")


def fig5b(DM):
    MATL = {"tio2": "TiO$_2$", "si3n4": "Si$_3$N$_4$", "gan": "GaN"}
    src = OUT / "prop-limit-all.json"
    if not src.exists():
        print("fig5b: no out/prop-limit-all.json (night 6) -- skipped")
        return
    dd = json.loads(src.read_text())
    F = dict(zip(("f", "2f"), dd["focal_um"]))
    pts = []  # (focal tag, material, D_pred, picker D_S, oracle D_S, coverage at D_S)
    for L in dd["libraries"]:
        c = _cov(L["key"], L["M"])
        assert c is not None and abs(c["span_fs"] - L["span_fs"]) < 1e-6, L["key"]
        assert c["designs"]["achromat"]["d_s_contig_um"] == L["runs"]["picker-f1"]["d_s_um"], L["key"]
        tol = DM.tau_req(c["designs"]["standard"]["d_s_contig_um"], F["f"])
        for tag, k in (("f", "1"), ("2f", "2")):
            pk, orc = L["runs"][f"picker-f{k}"], L["runs"][f"oracle-f{k}"]
            pts.append((tag, c["material"], DM.d_of_tau(L["span_fs"] + tol, F[tag]), pk["d_s_um"], orc["d_s_um"]))
    fig, axs = plt.subplots(1, 2, figsize=(6.4, 3.4))
    lo, top = 4, 56
    ax = axs[0]
    _fig5_axes(ax, lo, top, 0)
    for tag, mat, x, y, _ in pts:
        ax.scatter(x, y, marker=MAT[mat][2], s=22, facecolor=mcolors.to_rgba(FMARK[tag], 0.85),
                   edgecolor="white", linewidth=0.5, zorder=3)
    ax.set_xlabel(r"aperture allowed by span + tolerance ($\mu$m)")
    ax.set_ylabel(r"picker $D_S$ ($\mu$m)")
    ax.set_title("(a) propagation phase: span does not bind", color=INK)
    ax = axs[1]
    lo2, top2 = 8, 34
    _fig5_axes(ax, lo2, top2, 2)
    for tag, mat, _, y, o in pts:
        ax.scatter(y, o, marker=MAT[mat][2], s=22, facecolor=mcolors.to_rgba(FMARK[tag], 0.6),
                   edgecolor="white", linewidth=0.5, zorder=3)
    ax.text(lo2 + 0.6, top2 - 0.6, r"$\pm$2 $\mu$m (one grid step)", color=INK2, fontsize=6, va="top")
    ax.set_xlabel(r"picker $D_S$ ($\mu$m)")
    ax.set_ylabel(r"per-site oracle $D_S$ ($\mu$m)")
    ax.set_title("(b) oracle = picker: the library binds", color=INK)
    for tag in ("f", "2f"):
        e = np.array([o - y for t, _, _, y, o in pts if t == tag])
        r = np.array([y / x for t, _, x, y, _ in pts if t == tag])
        print(f"fig5b: {tag}: n {len(e)}, D_S / D_pred median {np.median(r):.2f} [{r.min():.2f}, {r.max():.2f}], "
              f"oracle - picker [{e.min():+.1f}, {e.max():+.1f}] um")
    hs = [plt.Line2D([], [], ls="", marker="s", ms=5, mfc=FMARK[t], mec="white",
                     label=f"{t} = {F[t]:.1f} $\\mu$m") for t in ("f", "2f")]
    hs += [plt.Line2D([], [], ls="", marker=MAT[m][2], mfc=INK2, mec="white", label=MATL[m]) for m in MAT]
    fig.legend(handles=hs, frameon=False, fontsize=6.5, ncol=5, loc="lower center",
               bbox_to_anchor=(0.5, -0.04), columnspacing=1.0, handletextpad=0.3)
    fig.subplots_adjust(wspace=0.35)
    save(fig, "fig5b_prop_coverage")


FIGURES = {"fig1": fig1, "fig2": fig2, "fig3": fig3, "fig4": fig4, "fig5": fig5, "figS1": figS1}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--only", choices=sorted(FIGURES), default=None)
    a = ap.parse_args()
    for name, fn in FIGURES.items():
        if a.only in (None, name):
            fn()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
