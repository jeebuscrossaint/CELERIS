"""R1.9 external check (2026-12-05, not pre-registered; logged in DEVIATIONS.md):
the zero-parameter Bloch-mode model against numbers PUBLISHED by others.

Khalilian et al., arXiv 2611.40198v1 (2026-11-30), RCWA of TiO2 (ALD) pillars, h = 600 nm,
square lattice p = 400 nm, on silica, PB, 470-670 nm. Their published numbers used here:
  - bulk group index of their TiO2 at 570 nm: n_g = 2.79 -> "ceiling" (h/c)(n_g - 1) ~ 3.6 fs (Eq. 6)
  - longest certified delays: 6.083 fs (standard library), 6.12 fs (expanded),
    6.29 fs (single smooth pillar, exploratory); h/c = 2.0 fs, so n_g ~ 3.04-3.14
  - certified cells span n_g = 1.52-3.06 (campaign) and 1.43-3.17 (exploratory)
The model is evaluated at THEIR period and height with OUR TiO2 dispersion (celeris.materials),
so a small material offset is expected; the bulk n_g of both materials is printed.

Run: LD_LIBRARY_PATH=... python research/r1/model/r19_external.py
"""
import math
import numpy as np
import modes

C = modes.C
LAMS = modes.band()
H = 0.600
H_OVER_C = H / C  # fs


def bulk_ng(mat):
    om = [2 * math.pi * C / l for l in LAMS]
    ph = [2 * math.pi / l * math.sqrt(modes.eps_of(mat, l).real) for l in LAMS]
    return modes.lstsq_slope(om, ph) * C


def ng(shape, fx, fy, P, pol):
    t, _, nm = modes.delay_per_um("tio2", shape, fx, fy, P, 6, pol)
    return t * C, nm


def main():
    print(f"bulk n_g (LS over 470-670 nm): ours {bulk_ng('tio2'):.3f}   Khalilian (ALD, at 570 nm) 2.79")
    print(f"h/c = {H_OVER_C:.3f} fs\n")
    for P in (0.40, 0.30):
        w = 0.05  # their narrowest fins are 50 nm; gaps >= 60 nm
        fills = np.round(np.arange(w / P, 1 - 0.06 / P + 1e-9, 0.025), 4)
        rows = []
        for f in fills:
            for shape in ("rect", "ellipse"):
                gx, nx = ng(shape, f, f, P, "x")
                rows.append((gx, shape, f, f, nx))
        # PB-style rectangles: tau = (tau_x + tau_y)/2
        for fx in fills[::2]:
            for fy in fills[::2]:
                if fx < fy:
                    gx, _ = ng("rect", fx, fy, P, "x")
                    gy, _ = ng("rect", fx, fy, P, "y")
                    rows.append((0.5 * (gx + gy), "rect-PB", fx, fy, 0))
        rows.sort()
        lo, hi = rows[0], rows[-1]
        print(f"P = {P*1000:.0f} nm, fills {fills[0]:.3f}-{fills[-1]:.3f} ({len(rows)} atoms):")
        print(f"  model n_g range {lo[0]:.3f} ({lo[1]} {lo[2]:.2f}x{lo[3]:.2f}) .. "
              f"{hi[0]:.3f} ({hi[1]} {hi[2]:.2f}x{hi[3]:.2f})")
        print(f"  model delays at h = 600 nm: {H_OVER_C*lo[0]:.2f} .. {H_OVER_C*hi[0]:.2f} fs, "
              f"span {H_OVER_C*(hi[0]-lo[0]):.2f} fs")
        top = sorted(rows, reverse=True)[:5]
        print("  top-5 n_g atoms: " + ", ".join(f"{r[0]:.3f} {r[1]} {r[2]:.2f}x{r[3]:.2f}" for r in top))
    print("\nKhalilian published (P = 400 nm): longest delays 6.083 / 6.12 / 6.29 fs "
          "(n_g 3.04 / 3.06 / 3.14); certified n_g 1.43-3.17; bulk ceiling 3.6 fs span")


if __name__ == "__main__":
    main()
