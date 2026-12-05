"""Fourier-order convergence of the Bloch-mode group index (Laurent rule)."""
import modes
C = modes.C
for mat, P, shape, f in [("tio2", .30, "rect", .2), ("tio2", .30, "rect", .6364), ("tio2", .30, "ellipse", .6909), ("tio2", .30, "rect", .8), ("si3n4", .30, "rect", .6364)]:
    out = []
    for M in (4, 6, 9):
        t, ph, nm = modes.delay_per_um(mat, shape, f, f, P, M)
        out.append(f"M={M}: n_g={t*C:.4f}")
    print(mat, P, shape, f, "  ".join(out), flush=True)
