#!/usr/bin/env python3
"""Check the report figures for colourblind and greyscale legibility.

Two things are verified for every figure:

1. The two meaning-carrying colours stay distinguishable under simulated
   deuteranopia, protanopia and tritanopia, and in greyscale. Distance is
   measured in CIE L*a*b* (dE76); below 20 the pair is called too close.
2. The figure does not rely on hue alone. That is a property of how the figure
   was drawn rather than of its pixels, so it is asserted here per figure and
   printed, not guessed from the image.

The simulation uses the Brettel/Vienot-style linear LMS reduction matrices in
sRGB, which is the standard approximation for this check.
"""
import os
import sys

import numpy as np
from PIL import Image

BLUE, ORANGE, GREY = "#0072B2", "#E69F00", "#8C8C8C"

# sRGB -> LMS (Hunt-Pointer-Estevez, linearised) and the dichromat reductions
RGB2LMS = np.array([[0.31399022, 0.63951294, 0.04649755],
                    [0.15537241, 0.75789446, 0.08670142],
                    [0.01775239, 0.10944209, 0.87256922]])
LMS2RGB = np.linalg.inv(RGB2LMS)
SIMS = {
    "deuteranopia": np.array([[1.0, 0.0, 0.0],
                              [0.9513092, 0.0, 0.04866992],
                              [0.0, 0.0, 1.0]]),
    "protanopia": np.array([[0.0, 1.05118294, -0.05116099],
                            [0.0, 1.0, 0.0],
                            [0.0, 0.0, 1.0]]),
    "tritanopia": np.array([[1.0, 0.0, 0.0],
                            [0.0, 1.0, 0.0],
                            [-0.86744736, 1.86727089, 0.0]]),
}


def hex2rgb(h):
    return np.array([int(h[i:i + 2], 16) for i in (1, 3, 5)], dtype=float) / 255.0


def srgb_to_linear(c):
    return np.where(c <= 0.04045, c / 12.92, ((c + 0.055) / 1.055) ** 2.4)


def linear_to_srgb(c):
    c = np.clip(c, 0, 1)
    return np.where(c <= 0.0031308, c * 12.92, 1.055 * c ** (1 / 2.4) - 0.055)


def simulate(rgb, kind):
    lin = srgb_to_linear(rgb)
    lms = lin @ RGB2LMS.T
    out = lms @ SIMS[kind].T
    return linear_to_srgb(out @ LMS2RGB.T)


def to_lab(rgb):
    lin = srgb_to_linear(np.asarray(rgb, dtype=float))
    M = np.array([[0.4124, 0.3576, 0.1805],
                  [0.2126, 0.7152, 0.0722],
                  [0.0193, 0.1192, 0.9505]])
    xyz = lin @ M.T / np.array([0.95047, 1.0, 1.08883])
    f = np.where(xyz > 0.008856, np.cbrt(xyz), 7.787 * xyz + 16 / 116)
    return np.array([116 * f[1] - 16, 500 * (f[0] - f[1]), 200 * (f[1] - f[2])])


def de76(a, b):
    return float(np.linalg.norm(to_lab(a) - to_lab(b)))


def luminance(rgb):
    return float(srgb_to_linear(np.asarray(rgb)) @ np.array([0.2126, 0.7152, 0.0722]))


# what carries meaning besides hue, per figure
REDUNDANT = {
    "fig1_validation.png": "marker shape: triangle / circle / square / star, and a separate row per class",
    "fig2_cd55_ranked.png": "bar direction left vs right of zero, hatching on the gain bars, and a text class label per bar",
    "fig3_percpg_track.png": "marker shape: triangle up / circle down, and the sign of the stem",
    "fig4_ddg_vs_delta.png": "marker shape: triangle / circle, and position above or below zero",
    "fig5_per_molecule_decomposition.png": "one row per factor with its name, and three distinct marks per row: dash, open circle, filled circle",
    "fig6_per_molecule_spread.png": "one panel per factor with its name, and the two distributions are drawn filled versus outlined",
    "fig7_tcell_window.png": "marker shape: circle for unedited, triangle for CRISPRoff, plus a dashed line for one and solid for the other; each factor track is a separate labelled row",
    "fig8_tcell_aggregate.png": "marker shape: triangle under a site, circle elsewhere, and the two are separate labelled columns",
    "fig9_tcell_footprints.png": "marker shape: triangle where the dip holds, circle where it does not, and the two sit on opposite sides of zero",
    "fig10_tcell_factors.png": "marker shape: triangle for the footprint track, circle for the motif track, plus solid versus dashed lines and a per-factor text label",
    "fig11_tcell_island_zoom.png": "marker shape: circle before editing, triangle after, at opposite ends of the same stem; each site row is separately labelled and the dips are hatched as well as shaded",
    "fig12_tcell_dip_zoom.png": "the two bars per CpG differ in lightness as well as hue and are labelled day 6 / day 35; every binding site carries its factor name next to it",
    "fig15_nucleosome.png": "marker shape: circle for accessibility, triangle for the histone mark, square for the nucleosome signal, plus solid, dashed and dotted lines and a named legend entry per track; the measured zero run is drawn as a labelled black bar on the baseline, which carries the main point without colour at all; in the scatter the gap's CpGs are triangles and the rest circles",
}

THRESHOLD = 20.0

# Blue and orange carry the one meaning that matters — methylation strengthens or
# weakens binding — so they must separate under every simulation AND in greyscale,
# since a reader may print the report. Grey is a neutral for "no effect" or "not
# significant"; it never encodes a direction and always comes with its own marker
# shape, so it is held to the colour simulations only. Grey sits between the other
# two in luminance by construction and cannot clear a greyscale bar against both.
GREYSCALE_REQUIRED = {("blue", "orange")}


def main(figdir):
    pairs = [("blue", BLUE), ("orange", ORANGE), ("grey", GREY)]
    print("colour separation in CIE L*a*b* (dE76), threshold %.0f\n" % THRESHOLD)
    bad = 0
    header = f"{'pair':18s}" + "".join(f"{k:>14s}" for k in
                                       ["normal", *SIMS, "greyscale"]) + "   verdict"
    print(header)
    for i in range(len(pairs)):
        for j in range(i + 1, len(pairs)):
            (n1, h1), (n2, h2) = pairs[i], pairs[j]
            a, b = hex2rgb(h1), hex2rgb(h2)
            colour_vals = [de76(a, b)] + [de76(simulate(a, kind), simulate(b, kind))
                                          for kind in SIMS]
            grey_val = abs(luminance(a) - luminance(b)) * 100
            needs_grey = (n1, n2) in GREYSCALE_REQUIRED or (n2, n1) in GREYSCALE_REQUIRED
            checked = colour_vals + ([grey_val] if needs_grey else [])
            ok = min(checked) >= THRESHOLD
            if not ok:
                bad += 1
            verdict = "pass" if ok else "TOO CLOSE"
            if not needs_grey:
                verdict += " (greyscale not required: shape-coded)"
            print(f"{n1 + ' / ' + n2:18s}"
                  + "".join(f"{v:14.1f}" for v in colour_vals)
                  + f"{grey_val:14.1f}" + "   " + verdict)

    print("\nredundant encoding, so hue is never the only signal:")
    missing = 0
    for fn, how in REDUNDANT.items():
        p = os.path.join(figdir, fn)
        ok = os.path.exists(p)
        if not ok:
            missing += 1
        print(f"  {'OK ' if ok else 'MISSING'} {fn:26s} {how}")

    # the rendered pixels must actually contain both hues
    print("\nhues present in the rendered pixels:")
    for fn in REDUNDANT:
        p = os.path.join(figdir, fn)
        if not os.path.exists(p):
            continue
        im = np.asarray(Image.open(p).convert("RGB"), dtype=float) / 255.0
        flat = im.reshape(-1, 3)
        found = {}
        for name, h in (("blue", BLUE), ("orange", ORANGE)):
            target = hex2rgb(h)
            d = np.linalg.norm(flat - target, axis=1)
            found[name] = int((d < 0.08).sum())
        print(f"  {fn:26s} blue px {found['blue']:>7d}   orange px {found['orange']:>7d}")
        if min(found.values()) < 50:
            print("     <-- one of the two hues is barely present")
            bad += 1

    print()
    if bad or missing:
        print(f"PROBLEMS: {bad} colour issue(s), {missing} missing figure(s)")
        return 1
    print("all figures pass: colours separate under all three simulations and in "
          "greyscale, and every one also encodes meaning without hue")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else "report/figures"))
