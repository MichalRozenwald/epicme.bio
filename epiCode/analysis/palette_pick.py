#!/usr/bin/env python3
"""Choose a set of line colours that stay apart from each other, including for a
colourblind reader.

The explorer page grew from three series to fourteen, and two hues plus a line style
stopped being enough to tell them apart. Rather than pick colours by eye, this searches
a grid of hues and lightnesses for the set whose closest pair is as far apart as
possible — measured not only in normal vision but also under simulated deuteranopia,
protanopia and tritanopia, so a pair that merges for a colourblind reader is rejected
even when it looks fine to us.

Distance is CIEDE2000 in CIELab. Colours are also required to stand off the page's dark
background by a minimum distance, so nothing disappears into it.

Two colours are fixed before the search: the sky blue and orange the project already
uses for unedited and CRISPRoff everywhere else.

Run:  ~/miniconda3/envs/cd55mo/bin/python epiCode/analysis/palette_pick.py
"""
from __future__ import annotations

import colorsys
import math

BG = "#0B1310"
SEED = ["#56B4E9", "#E69F00"]   # control, CRISPRoff — kept for continuity
N_WANTED = 8
MIN_FROM_BG = 46.0


def hex2rgb(h):
    h = h.lstrip("#")
    return tuple(int(h[i:i + 2], 16) / 255 for i in (0, 2, 4))


def rgb2hex(c):
    return "#%02X%02X%02X" % tuple(max(0, min(255, round(v * 255))) for v in c)


def srgb_to_lin(c):
    return [v / 12.92 if v <= 0.04045 else ((v + 0.055) / 1.055) ** 2.4 for v in c]


def lin_to_srgb(c):
    return [12.92 * v if v <= 0.0031308 else 1.055 * v ** (1 / 2.4) - 0.055 for v in c]


def lin_to_xyz(c):
    r, g, b = c
    return (0.4124 * r + 0.3576 * g + 0.1805 * b,
            0.2126 * r + 0.7152 * g + 0.0722 * b,
            0.0193 * r + 0.1192 * g + 0.9505 * b)


def xyz_to_lab(xyz):
    wp = (0.95047, 1.0, 1.08883)
    def f(t):
        return t ** (1 / 3) if t > 216 / 24389 else (24389 / 27 * t + 16) / 116
    fx, fy, fz = (f(v / w) for v, w in zip(xyz, wp))
    return (116 * fy - 16, 500 * (fx - fy), 200 * (fy - fz))


def lab(h):
    return xyz_to_lab(lin_to_xyz(srgb_to_lin(hex2rgb(h))))


# Brettel/Viénot-style simulation on linear RGB via the LMS space.
RGB2LMS = [[0.31399022, 0.63951294, 0.04649755],
           [0.15537241, 0.75789446, 0.08670142],
           [0.01775239, 0.10944209, 0.87256922]]
LMS2RGB = [[5.47221206, -4.6419601, 0.16963708],
           [-1.1252419, 2.29317094, -0.1678952],
           [0.02980165, -0.19318073, 1.16364789]]
CVD = {
    "deuteranopia": [[1, 0, 0], [0.9513092, 0, 0.04866992], [0, 0, 1]],
    "protanopia":   [[0, 1.05118294, -0.05116099], [0, 1, 0], [0, 0, 1]],
    "tritanopia":   [[1, 0, 0], [0, 1, 0], [-0.86744736, 1.86727089, 0]],
}


def mul(m, v):
    return [sum(m[i][j] * v[j] for j in range(3)) for i in range(3)]


def simulate(h, kind):
    lin = srgb_to_lin(hex2rgb(h))
    lms = mul(RGB2LMS, lin)
    lms = mul(CVD[kind], lms)
    out = mul(LMS2RGB, lms)
    out = [max(0.0, min(1.0, v)) for v in out]
    return rgb2hex(lin_to_srgb(out))


def ciede2000(l1, l2):
    L1, a1, b1 = l1
    L2, a2, b2 = l2
    C1, C2 = math.hypot(a1, b1), math.hypot(a2, b2)
    Cb = (C1 + C2) / 2
    G = 0.5 * (1 - math.sqrt(Cb ** 7 / (Cb ** 7 + 25 ** 7))) if Cb > 0 else 0.5
    a1p, a2p = (1 + G) * a1, (1 + G) * a2
    C1p, C2p = math.hypot(a1p, b1), math.hypot(a2p, b2)
    h1p = math.degrees(math.atan2(b1, a1p)) % 360 if (a1p or b1) else 0
    h2p = math.degrees(math.atan2(b2, a2p)) % 360 if (a2p or b2) else 0
    dLp = L2 - L1
    dCp = C2p - C1p
    if C1p * C2p == 0:
        dhp = 0.0
    elif abs(h2p - h1p) <= 180:
        dhp = h2p - h1p
    else:
        dhp = h2p - h1p - 360 if h2p > h1p else h2p - h1p + 360
    dHp = 2 * math.sqrt(C1p * C2p) * math.sin(math.radians(dhp) / 2)
    Lbp = (L1 + L2) / 2
    Cbp = (C1p + C2p) / 2
    if C1p * C2p == 0:
        hbp = h1p + h2p
    elif abs(h1p - h2p) <= 180:
        hbp = (h1p + h2p) / 2
    elif h1p + h2p < 360:
        hbp = (h1p + h2p + 360) / 2
    else:
        hbp = (h1p + h2p - 360) / 2
    T = (1 - 0.17 * math.cos(math.radians(hbp - 30))
         + 0.24 * math.cos(math.radians(2 * hbp))
         + 0.32 * math.cos(math.radians(3 * hbp + 6))
         - 0.20 * math.cos(math.radians(4 * hbp - 63)))
    dTh = 30 * math.exp(-(((hbp - 275) / 25) ** 2))
    Rc = 2 * math.sqrt(Cbp ** 7 / (Cbp ** 7 + 25 ** 7)) if Cbp > 0 else 0
    Sl = 1 + 0.015 * (Lbp - 50) ** 2 / math.sqrt(20 + (Lbp - 50) ** 2)
    Sc = 1 + 0.045 * Cbp
    Sh = 1 + 0.015 * Cbp * T
    Rt = -math.sin(math.radians(2 * dTh)) * Rc
    return math.sqrt((dLp / Sl) ** 2 + (dCp / Sc) ** 2 + (dHp / Sh) ** 2
                     + Rt * (dCp / Sc) * (dHp / Sh))


# Deuteranopia and protanopia together cover about one man in twelve; tritanopia is
# rarer than one in ten thousand. Scoring all three equally drags the search towards
# odd colours that serve almost nobody, so the two common forms set the score and
# tritanopia only has to clear a floor.
COMMON = ("deuteranopia", "protanopia")
TRIT_FLOOR = 8.0


def gap(a, b, kind=None):
    if kind is None:
        return ciede2000(lab(a), lab(b))
    return ciede2000(lab(simulate(a, kind)), lab(simulate(b, kind)))


def worst_gap(a, b):
    """Smallest gap in normal vision and in the two common forms of colourblindness."""
    g = gap(a, b)
    for kind in COMMON:
        g = min(g, gap(a, b, kind))
    if gap(a, b, "tritanopia") < TRIT_FLOOR:
        g = min(g, gap(a, b, "tritanopia"))
    return g


def score(colours):
    return min(worst_gap(colours[i], colours[j])
               for i in range(len(colours)) for j in range(i + 1, len(colours)))


def candidates():
    out = []
    for hue in range(0, 360, 6):
        for sat in (0.45, 0.60, 0.75, 0.90):
            for val in (0.70, 0.80, 0.90, 1.00):
                r, g, b = colorsys.hsv_to_rgb(hue / 360, sat, val)
                h = rgb2hex((r, g, b))
                if ciede2000(lab(h), lab(BG)) >= MIN_FROM_BG:
                    out.append(h)
    return sorted(set(out))


OKABE_ITO = ["#56B4E9", "#E69F00", "#009E73", "#F0E442",
             "#0072B2", "#D55E00", "#CC79A7"]


def main():
    pool = candidates()
    print(f"{len(pool)} candidate colours clear of the background")
    print(f"Okabe-Ito, 7 colours, for comparison: closest pair {score(OKABE_ITO):.1f}")

    # Greedy start, then swap colours one at a time for as long as the closest pair in
    # the whole set can be pushed further apart. Greedy alone paints itself into a
    # corner: its last picks are whatever is left.
    chosen = list(SEED)
    while len(chosen) < N_WANTED:
        best = max((c for c in pool if c not in chosen),
                   key=lambda c: min(worst_gap(c, o) for o in chosen))
        chosen.append(best)
    print(f"greedy start: closest pair {score(chosen):.1f}")

    improved = True
    while improved:
        improved = False
        for i in range(len(SEED), len(chosen)):
            cur = score(chosen)
            for c in pool:
                if c in chosen:
                    continue
                trial = list(chosen)
                trial[i] = c
                if score(trial) > cur + 1e-9:
                    chosen, cur, improved = trial, score(trial), True
    print(f"after swapping:  closest pair {score(chosen):.1f}")

    print("\nchosen palette")
    for c in chosen:
        print(" ", c, " ".join(f"{k[:4]}={simulate(c, k)}" for k in CVD))

    worst = min((worst_gap(chosen[i], chosen[j]), chosen[i], chosen[j])
                for i in range(len(chosen)) for j in range(i + 1, len(chosen)))
    print(f"\nclosest pair, normal or colourblind vision: "
          f"{worst[1]} vs {worst[2]}  gap {worst[0]:.1f}")
    print("JS:", "[" + ", ".join("'%s'" % c for c in chosen) + "]")


if __name__ == "__main__":
    main()
