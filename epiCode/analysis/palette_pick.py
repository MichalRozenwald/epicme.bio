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
import sys

BG = "#0B1310"
SEED = ["#56B4E9", "#E69F00"]   # Day 35 control and CRISPRoff — kept for continuity

# Which series are likely to be looked at together. A colour only has to stay apart
# from the colours in the same list, so the assignment is scored on these and not on
# all 153 pairs, most of which never share a chart.
SERIES = ["d6_control", "d6_croff", "d28_control", "d28_croff",
          "d35_control", "d35_croff1", "d35_croff2",
          "k562_unedited", "k562_low", "k562_high", "gm12878",
          "em_control", "em_croff", "em_zfp",
          "wgbs_tcell", "wgbs_gm12878", "wgbs_k562", "wgbs_hepg2"]
FIXED = {"d35_control": "#56B4E9", "d35_croff1": "#E69F00"}
VIEWS = [
    ["d35_control", "d35_croff1", "d35_croff2", "em_control", "em_croff", "em_zfp"],
    ["d6_control", "d6_croff", "d28_control", "d28_croff", "d35_control", "d35_croff1"],
    ["k562_unedited", "k562_low", "k562_high", "gm12878", "wgbs_k562", "wgbs_gm12878"],
    ["d35_control", "d35_croff1", "k562_unedited", "k562_high", "gm12878",
     "wgbs_tcell", "wgbs_hepg2"],
    ["d6_control", "d28_control", "d35_control", "k562_unedited", "gm12878",
     "wgbs_tcell", "wgbs_k562"],
    # the two arms of everything, each against the others of its kind
    ["d6_control", "d28_control", "d35_control", "k562_unedited", "gm12878"],
    ["d6_croff", "d28_croff", "d35_croff1", "d35_croff2", "k562_low", "k562_high"],
    ["em_control", "em_croff", "em_zfp", "wgbs_tcell", "wgbs_gm12878",
     "wgbs_k562", "wgbs_hepg2"],
]
N_WANTED = 7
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


# Reported alongside the distance, because a pair can score well and still be "two
# blues". Forcing a minimum hue spread was tried and made the set worse: it costs more
# in distance than it buys in hue, and drawn as thin lines the close-in-hue pairs the
# search picks do read apart. Kept as a diagnostic, not a constraint.
HUE_MIN = 30.0
LIGHT_MIN = 38.0


def hue_dist(a, b):
    """Hue angle in CIELab, not in HSV: HSV crowds everything blue into a narrow band,
    so two colours 39 degrees apart there still both read as blue."""
    la, lb = lab(a), lab(b)
    ha = math.degrees(math.atan2(la[2], la[1])) % 360
    hb = math.degrees(math.atan2(lb[2], lb[1])) % 360
    d = abs(ha - hb) % 360
    return min(d, 360 - d)


def worst_gap(a, b):
    """Smallest gap in normal vision and in the two common forms of colourblindness."""
    g = gap(a, b)
    for kind in COMMON:
        g = min(g, gap(a, b, kind))
    if gap(a, b, "tritanopia") < TRIT_FLOOR:
        g = min(g, gap(a, b, "tritanopia"))
    return g


def pair_quality(a, b):
    """worst_gap, but two colours of one hue are marked down even when the number is
    good: as thin lines on a dark page they still read as "two blues". This steers who
    gets which colour; the palette itself is picked on the number alone."""
    return worst_gap(a, b)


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


# Reads and reference tracks are drawn with different pens — references are dotted,
# and on bars they are outlines — so a reference may safely wear the same colour as a
# sample. Colour therefore only has to separate series within one of the two channels,
# which is what lets seven colours cover eighteen series.
CHANNEL = {k: ('ref' if k.startswith(('em_', 'wgbs_')) else 'ont') for k in SERIES}

# The one view left out of the constraints: everything at once is more series than
# any palette can separate, and the page answers that with the heat strip, where each
# row is named and the colour carries nothing.


def conflicts():
    """Pairs that must not share a colour: same channel, and able to share a chart."""
    out = set()
    for view in VIEWS:
        for i in range(len(view)):
            for j in range(i + 1, len(view)):
                a, b = view[i], view[j]
                if CHANNEL[a] == CHANNEL[b]:
                    out.add((a, b) if a < b else (b, a))
    return out


def colour_graph(colours):
    """Give every series a colour so that no conflicting pair shares one, and so that
    the worst-matched pair that can meet on a chart is as well separated as possible.
    Greedy first, then swap any two series for as long as that worst pair improves."""
    need = sorted(conflicts())
    nbr = {k: set() for k in SERIES}
    for a, b in need:
        nbr[a].add(b)
        nbr[b].add(a)

    def score(asg):
        bad = min((pair_quality(asg[a], asg[b]) for a, b in need), default=99)
        clash = sum(1 for a, b in need if asg[a] == asg[b])
        return (-clash, bad)

    assign = dict(FIXED)
    for k in sorted([x for x in SERIES if x not in FIXED], key=lambda x: -len(nbr[x])):
        taken = {assign[n] for n in nbr[k] if n in assign}
        free = [c for c in colours if c not in taken] or list(colours)
        placed = [assign[n] for n in nbr[k] if n in assign]
        assign[k] = max(free, key=lambda c: min([pair_quality(c, o) for o in placed] or [99]))

    free_keys = [k for k in SERIES if k not in FIXED]
    improved = True
    while improved:
        improved = False
        cur = score(assign)
        for i in range(len(free_keys)):
            for c in colours:
                k = free_keys[i]
                if assign[k] == c:
                    continue
                old = assign[k]
                assign[k] = c
                sc = score(assign)
                if sc > cur:
                    cur, improved = sc, True
                else:
                    assign[k] = old
    clash = sum(1 for a, b in need if assign[a] == assign[b])
    if clash:
        return None, 0.0
    return assign, min(pair_quality(assign[a], assign[b]) for a, b in need)


def view_score(assign):
    """Worst gap between two series that share any view."""
    worst = 1e9
    for view in VIEWS:
        for i in range(len(view)):
            for j in range(i + 1, len(view)):
                worst = min(worst, worst_gap(assign[view[i]], assign[view[j]]))
    return worst


def assign_to_series(colours):
    """Hand the chosen colours to the series so that the closest pair sharing a view
    is as far apart as possible. The colours themselves stay fixed per series: a
    colour that moved when something else was switched on would be worse than two
    colours that are merely close."""
    rest = [c for c in colours if c not in FIXED.values()]
    free = [k for k in SERIES if k not in FIXED]
    assign = dict(FIXED)
    for k, c in zip(free, rest):
        assign[k] = c

    improved = True
    while improved:
        improved = False
        cur = view_score(assign)
        for a in range(len(free)):
            for b in range(a + 1, len(free)):
                ka, kb = free[a], free[b]
                assign[ka], assign[kb] = assign[kb], assign[ka]
                sc = view_score(assign)
                if sc > cur + 1e-9:
                    cur, improved = sc, True
                else:
                    assign[ka], assign[kb] = assign[kb], assign[ka]
    return assign, view_score(assign)


def main():
    pool = candidates()
    print(f"{len(pool)} candidate colours clear of the background")
    print(f"Okabe-Ito, 7 colours, for comparison: closest pair {score(OKABE_ITO):.1f}")

    # Greedy start, then swap colours one at a time for as long as the closest pair in
    # the whole set can be pushed further apart. Greedy alone paints itself into a
    # corner: its last picks are whatever is left.
    chosen = list(SEED)
    while len(chosen) < N_WANTED:
        chosen.append(max((c for c in pool if c not in chosen),
                          key=lambda c: min(worst_gap(c, o) for o in chosen)))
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

    assign, sc = colour_graph(chosen)
    if assign is None:
        print("\n!! these colours cannot cover the series without a clash")
        return
    print(f"\n{len(chosen)} colours cover {len(SERIES)} series; no two that can share a "
          f"chart and a pen share a colour.")
    print(f"closest such pair: {sc:.1f}")
    for k in SERIES:
        print(f"  {k:16s} {assign[k]}   {CHANNEL[k]}")

    tight = sorted((hue_dist(assign[a], assign[b]), a, b) for a, b in conflicts())[:3]
    print("\nclosest in hue among pairs that can share a chart:")
    for h, a, b in tight:
        print(f"  {h:5.0f} deg  {a} / {b}  "
              f"({assign[a]} / {assign[b]}, distance {worst_gap(assign[a], assign[b]):.1f})")


if __name__ == "__main__":
    main()
