#!/usr/bin/env python3
"""Draw the README figures from the repository's own data.

Run from anywhere with `python3 figures/make_figures.py`. Each figure is one SVG file that
holds a light and a dark drawing and shows the one matching the reader's color scheme.
Every number drawn is recomputed and checked here before it is drawn.
"""

import math
import re
import runpy
from bisect import bisect_left
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCALES = runpy.run_path(str(HERE.parent / "verify_scales.py"), run_name="figures")

FONT = "system-ui, -apple-system, 'Segoe UI', Helvetica, Arial, sans-serif"
THEMES = {
    "light": {
        "surface": "#ffffff", "border": "rgba(11,11,11,0.10)", "ink": "#191919", "ink2": "#666666",
        "grid": "#e7e7e7", "axis": "#c2c2c2", "rise": "#257de0", "fall": "#ec4647",
        "square": "#f47230", "neutral": "#efefef", "muted": "#cfcfcf", "on_fill": "#ffffff",
    },
    "dark": {
        "surface": "#191919", "border": "rgba(255,255,255,0.10)", "ink": "#efefef", "ink2": "#9c9c9c",
        "grid": "#303030", "axis": "#474747", "rise": "#338ced", "fall": "#eb6263",
        "square": "#e76624", "neutral": "#383838", "muted": "#5c5c5c", "on_fill": "#ffffff",
    },
}

# One maximizing order of the Paley tournament on Z/31 (285 of 465 edges forward), found by the
# subset dynamic program that verify_scale_search.cpp uses. Of 300,000 random tie-breaks it was the
# one whose square-step scores sit closest to 7. Its excess is checked below.
BEST_31 = [30, 17, 19, 22, 1, 9, 29, 10, 5, 21, 0, 24, 16, 26, 4, 11, 12, 23, 6, 25, 2, 28, 8, 13,
           14, 15, 18, 27, 7, 3, 20]


def score(x, k):
    n = len(x)
    return sum((x[(j + k) % n] > x[j]) - (x[(j + k) % n] < x[j]) for j in range(n))


def legendre(a, p):
    return SCALES["legendre"](a, p)


def squares(p):
    return sorted({i * i % p for i in range(1, p)})


def esc(s):
    return str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def text(x, y, s, t, size=13, fill="ink", weight=400, anchor="start", extra=""):
    color = t[fill] if fill in t else fill
    return (f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" font-weight="{weight}" '
            f'fill="{color}" text-anchor="{anchor}"{extra}>{esc(s)}</text>')


def heading(t, title, subtitle):
    return [text(28, 40, title, t, size=19, weight=600), text(28, 64, subtitle, t, size=13, fill="ink2")]


def document(width, height, t, title, desc, body):
    """Return the drawing for one color scheme; main() puts both schemes in one file."""
    card = (f'<rect x="0.5" y="0.5" width="{width - 1}" height="{height - 1}" rx="12" '
            f'fill="{t["surface"]}" stroke="{t["border"]}"/>')
    return width, height, title, desc, "\n".join([card] + body)


def combine(light, dark):
    width, height, title, desc, light_body = light
    assert dark[:4] == light[:4]
    dark_body = re.sub(r'id="([\w-]+)"', r'id="\1-dark"', dark[4])
    dark_body = re.sub(r'url\(#([\w-]+)\)', r'url(#\1-dark)', dark_body)
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
            f'viewBox="0 0 {width} {height}" role="img" aria-labelledby="title desc" font-family="{FONT}">\n'
            f'<title id="title">{esc(title)}</title>\n<desc id="desc">{esc(desc)}</desc>\n'
            '<style>.dark{display:none}@media (prefers-color-scheme:dark){.light{display:none}'
            '.dark{display:inline}}</style>\n'
            f'<g class="light">\n{light_body}\n</g>\n<g class="dark">\n{dark_body}\n</g>\n</svg>\n')


def arrow_marker(name, color):
    return (f'<marker id="{name}" viewBox="0 0 10 10" refX="8.5" refY="5" markerWidth="9" markerHeight="9" '
            f'markerUnits="userSpaceOnUse" orient="auto"><path d="M0,0.8 L10,5 L0,9.2 z" fill="{color}"/></marker>')


def column(x, base, top, width, color, radius=4.0):
    """A column from the baseline to `top`, rounded at the data end and square at the baseline."""
    height = abs(base - top)
    r = min(radius, width / 2, height / 2)
    if top < base:
        d = (f"M{x:.2f},{base:.2f} L{x:.2f},{top + r:.2f} Q{x:.2f},{top:.2f} {x + r:.2f},{top:.2f} "
             f"L{x + width - r:.2f},{top:.2f} Q{x + width:.2f},{top:.2f} {x + width:.2f},{top + r:.2f} "
             f"L{x + width:.2f},{base:.2f} Z")
    else:
        d = (f"M{x:.2f},{base:.2f} L{x:.2f},{top - r:.2f} Q{x:.2f},{top:.2f} {x + r:.2f},{top:.2f} "
             f"L{x + width - r:.2f},{top:.2f} Q{x + width:.2f},{top:.2f} {x + width:.2f},{top - r:.2f} "
             f"L{x + width:.2f},{base:.2f} Z")
    return f'<path d="{d}" fill="{color}"/>'


def shift_three(t):
    cycle = [pow(4, j, 27) for j in range(9)]
    assert cycle == [1, 4, 16, 10, 13, 25, 19, 22, 7]
    comparisons = [(cycle[j], cycle[(j + 3) % 9]) for j in range(9)]
    rises = sum(b > a for a, b in comparisons)
    assert (rises, 9 - rises, score(cycle, 3)) == (6, 3, 3)
    for n in range(4, 9):  # "At every larger power of three the same shift wins by exactly three."
        assert score([pow(4, j, 3**n) for j in range(3 ** (n - 1))], 3) == 3

    title = "Compare each number with the one three places ahead"
    body = [f'<defs>{arrow_marker("rise", t["rise"])}{arrow_marker("fall", t["fall"])}</defs>']
    body += heading(t, title, "The powers of 4 modulo 27, in order around a circle. "
                              "Blue arrows rise to a larger number, red arrows fall.")
    cx, cy, radius, node = 210, 246, 132, 21
    spot = [(cx + radius * math.cos(math.radians(-90 + 40 * j)), cy + radius * math.sin(math.radians(-90 + 40 * j)))
            for j in range(9)]
    for j, (a, b) in enumerate(comparisons):
        (x1, y1), (x2, y2) = spot[j], spot[(j + 3) % 9]
        length = math.hypot(x2 - x1, y2 - y1)
        ux, uy = (x2 - x1) / length, (y2 - y1) / length
        kind = "rise" if b > a else "fall"
        body.append(f'<line x1="{x1 + ux * (node + 3):.1f}" y1="{y1 + uy * (node + 3):.1f}" '
                    f'x2="{x2 - ux * (node + 4):.1f}" y2="{y2 - uy * (node + 4):.1f}" stroke="{t[kind]}" '
                    f'stroke-width="2" stroke-linecap="round" marker-end="url(#{kind})"/>')
    for (x, y), value in zip(spot, cycle):
        body.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{node}" fill="{t["neutral"]}" stroke="{t["axis"]}"/>')
        body.append(text(x, y, value, t, size=15, weight=600, anchor="middle", extra=' dy="0.35em"'))
    body.append(text(cx, cy, "start at the top,", t, size=11, fill="ink2", anchor="middle", extra=' dy="-0.3em"'))
    body.append(text(cx, cy, "go clockwise", t, size=11, fill="ink2", anchor="middle", extra=' dy="1em"'))

    x0, y0 = 438, 112
    body.append(text(x0, y0 - 18, "All nine comparisons", t, size=12, fill="ink2", weight=600))
    for i, (a, b) in enumerate(comparisons):
        y = y0 + 8 + 23 * i
        kind = "rise" if b > a else "fall"
        glyph = "M0,-6 L6,5 L-6,5 Z" if kind == "rise" else "M0,6 L6,-5 L-6,-5 Z"
        body.append(f'<path transform="translate({x0 + 7},{y - 4})" d="{glyph}" fill="{t[kind]}"/>')
        body.append(text(x0 + 52, y, a, t, size=14, anchor="end"))
        body.append(text(x0 + 64, y, "→", t, size=14, fill="ink2", anchor="middle"))
        body.append(text(x0 + 76, y, b, t, size=14))
        body.append(text(x0 + 112, y, "rises" if kind == "rise" else "falls", t, size=13, fill="ink2"))
    body.append(f'<line x1="{x0}" y1="326" x2="{x0 + 320}" y2="326" stroke="{t["grid"]}"/>')
    body.append(text(x0, 378, "+3", t, size=48, weight=650))
    body.append(text(x0 + 80, 356, "6 rises − 3 falls", t, size=15))
    body.append(text(x0 + 80, 378, "At every larger power of three,", t, size=13, fill="ink2"))
    body.append(text(x0 + 80, 396, "this shift still wins by exactly 3.", t, size=13, fill="ink2"))
    desc = ("Nine numbers 1, 4, 16, 10, 13, 25, 19, 22, 7 around a circle. Arrows join each to the number three "
            "places later. Six arrows rise and three fall (25 to 7, 19 to 1, 22 to 4), so the margin is +3.")
    return document(800, 420, t, title, desc, body)


def powers_of_three(t):
    cycle = [pow(4, j, 243) for j in range(81)]
    margins = [score(cycle, k) for k in range(1, 81)]
    for k, m in enumerate(margins, start=1):
        r, u = 0, k
        while u % 3 == 0:
            u, r = u // 3, r + 1
        assert m == (3**r if u % 3 == 1 else -(3**r))

    title = "Every shift wins or loses by a power of three"
    body = heading(t, title, "Rises minus falls at each shift k of the 81-number cycle of powers of 4 modulo 243")
    left, right, base, unit = 64, 772, 206, 100 / 27
    slot = (right - left) / 80
    width = slot - 2.6
    for value in (27, 9, -9, -27):
        y = base - value * unit
        body.append(f'<line x1="{left}" y1="{y:.1f}" x2="{right}" y2="{y:.1f}" stroke="{t["grid"]}"/>')
        body.append(text(left - 10, y, f"{value:+d}".replace("-", "−"), t, size=11, fill="ink2", anchor="end",
                         extra=' dy="0.35em"'))
    body.append(text(left - 10, base, "0", t, size=11, fill="ink2", anchor="end", extra=' dy="0.35em"'))
    for k, m in enumerate(margins, start=1):
        x = left + (k - 1) * slot + (slot - width) / 2
        body.append(column(x, base, base - m * unit, width, t["rise"] if m > 0 else t["fall"], radius=2))
    body.append(f'<line x1="{left}" y1="{base}" x2="{right}" y2="{base}" stroke="{t["axis"]}"/>')
    for k in (1, 9, 18, 27, 36, 45, 54, 63, 72, 80):
        x = left + (k - 0.5) * slot
        body.append(text(x, base + 27 * unit + 20, k, t, size=11, fill="ink2", anchor="middle"))
    body.append(text(right, base + 27 * unit + 38, "shift k", t, size=11, fill="ink2", anchor="end"))
    body.append(text(left + 26.5 * slot, base - 27 * unit - 8, "+27 at k = 27", t, size=12, anchor="middle"))
    body.append(text(left + 53.5 * slot + 10, base + 27 * unit - 6, "−27 at k = 54", t, size=12))
    lx = right - 236
    body.append(f'<rect x="{lx}" y="80" width="10" height="10" rx="2" fill="{t["rise"]}"/>')
    body.append(text(lx + 16, 89, "more rises than falls", t, size=12, fill="ink2"))
    body.append(f'<rect x="{lx + 150}" y="80" width="10" height="10" rx="2" fill="{t["fall"]}"/>')
    body.append(text(lx + 166, 89, "more falls", t, size=12, fill="ink2"))
    desc = ("Column chart of the margin at each of the 80 shifts. Every margin is plus or minus 1, 3, 9 or 27: "
            "multiples of 3 give 3, multiples of 9 give 9, and the shifts 27 and 54 give +27 and -27.")
    return document(800, 360, t, title, desc, body)


def scale_seven(t):
    p, q_list = 31, squares(31)
    assert sorted(BEST_31) == list(range(p))
    best = [score(BEST_31, q) for q in q_list]
    assert sum(best) == 105 == 2 * 285 - 465  # F(31) = 105, recomputed by both exclusion searches
    certificates = {prime: children for prime, _, children in SCALES["square_certificates"]()}
    long_order = SCALES["join_classes"](p, certificates[p], 7)
    assert sorted(long_order) == list(range(p * p))
    level = [score(long_order, q) for q in q_list]
    assert level == [7] * 15 and all(score(long_order, p * q) == 217 for q in q_list)

    title = "An average of 7 is not the same as 7 at every step"
    body = heading(t, title, "Scores at the 15 square steps, the steps that are nonzero squares modulo 31")
    ymin, ymax, top, bottom = -2, 16, 156, 326
    unit = (bottom - top) / (ymax - ymin)

    def ypos(v):
        return bottom - (v - ymin) * unit

    panels = [
        (28, best, "Length 31: one of the best orderings", "The scores average exactly 7. Two exhaustive",
         "searches show no ordering hits 7 at all 15.", "average 7"),
        (412, level, "Length 961 = 31²: one ordering", "Exactly 7 at all 15 steps, and 217 = 31 × 7",
         "at each step 31q.", "7 at all 15"),
    ]
    for x0, values, name, note1, note2, tag in panels:
        left, right = x0 + 34, x0 + 360
        body.append(text(x0, 104, name, t, size=14, weight=600))
        body.append(text(x0, 124, note1, t, size=12, fill="ink2"))
        body.append(text(x0, 140, note2, t, size=12, fill="ink2"))
        for v in (0, 5, 10, 15):
            body.append(f'<line x1="{left}" y1="{ypos(v):.1f}" x2="{right}" y2="{ypos(v):.1f}" '
                        f'stroke="{t["axis"] if v == 0 else t["grid"]}"/>')
            body.append(text(left - 8, ypos(v), v, t, size=11, fill="ink2", anchor="end", extra=' dy="0.35em"'))
        slot = 17
        for i, (q, v) in enumerate(zip(q_list, values)):
            x = left + i * slot + (slot - 14) / 2
            body.append(column(x, ypos(0), ypos(v), 14, t["rise"]))
            body.append(text(left + (i + 0.5) * slot, bottom + 16, q, t, size=10, fill="ink2", anchor="middle"))
        body.append(f'<line x1="{left}" y1="{ypos(7):.1f}" x2="{right}" y2="{ypos(7):.1f}" stroke="{t["ink"]}" '
                    f'stroke-width="1.5"/>')
        body.append(text(right, ypos(7) - 6, tag, t, size=11, weight=600, anchor="end"))
    for x0 in (28, 412):
        body.append(text(x0 + 34 + 15 * 17 / 2, 366, "square step q", t, size=11, fill="ink2", anchor="middle"))
    desc = ("Two column charts. Left: a best ordering of length 31 scores 7, 5, 7, -1, 1, 15, 3, 15, 7, 7, 15, 1, "
            "5, 13, 5 at the square steps 1, 2, 4, 5, 7, 8, 9, 10, 14, 16, 18, 19, 20, 25, 28, averaging 7. "
            "Right: an ordering of length 961 scores exactly 7 at all fifteen.")
    return document(800, 384, t, title, desc, body)


def scale_table(t):
    excess = {3: 1, 7: 7, 11: 15, 19: 43, 23: 69, 31: 105, 43: 183}
    prime_witnesses = set(SCALES["CERTIFICATES"])
    square_witnesses = {(prime, scale) for prime, scale, _ in SCALES["square_certificates"]()}
    first = {}
    for p, f in excess.items():
        b = (p - 1) // 2
        for c in (1, 3, 5, 7):
            if b * c > f:
                first[p, c] = None  # excluded at every power by the Paley excess bound
            elif c == 1 or (p, c) in prime_witnesses:
                first[p, c] = p
            else:
                assert (p, c) in square_witnesses  # the three exhaustive exclusions at prime length
                first[p, c] = p * p
    assert sorted(k for k, v in first.items() if v and v > k[0]) == [(11, 3), (23, 5), (31, 7)]

    title = "Which scales can a flat cycle have?"
    body = heading(t, title, "Each cell gives the first length, a power of p, where that scale occurs. "
                             "Every higher power keeps it.")
    gx, gy, cw, ch, gap = 150, 112, 106, 30, 4
    for i, c in enumerate((1, 3, 5, 7)):
        body.append(text(gx + i * (cw + gap) + cw / 2, gy - 12, f"scale {c}", t, size=12, fill="ink2",
                         weight=600, anchor="middle"))
    for row, p in enumerate(excess):
        y = gy + row * (ch + gap)
        body.append(text(gx - 14, y + ch / 2, f"p = {p}", t, size=13, anchor="end", extra=' dy="0.35em"'))
        for i, c in enumerate((1, 3, 5, 7)):
            x = gx + i * (cw + gap)
            length = first[p, c]
            if length is None:
                body.append(f'<rect x="{x}" y="{y}" width="{cw}" height="{ch}" rx="4" fill="{t["neutral"]}"/>')
                body.append(text(x + cw / 2, y + ch / 2, "never", t, size=12, fill="ink2", anchor="middle",
                                 extra=' dy="0.35em"'))
            else:
                fill = t["rise"] if length == p else t["square"]
                label = f"{p}² = {length}" if length != p else f"{length}"
                body.append(f'<rect x="{x}" y="{y}" width="{cw}" height="{ch}" rx="4" fill="{fill}"/>')
                body.append(text(x + cw / 2, y + ch / 2, label, t, size=13, fill="on_fill", weight=600,
                                 anchor="middle", extra=' dy="0.35em"'))
    lx, ly = 606, 128
    for i, (key, label1, label2) in enumerate([
            ("rise", "Occurs at length p itself", ""),
            ("square", "First occurs at p²,", "after squaring the length"),
            ("neutral", "Never, at any power of p", "")]):
        y = ly + i * 52
        body.append(f'<rect x="{lx}" y="{y - 11}" width="14" height="14" rx="3" fill="{t[key]}"/>')
        body.append(text(lx + 22, y, label1, t, size=13))
        if label2:
            body.append(text(lx + 22, y + 17, label2, t, size=12, fill="ink2"))
    body.append(text(lx, 300, "Scales above 7 never occur", t, size=12, fill="ink2"))
    body.append(text(lx, 317, "for these primes.", t, size=12, fill="ink2"))
    desc = ("Grid of primes 3, 7, 11, 19, 23, 31, 43 against scales 1, 3, 5, 7. Scale 1 occurs at every prime "
            "length. Scale 3 first occurs at 19, 23, 31, 43 and at 121 for p = 11. Scale 5 occurs at 31 and 43 "
            "and first at 529 for p = 23. Scale 7 occurs at 43 and first at 961 for p = 31. All other cells never occur.")
    return document(800, 366, t, title, desc, body)


def paley_dice(t):
    p, q_list = 7, squares(7)
    dice = [[] for _ in range(p)]
    for block, q in enumerate(q_list):
        inverse = pow(q, -1, p)
        for row in range(p):
            for i, die in enumerate(dice):
                die.append(p * (block * p + row) + (row + inverse * i) % p)
    beats = {}
    for i in range(p):
        for j in range(p):
            if i != j:
                wins = sum(bisect_left(dice[j], face) for face in dice[i])  # faces of i above faces of j
                beats[i, j] = Fraction(wins, len(dice[i]) ** 2)
    assert all(beats[i, j] == (Fraction(32, 63) if (i - j) % p in q_list else Fraction(31, 63))
               for (i, j) in beats)
    assert Fraction(1, 2) + Fraction(2 * 1, p * (p - 1) ** 2) == Fraction(32, 63)  # h(-7) = 1

    title = "Seven dice, and none of them is best"
    body = [f'<defs>{arrow_marker("win", t["rise"])}{arrow_marker("loss", t["fall"])}'
            f'{arrow_marker("other", t["muted"])}</defs>']
    body += heading(t, title, "Bozóki's dice for p = 7, with 21 faces each. "
                              "Each arrow points from a die to a die it beats.")
    cx, cy, radius, half = 214, 246, 124, 22
    spot = [(cx + radius * math.cos(math.radians(-90 + 360 * i / p)),
             cy + radius * math.sin(math.radians(-90 + 360 * i / p))) for i in range(p)]
    layers = {"other": [], "win": [], "loss": []}
    for (i, j), chance in beats.items():
        if chance > Fraction(1, 2):
            kind = "win" if i == 0 else "loss" if j == 0 else "other"
            (x1, y1), (x2, y2) = spot[i], spot[j]
            length = math.hypot(x2 - x1, y2 - y1)
            ux, uy = (x2 - x1) / length, (y2 - y1) / length
            pad = half * 1.18 + 4
            color = {"win": t["rise"], "loss": t["fall"], "other": t["muted"]}[kind]
            layers[kind].append(f'<line x1="{x1 + ux * pad:.1f}" y1="{y1 + uy * pad:.1f}" '
                                f'x2="{x2 - ux * pad:.1f}" y2="{y2 - uy * pad:.1f}" stroke="{color}" '
                                f'stroke-width="{1.5 if kind == "other" else 2}" stroke-linecap="round" '
                                f'marker-end="url(#{kind})"/>')
    body += layers["other"] + layers["win"] + layers["loss"]
    for i, (x, y) in enumerate(spot):
        body.append(f'<rect x="{x - half:.1f}" y="{y - half:.1f}" width="{2 * half}" height="{2 * half}" rx="9" '
                    f'fill="{t["neutral"]}" stroke="{t["ink"] if i == 0 else t["axis"]}" '
                    f'stroke-width="{1.5 if i == 0 else 1}"/>')
        body.append(text(x, y, i, t, size=16, weight=600, anchor="middle", extra=' dy="0.35em"'))

    x0 = 432
    body.append(text(x0, 150, "32/63", t, size=44, weight=650))
    body.append(text(x0 + 140, 128, "chance that a die beats each", t, size=13, fill="ink2"))
    body.append(text(x0 + 140, 146, "of the three dice it points to", t, size=13, fill="ink2"))
    body.append(f'<line x1="{x0}" y1="176" x2="{x0 + 330}" y2="176" stroke="{t["grid"]}"/>')
    rows = [("rise", "Die 0 beats dice 3, 5 and 6"), ("fall", "Die 0 loses to dice 1, 2 and 4"),
            ("muted", "Every other die has the same pattern,"), (None, "turned around the circle")]
    for i, (key, label) in enumerate(rows):
        y = 208 + 24 * i
        if key:
            body.append(f'<line x1="{x0}" y1="{y - 4}" x2="{x0 + 18}" y2="{y - 4}" stroke="{t[key]}" '
                        f'stroke-width="2.5" stroke-linecap="round"/>')
        body.append(text(x0 + 28, y, label, t, size=13, fill="ink" if key in ("rise", "fall") else "ink2"))
    body.append(f'<line x1="{x0}" y1="316" x2="{x0 + 330}" y2="316" stroke="{t["grid"]}"/>')
    body.append(text(x0, 344, "In general the favored die wins with probability", t, size=13, fill="ink2"))
    body.append(text(x0, 368, "½ + 2h(−p) / (p(p − 1)²). For p = 7, h(−7) = 1.", t, size=13, fill="ink2"))
    desc = ("Seven dice numbered 0 to 6 around a circle. Each die beats the dice 3, 5 and 6 places ahead and loses "
            "to the dice 1, 2 and 4 places ahead, each time with probability 32/63.")
    return document(800, 400, t, title, desc, body)


FIGURES = {
    "shift-three": shift_three,
    "powers-of-three": powers_of_three,
    "scale-seven": scale_seven,
    "scale-table": scale_table,
    "paley-dice": paley_dice,
}


def main():
    for name, draw in FIGURES.items():
        (HERE / f"{name}.svg").write_text(combine(draw(THEMES["light"]), draw(THEMES["dark"])), encoding="utf-8")
        print(f"wrote figures/{name}.svg")


if __name__ == "__main__":
    main()
