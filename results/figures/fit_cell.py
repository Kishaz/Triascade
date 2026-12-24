#!/usr/bin/env python3
"""Bring manuscript figures to Cell Press production size and font.

Cell Press figure guidelines (production files): Arial only; at most 17.4 cm wide
(full page width); a recommended maximum height of 20 cm so the legend fits on the
same page.

For each SVG this tool
  1. sets every font-family to Arial, except inside protected groups (KEEP below);
  2. scales the whole figure down, if needed, so that after the standard margins
     (apply_margins.py: 8 mm left, 3 mm top, right and bottom) it is at most
     MAX_W_MM x MAX_H_MM. Only width/height change; the drawing, the viewBox and the
     text objects are untouched, so text stays editable and keeps its proportions.
Figures already within the limits are not scaled.

Afterwards render the PNG and reapply the margins:
  python3 results/figures/fit_cell.py FIG.svg [FIG.svg ...]
  inkscape FIG.svg --export-type=png --export-area-page --export-dpi=600 --export-filename=FIG.png
  python3 results/figures/apply_margins.py FIG.svg
Running it twice changes nothing.
"""
import re, sys, os

MAX_W_MM, MAX_H_MM = 174.0, 200.0
ML, MT, MR, MB = 8.0, 3.0, 3.0, 3.0                  # apply_margins.py margins, mm
MM_PER = {"pt": 25.4 / 72, "px": 25.4 / 96, "mm": 1.0, "cm": 10.0, "in": 25.4}

# Groups whose fonts are left as drawn, found by the start of their transform.
# Figure 3B (the anatomical atlas) is kept exactly as drawn.
KEEP = {"Figure_3": ['transform="translate(0.0, 175.74786']}

FONT_ATTR = re.compile(r"""font-family=("[^"]*"|'[^']*')""")
FONT_CSS = re.compile(r"""font-family\s*:\s*(?:&quot;|[^;"'<>])+""")

def to_mm(v):
    m = re.fullmatch(r"([0-9.eE+-]+)([a-z]*)", v.strip())
    return float(m[1]) * MM_PER[m[2] or "px"], m[2] or "px"

def protected_spans(x, prefixes):
    spans = []
    for p in prefixes:
        hits = [m.start() for m in re.finditer(r"<g\b[^>]*" + re.escape(p), x)]
        if len(hits) != 1:
            sys.exit(f"protected group {p!r}: found {len(hits)} matches, expected 1")
        i, depth = hits[0], 0
        for t in re.finditer(r"<(/?)g\b[^>]*?(/?)>", x[i:]):
            if t[2]: continue                         # self-closing <g/>
            depth += -1 if t[1] else 1
            if depth == 0:
                spans.append((i, i + t.end())); break
    return spans

def arial(seg):
    seg = FONT_ATTR.sub('font-family="Arial"', seg)
    return FONT_CSS.sub("font-family: Arial", seg)

def fit(path):
    stem = os.path.splitext(os.path.basename(path))[0]
    x = open(path, encoding="utf-8").read()
    # 1. fonts
    spans = protected_spans(x, KEEP.get(stem, []))
    out, last = [], 0
    for a, b in sorted(spans):
        out += [arial(x[last:a]), x[a:b]]; last = b
    out.append(arial(x[last:]))
    y = "".join(out)
    for a, b in spans:
        assert x[a:b] in y, "protected group changed"
    # 2. size
    root = re.search(r"<svg\b[^>]*>", y, re.S)
    tag = root.group(0)
    w, wu = to_mm(re.search(r"""\swidth=["']([^"']+)["']""", tag)[1])
    h, hu = to_mm(re.search(r"""\sheight=["']([^"']+)["']""", tag)[1])
    f = min(1.0, (MAX_W_MM - ML - MR) / (w - ML - MR), (MAX_H_MM - MT - MB) / (h - MT - MB))
    if f < 0.99995:
        new = re.sub(r"""(\swidth=)["'][^"']+["']""", lambda m: f'{m[1]}"{w * f / MM_PER["pt"]:.2f}pt"', tag, count=1)
        new = re.sub(r"""(\sheight=)["'][^"']+["']""", lambda m: f'{m[1]}"{h * f / MM_PER["pt"]:.2f}pt"', new, count=1)
        y = y[:root.start()] + new + y[root.end():]
    open(path, "w", encoding="utf-8").write(y)
    print(f"{stem:12s} {w:5.0f} x {h:3.0f} mm -> {w * f:5.0f} x {h * f:3.0f} mm (scale {f:.3f})"
          + (f"; fonts kept in {len(spans)} protected group" if spans else ""))

if __name__ == "__main__":
    for p in sys.argv[1:]:
        fit(p)
