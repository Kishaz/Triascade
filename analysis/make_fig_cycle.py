#!/usr/bin/env python3
# See, Reach, Kill: the tumor immunity cycle (conceptual overview figure, Figure 0).
# Draws the seven cycle steps as cards with illustrated cells (shaded gradients, nuclei,
# dendritic processes, vessel lumen) and writes an editable SVG with no textLength.
# Palette follows the layers: See = Sensory gold, Reach = Integration plum,
# Kill = Execution rose.
# Output: results/figures/composite/Fig0_cycle.svg
# Run   : from analysis/, python3 make_fig_cycle.py
import math

W, H = 1760, 1020
CX, CY = 760, 470
SAND, PLUM, ROSE = "#9C7A3E", "#6A2C5A", "#B2567E"
INK, GREY = "#1A1A1A", "#595959"
TINT = {"See": "#EFE7D6", "Reach": "#EADFE8", "Kill": "#F4E6EC"}
GC   = {"See": SAND, "Reach": PLUM, "Kill": ROSE}
FONT = "Arial, Helvetica, sans-serif"

NODES = [
 (255, 235, "Antigen release",      ["Tumor cell death releases", "tumor antigens"],            "See"),
 (665,  95, "Antigen presentation", ["Dendritic cells present",    "antigens to T cells"],       "See"),
 (1095,210, "T-cell priming",       ["Activation and expansion of","tumor-specific T cells"],     "See"),
 (1258,470, "Trafficking",          ["Activated T cells migrate",  "through the blood"],          "Reach"),
 (1082,745, "Tumor infiltration",   ["T cells cross the",          "endothelium into the tumor"], "Reach"),
 (560, 800, "Tumor recognition",    ["T cells recognize antigens", "on cancer cells"],            "Kill"),
 (165, 520, "Tumor killing",        ["Activated T cells",          "eliminate tumor cells"],      "Kill"),
]
CW, DR = 300, 21
def disc(n): return (n[0] + 24, n[1] + 22)

out = []
def e(s): out.append(s)

e(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" font-family="{FONT}">')

# ---- gradients for shaded cells ----
e('<defs>')
def rgrad(i, c0, c1):
    e(f'<radialGradient id="{i}" cx="38%" cy="34%" r="72%">'
      f'<stop offset="0%" stop-color="{c0}"/><stop offset="100%" stop-color="{c1}"/></radialGradient>')
rgrad("gT",   "#CFE4F6", "#4E86BC")   # T / NK cell (blue)
rgrad("gTum", "#E8C2CF", "#A64A72")   # tumor cell (rose)
rgrad("gDC",  "#DCCBEE", "#7A5BA8")   # dendritic cell (violet)
rgrad("gApo", "#D9C6C0", "#8F635A")   # dying tumor cell (desaturated)
e('<linearGradient id="gVes" x1="0" y1="0" x2="0" y2="1">'
  '<stop offset="0%" stop-color="#F3B7AE"/><stop offset="55%" stop-color="#E08C7F"/>'
  '<stop offset="100%" stop-color="#C86B5E"/></linearGradient>')
e('</defs>')

e(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#FFFFFF"/>')
# shaded background regions, one per group
e(f'<ellipse cx="700" cy="300" rx="590" ry="340" fill="{TINT["See"]}" opacity="0.55"/>')
e(f'<ellipse cx="1180" cy="620" rx="540" ry="390" fill="{TINT["Reach"]}" opacity="0.5"/>')
e(f'<ellipse cx="380" cy="720" rx="500" ry="360" fill="{TINT["Kill"]}" opacity="0.5"/>')

# arrowhead markers
for g, c in GC.items():
    e(f'<marker id="arr{g}" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse">'
      f'<path d="M0,0 L10,5 L0,10 z" fill="{c}"/></marker>')

def arrow(a, b, col, g):
    ax, ay = disc(a); bx, by = disc(b)
    dx, dy = bx-ax, by-ay; L = math.hypot(dx, dy); ux, uy = dx/L, dy/L
    sx, sy = ax+ux*(DR+10), ay+uy*(DR+10); ex, ey = bx-ux*(DR+14), by-uy*(DR+14)
    mx, my = (ax+bx)/2, (ay+by)/2; ox, oy = mx-CX, my-CY; OL = math.hypot(ox, oy) or 1
    cxp, cyp = mx + ox/OL*70, my + oy/OL*70
    e(f'<path d="M{sx:.0f},{sy:.0f} Q{cxp:.0f},{cyp:.0f} {ex:.0f},{ey:.0f}" fill="none" '
      f'stroke="{col}" stroke-width="5" marker-end="url(#arr{g})" opacity="0.9"/>')
for i in range(7):
    a, b = NODES[i], NODES[(i+1) % 7]; arrow(a, b, GC[b[4]], b[4])

# ---- cell drawing primitives ----
def scell(x, y, r, grad, stroke, nucleus="#2E567A", nr=0.42):
    """shaded sphere: body + rim + nucleus + specular highlight"""
    e(f'<circle cx="{x:.0f}" cy="{y:.0f}" r="{r:.0f}" fill="url(#{grad})" stroke="{stroke}" stroke-width="2"/>')
    if nucleus:
        e(f'<circle cx="{x+r*0.12:.0f}" cy="{y+r*0.14:.0f}" r="{r*nr:.0f}" fill="{nucleus}" opacity="0.45"/>')
    e(f'<ellipse cx="{x-r*0.34:.0f}" cy="{y-r*0.4:.0f}" rx="{r*0.3:.0f}" ry="{r*0.2:.0f}" fill="#FFFFFF" opacity="0.55"/>')

def dendritic(x, y, R, grad, stroke):
    # radiating processes, then shaded body + nucleus
    for k in range(10):
        a = math.radians(k*36 + 8); ln = R*(1.9 if k % 2 else 1.5)
        x1, y1 = x+math.cos(a)*R*0.7, y+math.sin(a)*R*0.7
        x2, y2 = x+math.cos(a)*ln, y+math.sin(a)*ln
        pa, pb = a+0.28, a-0.28
        bx1, by1 = x+math.cos(pa)*R*0.7, y+math.sin(pa)*R*0.7
        bx2, by2 = x+math.cos(pb)*R*0.7, y+math.sin(pb)*R*0.7
        e(f'<path d="M{bx1:.0f},{by1:.0f} L{x2:.0f},{y2:.0f} L{bx2:.0f},{by2:.0f} Z" fill="url(#{grad})" stroke="{stroke}" stroke-width="1.4"/>')
    scell(x, y, R, grad, stroke, nucleus="#4A357A", nr=0.5)

def vessel(x, y, w, grad):
    # a tube with lumen highlight
    e(f'<path d="M{x-w},{y-13} q{w},12 {2*w},0 v16 q-{w},12 -{2*w},0 z" fill="url(#{grad})" stroke="#B35B4E" stroke-width="2"/>')
    e(f'<path d="M{x-w+6},{y-5} q{w-6},9 {2*(w-6)},0" fill="none" stroke="#FFFFFF" stroke-width="2" opacity="0.5"/>')

# ---- per-node icons ----
def icon(n):
    ix, iy = n[0] + CW - 48, n[1] + 58
    t = n[2]
    if t == "Antigen release":                 # tumor cell shedding antigen
        scell(ix, iy, 17, "gTum", "#9A3F63")
        for k in range(8):
            a = math.radians(k*45); e(f'<circle cx="{ix+28*math.cos(a):.0f}" cy="{iy+28*math.sin(a):.0f}" r="3.6" fill="{SAND}"/>')
    elif t == "Antigen presentation":          # dendritic cell + T cell
        dendritic(ix-6, iy, 15, "gDC", "#5E4590"); scell(ix+26, iy+14, 9, "gT", "#30597E")
    elif t == "T-cell priming":                # cluster of T cells
        for dx2, dy2, r in [(-13,-7,11),(12,-5,11),(-3,13,11),(9,10,10)]: scell(ix+dx2, iy+dy2, r, "gT", "#30597E")
    elif t == "Trafficking":                   # vessel + cell inside
        vessel(ix, iy, 28, "gVes"); scell(ix, iy, 9, "gT", "#30597E")
    elif t == "Tumor infiltration":            # endothelial wall + crossing cell
        e(f'<rect x="{ix-30}" y="{iy-18}" width="60" height="13" rx="6" fill="url(#gVes)" stroke="#B35B4E" stroke-width="2"/>')
        scell(ix, iy+12, 11, "gT", "#30597E")
    elif t == "Tumor recognition":             # T cell engaging tumor cell (TCR)
        scell(ix-15, iy, 12, "gT", "#30597E"); scell(ix+17, iy, 13, "gTum", "#9A3F63")
        e(f'<line x1="{ix-3}" y1="{iy}" x2="{ix+4}" y2="{iy}" stroke="{INK}" stroke-width="2.5"/>')
    else:                                       # Tumor killing: effector + apoptotic cell
        scell(ix-15, iy, 12, "gT", "#30597E")
        scell(ix+18, iy, 13, "gApo", "#7A574E", nucleus="#5A423B")
        e(f'<line x1="{ix+10}" y1="{iy-10}" x2="{ix+27}" y2="{iy+9}" stroke="#B22222" stroke-width="2.6"/>')
        e(f'<line x1="{ix+27}" y1="{iy-9}" x2="{ix+10}" y2="{iy+10}" stroke="#B22222" stroke-width="2.6"/>')
        for dx2, dy2 in [(1,-4),(6,1),(-1,6)]: e(f'<circle cx="{ix+dx2}" cy="{iy+dy2}" r="2.6" fill="{SAND}"/>')

# ---- center: title and tumor microenvironment ----
e(f'<text x="{CX}" y="420" text-anchor="middle" font-size="34" font-weight="bold" fill="{PLUM}">The Tumor Immunity Cycle</text>')
e(f'<text x="{CX}" y="455" text-anchor="middle" font-size="19" fill="{GREY}">See  ·  Reach  ·  Kill</text>')
tx, ty = CX, 580
e(f'<g>')
for ddx, ddy, rr in [(-48,-4,42),(2,-34,44),(46,4,42),(-16,40,40),(30,46,36),(2,12,42)]:
    scell(tx+ddx, ty+ddy, rr, "gTum", "#9A3F63", nucleus="#7A2E50", nr=0.38)
for ddx, ddy in [(-20,-8),(20,2),(2,30)]:          # infiltrating T cells
    scell(tx+ddx, ty+ddy, 12, "gT", "#30597E")
e('</g>')

# ---- node cards ----
for n in NODES:
    x, y, title, desc, g = n; c = GC[g]; dxc, dyc = disc(n)
    e(f'<rect x="{x}" y="{y}" width="{CW}" height="100" rx="12" fill="#FFFFFF" stroke="#D7D7D7" stroke-width="1.5"/>')
    icon(n)
    e(f'<circle cx="{dxc}" cy="{dyc}" r="{DR}" fill="{c}"/>')
    e(f'<text x="{dxc}" y="{dyc+7}" text-anchor="middle" font-size="21" font-weight="bold" fill="#FFFFFF">{NODES.index(n)+1}</text>')
    e(f'<text x="{x+52}" y="{y+28}" font-size="20" font-weight="bold" fill="{INK}">{title}</text>')
    e(f'<text x="{x+16}" y="{y+56}" font-size="15.5" fill="{GREY}">{desc[0]}'
      f'<tspan x="{x+16}" dy="20">{desc[1]}</tspan></text>')

# ---- group labels ----
def grp(x, y, word, sub, col, anchor="start"):
    e(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="46" font-weight="bold" font-style="italic" fill="{col}">{word}</text>')
    e(f'<text x="{x}" y="{y+34}" text-anchor="{anchor}" font-size="18" fill="{INK}">{sub[0]}'
      f'<tspan x="{x}" dy="23">{sub[1]}</tspan></text>')
grp(70, 110, "See",   ["Tumor recognition", "and immune activation"], SAND, "start")
grp(1712, 638, "Reach", ["Immune recruitment", "and tumor access"],    PLUM, "end")
grp(70, 860, "Kill",  ["Cytotoxic execution", "and tumor elimination"], ROSE, "start")

e('</svg>')
open("../results/figures/composite/Fig0_cycle.svg", "w").write("\n".join(out))
print("wrote results/figures/composite/Fig0_cycle.svg")
