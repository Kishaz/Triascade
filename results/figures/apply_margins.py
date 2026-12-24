#!/usr/bin/env python3
"""Give every figure the same white margin around its content.

Margins (mm, at print size): left 8, top 3, right 3, bottom 3. The content box is
found from the drawing itself (every non-white pixel), so existing white space is
trimmed first and the result is the same whatever the figure carried before.

SVG: the viewBox is moved to the padded content box and width/height are set from
it, so text and vector content are untouched. A white rectangle is added behind
everything. PNG: cropped to the content and padded at its own resolution; the DPI
tag is kept (600 dpi for every figure).

Units. 1 user unit = width / viewBox width. Two exceptions, stated per file:
  - an SVG in pt with no viewBox (an svgutils composite) is read as 1 user unit = 1 pt,
    the composer's intent;
  - PRINT_WIDTH_MM overrides the declared width where the declared size is not the
    print size (none at present: every figure now declares its print size).

Usage: python3 results/figures/apply_margins.py FIG.svg [FIG.svg ...]
       (the PNG with the same stem is processed too). Running it again changes the
       margins by less than one measuring pixel (0.04 mm). Needs Inkscape and Pillow.
"""
import io, os, re, subprocess, sys, tempfile
import xml.etree.ElementTree as ET
import numpy as np
from PIL import Image

ML, MT, MR, MB = 8.0, 3.0, 3.0, 3.0
INK = "/Applications/Inkscape.app/Contents/MacOS/inkscape"
MM2PT = 72 / 25.4
PRINT_WIDTH_MM = {}
SVGNS = "http://www.w3.org/2000/svg"
for p, u in [("", SVGNS), ("xlink", "http://www.w3.org/1999/xlink"),
             ("inkscape", "http://www.inkscape.org/namespaces/inkscape"),
             ("sodipodi", "http://sodipodi.sourceforge.net/DTD/sodipodi-0.dtd")]:
    ET.register_namespace(p, u)

def to_pt(v):
    n = float(re.sub(r"[a-z%]+$", "", v)); u = re.sub(r"^[0-9.eE+-]+", "", v) or "px"
    return n * {"pt": 1, "px": 0.75, "mm": MM2PT, "in": 72, "cm": 10 * MM2PT}[u]

def content_box(mask):
    ys = np.where(mask.any(1))[0]; xs = np.where(mask.any(0))[0]
    return xs[0], ys[0], xs[-1] + 1, ys[-1] + 1

def ink_mask(img):
    im = Image.open(img) if isinstance(img, str) else img
    if im.mode in ("RGBA", "LA", "P"):
        im = im.convert("RGBA"); bg = Image.new("RGBA", im.size, "white"); bg.alpha_composite(im); im = bg
    return np.array(im.convert("L")) < 250

def do_svg(path):
    stem = os.path.splitext(os.path.basename(path))[0]
    tree = ET.parse(path); r = tree.getroot()
    wpt, hpt = to_pt(r.get("width")), to_pt(r.get("height"))
    vb = r.get("viewBox")
    if vb:
        vx, vy, vw, vh = [float(v) for v in vb.replace(",", " ").split()]
        pt_per_uu = wpt / vw
    else:                                            # svgutils composite: 1 uu = 1 pt
        vx, vy, vw, vh = 0.0, 0.0, wpt, hpt
        pt_per_uu = 1.0
        r.set("viewBox", f"0 0 {vw} {vh}"); r.set("width", f"{vw}pt"); r.set("height", f"{vh}pt")
    if stem in PRINT_WIDTH_MM:
        pt_per_uu = PRINT_WIDTH_MM[stem] * MM2PT / vw
    # render the viewBox area and find the drawn content
    tmp = tempfile.NamedTemporaryFile(suffix=".svg", delete=False).name
    tree.write(tmp, xml_declaration=True, encoding="UTF-8")
    png = tmp[:-4] + ".png"
    subprocess.run([INK, tmp, "--export-type=png", "--export-area-page", "--export-dpi=600",
                    "--export-filename=" + png], capture_output=True, check=True)
    m = ink_mask(png); H, W = m.shape
    x0, y0, x1, y1 = content_box(m)
    sx, sy = vw / W, vh / H                          # user units per rendered pixel
    cx0, cy0, cx1, cy1 = vx + x0 * sx, vy + y0 * sy, vx + x1 * sx, vy + y1 * sy
    u = MM2PT / pt_per_uu                            # user units per mm
    nx, ny = cx0 - ML * u, cy0 - MT * u
    nw, nh = (cx1 - cx0) + (ML + MR) * u, (cy1 - cy0) + (MT + MB) * u
    r.set("viewBox", f"{nx:.3f} {ny:.3f} {nw:.3f} {nh:.3f}")
    r.set("width", f"{nw * pt_per_uu:.2f}pt"); r.set("height", f"{nh * pt_per_uu:.2f}pt")
    old = r.find(f"{{{SVGNS}}}rect[@id='margin_background']")
    if old is not None: r.remove(old)
    bg = ET.Element(f"{{{SVGNS}}}rect", {"id": "margin_background", "x": f"{nx:.3f}", "y": f"{ny:.3f}",
                                        "width": f"{nw:.3f}", "height": f"{nh:.3f}", "fill": "white"})
    idx = next((i for i, c in enumerate(list(r)) if not c.tag.endswith(("defs", "style", "namedview", "metadata"))), len(r))
    r.insert(idx, bg)
    tree.write(path, xml_declaration=True, encoding="UTF-8")
    os.remove(tmp); os.remove(png)
    return nw * pt_per_uu / MM2PT, nh * pt_per_uu / MM2PT

def do_png(path, width_mm_hint):
    im = Image.open(path); dpi = im.info.get("dpi")
    pxmm = dpi[0] / 25.4 if dpi else im.width / width_mm_hint
    m = ink_mask(im); x0, y0, x1, y1 = content_box(m)
    rgb = im.convert("RGBA"); bg = Image.new("RGBA", im.size, "white"); bg.alpha_composite(rgb)
    crop = bg.convert("RGB").crop((x0, y0, x1, y1))
    L, T, R, Bm = [round(v * pxmm) for v in (ML, MT, MR, MB)]
    out = Image.new("RGB", (crop.width + L + R, crop.height + T + Bm), "white"); out.paste(crop, (L, T))
    d = round(pxmm * 25.4)
    out.save(path, dpi=(d, d))
    return out.width / pxmm, out.height / pxmm, d

if __name__ == "__main__":
    for svg in sys.argv[1:]:
        stem = os.path.splitext(svg)[0]
        sw, sh = do_svg(svg)
        msg = f"{os.path.basename(stem):12s} svg {sw:5.1f} x {sh:5.1f} mm"
        if os.path.exists(stem + ".png"):
            pw, ph, d = do_png(stem + ".png", PRINT_WIDTH_MM.get(os.path.basename(stem), sw))
            msg += f" | png {pw:5.1f} x {ph:5.1f} mm at {d} dpi"
        print(msg)
