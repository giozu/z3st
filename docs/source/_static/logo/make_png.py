"""PNG exports of the logo with transparent background, drawn with Pillow from the SVGs in this folder.

Reads only what make_marks.py writes: <polygon> and <circle> with fill, stroke and stroke-width.
Strokes are centred on the outline with round joins, as in SVG.
"""
import os
import re
import sys

from PIL import Image, ImageDraw

HERE = os.path.dirname(os.path.abspath(__file__))
SS = 4  # supersampling factor


def rgba(c):
    c = c.lstrip("#")
    if len(c) == 3:
        c = "".join(ch * 2 for ch in c)
    return tuple(int(c[i:i + 2], 16) for i in (0, 2, 4)) + (255,)


def render(svg_name, px, png_name):
    s = open(os.path.join(HERE, svg_name)).read()
    W = float(re.search(r'viewBox="0 0 ([\d.]+)', s).group(1))
    k = px * SS / W
    img = Image.new("RGBA", (px * SS, px * SS), (0, 0, 0, 0))
    d = ImageDraw.Draw(img)

    def stroke_path(pts, col, w):
        for a, b in zip(pts, pts[1:] + pts[:1]):
            d.line([a, b], fill=col, width=max(1, round(w)))
        r = w / 2
        for x, y in pts:  # round joins
            d.ellipse([x - r, y - r, x + r, y + r], fill=col)

    for m in re.finditer(r'<(polygon|circle) ([^>]*)/>', s):
        a = dict(re.findall(r'([\w-]+)="([^"]*)"', m.group(2)))
        fill, stroke = a.get("fill", "none"), a.get("stroke")
        w = float(a.get("stroke-width", 0)) * k
        if m.group(1) == "polygon":
            pts = [(float(x) * k, float(y) * k) for x, y in (p.split(",") for p in a["points"].split())]
            if fill != "none":
                d.polygon(pts, fill=rgba(fill))
            if stroke and w > 0:
                stroke_path(pts, rgba(stroke), w)
        else:
            cx, cy, r = float(a["cx"]) * k, float(a["cy"]) * k, float(a["r"]) * k
            if stroke and w > 0:
                ro = r + w / 2
                d.ellipse([cx - ro, cy - ro, cx + ro, cy + ro], fill=rgba(stroke))
                ri = max(0.0, r - w / 2)
                if fill != "none":
                    d.ellipse([cx - ri, cy - ri, cx + ri, cy + ri], fill=rgba(fill))
            elif fill != "none":
                d.ellipse([cx - r, cy - r, cx + r, cy + r], fill=rgba(fill))
    img.resize((px, px), Image.LANCZOS).save(os.path.join(HERE, png_name))


JOBS = [("z3st-logo.svg", 1024, "z3st-logo.png"),
        ("z3st-logo.svg", 256, "z3st-logo-256.png"),
        ("z3st-favicon.svg", 64, "z3st-favicon.png")]

if __name__ == "__main__":
    for svg_name, px, png_name in JOBS:
        render(svg_name, px, png_name)
        print(png_name, file=sys.stderr)
