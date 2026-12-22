"""Z3ST logo marks: mesh Z, cracked pellet, deformed element.

Writes SVG files next to this script.
"""
import math
import os
import re

OUT = os.path.dirname(os.path.abspath(__file__))
INK = "#0F1B2D"
STEPS = ["#1E4A9A", "#3D6DB5", "#8FA3B8", "#E9B25A", "#E8762F"]   # cold -> hot
MONO = ["#0F1B2D"] * 5


def col(t, pal):
    return pal[min(len(pal) - 1, int(t * len(pal)))]


def wrap(body, w, h, label):
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" '
            f'viewBox="0 0 {w} {h}" role="img" aria-label="{label}">{body}</svg>')


def poly(pts, fill, extra=""):
    return f'<polygon points="{" ".join(f"{x:.2f},{y:.2f}" for x, y in pts)}" fill="{fill}"{extra}/>'


# ---------- 1. mesh Z ----------
def mesh_z(size=240, pal=STEPS, gap=None, nodes=True, bg="#fff", node=INK):
    s = size / 5.6
    o = 0.3 * s
    P = lambda x, y: (o + x * s, o + y * s)
    tris = []  # (pts, t), t = position along the stroke
    # top bar: 5 squares, x in [0,5], y in [0,1]
    for i in range(5):
        a, b = P(i, 0), P(i + 1, 0)
        c, d = P(i + 1, 1), P(i, 1)
        t = (i + 0.5) / 5 / 3
        tris += [([a, b, c], t), ([a, c, d], t)] if i % 2 == 0 else [([a, b, d], t), ([b, c, d], t)]
    # diagonal: from the top bar (3..5, y=1) to the bottom bar (0..2, y=4)
    n = 3
    for k in range(n):
        f0, f1 = k / n, (k + 1) / n
        L = lambda f: (3.0 * (1 - f) + 0.0 * f, 1 + 3 * f)
        R = lambda f: (5.0 * (1 - f) + 2.0 * f, 1 + 3 * f)
        a, b = P(*L(f0)), P(*R(f0))
        c, d = P(*R(f1)), P(*L(f1))
        t = 1 / 3 + (k + 0.5) / n / 3
        # split along the shorter diagonal, so no sliver triangles
        if math.dist(a, c) <= math.dist(b, d):
            tris += [([a, b, c], t), ([a, c, d], t)]
        else:
            tris += [([a, b, d], t), ([b, c, d], t)]
    # bottom bar
    for i in range(5):
        a, b = P(i, 4), P(i + 1, 4)
        c, d = P(i + 1, 5), P(i, 5)
        t = 2 / 3 + (i + 0.5) / 5 / 3
        tris += [([a, b, c], t), ([a, c, d], t)] if i % 2 == 1 else [([a, b, d], t), ([b, c, d], t)]
    g = gap if gap is not None else max(0.8, size * 0.008)
    body = "".join(poly(p, col(t, pal), f' stroke="{bg}" stroke-width="{g:.2f}" stroke-linejoin="round"')
                   for p, t in tris)
    if nodes:
        r = max(1.5, size * 0.028)
        for x, y in [(0, 0), (5, 0), (0, 5), (5, 5)]:
            cx, cy = P(x, y)
            body += (f'<circle cx="{cx:.2f}" cy="{cy:.2f}" r="{r:.2f}" fill="{node}" '
                     f'stroke="{bg}" stroke-width="{g:.2f}"/>')
    return wrap(body, size, size, "Z3ST mesh Z")


def inset(tri, d):
    """Triangle shrunk towards its incentre so that every edge moves inwards by d."""
    (ax, ay), (bx, by), (cx, cy) = tri
    la, lb, lc = math.dist(tri[1], tri[2]), math.dist(tri[0], tri[2]), math.dist(tri[0], tri[1])
    per = la + lb + lc
    ix, iy = (la * ax + lb * bx + lc * cx) / per, (la * ay + lb * by + lc * cy) / per
    area = abs((bx - ax) * (cy - ay) - (cx - ax) * (by - ay)) / 2
    k = max(0.0, 1 - d / (2 * area / per))
    return [(ix + k * (x - ix), iy + k * (y - iy)) for x, y in tri]


def mesh_z_vector(size=240, pal=STEPS, gap=None, nodes=True, node=INK):
    """Mesh Z with transparent background: real gaps between the triangles, no background-coloured strokes.

    gap=0 gives a solid Z (favicon): each triangle is stroked in its own colour to hide the seams.
    """
    s = size / 5.6
    o = 0.3 * s
    P = lambda x, y: (o + x * s, o + y * s)
    tris = []
    for i in range(5):
        a, b = P(i, 0), P(i + 1, 0)
        c, d = P(i + 1, 1), P(i, 1)
        t = (i + 0.5) / 5 / 3
        tris += [([a, b, c], t), ([a, c, d], t)] if i % 2 == 0 else [([a, b, d], t), ([b, c, d], t)]
    n = 3
    for k in range(n):
        f0, f1 = k / n, (k + 1) / n
        L = lambda f: (3.0 * (1 - f), 1 + 3 * f)
        R = lambda f: (5.0 * (1 - f) + 2.0 * f, 1 + 3 * f)
        a, b = P(*L(f0)), P(*R(f0))
        c, d = P(*R(f1)), P(*L(f1))
        t = 1 / 3 + (k + 0.5) / n / 3
        if math.dist(a, c) <= math.dist(b, d):
            tris += [([a, b, c], t), ([a, c, d], t)]
        else:
            tris += [([a, b, d], t), ([b, c, d], t)]
    for i in range(5):
        a, b = P(i, 4), P(i + 1, 4)
        c, d = P(i + 1, 5), P(i, 5)
        t = 2 / 3 + (i + 0.5) / 5 / 3
        tris += [([a, b, c], t), ([a, c, d], t)] if i % 2 == 1 else [([a, b, d], t), ([b, c, d], t)]
    g = gap if gap is not None else max(0.8, size * 0.008)
    if g > 0:
        body = "".join(poly(inset(p, g / 2), col(t, pal)) for p, t in tris)
    else:
        body = "".join(poly(p, col(t, pal), f' stroke="{col(t, pal)}" stroke-width="{size * 0.004:.2f}" '
                                             f'stroke-linejoin="round"') for p, t in tris)
    if nodes:
        r = max(1.5, size * 0.028)
        for x, y in [(0, 0), (5, 0), (0, 5), (5, 5)]:
            cx, cy = P(x, y)
            body += f'<circle cx="{cx:.2f}" cy="{cy:.2f}" r="{r:.2f}" fill="{node}"/>'
    return wrap(body, size, size, "Z3ST mesh Z")


def mesh_z_favicon(size=64, pal=STEPS, outline=INK):
    """Solid mesh Z for small sizes: colour bands without internal lines, outlined in ink."""
    s = size / 5.6
    o = 0.3 * s
    P = lambda x, y: (o + x * s, o + y * s)
    tris = re.findall(r'<polygon points="([^"]+)" fill="([^"]+)"', mesh_z_vector(size, pal, gap=0.0, nodes=False))
    seam = f'{size * 0.004:.2f}'
    body = "".join(f'<polygon points="{p}" fill="{f}" stroke="{f}" stroke-width="{seam}" stroke-linejoin="round"/>'
                   for p, f in tris)
    outline_pts = [P(0, 0), P(5, 0), P(5, 1), P(2, 4), P(5, 4), P(5, 5), P(0, 5), P(0, 4), P(3, 1), P(0, 1)]
    body += poly(outline_pts, "none", f' stroke="{outline}" stroke-width="{size * 0.05:.2f}" stroke-linejoin="round"')
    return wrap(body, size, size, "Z3ST")


# ---------- 2. cracked pellet ----------
def pellet(size=240, pal=STEPS, rim=True):
    c = size / 2
    R = size * 0.44
    body = ""
    rings = 4
    for i in range(rings):  # outer (cold) to inner (hot)
        r = R * (1 - i / rings) ** 0.9
        body += f'<circle cx="{c}" cy="{c}" r="{r:.2f}" fill="{pal[i if i < 2 else i + 1]}"/>'
    # radial cracks: white wedges, wide at the rim, closing towards the centre
    for ang, dep, wf in [(-100, 0.12, 0.045), (20, 0.18, 0.042), (128, 0.15, 0.044),
                         (-40, 0.55, 0.026), (75, 0.6, 0.024), (190, 0.5, 0.026)]:
        a = math.radians(ang)
        w = size * wf
        tip = (c + R * dep * math.cos(a), c + R * dep * math.sin(a))
        o = R * 1.06
        nx, ny = -math.sin(a), math.cos(a)
        p1 = (c + o * math.cos(a) + nx * w, c + o * math.sin(a) + ny * w)
        p2 = (c + o * math.cos(a) - nx * w, c + o * math.sin(a) - ny * w)
        body += poly([tip, p1, p2], "#fff")
    if rim:
        body += (f'<circle cx="{c}" cy="{c}" r="{R*1.06:.2f}" fill="none" stroke="{INK}" '
                 f'stroke-width="{size*0.024:.2f}"/>')
    return wrap(body, size, size, "Z3ST cracked pellet")


# ---------- 3. deformed element ----------
def element(size=240, pal=STEPS, n=4):
    s = size * 0.62
    ox, oy = size * 0.10, size * 0.21

    def X(u, v):  # deformed map: shear plus lateral bulge
        x = u + 0.22 * v + 0.10 * math.sin(math.pi * v) * (2 * u - 1)
        y = v - 0.10 * math.sin(math.pi * u) * v
        return (ox + x * s, oy + (1 - y) * s)

    body = ""
    # reference shape, dashed
    U = lambda u, v: (ox + u * s, oy + (1 - v) * s)
    ref = [U(0, 0), U(1, 0), U(1, 1), U(0, 1)]
    g = max(0.8, size * 0.01)
    body += poly(ref, "none", f' stroke="{INK}" stroke-opacity="0.45" stroke-width="{g*1.4:.2f}" '
                              f'stroke-dasharray="{size*0.03:.1f} {size*0.025:.1f}"')
    for i in range(n):
        for j in range(n):
            pts = []
            m = 6
            for k in range(m + 1):
                pts.append(X((i + k / m) / n, j / n))
            for k in range(m + 1):
                pts.append(X((i + 1) / n, (j + k / m) / n))
            for k in range(m + 1):
                pts.append(X((i + 1 - k / m) / n, (j + 1) / n))
            for k in range(m + 1):
                pts.append(X(i / n, (j + 1 - k / m) / n))
            t = 1 - (j + 0.5) / n   # hot at the bottom
            body += poly(pts, col(t * 0.999, pal), f' stroke="#fff" stroke-width="{g:.2f}" stroke-linejoin="round"')
    r = max(1.5, size * 0.026)
    for u, v in [(0, 0), (1, 0), (1, 1), (0, 1)]:
        cx, cy = X(u, v)
        body += f'<circle cx="{cx:.2f}" cy="{cy:.2f}" r="{r:.2f}" fill="{INK}" stroke="#fff" stroke-width="{g:.2f}"/>'
    return wrap(body, size, size, "Z3ST deformed element")


files = {
    "logo": lambda: mesh_z(bg=INK, node="#E8EEF6"),
    "favicon": lambda: mesh_z_favicon(),
}

if __name__ == "__main__":
    for k, f in files.items():
        with open(os.path.join(OUT, f"z3st-{k}.svg"), "w") as fh:
            fh.write(f())
