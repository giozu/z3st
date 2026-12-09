# Adapted from z3st/cases/verification/fuel_element/fe103_full_2D/mesh.py solely to parameterize cell counts.
"""Conforming FE103 blocks, with an unmeshed annular gap."""

from collections import defaultdict

import gmsh


def generate(path, geom, refinement, fuel_radial, fuel_axial):
    labels = geom["labels"]
    radii = [0, geom["inner_radius_1"], geom["pin_radius_m"], geom["outer_radius_1"],
             geom["inner_radius_2"], geom["outer_radius_2"]]
    planes = [geom["axial_planes_m"][name] for name in (
        "pin_bottom", "support", "cap_bottom", "stack_bottom", "fuel_bottom",
        "fuel_top", "stack_top", "cap_inner_top", "cap_top", "pin_top",
    )]
    nr = [5, 3, fuel_radial - 3, 1, 6]
    nz = [3, 4, 4, 10, fuel_axial, 10, 3, 4, 6]
    blocks = [
        ("ss304", "ss304", None, None, None),
        ("ss304", "ss304", None, None, None),
        ("ss304",) * 5,
        ("graphite", "graphite", "graphite", None, "ss304"),
        ("zirconium", "fuel", "fuel", None, "ss304"),
        ("graphite", "graphite", "graphite", None, "ss304"),
        (None, None, None, None, "ss304"),
        ("ss304",) * 5,
        ("ss304", "ss304", None, None, None),
    ]
    gmsh.initialize()
    try:
        gmsh.model.add("FE103")
        geo = gmsh.model.geo
        point, edge = {}, {}
        usage = defaultdict(int)
        surfaces, facets = defaultdict(list), defaultdict(list)
        for j, row in enumerate(blocks):
            for i, material in enumerate(row):
                if material is None:
                    continue
                corners = [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)]
                for ir, iz in corners:
                    if (ir, iz) not in point:
                        point[ir, iz] = geo.addPoint(radii[ir], planes[iz], 0)
                oriented = []
                for a, b in zip(corners, corners[1:] + corners[:1]):
                    key = tuple(sorted((a, b)))
                    usage[key] += 1
                    if key not in edge:
                        edge[key] = geo.addLine(point[key[0]], point[key[1]])
                        nodes = nr[i] if a[1] == b[1] else nz[j]
                        geo.mesh.setTransfiniteCurve(edge[key], nodes * refinement + 1)
                    oriented.append(edge[key] if key[0] == a else -edge[key])
                face = geo.addPlaneSurface([geo.addCurveLoop(oriented)])
                geo.mesh.setTransfiniteSurface(face)
                geo.mesh.setRecombine(2, face)
                surfaces[material].append(face)
        for key, tag in edge.items():
            (i, j), (_, jj) = key
            horizontal = j == jj
            label = None
            if horizontal and j in (4, 5) and i in (1, 2):
                label = "fuel_bottom" if j == 4 else "fuel_top"
            elif horizontal and i == 4 and j in (3, 6, 7):
                label = {3: "tube_bottom", 6: "tube_stack_top", 7: "tube_top"}[j]
            elif horizontal and j in (0, 1, 9):
                label = {0: "pin_bottom", 1: "support", 9: "pin_top"}[j]
            elif horizontal and j in (6, 7) and i < 3:
                label = "free_bottom" if j == 6 else "free_top"
            elif not horizontal and i == 0:
                label = "axis"
            elif not horizontal and j in (3, 4, 5) and i in (3, 4):
                label = "stack_gap" if i == 3 else "clad_gap"
            # The sub-grid extension and surfaces inside the void are insulated.
            elif usage[key] == 1 and not (
                (not horizontal and (j == 0 or (j == 6 and i == 4)))
                or (horizontal and i == 3 and j in (3, 7))
            ):
                label = "wet"
            if label:
                facets[label].append(tag)
        geo.synchronize()
        for dim, groups in ((2, surfaces), (1, facets)):
            for label, entities in groups.items():
                gmsh.model.addPhysicalGroup(dim, entities, labels[label], label)
        gmsh.model.mesh.generate(2)
        types, tags, _ = gmsh.model.mesh.getElements(2)
        if list(types) != [3]:
            raise ValueError("Expected first-order quadrilaterals")
        minimum = min(gmsh.model.mesh.getElementQualities(tags[0], "minDetJac"))
        if minimum <= 0:
            raise ValueError("Nonpositive Jacobian")
        gmsh.write(str(path))
        return {"cell_count": len(tags[0]), "min_jacobian_m2": float(minimum)}
    finally:
        gmsh.finalize()
