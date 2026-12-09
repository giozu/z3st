# Adapted from z3st/cases/verification/fuel_element/fe101_full_2D/mesh.py solely to parameterize cell counts.
"""Generate conforming rectangular blocks from the documented CSG planes."""

from collections import defaultdict

import gmsh


def generate(path, geometry, segment, refinement, fuel_radial, fuel_axial):
    labels = geometry["labels"]
    planes = [geometry["axial_planes_m"][name] for name in (
        "pin_bottom", "cap_bottom", "stack_bottom", "sm_bottom", "fuel_bottom",
        "fuel_top", "sm_top", "stack_top", "cap_top", "pin_top",
    )]
    radii = [0.0, geometry["pin_radius_m"], geometry["outer_radius_1"],
             geometry["inner_radius_2"], geometry["outer_radius_2"]]
    radial_elements = [5, fuel_radial - 5, 1, 6]
    axial_elements = [4, 4, 10, 2, fuel_axial, 2, 10, 4, 6]
    # Each row gives materials for the radial bands, from the axis outwards.
    blocks = [
        ("aluminum", None, None, None),
        ("aluminum",) * 4,
        ("graphite", "graphite", "aluminum", "aluminum"),
        ("sm_disk", "sm_disk", "aluminum", "aluminum"),
        ("fuel", "fuel", None, "aluminum"),
        ("sm_disk", "sm_disk", "aluminum", "aluminum"),
        ("graphite", "graphite", "aluminum", "aluminum"),
        ("aluminum",) * 4,
        ("aluminum", None, None, None),
    ]

    gmsh.initialize()
    try:
        gmsh.model.add("FE101")
        geo = gmsh.model.geo
        point_tags = {}
        edge_tags = {}
        sides = defaultdict(list)
        surface_groups = defaultdict(list)
        for j in ([4] if segment else range(len(blocks))):
            for i, material in enumerate(blocks[j]):
                if material is None:
                    continue
                corners = [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)]
                for corner in corners:
                    if corner not in point_tags:
                        ir, iz = corner
                        point_tags[corner] = geo.addPoint(radii[ir], planes[iz], 0)
                oriented_edges = []
                for a, b in zip(corners, corners[1:] + corners[:1]):
                    key = tuple(sorted((a, b)))
                    if key not in edge_tags:
                        start, end = key
                        tag = geo.addLine(point_tags[start], point_tags[end])
                        nr = radial_elements[start[0]] if start[1] == end[1] else axial_elements[start[1]]
                        geo.mesh.setTransfiniteCurve(tag, nr * refinement + 1)
                        edge_tags[key] = tag
                    oriented_edges.append(edge_tags[key] if (a, b) == key else -edge_tags[key])
                    sides[key].append(material)
                surface = geo.addPlaneSurface([geo.addCurveLoop(oriented_edges)])
                geo.mesh.setTransfiniteSurface(surface)
                geo.mesh.setRecombine(2, surface)
                surface_groups[material].append(surface)

        facet_groups = defaultdict(list)
        for ((i, j), (ii, jj)), materials in sides.items():
            radial_edge = j == jj
            label = None
            if radial_edge and j in (4, 5) and ii <= 2:
                label = "fuel_bottom" if j == 4 else "fuel_top"
            elif not segment and radial_edge and j in (2, 7) and i >= 2:
                label = "tube_bottom" if j == 2 else "tube_top"
            elif not segment and radial_edge and j == 0:
                label = "support"
            elif not segment and radial_edge and j == 9:
                label = "pin_top"
            elif segment and radial_edge and j in (4, 5):
                label = "clad_support" if j == 4 else "tube_top"
            elif not radial_edge and i == 0:
                label = "axis"
            elif not radial_edge and j == 4 and i in (2, 3):
                label = "fuel_gap" if i == 2 else "clad_gap"
            elif len(materials) == 2 and materials[0] != materials[1]:
                label = "bonded"
            elif len(materials) == 1:
                # The short surfaces closing the open gap at its two ends
                # are internal to the element and are left adiabatic.
                if (not segment and not (radial_edge and j in (4, 5))) or (
                    not radial_edge and i == 4
                ):
                    label = "wet"
            if label:
                facet_groups[label].append(edge_tags[((i, j), (ii, jj))])

        geo.synchronize()
        for dim, groups in ((2, surface_groups), (1, facet_groups)):
            for label, entities in groups.items():
                gmsh.model.addPhysicalGroup(dim, entities, labels[label], label)
        gmsh.option.setNumber("Mesh.ElementOrder", 1)
        gmsh.model.mesh.generate(2)
        types, tags, _ = gmsh.model.mesh.getElements(2)
        if list(types) != [3]:
            raise RuntimeError("Expected only four-node quadrilaterals")
        min_jacobian = min(gmsh.model.mesh.getElementQualities(tags[0], "minDetJac"))
        if min_jacobian <= 0:
            raise RuntimeError("Mesh contains a nonpositive Jacobian")
        gmsh.write(str(path))
        return {"cell_count": len(tags[0]), "min_jacobian_m2": float(min_jacobian)}
    finally:
        gmsh.finalize()
