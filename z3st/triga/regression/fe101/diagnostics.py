"""Measure the stationary FE101 fields and check the feasibility solve."""

import dolfinx
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
import ufl


def diagnose(problem, geometry, segment, power_per_length):
    p = problem
    labels = geometry["labels"]
    mesh = p.mesh
    dim = mesh.topology.dim
    mesh.topology.create_connectivity(dim - 1, dim)
    face_cells = mesh.topology.connectivity(dim - 1, dim)
    n_cells = mesh.topology.index_map(dim).size_local
    n_faces = mesh.topology.index_map(dim - 1).size_local
    edges = [face_cells.links(i) for i in range(n_faces) if len(face_cells.links(i)) == 2]
    first, second = np.asarray(edges).T
    adjacency = coo_matrix((np.ones(len(first)), (first, second)), shape=(n_cells, n_cells))
    n_components = connected_components(adjacency, directed=False, return_labels=False)
    if n_components != (2 if segment else 1):
        raise RuntimeError(f"Unexpected number of face-connected components: {n_components}")

    def scalar(expression):
        return float(dolfinx.fem.assemble_scalar(dolfinx.fem.form(expression)))

    def facets(name):
        return p.facet_tags.find(labels[name])

    def facet_dofs(space, name):
        return dolfinx.fem.locate_dofs_topological(space, dim - 1, facets(name))

    weight = p.weight
    coordinates = p.V_m.tabulate_dof_coordinates()
    u = p.u.x.array.reshape(-1, 2)
    if not np.isfinite(u).all() or not np.isfinite(p.T.x.array).all():
        raise RuntimeError("Nonfinite temperature or displacement")
    supports = ("fuel_bottom", "clad_support") if segment else ("support",)
    axis_ur = np.max(np.abs(u[facet_dofs(p.V_m, "axis"), 0]))
    support_uz = max(np.max(np.abs(u[facet_dofs(p.V_m, name), 1])) for name in supports)
    np.testing.assert_allclose([axis_ur, support_uz], 0, atol=1e-12)

    def section(name, expected_area, interior=False):
        selected = facets(name)
        if not len(selected) or any(len(face_cells.links(f)) != (2 if interior else 1) for f in selected):
            raise RuntimeError(f"Unexpected face connectivity on section {name}")
        if interior:
            measure = ufl.Measure("dS", domain=mesh, subdomain_data=p.facet_tags)(labels[name])
            weighted_area = ufl.avg(weight)
            displacement = ufl.avg(p.u[1])
        else:
            measure = p.ds_tags[labels[name]]
            weighted_area = weight
            displacement = p.u[1]
        area = scalar(weighted_area * measure)
        np.testing.assert_allclose(area, expected_area, rtol=1e-9, atol=0)
        return scalar(weighted_area * displacement * measure) / area

    def elongation(bottom, top, area, interior=False):
        uz_bottom = section(bottom, area, interior)
        uz_top = section(top, area, interior)
        top_uz = u[facet_dofs(p.V_m, top), 1]
        return {
            "delta_length_m": uz_top - uz_bottom,
            "bottom_mean_uz_m": uz_bottom,
            "top_mean_uz_m": uz_top,
            "top_uz_range_m": [float(top_uz.min()), float(top_uz.max())],
        }

    rf, ri, ro = (geometry[key] for key in ("outer_radius_1", "inner_radius_2", "outer_radius_2"))
    if segment:
        # The segment top cuts are external and have diagnostic-only tags.
        tube_area = np.pi * (ro**2 - ri**2)
    else:
        tube_area = np.pi * (ro**2 - rf**2)

    power = {}
    stress_space = dolfinx.fem.functionspace(mesh, ("DG", 0, (3, 3)))
    stress = dolfinx.fem.Function(stress_space)
    materials = {}
    # Use the sum of constrained nodal thermal reactions for the heat removed
    # by the 300 K sink. The gap traces have zero test value here.
    sink_test = dolfinx.fem.Function(p.V_t)
    wet = ("wet",) if segment else ("wet", "pin_top")
    for name in wet:
        sink_test.x.array[facet_dofs(p.V_t, name)] = 1
    for name in ("fuel_gap", "clad_gap"):
        np.testing.assert_array_equal(sink_test.x.array[facet_dofs(p.V_t, name)], 0)

    reaction_form = 0
    for name, card in p.materials.items():
        measure = p.dx_tags[labels[name]]
        power[name] = scalar(weight * p.q_third * measure)
        reaction_form += weight * (
            p.q_third * sink_test - card["k"] * ufl.dot(ufl.grad(p.T), ufl.grad(sink_test))
        ) * measure

        selected = p.cell_tags.find(labels[name])
        stress.interpolate(dolfinx.fem.Expression(p.stress[name], stress_space.element.interpolation_points),
                           cells0=selected)
        indices = [stress_space.dofmap.cell_dofs(int(c))[0] for c in selected]
        tensors = stress.x.array.reshape(-1, 3, 3)[indices]
        if not np.isfinite(tensors).all():
            raise RuntimeError(f"Nonfinite cell stress in {name}")
        dev = tensors - np.trace(tensors, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3
        material_u = u[p.mgr.locate_domain_dofs(labels[name], p.V_m)]
        materials[name] = {
            "von_mises_cell_max_Pa": float(np.sqrt(1.5 * (dev**2).sum(axis=(1, 2))).max()),
            "max_abs_uz_m": float(np.abs(material_u[:, 1]).max()),
            "max_abs_ur_m": float(np.abs(material_u[:, 0]).max()),
        }

    extracted = scalar(reaction_form)
    expected = power_per_length * geometry["Lz"]
    np.testing.assert_allclose(power["fuel"], expected, rtol=1e-9, atol=1e-8)
    np.testing.assert_allclose([value for name, value in power.items() if name != "fuel"], 0, atol=1e-8)
    np.testing.assert_allclose(extracted, expected, rtol=1e-6, atol=1e-6)

    def ordered_trace(space, name, values):
        ids = facet_dofs(space, name)
        z = space.tabulate_dof_coordinates()[ids, 1]
        order = np.argsort(z)
        return z[order], values[ids][order]

    z, fuel_ur = ordered_trace(p.V_m, "fuel_gap", u[:, 0])
    z_clad, clad_ur = ordered_trace(p.V_m, "clad_gap", u[:, 0])
    np.testing.assert_allclose(z, z_clad, rtol=0, atol=1e-10)
    gap = ri - rf + clad_ur - fuel_ur
    if gap.min() <= 0:
        raise RuntimeError("The prescribed open-gap model predicts geometric closure")
    z_t, fuel_temp = ordered_trace(p.V_t, "fuel_gap", p.T.x.array)
    z_tc, clad_temp = ordered_trace(p.V_t, "clad_gap", p.T.x.array)
    np.testing.assert_allclose(z_t, z_tc, rtol=0, atol=1e-10)
    gap_power = 2 * np.pi * rf * float(p._h_gap_const.value) * np.trapezoid(fuel_temp - clad_temp, z_t)
    if segment:
        np.testing.assert_allclose(gap_power, expected, rtol=1e-6, atol=1e-6)

    center_nodes = p.V_t.tabulate_dof_coordinates()
    on_axis = np.isclose(center_nodes[:, 0], 0.0, atol=1e-12)
    z_axis = center_nodes[on_axis, 1]
    temperatures = p.T.x.array[on_axis]
    order = np.argsort(z_axis)
    mid = geometry["Lz"] / 2
    profiles = {
        str(fraction): float(np.interp(fraction * geometry["Lz"], z_axis[order], temperatures[order]))
        for fraction in (0, 0.1, 0.25, 0.5, 0.75, 0.9, 1)
    }

    sections = {
        "fuel": elongation("fuel_bottom", "fuel_top", np.pi * rf**2, interior=not segment),
        "cladding": elongation(
            "clad_support" if segment else "tube_bottom", "tube_top", tube_area, interior=not segment
        ),
    }
    bonded_faces = 0
    if not segment:
        sections["assembly"] = elongation("support", "pin_top", np.pi * geometry["pin_radius_m"]**2)
        bonded = np.concatenate([facets(name) for name in ("bonded", "fuel_top", "fuel_bottom")])
        if not all(len(face_cells.links(f)) == 2 for f in bonded):
            raise RuntimeError("A bonded interface has disconnected traces")
        bonded_faces = len(bonded)

    result = {
        "face_connected_components": int(n_components),
        "bonded_interior_facets": bonded_faces,
        "max_axis_abs_ur_m": float(axis_ur),
        "max_support_abs_uz_m": float(support_uz),
        "power_by_material_W": power,
        "sink_reaction_W": extracted,
        "energy_imbalance_W": extracted - sum(power.values()),
        "power_across_open_gap_W": float(gap_power),
        "Tmax_K": float(p.T.x.array.max()),
        "Tmin_K": float(p.T.x.array.min()),
        "fuel_axis_temperature_K_by_active_fraction": profiles,
        "midplane_gap_temperature_jump_K": float(np.interp(mid, z_t, fuel_temp - clad_temp)),
        "midplane_fuel_surface_ur_m": float(np.interp(mid, z, fuel_ur)),
        "minimum_deformed_gap_m": float(gap.min()),
        "max_abs_ur_m": float(np.abs(u[:, 0]).max()),
        "max_abs_uz_m": float(np.abs(u[:, 1]).max()),
        "sections": sections,
        "materials": materials,
    }
    if segment:
        # Exact steady solution for uniform heating, insulated ends, and an
        # outer wall at 300 K. This benchmark uses no archived numerical field.
        center = 300 + power_per_length * (
            np.log(ro / ri) / (2 * np.pi * p.materials["aluminum"]["k"])
            + 1 / (2 * np.pi * rf * float(p._h_gap_const.value))
            + 1 / (4 * np.pi * p.materials["fuel"]["k"])
        )
        result["analytic_segment_Tmax_K"] = float(center)
        np.testing.assert_allclose(result["Tmax_K"], center, rtol=0, atol=0.1)
    return result
