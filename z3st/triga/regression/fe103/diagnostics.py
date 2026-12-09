"""Section and balance diagnostics for the FE103 stationary prototype."""

import dolfinx
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
import ufl


def diagnose(p, geometry, expected_power):
    mesh, weight = p.mesh, p.weight
    dim = mesh.topology.dim
    mesh.topology.create_connectivity(dim - 1, dim)
    face_cells = mesh.topology.connectivity(dim - 1, dim)
    n_cells = mesh.topology.index_map(dim).size_local
    n_faces = mesh.topology.index_map(dim - 1).size_local
    interior = [face_cells.links(i) for i in range(n_faces) if len(face_cells.links(i)) == 2]
    first, second = np.asarray(interior).T
    adjacency = coo_matrix((np.ones(len(first)), (first, second)), shape=(n_cells, n_cells))
    assert connected_components(adjacency, directed=False, return_labels=False) == 1

    def scalar(form):
        return float(dolfinx.fem.assemble_scalar(dolfinx.fem.form(form)))

    def facets(name):
        return p.facet_tags.find(p.label_map[name])

    def dofs(space, name):
        return dolfinx.fem.locate_dofs_topological(space, dim - 1, facets(name))

    coords = p.V_m.tabulate_dof_coordinates()
    coords_t = p.V_t.tabulate_dof_coordinates()
    u = p.u.x.array.reshape(-1, 2)
    temp = p.T.x.array
    if not np.isfinite(u).all() or not np.isfinite(temp).all():
        raise ValueError("Nonfinite temperature or displacement")
    supports = [np.max(np.abs(u[dofs(p.V_m, name), component]))
                for name, component in (("axis", 0), ("support", 1))]
    np.testing.assert_allclose(supports, 0, atol=1e-12)

    def mean(name, area, internal):
        selected = facets(name)
        assert len(selected) and all(len(face_cells.links(f)) == (2 if internal else 1) for f in selected)
        measure = ufl.Measure("dS" if internal else "ds", domain=mesh,
                              subdomain_data=p.facet_tags)(p.label_map[name])
        w, uz = (ufl.avg(weight), ufl.avg(p.u[1])) if internal else (weight, p.u[1])
        np.testing.assert_allclose(scalar(w * measure), area, rtol=1e-9)
        return scalar(w * uz * measure) / area

    zr, rf, ri, ro = (geometry[key] for key in
                      ("inner_radius_1", "outer_radius_1", "inner_radius_2", "outer_radius_2"))
    spans = {}
    tube_area = np.pi * (ro**2 - ri**2)
    pin_area = np.pi * geometry["pin_radius_m"]**2
    for name, bottom, top, area, bottom_internal, top_internal in (
        ("fuel", "fuel_bottom", "fuel_top", np.pi * (rf**2 - zr**2), True, True),
        ("cladding", "tube_bottom", "tube_top", tube_area, True, True),
        ("assembly", "pin_bottom", "pin_top", pin_area, False, False),
        ("cladding_legacy_gauge", "tube_bottom", "tube_stack_top", tube_area, True, True),
        ("assembly_legacy_gauge", "support", "pin_top", pin_area, True, False),
    ):
        spans[name] = mean(top, area, top_internal) - mean(bottom, area, bottom_internal)

    planes = geometry["axial_planes_m"]
    free_length = planes["cap_inner_top"] - planes["stack_top"]
    lower_free = dofs(p.V_m, "free_bottom")
    upper_free = dofs(p.V_m, "free_top")
    lower_free = lower_free[np.argsort(coords[lower_free, 0])]
    upper_free = upper_free[np.argsort(coords[upper_free, 0])]
    np.testing.assert_allclose(coords[lower_free, 0], coords[upper_free, 0], rtol=0, atol=1e-10)
    free_deformed = free_length + u[upper_free, 1] - u[lower_free, 1]
    if free_deformed.min() <= 0:
        raise ValueError("The adiabatic upper free volume has closed")

    sink_test = dolfinx.fem.Function(p.V_t)
    for name in ("wet", "pin_top"):
        sink_test.x.array[dofs(p.V_t, name)] = 1
    for name in ("stack_gap", "clad_gap", "free_bottom", "free_top"):
        np.testing.assert_array_equal(sink_test.x.array[dofs(p.V_t, name)], 0)

    stress_space = dolfinx.fem.functionspace(mesh, ("DG", 0, (3, 3)))
    stress = dolfinx.fem.Function(stress_space)
    materials = {}
    stress_profiles = {}
    reaction = 0
    for name, card in p.materials.items():
        tag = p.label_map[name]
        measure = p.dx_tags[tag]
        power = scalar(weight * p.q_third * measure)
        np.testing.assert_allclose(power, expected_power if name == "fuel" else 0, rtol=1e-10, atol=1e-9)
        reaction += weight * (p.q_third * sink_test - card["k"] *
                              ufl.dot(ufl.grad(p.T), ufl.grad(sink_test))) * measure
        cells = p.cell_tags.find(tag)
        expr = dolfinx.fem.Expression(p.stress[name], stress_space.element.interpolation_points)
        stress.interpolate(expr, cells0=cells)
        indices = [stress_space.dofmap.cell_dofs(int(c))[0] for c in cells]
        values = stress.x.array.reshape(-1, 3, 3)[indices]
        if not np.isfinite(values).all():
            raise ValueError(f"Nonfinite cell stress in {name}")
        deviator = values - np.trace(values, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3
        vm = np.sqrt(1.5 * (deviator**2).sum(axis=(1, 2)))
        rz = mesh.geometry.x[mesh.geometry.dofmap[cells], :2].mean(axis=1)
        materials[name] = {
            "power_W": power, "von_mises_cell_max_Pa": float(vm.max()),
            "von_mises_peak_rz_m": rz[vm.argmax()].tolist(),
        }
        if name in ("fuel", "ss304"):
            cell_z = mesh.geometry.x[mesh.geometry.dofmap[cells], 1]
            bounds = np.column_stack((cell_z.min(axis=1), cell_z.max(axis=1))).round(10)
            layers, groups = np.unique(bounds, axis=0, return_inverse=True)
            peaks = np.zeros(len(layers))
            np.maximum.at(peaks, groups, vm)
            stress_profiles[name] = (layers, peaks)

    extracted = scalar(reaction)
    np.testing.assert_allclose(extracted, expected_power, rtol=1e-6, atol=1e-6)
    length = geometry["Lz"]

    def profile(coordinates, field, selected, active):
        z = coordinates[selected, 1]
        if active:
            selected = selected[(z >= -1e-10) & (z <= length + 1e-10)]
            z = coordinates[selected, 1]
        order = np.argsort(z)
        assert len(order) > 1 and np.all(np.diff(z[order]) > 1e-10)
        return z[order], field[selected[order]]

    def radial_nodes(coordinates, radius):
        return np.flatnonzero(np.isclose(coordinates[:, 0], radius, rtol=0, atol=1e-10))

    z, fuel_ur = profile(coords, u[:, 0], dofs(p.V_m, "stack_gap"), True)
    zc, clad_ur = profile(coords, u[:, 0], dofs(p.V_m, "clad_gap"), True)
    np.testing.assert_allclose(z, zc, rtol=0, atol=1e-10)
    np.testing.assert_allclose(z[[0, -1]], [0, length], rtol=0, atol=1e-10)
    gap = ri - rf + clad_ur - fuel_ur
    if gap.min() <= 0:
        raise ValueError("Invalid closed gap under the prescribed open-gap assumption")
    traces = {
        "zr_axis": profile(coords_t, temp, dofs(p.V_t, "axis"), True),
        "fuel_inner": profile(coords_t, temp, radial_nodes(coords_t, zr), True),
        "fuel_outer": profile(coords_t, temp, dofs(p.V_t, "stack_gap"), True),
        "clad_inner": profile(coords_t, temp, dofs(p.V_t, "clad_gap"), True),
        "clad_outer": profile(coords_t, temp, radial_nodes(coords_t, ro), True),
    }
    motion = {
        "fuel_outer": profile(coords, u[:, 1], dofs(p.V_m, "stack_gap"), True),
        "clad_outer": profile(coords, u[:, 1], radial_nodes(coords, ro), False),
    }
    axis = dofs(p.V_m, "axis")
    for label, selection in (
        ("assembly_axis", coords[axis, 1] <= planes["stack_top"] + 1e-10),
        ("upper_axis", coords[axis, 1] >= planes["cap_inner_top"] - 1e-10),
    ):
        motion[label] = profile(coords, u[:, 1], axis[selection], False)
    peak = int(temp.argmax())
    return {
        "Tmax_K": float(temp[peak]), "Tmax_rz_m": coords_t[peak, :2].tolist(),
        "delta_length_m": spans, "max_abs_ur_m": float(np.abs(u[:, 0]).max()),
        "max_abs_uz_m": float(np.abs(u[:, 1]).max()),
        "max_axis_abs_ur_m": float(supports[0]), "max_support_abs_uz_m": float(supports[1]),
        "face_connected_components": 1, "sink_W": extracted,
        "upper_free_space_m": free_length,
        "upper_free_space_deformed_min_m": float(free_deformed.min()),
        "energy_imbalance_W": extracted - expected_power, "materials": materials,
        "gap": {"minimum_m": float(gap.min()), "mean_m": float(np.trapezoid(gap, z) / length),
                "maximum_m": float(gap.max()), "minimum_z_m": float(z[gap.argmin()])},
        "profiles": {"gap": (z, gap), "temperature": traces, "uz": motion,
                     "stress_cell_layer_max": stress_profiles},
    }
