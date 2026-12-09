"""Case-local FE103 swelling coefficient with explicit independent ownership."""

import dolfinx
import numpy as np

from z3st.coupling.openmc.conservative_transfer import ConservativeTransfer
from z3st.coupling.openmc.depletion_fields import DepletionHistory
from z3st.materials.fuel_swelling import uzrh_isotropic_fission_product_eigenstrain


def eigenstrain(T, material, model=None, dim=3):
    """Reuse the verified FE101 tensor law without using BU or the heat source."""
    if model is None or not hasattr(model, "fima_input"):
        raise ValueError("An explicit FE103 FIMA input is required")
    return uzrh_isotropic_fission_product_eigenstrain(model.fima_input, dim)


def fuel_cells(problem):
    cells = problem.cell_tags.find(problem.label_map["fuel"])
    xyz = problem.mesh.geometry.x[problem.mesh.geometry.dofmap[cells], :2]
    low, high = xyz.min(axis=1), xyz.max(axis=1)
    corners = np.stack((low, np.column_stack((low[:, 0], high[:, 1])),
                        np.column_stack((high[:, 0], low[:, 1])), high), axis=1)
    if xyz.shape[1] != 4 or not np.isclose(
        xyz[:, :, None, :], corners[:, None, :, :], rtol=0, atol=1e-12
    ).all(axis=-1).any(axis=1).all():
        raise ValueError("Expected rectangular first-order fuel cells")
    bounds = np.column_stack((low[:, 0], high[:, 0], low[:, 1], high[:, 1]))
    dofs = np.array([problem.Q.dofmap.cell_dofs(int(c))[0] for c in cells])
    return cells, bounds, dofs


class SwellingInput:
    """Bind one DG0 field to the material law and replace its values in place."""

    def __init__(self, problem, destination, dofs):
        self.problem = problem
        self.destination = destination
        self.dofs = dofs
        self.field = dolfinx.fem.Function(problem.Q, name="FE103_FIMA_input")
        self.problem.fima_input = self.field

    def assign(self, values):
        values = np.broadcast_to(np.asarray(values, dtype=float), self.dofs.shape)
        if not np.isfinite(values).all() or np.any(values < 0):
            raise ValueError("Invalid FIMA")
        self.field.x.array[:] = 0
        self.field.x.array[self.dofs] = values
        self.field.x.scatter_forward()

    def set_history(self, history, time_s):
        transfer = ConservativeTransfer(history, self.destination, 8.81)
        coverage = transfer.validate_complete_coverage(self.problem.mesh.comm)
        fissions = history.fissions_at(time_s)
        mapped = transfer.fima_at(time_s)
        np.testing.assert_allclose(transfer.initial_atoms.sum(), history.initial_atoms.sum(), rtol=1e-11)
        np.testing.assert_allclose(mapped @ transfer.initial_atoms, fissions.sum(), rtol=1e-11)
        self.assign(mapped)
        return coverage

    def load_archive(self, path, time_s, reference_bounds_m):
        history = DepletionHistory(path)
        if history.shape != (3, 10):
            raise ValueError("FE103 requires 3 radial and 10 axial bins")
        bounds = history.bounds_cm / 100
        bounds[:, 2:] -= 0.0881
        ordered = reference_bounds_m.reshape(10, 3, 4).transpose(1, 0, 2).reshape(30, 4)
        np.testing.assert_allclose(bounds, ordered, rtol=0, atol=1e-12)
        coverage = self.set_history(history, time_s)
        return {"source": str(path), "sha256": history.sha256, "time_s": time_s, "coverage_error": coverage}
