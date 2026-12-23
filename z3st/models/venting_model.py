# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: An open-source FEniCSx framework for thermo-mechanical analysis
# Author: Giovanni Zullo
# Version: 0.4.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---

import dolfinx
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components


class VentingModel:
    """Loss of pressure of a gas-filled cavity reached by an open crack.

    A Neumann boundary condition with a ``vent`` block is a closed cavity: it
    keeps its prescribed traction until a path of broken material joins it to
    an outlet, and from then on carries the outlet traction. In
    ``boundary_conditions.yaml``::

        - type: Neumann
          region: pore_1
          traction: [-10.0e+6, -20.0e+6]
          vent: {outlet: [ymax], damage: 0.9, traction: 0.0}

    ``outlet``    boundary regions open to the outside (required)
    ``damage``    damage above which material is an open gas path (default 0.9)
    ``traction``  traction after venting, same sign convention (default 0.0)

    The path may cross other cavities. A crack that starts at a cavity and
    ends inside the solid does not vent it. Venting is irreversible, and the
    step is solved again at the same load until no further cavity opens.

    Not represented: the pressure drop as the gas expands into a closed crack
    or into a neighbouring cavity, the gas pressure on the crack faces, and the
    time the gas needs to flow out.
    """

    @staticmethod
    def parse_vent(bc_info, region_name, label_map):
        """Validated ``vent`` block of a Neumann BC, or None if absent."""
        vent = bc_info.get("vent")
        if vent is None:
            return None
        outlet = vent.get("outlet")
        if not outlet:
            raise ValueError(f"vent on region '{region_name}' requires 'outlet' regions.")
        outlet = [outlet] if isinstance(outlet, str) else list(outlet)
        unknown = [r for r in outlet if r not in label_map]
        if unknown:
            raise ValueError(f"vent on region '{region_name}': unknown outlet {unknown}.")
        damage = float(vent.get("damage", 0.9))
        if not 0.0 < damage <= 1.0:
            raise ValueError(f"vent.damage must be in (0, 1], got {damage}.")
        return {"outlet": outlet, "damage": damage, "traction": float(vent.get("traction", 0.0))}

    def _venting_bcs(self):
        return [bc for bcs in self.traction.values() for bc in bcs if bc.get("vent")]

    def check_venting(self):
        """Refuse the settings under which solving a step twice is wrong."""
        if not self._venting_bcs():
            return
        if not (self.on.get("damage", False) or self.on.get("cohesive", False)):
            raise ValueError("vent requires the damage or the cohesive model.")
        if self.mesh.comm.size > 1:
            raise NotImplementedError("vent is serial only: the crack path is not followed across ranks.")
        history = [m for m in ("thermal", "plasticity", "cluster", "porosity", "contact") if self.on.get(m, False)]
        if any(self.creep_active(m) for m in self.materials.values()):
            history.append("creep")
        if history:
            raise NotImplementedError(
                f"vent solves a step more than once and is not available with {history}."
            )

    def update_venting(self):
        """Open every cavity now connected to an outlet; return their names."""
        closed = [bc for bc in self._venting_bcs() if not bc["vented"]]
        if not closed:
            return []

        fdim = self.mesh.topology.dim - 1

        def region_dofs(region_id):
            return dolfinx.fem.locate_dofs_topological(self.V_d, fdim, self.facet_tags.find(region_id))

        opened = []
        # One graph per (outlets, threshold): normally a single one.
        for outlet, damage in {(tuple(bc["vent"]["outlet"]), bc["vent"]["damage"]) for bc in closed}:
            broken = self.D.x.array >= damage
            n = broken.size
            cells = self.V_d.dofmap.list
            # Broken nodes sharing a cell are joined.
            rows, cols = [], []
            for i in range(cells.shape[1]):
                for j in range(i + 1, cells.shape[1]):
                    both = broken[cells[:, i]] & broken[cells[:, j]]
                    rows.append(cells[both, i])
                    cols.append(cells[both, j])
            # One extra node for each cavity, and one (n) for the outside.
            cavities = [bc for bc in self._venting_bcs()]
            links = [(n + 1 + k, bc["id"]) for k, bc in enumerate(cavities)]
            links += [(n, self.label_map[r]) for r in outlet]
            for node, region_id in links:
                dofs = region_dofs(region_id)
                dofs = dofs[broken[dofs]]
                rows.append(np.full(dofs.size, node))
                cols.append(dofs)
            rows, cols = np.concatenate(rows), np.concatenate(cols)
            size = n + 1 + len(cavities)
            graph = coo_matrix((np.ones(rows.size), (rows, cols)), shape=(size, size))
            _, component = connected_components(graph, directed=False)

            for k, bc in enumerate(cavities):
                same = tuple(bc["vent"]["outlet"]) == outlet and bc["vent"]["damage"] == damage
                if same and not bc["vented"] and component[n + 1 + k] == component[n]:
                    if bc.get("injection"):
                        bc["injection"]["lost"] = self.cavity_volume(bc)
                    bc["vented"] = True
                    # The assembled forms hold this Constant by reference.
                    bc["const"].value = bc["vent"]["traction"]
                    opened.append(bc["region_name"])
        if opened:
            print(f"  [INFO] Step {self.current_step}: vented {', '.join(opened)}")
        return opened
