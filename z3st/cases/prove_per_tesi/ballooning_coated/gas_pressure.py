import numpy as np
import dolfinx


class GasPressureModel:
    """Legge dei gas ideali p * V_gap = k_r * T con V_gap(t) integrato lungo l'altezza y."""

    def __init__(
        self,
        p0: float = 4.1e6,
        T0: float = 823.0,
        r_clad_in0: float = 4.18e-3,
        r_fuel0: float = 4.095e-3,
        height0: float = 77.0e-3,
        r_col: int = 0,
        y_col: int = 1,
    ):
        self.p0 = float(p0)
        self.T0 = float(T0)
        self.r_clad_in0 = float(r_clad_in0)
        self.r_fuel0 = float(r_fuel0)
        self.height0 = float(height0)
        self.r_col = int(r_col)
        self.y_col = int(y_col)

        self.V0 = self.compute_gap_volume_uniform(
            self.r_clad_in0, self.r_fuel0, self.height0
        )
        if self.V0 <= 0.0:
            raise ValueError(
                f"Initial gap volume V0={self.V0} is non-positive; check r_clad_in0 > r_fuel0."
            )
        self.k_r = (self.p0 * self.V0) / self.T0

    @staticmethod
    def compute_gap_volume_uniform(r_clad_in: float, r_fuel: float, height: float) -> float:
        return float(np.pi * max(0.0, r_clad_in**2 - r_fuel**2) * height)

    def _extract_inner_profile(self, u: dolfinx.fem.Function):
        """Restituisce quota y ordinata e r_clad_in(y) = Ri + ur(y) lungo il bordo interno."""
        import dolfinx.fem as fem

        mesh = u.function_space.mesh
        coords = mesh.geometry.x                       # (n_nodi_geom, gdim)
        gdim = coords.shape[1]

        # Valuta u nei nodi geometrici (allinea ur a coords)
        import dolfinx.geometry as geom

        points = np.zeros((coords.shape[0], 3), dtype=np.float64)
        points[:, :gdim] = coords[:, :gdim]

        # Trova la cella che contiene ciascun punto (API dolfinx >= 0.11)
        bb_tree = geom.bb_tree(mesh, mesh.topology.dim)
        collisions = geom.compute_collisions_points(bb_tree, points)
        colliding_cells = geom.compute_colliding_cells(mesh, collisions, points)
        cells = np.zeros(points.shape[0], dtype=np.int32)
        for i in range(points.shape[0]):
            links = colliding_cells.links(i)
            cells[i] = int(links[0]) if len(links) > 0 else -1

        u_vals = u.eval(points, cells)                 # (n_nodi_geom, n_comp)
        if u_vals.ndim == 1:
            u_vals = u_vals.reshape(-1, 1)

        r0 = coords[:, self.r_col]
        y0 = coords[:, self.y_col]
        ur = u_vals[:, self.r_col]                     # ora allineato a coords

        tol = max(1e-7, 1e-3 * self.r_clad_in0)
        mask_inner = np.isclose(r0, self.r_clad_in0, atol=tol)
        if np.sum(mask_inner) < 2:
            order_r = np.argsort(np.abs(r0 - self.r_clad_in0))
            mask_inner = np.zeros_like(r0, dtype=bool)
            mask_inner[order_r[: max(2, len(r0) // 10)]] = True

        y_in = y0[mask_inner]
        r_curr_in = r0[mask_inner] + ur[mask_inner]

        order = np.argsort(y_in)
        y_sorted = y_in[order]
        r_sorted = r_curr_in[order]

        y_keys, inv = np.unique(np.round(y_sorted, decimals=12), return_inverse=True)
        r_sum = np.zeros_like(y_keys, dtype=float)
        y_sum = np.zeros_like(y_keys, dtype=float)
        counts = np.bincount(inv)

        np.add.at(r_sum, inv, r_sorted)
        np.add.at(y_sum, inv, y_sorted)

        r_prof = np.maximum(0.0, r_sum / np.maximum(counts, 1))
        y_prof = y_sum / np.maximum(counts, 1)
        return y_prof, r_prof

    def compute_gap_volume(self, u: dolfinx.fem.Function, r_fuel_profile=None) -> float:
        """Calcola V_gap(t) = int pi * (r_clad_in(y)^2 - r_fuel(y)^2) dy."""
        y_prof, r_in_prof = self._extract_inner_profile(u)
        if len(y_prof) < 2:
            r_in = float(r_in_prof[0]) if len(r_in_prof) == 1 else self.r_clad_in0
            r_f = self.r_fuel0 if r_fuel_profile is None else float(np.mean(r_fuel_profile))
            return self.compute_gap_volume_uniform(r_in, r_f, self.height0)

        if r_fuel_profile is None:
            r_f_prof = np.full_like(r_in_prof, self.r_fuel0, dtype=float)
        elif np.ndim(r_fuel_profile) == 0:
            r_f_prof = np.full_like(r_in_prof, float(r_fuel_profile), dtype=float)
        else:
            r_f_prof = np.asarray(r_fuel_profile, dtype=float)

        integrand = np.pi * np.maximum(0.0, r_in_prof**2 - r_f_prof**2)
        trapz_fn = np.trapezoid
        return float(trapz_fn(integrand, y_prof))

    def pressure(self, T_gas: float, u: dolfinx.fem.Function, r_fuel_profile=None) -> float:
        V_gap = self.compute_gap_volume(u, r_fuel_profile=r_fuel_profile)
        p = float(self.k_r * float(T_gas) / max(V_gap, 1e-18))
        print(f"[gas] T={float(T_gas):.1f} K | V_gap={V_gap:.4e} m^3 | p={p:.4e} Pa")
        return p