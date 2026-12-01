# Thermo-elasticity of a cladding with a thin coating

Reference: case `guaina_fig5_coated` (Zircaloy 570 µm + Cr 15 µm, constant
internal pressure, T ramp at 4 K/s). Valid in the elastic phase (t < ~35 s,
negligible creep).

## Data

| | $E$ (GPa) | $\nu$ | $\alpha$ (1/K) | $t$ (mm) | $M = E/(1-\nu)$ (GPa) | $k = M\,t$ (GPa·mm) |
|---|---|---|---|---|---|---|
| Zry | 65 | 0.34 | 6.5e-6 | 0.570 | 98.5 | 56.1 |
| Cr | 223 | 0.21 | 8.2e-6 | 0.015 | 282 | 4.2 |

Notation:

- $\Delta T = T - T_{ref}$: the only $\Delta$ in this note (change in time);
- $m = (\alpha_{Cr} - \alpha_{Zr})\,\Delta T$: thermal misfit, the difference
  between the free expansions of the two materials
  ($\alpha_{Cr} - \alpha_{Zr} = 1.7\times10^{-6}$ 1/K).

## Equations

**Strain decomposition** (for each material $i$):

$$
\varepsilon_{tot,\theta} = \varepsilon_{el,\theta,i} + \alpha_i\,\Delta T,
\qquad
\varepsilon_{el,\theta,i} = \frac{\sigma_{\theta,i} - \nu_i\,(\sigma_{z,i} + \sigma_{r,i})}{E_i}
$$

**Compatibility** (bonded layers, same $\varepsilon_{tot,\theta}$):

$$
\varepsilon_{el,\theta,Zr} + \alpha_{Zr}\,\Delta T = \varepsilon_{el,\theta,Cr} + \alpha_{Cr}\,\Delta T
\quad\Rightarrow\quad
\varepsilon_{el,\theta,Zr} - \varepsilon_{el,\theta,Cr} = m
$$

The misfit must be taken up by elastic strain, i.e. by stress. If
$\alpha_{Cr} = \alpha_{Zr}$, no thermal stress arises.

**Equilibrium** (thin wall):

$$
\sigma_{\theta,Zr}\,t_{Zr} + \sigma_{\theta,Cr}\,t_{Cr} = p\,R_i
$$

## Superposition: pressure problem + thermal problem

As long as everything is linear elastic, the stress is the sum of two
independent problems:

$$
\boldsymbol\sigma = \boldsymbol\sigma^{p} + \boldsymbol\sigma^{T}
$$

| | pressure problem $\sigma^p$ | thermal problem $\sigma^T$ |
|---|---|---|
| load | $p$, with $m = 0$ | $m$, with $p = 0$ |
| equilibrium $\theta$ | $p\,R_i$ | $0$ |
| equilibrium $z$ | $p\,R_i/2$ | $0$ |
| state | $\sigma_z \approx \sigma_\theta/2$ | equibiaxial, $\sigma_z = \sigma_\theta$ |
| depends on $t$? | no ($p$ constant) | yes, through $\Delta T$ |

Each problem has its own assumptions: equibiaxiality holds only for
$\sigma^T$, because the misfit is the same in $\theta$ and $z$.

### Thermal problem

With $\sigma_r \approx 0$ and $\sigma_z = \sigma_\theta$,
$\sigma^T = M\,\varepsilon^T_{el}$, so

$$
\begin{aligned}
\varepsilon^T_{el,Zr} - \varepsilon^T_{el,Cr} &= m \\
k_{Zr}\,\varepsilon^T_{el,Zr} + k_{Cr}\,\varepsilon^T_{el,Cr} &= 0
\end{aligned}
$$

hence

$$
\varepsilon^T_{el,Cr} = -\frac{k_{Zr}}{k_{Zr} + k_{Cr}}\,m \;\;(\approx 93\%\ \text{of the misfit}),
\qquad
\varepsilon^T_{el,Zr} = +\frac{k_{Cr}}{k_{Zr} + k_{Cr}}\,m \;\;(\approx 7\%)
$$

and the tube expands as

$$
\varepsilon_{tot,\theta} = \bar\alpha\,\Delta T,
\qquad
\bar\alpha = \frac{k_{Zr}\,\alpha_{Zr} + k_{Cr}\,\alpha_{Cr}}{k_{Zr} + k_{Cr}} \approx 6.62\times10^{-6}\ \text{1/K}
$$

The tube expands with a mean $\alpha$ weighted by the layer stiffnesses; each
layer has elastic strain $(\bar\alpha - \alpha_i)\,\Delta T$: the Zry is pulled
into tension, the Cr is compressed.

**Thin-film limit** ($k_{Cr} \ll k_{Zr}$): the Zry does not feel the Cr,
$\varepsilon^T_{el,Zr} \approx 0$, and

$$
\sigma^T_{Cr} = -\frac{E_{Cr}}{1 - \nu_{Cr}}\,m
$$

### Pressure problem

The state is not equibiaxial, so $\theta$ and $z$ must be kept separate:
4 unknowns ($\sigma_\theta$, $\sigma_z$ for Zry and Cr), $\sigma_r \approx 0$,
$m = 0$:

$$
\begin{aligned}
&\text{compatibility } \theta: && \frac{\sigma_{\theta,Zr} - \nu_{Zr}\,\sigma_{z,Zr}}{E_{Zr}} = \frac{\sigma_{\theta,Cr} - \nu_{Cr}\,\sigma_{z,Cr}}{E_{Cr}} \\
&\text{compatibility } z: && \frac{\sigma_{z,Zr} - \nu_{Zr}\,\sigma_{\theta,Zr}}{E_{Zr}} = \frac{\sigma_{z,Cr} - \nu_{Cr}\,\sigma_{\theta,Cr}}{E_{Cr}} \\
&\text{equilibrium } \theta: && \sigma_{\theta,Zr}\,t_{Zr} + \sigma_{\theta,Cr}\,t_{Cr} = p\,R_i \\
&\text{equilibrium } z: && \sigma_{z,Zr}\,t_{Zr} + \sigma_{z,Cr}\,t_{Cr} = p\,R_i/2
\end{aligned}
$$

The same system with $m$ on the right-hand side of the compatibility equations
gives $\sigma^p + \sigma^T$ directly.

## Numbers ($\Delta T = 100$ K, i.e. 25 s)

$\sigma^T_{\theta,Cr}$: thin film −48 MPa, bilayer −44.6 MPa.

| MPa | $\sigma_{\theta,Zr}$ | $\sigma_{z,Zr}$ | $\sigma_{\theta,Cr}$ | $\sigma_{z,Cr}$ |
|---|---|---|---|---|
| $\sigma^p$ | 27.8 | 14.1 | 86.0 | 34.1 |
| $\sigma^T$ | +1.2 | +1.2 | −44.6 | −44.6 |
| $\sigma^p + \sigma^T$ | 29.0 | 15.3 | 41.4 | −10.5 |
| z3st, $t = 0$ ($\sigma^p$ only) | 28 | 13 | 81 | 32 |
| z3st, $t \approx 25$ s | 29 | 14 | ≈ 41 | ≈ −10 |

$\sigma^T_{Zr} = -\sigma^T_{Cr}\,t_{Cr}/t_{Zr}$ (equilibrium with zero load).

## In z3st

Zry and Cr are a single mesh with shared nodes at the interface (line 7 in
`mesh.geo`): $u$ is continuous, hence the same $\varepsilon_{tot}$ (perfect
bonding). For each material the code computes

$$
\boldsymbol\sigma = \mathbb{C} : \left(\boldsymbol\varepsilon(\mathbf u) - \alpha\,\Delta T\,\mathbf I - \boldsymbol\varepsilon_{cr}\right)
$$

solving a single problem (it does not split $\sigma^p$ and $\sigma^T$): the
misfit does not have to be imposed, it appears by itself.

## Limits

- Elastic phase only: with creep ($t >$ ~35 s) $\varepsilon_{cr}$ is added,
  the superposition $\sigma^p + \sigma^T$ no longer holds and load is
  transferred from the Zry to the Cr.
- Thin wall, $\sigma_r \approx 0$, constant $E$ ($E_{Cr}$ estimated at 1100 K).
