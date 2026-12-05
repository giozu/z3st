# Literature note on the TRIGA Mark II reactor at the University of Pavia

## Sources and pagination

- **Pavia** — Chiesa et al., *Fuel burnup analysis of the TRIGA Mark II reactor at the University of Pavia*, Annals of Nuclear Energy 96 (2016), 270–276. [Journal article](https://doi.org/10.1016/j.anucene.2016.06.008) · [Author preprint](https://arxiv.org/pdf/1511.06274)
- **RC-1** — Chiesa et al., *Characterization of TRIGA RC-1 neutron irradiation facilities for radiation damage testing*, European Physical Journal Plus 135 (2020), article 349. [Journal article](https://doi.org/10.1140/epjp/s13360-020-00334-7) · [Author preprint](https://arxiv.org/pdf/1911.09374)

Pavia page locators use the published journal pagination. RC-1 is identified by its published article number and figure identifiers. RC-1 page locators refer to the linked author preprint.

## Pavia reactor and fuel elements

| Paper and locator | Reported statement and values | Thesis use and applicability |
|---|---|---|
| Pavia, §1, pp. 270–271, Fig. 1 (p. 271) | LENA pool-type TRIGA Mark II, nominally **250 kW**, first critical in **1965**. The cylindrical core has **90 slots in five concentric rings** for fuel, graphite, control rods and irradiation channels. Fig. 1 shows the 1965 arrangement. | **Direct Pavia.** Establish the reactor description and identify the historical core layout. |
| Pavia, §1, pp. 270–271 | The introductory bulk description gives **8 wt% U**, enriched to **20 wt% U-235 within the uranium**, **91 wt% Zr** and **1 wt% H**. The paper also distinguishes type-specific Zr:H atomic ratios. | **Direct Pavia.** Cite the nominal composition and distinguish mass fractions, enrichment and atomic ratios. |
| Pavia, §1, pp. 270–271 | **FE101:** aluminium cladding, **Zr:H = 1:1**, two samarium-bearing burnable-poison disks. | **Direct Pavia.** Cite the FE101 construction when introducing the Z3ST model. |
| Pavia, §1, pp. 270–271 | **FE103:** stainless-steel cladding, **Zr:H = 1:1.6**, central zirconium rod. | **Direct Pavia.** Cite the FE103 construction and the geometric and material differences from FE101. |
| Pavia, §1, pp. 270–271 | **FE104:** stainless-steel cladding, **Zr:H = 1:1.6**, central zirconium rod and a molybdenum-bearing burnable-poison disk. | **Direct Pavia.** Distinguish the two steel-clad series. |

## Historical burnup reconstruction

| Paper and locator | Reported statement and values | Thesis use and applicability |
|---|---|---|
| Pavia, §1, pp. 270–271, Fig. 1 (p. 271) | The 1965 initial core used fresh elements. The MCNP5 model took the original isotopic composition from manufacturer data. | **Direct Pavia, historical model.** Cite the provenance of the initial condition for the historical reconstruction. |
| Pavia, §§2–3, pp. 271–272, Eq. (1) (p. 271) | For each configuration, MCNP5 supplied local fluxes and spectra with full-power thermal effects (**250 kW**) and historical control-rod positions. The authors folded ENDF/B-VII cross sections with the spectra, evolved isotope concentrations using fission yields, capture/transmutation and decay, then prepared the next MCNP5 input with updated compositions and element positions. | **Direct Pavia, historical method.** Cite the precedent for transport–depletion feedback and following individual elements through core moves. |
| Pavia, §3, p. 272 | Over about **3,500 operating hours at 250 kW**, flux changes attributed to aging were **below 3% at all core positions** in their tests. Reconfiguration could change flux by **more than 10%**. The authors treated the flux distribution as effectively constant within each of **27 historical steps** across **1965–2013**. | **Direct Pavia, model result.** Explain why configuration history governed the transport-update schedule. |
| Pavia, §§2–3, pp. 271–273 | Burnup varies across the core and changes the flux and power distributions. Elements could be replaced, added or moved, and the next step used their updated locations and inventories. | **Direct Pavia, historical model.** Distinguish an element’s irradiation history from the history of a fixed lattice position. |
| Pavia, §3, p. 273, approximation 1 | **Every fuel element was split into five axial sections** to represent axial flux variation. The authors tested additional axial or radial sections and reported compatible results within their model uncertainties. They retained five sections to save computation time. The passage gives neither the finer meshes nor a quantity-specific convergence tolerance. | **Direct Pavia, historical model.** Cite as a spatial discretization precedent with its stated uncertainty scope. |
| Pavia, §3, p. 272, approximations 3–4 | Each historical step used **6 h ON** subintervals. OFF intervals were sized to span the recorded calendar time between configurations. Xe-135 was evaluated separately because of its daily variability, using a representative week of **6 h/day, Monday–Friday**. | **Direct Pavia, historical approximation.** Document the distinction between accumulated irradiation and calendar time available for decay. |
| Pavia, §3, pp. 272–273, Table 1 (p. 272) | The authors screened the nuclides incorporated into MCNP5 against their estimated maximum reactivity effect, using Xe-135 as a reference and omitting candidates below **0.01% impact on k_eff**. Table 1 lists the retained burnup nuclides. | **Direct Pavia, historical model.** Explain the inventory simplification and identify the nuclides included in that study. |

## Spatial and isotopic evolution

Pavia §4, pp. 272–273, Fig. 2 (p. 273) plots calculated atomic concentrations in five sections of one element that operated from 1965 to 2013 and changed positions during its lifetime. The horizontal axis is net full-power operating time. The red series is the energy-integrated flux averaged over the central section (section 3). The figure is useful for showing spatial and temporal variation within a single element’s history. [Pavia preprint, Fig. 2](https://arxiv.org/pdf/1511.06274#page=8)

| Paper and locator | Reported behavior | Thesis use and applicability |
|---|---|---|
| Pavia, §4, pp. 272–273, Fig. 2 (p. 273) | **U-235** concentration decreases through consumption. **Pu-239** builds up through the production chain initiated by neutron capture in U-238. | **Direct Pavia, calculated example.** Describe fissile inventory evolution and the contribution of bred plutonium. |
| Pavia, §4, pp. 272–273, Fig. 2 (p. 273) | **Cs-133** builds up approximately linearly with net operating time over the plotted history, without reaching saturation. | **Direct Pavia, calculated example.** Illustrate accumulation of a fission product. |
| Pavia, §4, p. 273, Fig. 2 | **Sm-149** reaches saturation. The saturation level changes as flux and fissile concentrations change. | **Direct Pavia, calculated example.** Illustrate the effect of strong absorption on poison inventory. |
| Pavia, §4, p. 273, Fig. 2 | **Eu-155** decays to **Gd-155** with a reported half-life of **4.75 years**. Both inventories are sensitive to shutdown time because decay continues during OFF periods. Eu-155 does not reach a stable concentration over the illustrated history because the ON/OFF ratio varies. | **Direct Pavia, calculated example.** Explain why equal accumulated operating time can correspond to different isotope inventories. |

## Pavia benchmarks and the September 2013 reconfiguration

| Paper and locator | Reported statement and values | Thesis use and applicability |
|---|---|---|
| Pavia, §1, pp. 270–271 | Earlier MCNP5 work reproduced startup control-rod calibration curves and evaluated critical configurations at low power (**about 10 W**) and full power (**250 kW**). The burnup paper cites the underlying benchmark studies. | **Direct Pavia, summary of earlier work.** Establish what had been checked for the fresh-core model. |
| Pavia, §5, p. 274, Fig. 3 | At the first full-power critical configuration after each historical reconfiguration, calculated k_eff was within **±0.005** of unity. The mean and standard deviation were **1.00067 ± 0.00291**, with no evident long-term trend. The reported systematic contributions were about **0.0018** for material composition and **0.0015** for full-power thermal effects. | **Direct Pavia, historical criticality benchmark.** Cite the long-term check on the net neutronic effects of fuel aging. |
| Pavia, §5, p. 274 | With measured critical rod positions on **9 September 2013** at approximately **1.5 W**, MCNP5 gave **k_eff = 1.00117 ± 0.00025 (stat.) ± 0.00180 (syst.)**, compatible with unity when the systematic component was considered. | **Direct Pavia, low-power benchmark.** Cite a criticality check on the composition after historical irradiation. |
| Pavia, §5, p. 274, Fig. 4 | MCNP5 reproduced the **July 2013 Regulating rod** calibration curve. One position step corresponds to about **0.05 cm**. Fig. 4 shows statistical error bars. | **Direct Pavia, rod-worth benchmark.** Cite the measured versus calculated reactivity curve. |
| Pavia, §5, p. 274, Chiesa et al. (2015) | The authors report good agreement between measured and calculated **integral and fast fluxes** from a **2013** campaign. The quantitative comparison is in the cited flux paper, *Measurement and simulation of the neutron flux distribution in the TRIGA Mark II reactor core*. | **Direct Pavia, benchmark cited by the paper.** Locate the primary flux comparison separately if numerical benchmark data are needed. |
| Pavia, §5.1, pp. 274–275 | Core Excess (CE) is the reactivity with all control rods fully withdrawn. On **9 September 2013**, measured CE was **1504 ± 18 pcm** at about **10 W** and **314 ± 18 pcm** at **250 kW**. The Monday measurement was timed to avoid residual Xe-135 from the previous week. | **Direct Pavia, historical measurements.** Establish the two power conditions and the baseline for the reconfiguration. |
| Pavia, §5.1, pp. 274–275, Eq. (2) (p. 274), Fig. 5 (p. 275) | The model ranked elements using a Burnup Index that accounts for U-235 depletion and Pu-239 buildup via a fission-cross-section ratio. The selected configuration went from **83 to 80 fuel elements**. Fig. 5 maps the layouts, cladding distinctions and index scale. | **Direct Pavia, historical design and index.** Cite the core maps for the change in loading. Treat the index as a reactivity-oriented ranking metric distinct from FIMA. |
| Pavia, §5.1, p. 275 | Predicted gain **416 ± 37 pcm**, corresponding to predicted low-power CE **1920 ± 37 pcm**. After the **25 September 2013** reconfiguration, measured CE was **1851 ± 22 pcm**, reported within **2σ** of the prediction. The paper separately reports a realized gain of **325 ± 22 pcm**. | **Direct Pavia, prediction and measurement.** Compare low-power CE endpoints and quote the gain as separately reported. **CHECK before thesis use:** Subtracting the quoted initial CE from the quoted final CE gives a different value from the reported gain. Quote the published quantities separately unless this is reconciled from another source. |
| Pavia, §5.1, p. 275, Fig. 6 | The post-reconfiguration critical rod settings tabulated in Fig. 6 yielded a reported mean **k_eff = 1.00196 ± 0.00043 (stat.) ± 0.00180 (syst.)**. | **Direct Pavia, follow-up benchmark.** Cite the check of the adjusted core at multiple critical rod settings. |

## RC-1 methodology and reuse of Pavia spectra

| Paper and locator | Reported statement and values | Thesis use and applicability |
|---|---|---|
| RC-1, article 349, §2, Eqs. (1)–(2) (preprint pp. 2–3), and §4, Eqs. (4)–(5) (preprint p. 10) | Infer activation rates from gamma-spectroscopy activities and relate them to energy integrals of cross section times neutron flux. In the multigroup Bayesian unfolding, a candidate spectrum supplies the shape used to average cross sections inside each group. Group flux magnitudes are inferred from the activation data. | **Methodological.** Explain spectrum weighting and how activation measurements constrain multigroup flux. |
| RC-1, article 349, §3.2, Figs. 6–7 (preprint pp. 5–8) | Spatially distributed Al–Co monitors used Co capture and an Al threshold reaction to probe thermal/intermediate and fast responses, respectively. | **Methodological.** Cite a general experimental approach to mapping spatial flux variation with complementary reactions. |
| RC-1, article 349, §4, Fig. 8, refs. [23–26] (preprint pp. 10–13 and 15) | The candidate library contained **about 100 spectra** tallied in the Pavia MCNP core, reflector and irradiation facilities. Fig. 8 shows unity-normalized lethargy spectra for the **Pavia Rabbit Channel** at **0, 18, 25 and 32 cm** above the core mid-plane. The unfolding iteratively selected a candidate shape to calculate the group effective cross sections. Ref. [26] is the Pavia burnup paper. | **Explicit Pavia-model reuse, methodological application to RC-1.** Cite Fig. 8 for the Pavia model provenance and the shape-only role of its spectra. RC-1 facility-specific measurements have a separate reactor provenance. |

## Connections to current thesis work

- **OpenMC depletion and FIMA reconstruction.** Pavia §§2–4 provide a precedent for following individual elements through changes in position, spectrum and irradiation history, including elapsed shutdown time in isotope evolution. In the thesis, FIMA (fissions per initial metal atom) is reconstructed from the present depletion work. The Pavia paper’s Eq. (2) Burnup Index includes a Pu-239 term weighted relative to U-235 fission and serves a different purpose. Fig. 2 provides qualitative inventory context for the reconstruction. [Pavia preprint, §§2–4](https://arxiv.org/pdf/1511.06274#page=3)
- **FE101 and FE103 thermo-mechanical modelling in Z3ST.** The aluminium versus stainless-steel cladding, different Zr:H ratios and FE103 central zirconium rod provide literature support for treating the two fuel types separately. The paper supplies construction context. Material constitutive laws, boundary conditions and mechanical responses belong to the present Z3ST study. [Pavia preprint, §1](https://arxiv.org/pdf/1511.06274#page=2)
- **OpenMC axial tally resolution.** The present comparisons are **FE101 10×10 → 10×20** and **FE103 3×10 → 3×20**, doubling the axial bins with the radial count fixed for each element. The Pavia paper reports that finer axial or radial subdivisions were compatible within the uncertainties of its historical neutronics model. That result provides context for checking spatial resolution. The present thesis observation is that the global thermo-mechanical quantities examined were weakly sensitive to the axial source refinement over the tested comparisons. [Pavia preprint, §3](https://arxiv.org/pdf/1511.06274#page=6)
- **FEM mesh convergence.** The current study found local stresses more sensitive to FEM mesh refinement than the global quantities were to axial source refinement. Source tally resolution and FEM mesh resolution affect different stages of the coupled calculation, so each comparison supports a separate sensitivity statement. The historical benchmark evidence concerns the Pavia MCNP5 model’s neutronic response. Evidence for the present OpenMC and Z3ST calculations comes from the thesis’s own verification, comparisons and convergence studies. [Pavia preprint, §5](https://arxiv.org/pdf/1511.06274#page=9)

## High-priority citations for thesis

| Literature item | Paper and locator | Use |
|---|---|---|
| Pavia reactor description and original layout | Pavia, §1, pp. 270–271, Fig. 1 (p. 271) | Facility and initial-core description |
| Fuel composition and FE101/FE103/FE104 distinctions | Pavia, §1, pp. 270–271 | Fuel and cladding model provenance |
| Transport–depletion workflow | Pavia, §3, pp. 271–272, Eq. (1) (p. 271) | Historical modelling methodology |
| Flux sensitivity to aging and reconfiguration | Pavia, §3, p. 272 | Historical transport-update intervals |
| Five axial sections and finer subdivision tests | Pavia, §3, p. 273 | Spatial discretization context |
| Daily ON/OFF approximation and separate Xe-135 treatment | Pavia, §3, p. 272 | Irradiation and decay history |
| Axial isotope and flux evolution | Pavia, §4, pp. 272–273, Fig. 2 (p. 273) | Representative inventory histories |
| Criticality over the operating history | Pavia, §5, p. 274, Fig. 3 | Historical neutronics benchmark |
| Regulating rod calibration and flux benchmark reference | Pavia, §5, p. 274, Fig. 4, Chiesa et al. (2015) | Experimental checks and primary flux reference |
| 2013 Burnup Index and old/new core maps | Pavia, §5.1, pp. 274–275, Eq. (2) (p. 274), Fig. 5 (p. 275) | Core history and distinction from FIMA |
| Predicted and measured Core Excess | Pavia, §5.1, pp. 274–275 | Integral prediction check |
| Explicit reuse of Pavia MCNP spectra | RC-1, article 349, §4, Fig. 8 (preprint pp. 10–13) | Model provenance and group cross-section weighting |
