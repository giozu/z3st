import h5py
import numpy as np
import matplotlib.pyplot as plt
from z3st.materials.zircaloy import OVERSTRAIN

BURST_PCT = 100.0 * OVERSTRAIN
RO_INTERFACE = 4.75e-3  # m, interfaccia Zry/Cr (Ro in mesh.geo)

def parse_time_key(key: str) -> float:
    return float(key.replace("_", "."))

def hoop_strain_series_coated(path="output/simulation.h5"):
    times, eps_max_zry, eps_max_cr = [], [], []
    with h5py.File(path, "r") as f:
        points = np.asarray(f["Mesh/mesh/geometry"][:], dtype=float)
        r = points[:, 0]
        # maschere per materiale (nodi all'interfaccia vanno in entrambi)
        mask_zry = r <= RO_INTERFACE + 1e-12
        mask_cr  = r >= RO_INTERFACE - 1e-12
        print(f"nodi totali: {len(r)}, Zry: {mask_zry.sum()}, Cr: {mask_cr.sum()}, interfaccia: {(mask_zry & mask_cr).sum()}")

        disp_grp = f["Function/Displacement"]
        keys = sorted(disp_grp.keys(), key=parse_time_key)

        for k, key in enumerate(keys):
            u = np.asarray(disp_grp[key][:], dtype=float).reshape(len(r), -1)
            if k == 0:
                print("punti", points.shape, "u shape", u.shape)

            lam = 1.0 + u[:, 0] / r
            ok = np.isfinite(lam) & (r > 0) & (lam > 0)
            if ok.sum() < 0.99 * lam.size:
                print(f"[WARN] t={parse_time_key(key):.0f} s: serie troncata (NaN/invalid)")
                break

            eps_th = np.log(lam[ok])
            r_ok = r[ok]
            mask_zry_ok = r_ok <= RO_INTERFACE + 1e-12
            mask_cr_ok  = r_ok >= RO_INTERFACE - 1e-12

            times.append(parse_time_key(key))
            eps_max_zry.append(float(eps_th[mask_zry_ok].max()) if mask_zry_ok.any() else 0.0)
            eps_max_cr.append(float(eps_th[mask_cr_ok].max()) if mask_cr_ok.any() else 0.0)

    return np.array(times), np.array(eps_max_zry), np.array(eps_max_cr)


times, eps_zry, eps_cr = hoop_strain_series_coated()
eps_zry_pct = 100.0 * eps_zry
eps_cr_pct  = 100.0 * eps_cr
print(f"{len(times)} punti, t_max={times[-1]:.1f} s")
print(f"  Zry: eps_theta_max={eps_zry_pct[-1]:.2f}%")
print(f"  Cr:  eps_theta_max={eps_cr_pct[-1]:.2f}%")

fig, ax = plt.subplots(figsize=(7.5, 4.5))
ax.plot(times, eps_zry_pct, ls="-", lw=0.9, marker="", label=r"Zry: max $\varepsilon_\theta^{true}$", color="tab:blue")
ax.plot(times, eps_cr_pct,  ls="-", lw=0.9, marker="", label=r"Cr:  max $\varepsilon_\theta^{true}$", color="tab:orange")
ax.axhline(BURST_PCT, ls="--", lw=0.8, color="k", label=f"Burst threshold ({BURST_PCT:.1f}%)")

# crossing sullo Zry (materiale che rompe)
above = np.flatnonzero(eps_zry_pct >= BURST_PCT)
if above.size:
    i = int(above[0])
    t_burst = (
        float(times[0])
        if i == 0
        else float(
            times[i - 1]
            + (times[i] - times[i - 1])
            * (BURST_PCT - eps_zry_pct[i - 1])
            / (eps_zry_pct[i] - eps_zry_pct[i - 1])
        )
    )
    ax.axvline(t_burst, color="k", ls=":", lw=0.8)
    ax.annotate(
        f"$t_{{burst}}$ = {t_burst:.0f} s",
        xy=(t_burst, BURST_PCT),
        xytext=(6, -14),
        textcoords="offset points",
        fontsize=9,
        color="tab:blue"
    )
    print(f"[BURST] t_burst (Zry) ≈ {t_burst:.0f} s")
else:
    print("[BURST] Soglia mai raggiunta nello Zry.")

ax.set_xlabel("Time [s]")
ax.set_ylabel(r"Hoop strain $\varepsilon_\theta^{true}$ [%]")
ax.set_title("Brachet coated (600 °C) — hoop strain vs. time (Zry vs Cr)")
ax.grid(True, ls=":", alpha=0.6)
ax.legend()
plt.tight_layout()
plt.savefig("strain_vs_time_coated.png", dpi=200)
print("Salvato strain_vs_time_coated.png")