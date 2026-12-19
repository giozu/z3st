import h5py
import numpy as np
import matplotlib.pyplot as plt
from z3st.materials.zircaloy import OVERSTRAIN

BURST_PCT = 100.0 * OVERSTRAIN


def parse_time_key(key: str) -> float:
    return float(key.replace("_", "."))


def hoop_strain_series(path="output/simulation.h5"):
    times, eps_max = [], []
    with h5py.File(path, "r") as f:
        points = np.asarray(f["Mesh/mesh/geometry"][:], dtype=float)
        r = points[:, 0]
        disp_grp = f["Function/Displacement"]
        keys = sorted(disp_grp.keys(), key=parse_time_key)

        for k, key in enumerate(keys):
            u = np.asarray(disp_grp[key][:], dtype=float).reshape(len(r), -1)
            if k == 0:
                print("punti", points.shape, "u shape", u.shape)
            eps_th = np.log1p(u[:, 0] / r)  # ln(1 + u_r / r)
            ok = np.isfinite(eps_th) & (r > 0) & ((1.0 + u[:, 0] / r) > 0)
            if ok.sum() < 0.99 * eps_th.size:
                print(f"[WARN] t={parse_time_key(key):.0f} s: serie troncata (NaN/invalid)")
                break
            times.append(parse_time_key(key))
            eps_max.append(float(eps_th[ok].max()))

    return np.array(times), np.array(eps_max)


times, eps_frac = hoop_strain_series()
eps_pct = 100.0 * eps_frac
print(f"{len(times)} punti, t_max={times[-1]:.1f} s, eps_theta_max={eps_pct[-1]:.2f}%")

fig, ax = plt.subplots(figsize=(7.5, 4.5))
ax.plot(times, eps_pct, ls="-", lw=0.9, marker="", label=r"max $\varepsilon_\theta^{true}$")
ax.axhline(BURST_PCT, ls="--", lw=0.8, label=f"Burst threshold ({BURST_PCT:.1f}%)")
above = np.flatnonzero(eps_pct >= BURST_PCT)
if above.size:
    i = int(above[0])
    t_burst = (
        float(times[0])
        if i == 0
        else float(
            times[i - 1]
            + (times[i] - times[i - 1])
            * (BURST_PCT - eps_pct[i - 1])
            / (eps_pct[i] - eps_pct[i - 1])
        )
    )
    ax.axvline(t_burst, color="k", ls=":", lw=0.8)
    ax.annotate(
        f"$t_{{burst}}$ = {t_burst:.0f} s",
        xy=(t_burst, BURST_PCT),
        xytext=(6, -14),
        textcoords="offset points",
        fontsize=9,
    )
    print(f"[BURST] t_burst ≈ {t_burst:.0f} s")
else:
    print("[BURST] Soglia mai raggiunta.")

ax.set_xlabel("Time [s]")
ax.set_ylabel(r"Hoop strain $\varepsilon_\theta^{true}$ [%]")
ax.set_title("Brachet uncoated (600 °C) — hoop strain vs. time")
ax.grid(True, ls=":", alpha=0.6)
ax.legend()
plt.tight_layout()
plt.savefig("strain_vs_time_uncoated.png", dpi=200)
print("Salvato strain_vs_time_uncoated.png")