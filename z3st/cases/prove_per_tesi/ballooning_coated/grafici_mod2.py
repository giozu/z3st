import numpy as np, matplotlib.pyplot as plt

R = 8.314462618
q = 4.0
H = 0.0
sig = 30e6
T = np.linspace(1000, 1300, 1201)

ys = 0.5 * (1 + np.tanh((T - (1159 - 0.096 * H)) / (44 - 0.026 * H)))
Ton = (1113 - 0.156 * H) * q ** 0.0118
y = np.where(T >= Ton, ys, 0.0)
ykin = np.zeros_like(T)

for i in range(1, len(T)):
    k = (60457 + 18129 * q) * np.exp(-16650.0 / T[i]) if T[i] >= Ton else 0.0
    ykin[i] = ykin[i-1] + (T[i] - T[i-1]) / q * k * (ys[i] - ykin[i-1])
alpha = (np.log(19370.0) - 5.89 * np.log(1e6), 3.21e5 + 25.0 * (T - 923.15), 5.89)
sp = (np.log(0.24) - 2.33 * np.log(1e6), 1.02e5, 2.33)
beta = (np.log(7.9) - 3.78 * np.log(1e6), 1.42e5, 3.78)
lerp = lambda a, b, w: tuple((1 - w) * x + w * z for x, z in zip(a, b))
fast = lerp(alpha, beta, y)
slow = lerp(lerp(alpha, sp, np.minimum(2*y, 1.0)), beta, np.maximum(2 * y-1, 0.0))
rate = lambda p: np.exp(p[0] - p[1] / (R * T))* sig ** p[2]
fig,ax = plt.subplots(figsize=(9, 5.5))
ax.plot(T, ys, color = "tab:blue", label=r"$y_s$ tanh"); ax.plot(T, ykin, color="tab:orange", label=r"$y$ cinetica"); ax.plot(T, y, color="tab:green", label=r"$y_{eff}$ z3st"); ax.set_xlabel("T [K]"); ax.set_ylabel(r"$y_{\beta}$ (asse sinistro)"); ax.set_xlim(1000, 1300); ax.set_ylim(-0.05, 1.18); ax.grid(alpha=0.3)
ax2 = ax.twinx(); ax2.plot(T, np.log10(rate(slow)), color="tab:purple", ls="--", label="creep lento (superplastico)"); ax2.plot(T,np.log10(rate(fast)), color="tab:brown", ls="-.", label=r"creep veloce ($\alpha\to\beta$)"); ax2.set_ylabel(r"$\log_{10}\dot{\varepsilon}$ [s$^{-1}$] a 30 MPa (asse destro)"); ax2.axhline(np.log10(3e-3),color="k",ls=":",label=r"soglia $3\times10^{-3}\,\mathrm{s^{-1}}$")
ax.axvline(Ton,color="k", ls="--",lw=1.5); ax.annotate(f"$T_{{onset}}$ = {Ton:.0f} K", xy=(Ton, 1.08),ha="center", fontsize=11, fontweight="bold")
h1,l1 = ax.get_legend_handles_labels(); h2, l2 = ax2.get_legend_handles_labels(); ax.legend(h1 + h2, l1 + l2, loc="center left", fontsize=8); fig.tight_layout(); fig.savefig("mod2_y_creep_overlap.png",dpi=200); plt.show()
for TT in [1100, 1159, 1250]:
    i = np.argmin(np.abs(T - TT)); print(TT, f"y={y[i]:.3f} slow={rate(slow)[i]:.3e} fast={rate(fast)[i]:.3e}")
print(f"T_onset={Ton:.1f} K  y_s(T_onset)={ys[np.argmin(np.abs(T-Ton))]:.3f}")