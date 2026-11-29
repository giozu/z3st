import re
import matplotlib.pyplot as plt

# Pattern per il tempo (intestazione di step)
re_time = re.compile(r"##\s*Step\s+\d+/\d+:\s*t\s*=\s*([\d.eE+-]+)\s*s")
# Pattern per i dati del gas
re_gas = re.compile(
    r"\[gas\]\s*T=([\d.eE+-]+)\s*K\s*\|\s*V_gap=([\d.eE+-]+)\s*m\^3\s*\|\s*p=([\d.eE+-]+)\s*Pa"
)

# Per ogni step teniamo l'ULTIMA chiamata a pressure() (convergenza)
# dizionario: t -> (T, V, p)
data = {}
current_t = None

with open("log.md", "r") as f:
    for line in f:
        m_t = re_time.search(line)
        if m_t:
            current_t = float(m_t.group(1))
            continue
        m_g = re_gas.search(line)
        if m_g and current_t is not None:
            T = float(m_g.group(1))
            V = float(m_g.group(2))
            p = float(m_g.group(3))
            data[current_t] = (T, V, p)   # sovrascrive → tiene l'ultima per step

# Ordina per tempo
times = sorted(data.keys())
T = [data[t][0] for t in times]
V = [data[t][1] for t in times]
p = [data[t][2] for t in times]

# Plot
fig, axes = plt.subplots(3, 1, figsize=(10, 9), sharex=True)

axes[0].plot(times, T, color="tab:red", marker=".", markersize=3)
axes[0].set_ylabel("T [K]")
axes[0].grid(True)

axes[1].plot(times, V, color="tab:blue", marker=".", markersize=3)
axes[1].set_ylabel("V_gap [m³]")
axes[1].grid(True)

axes[2].plot(times, p, color="tab:green", marker=".", markersize=3)
axes[2].set_ylabel("p [Pa]")
axes[2].set_xlabel("t [s]")
axes[2].grid(True)

fig.suptitle("Evoluzione gas interna nel tempo (da log.md)")
fig.tight_layout()
fig.savefig("gas_history_vs_time.png", dpi=150)
plt.show()
