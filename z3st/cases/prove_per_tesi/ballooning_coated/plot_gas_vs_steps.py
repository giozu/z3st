import re
import matplotlib.pyplot as plt

# Legge il log e estrae le righe [gas]
T, V, p = [], [], []
pattern = re.compile(
    r"\[gas\] T=([\d.eE+-]+) K \| V_gap=([\d.eE+-]+) m\^3 \| p=([\d.eE+-]+) Pa"
)
with open("log.md", "r") as f:
    for line in f:
        m = pattern.search(line)
        if m:
            T.append(float(m.group(1)))
            V.append(float(m.group(2)))
            p.append(float(m.group(3)))

if len(T) == 0:
    raise SystemExit("Nessuna riga [gas] trovata: controlla il nome del log.")

step = list(range(len(T)))

# Plot
fig, axes = plt.subplots(3, 1, figsize=(9, 8), sharex=True)

axes[0].plot(step, T, color="tab:red")
axes[0].set_ylabel("T [K]")
axes[0].grid(True)

axes[1].plot(step, V, color="tab:blue")
axes[1].set_ylabel("V_gap [m³]")
axes[1].grid(True)

axes[2].plot(step, p, color="tab:green")
axes[2].set_ylabel("p [Pa]")
axes[2].set_xlabel("Step")
axes[2].grid(True)

fig.suptitle("Evoluzione gas interna (da log.md)")
fig.tight_layout()
fig.savefig("gas_history_vs_steps.png", dpi=150)
plt.show()
