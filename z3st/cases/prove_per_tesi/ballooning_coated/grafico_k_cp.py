import numpy as np, matplotlib.pyplot as plt
from z3st.materials import chromium as Cr, zircaloy as Zr
T=np.linspace(800,1300,1001)
cpZr=np.interp(T,Zr._CP_T,Zr._CP)
fig,ax=plt.subplots(2,1,sharex=True,figsize=(8,6))
ax[0].plot(T,Cr.k(T),label="Cr"); ax[0].plot(T,Zr.k(T),label="Zry"); ax[0].set_ylabel("k [W/(m K)]"); ax[0].legend(); ax[0].grid(alpha=0.3)
ax[1].plot(T,Cr.cp(T),label="Cr"); ax[1].plot(T,cpZr,label="Zry"); ax[1].set_ylabel("cp [J/(kg K)]"); ax[1].set_xlabel("T [K]"); ax[1].legend(); ax[1].grid(alpha=0.3)
for a in ax: a.axvspan(1080,1250,color="gray",alpha=0.15); a.axvline(1273,color="k",ls="--")
ax[1].annotate("picco cp Zry: latent heat alfa->beta",xy=(1173,816),xytext=(850,760),arrowprops=dict(arrowstyle="->"))
fig.tight_layout(); fig.savefig("k_cp_vs_T.png",dpi=200); plt.show()
for TT in [823,1173]:
    i=np.argmin(np.abs(T-TT)); print(TT,f"Cr k={Cr.k(T)[i]:.1f} cp={Cr.cp(T)[i]:.0f}",f"Zry k={Zr.k(T)[i]:.1f} cp={cpZr[i]:.0f}")