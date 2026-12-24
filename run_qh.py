"""Figure 5: perpendicular magnetic field (Peierls phase) -> Landau levels and edge channels."""
import json, numpy as np, kwant, gnr
from common import plt
OUT = {}
N, L = 80, 10
Es = np.linspace(0.004, 0.2, 80)
HBARV_EVNM = 1.5 * gnr.T_EV * gnr.D_NM      # hbar*v_F = (3/2) t d  [eV nm]
def lB(B): return 25.656 / np.sqrt(B)       # magnetic length in nm
def LL(n, B): return HBARV_EVNM * np.sqrt(2 * n) / lB(B) / gnr.T_EV   # in units of t
fig, ax = plt.subplots(1, 2, figsize=(12.5, 4.2))
cols = {0: "k", 40: "tab:blue", 80: "tab:red"}
for B, c in cols.items():
    f = gnr.make_system("zigzag", N, L, B=B).finalized()
    T = gnr.transmission(f, Es)
    ax[0].step(Es * gnr.T_EV, T, where="mid", c=c, lw=1.8, label=f"B = {B} T")
    OUT[f"B={B}"] = {"E_eV": (Es * gnr.T_EV).tolist(), "T": T.tolist()}
for n in range(1, 5):
    ax[0].axvline(LL(n, 80) * gnr.T_EV, c="tab:red", ls=":", lw=.9)
    ax[0].axvline(LL(n, 40) * gnr.T_EV, c="tab:blue", ls=":", lw=.9)
ax[0].text(0.01, 0.97, "dotted: Landau levels $E_n=\\hbar v_F\\sqrt{2n}/\\ell_B$", transform=ax[0].transAxes, va="top", fontsize=8)
ax[0].set_xlabel("E (eV)"); ax[0].set_ylabel(r"$G/(2e^2/h)$"); ax[0].set_xlim(0, 0.55)
ax[0].set_title(f"ZGNR N={N} (W={gnr.width_nm('zigzag', N):.1f} nm): plateaus 1, 3, 5 ..."); ax[0].legend(fontsize=8)
OUT["E1_eV_at_40T"] = LL(1, 40) * gnr.T_EV; OUT["E1_eV_at_80T"] = LL(1, 80) * gnr.T_EV
# first-step energies extracted from Kwant (first E where T>=2)
for B in (40, 80):
    T = np.array(OUT[f"B={B}"]["T"]); E_ = np.array(OUT[f"B={B}"]["E_eV"])
    OUT[f"first_1to3_step_eV_B={B}"] = float(E_[np.argmax(T >= 2)])
# density map at a plateau energy: edge channels
E = 0.12
f = gnr.make_system("zigzag", N, 14, B=80).finalized()
f0 = gnr.make_system("zigzag", N, 14, B=0).finalized()
for k, (ff, ttl) in enumerate([(f0, "B = 0: states fill the ribbon"), (f, "B = 80 T: chiral edge channels")]):
    wf = kwant.wave_function(ff, E)(0); rho = (np.abs(wf) ** 2).sum(0)
    pos = np.array([s.pos for s in ff.sites])
    # transverse profile, averaged along x
    ynm = pos[:, 1] * gnr.D_NM
    edges = np.arange(0, ynm.max() + 0.5, 0.5)          # 0.5 nm bins wash out the sublattice zig-zag
    idx = np.digitize(ynm, edges)
    uy = 0.5 * (edges[:-1] + edges[1:])
    prof = np.array([rho[idx == i + 1].mean() if np.any(idx == i + 1) else 0.0 for i in range(len(uy))])
    ax[1].plot(uy, prof / prof.sum(), c=["tab:gray", "tab:red"][k], label=ttl)
ax[1].set_xlabel("transverse position y (nm)"); ax[1].set_ylabel("normalised $|\\psi|^2$ (x-averaged)")
ax[1].set_title(f"Transverse density at E = {E*gnr.T_EV:.2f} eV"); ax[1].legend(fontsize=8)
fig.tight_layout(); fig.savefig("figures/fig5_quantum_hall.png"); plt.close(fig)
json.dump(OUT, open("results/results_qh.json", "w"), indent=1)
print({k: v for k, v in OUT.items() if not k.startswith("B=")})
