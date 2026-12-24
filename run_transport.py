"""Figures 3-4: Landauer conductance plateaus, |psi|^2 maps, edge/Anderson disorder."""
import json, time, numpy as np, kwant, gnr
from common import plt
t0 = time.time(); OUT = {}

def nmodes(f, E): return kwant.smatrix(f, E).num_propagating(0)

# ---------- Fig 3a: clean quantised conductance ----------
Es = np.linspace(0.002, 1.3, 260)
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
for a, (kind, N, ttl) in zip(ax, [("armchair", 13, "AGNR N=13"), ("zigzag", 12, "ZGNR N=12")]):
    f = gnr.make_system(kind, N, 8).finalized()
    T = gnr.transmission(f, Es); M = np.array([nmodes(f, E) for E in Es])
    a.step(Es * gnr.T_EV, T, where="mid", c="tab:blue", lw=2, label=r"$G/(2e^2/h)=T(E)$ (Kwant)")
    a.plot(Es * gnr.T_EV, M, "k:", lw=1.2, label="open lead modes")
    a.set_xlabel("E (eV)"); a.set_ylabel(r"$G$ in units of $2e^2/h$"); a.set_title(ttl + " - clean"); a.legend(fontsize=8)
    OUT[f"clean_{kind}{N}_max|T-M|"] = float(np.max(np.abs(T - M)))
fig.tight_layout(); fig.savefig("figures/fig3a_quantized_conductance.png"); plt.close(fig)
print("3a", OUT, f"{time.time()-t0:.0f}s")

# ---------- Fig 3b: |psi|^2 maps ----------
def density_map(ax, syst, E, title):
    f = syst.finalized()
    wf = kwant.wave_function(f, E)(0)
    rho = (np.abs(wf) ** 2).sum(axis=0)
    pos = np.array([s.pos for s in f.sites])
    sc = ax.scatter(pos[:, 0], pos[:, 1], c=rho, s=14, cmap="inferno", vmax=np.percentile(rho, 99))
    ax.set_aspect("equal"); ax.set_title(title, fontsize=9); ax.set_xlabel("x (d = 1.42 Å)"); ax.set_yticks([])
    ax.grid(False)
    return sc
kind, N, L, E = "zigzag", 12, 40, 0.45
fig, ax = plt.subplots(2, 1, figsize=(12, 5.2))
density_map(ax[0], gnr.make_system(kind, N, L), E, f"ZGNR N={N}, clean, E={E*gnr.T_EV:.2f} eV: delocalised scattering states")
syst = gnr.make_system(kind, N, L, edge_vacancy=0.08, seed=3)
density_map(ax[1], syst, E, "same ribbon with 8 % random edge vacancies: scattering, nodes, backreflection")
fig.tight_layout(); fig.savefig("figures/fig3b_wavefunction_density.png"); plt.close(fig)
print("3b", f"{time.time()-t0:.0f}s")

# ---------- Fig 4a: plateau degradation with edge-vacancy probability ----------
kind, N, L = "zigzag", 12, 30
Es = np.linspace(0.02, 1.0, 50); nreal = 12
fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
OUT["edge_vac_mean_T_at_E0.6"] = {}
for p, c in zip([0.0, 0.02, 0.05, 0.1], ["k", "tab:blue", "tab:orange", "tab:red"]):
    Ts = np.array([gnr.transmission(gnr.make_system(kind, N, L, edge_vacancy=p, seed=i).finalized(), Es)
                   for i in range(1 if p == 0 else nreal)])
    ax[0].plot(Es * gnr.T_EV, Ts.mean(0), c=c, lw=1.8, label=f"p = {p}")
    OUT["edge_vac_mean_T_at_E0.6"][str(p)] = float(np.interp(0.6, Es, Ts.mean(0)))
ax[0].set_xlabel("E (eV)"); ax[0].set_ylabel(r"$\langle G\rangle/(2e^2/h)$"); ax[0].legend(title="edge vacancy prob.", fontsize=8)
ax[0].set_title(f"ZGNR N={N}, L={L} cells: edge vacancies ({nreal} samples)")
print("4a", f"{time.time()-t0:.0f}s")

# ---------- Fig 4b: Anderson disorder strength ----------
OUT["anderson_mean_T_at_E0.6"] = {}
for w, c in zip([0.0, 0.3, 0.6, 1.0], ["k", "tab:blue", "tab:orange", "tab:red"]):
    Ts = np.array([gnr.transmission(gnr.make_system(kind, N, L, anderson=w, seed=100 + i).finalized(), Es)
                   for i in range(1 if w == 0 else nreal)])
    ax[1].plot(Es * gnr.T_EV, Ts.mean(0), c=c, lw=1.8, label=fr"W = {w} t")
    OUT["anderson_mean_T_at_E0.6"][str(w)] = float(np.interp(0.6, Es, Ts.mean(0)))
ax[1].set_xlabel("E (eV)"); ax[1].set_title("same ribbon: Anderson on-site disorder"); ax[1].legend(fontsize=8)
print("4b", f"{time.time()-t0:.0f}s")

# ---------- Fig 4c: length dependence (localisation) ----------
E0 = 0.6; Ls = [5, 10, 20, 30, 45, 60, 80]; nreal = 16
for lab, kw, c in [("edge vacancies p=0.05", dict(edge_vacancy=0.05), "tab:orange"),
                   ("Anderson W=0.6t", dict(anderson=0.6), "tab:blue")]:
    meanT, typT = [], []
    for Lc in Ls:
        Ts = np.array([gnr.transmission(gnr.make_system(kind, N, Lc, seed=1000 + i, **kw).finalized(), [E0])[0]
                       for i in range(nreal)])
        meanT.append(Ts.mean()); typT.append(np.exp(np.mean(np.log(Ts + 1e-12))))
    ax[2].semilogy(np.array(Ls) * gnr.PERIOD[kind] * gnr.D_NM, meanT, "o-", c=c, label=lab + r"  $\langle T\rangle$")
    ax[2].semilogy(np.array(Ls) * gnr.PERIOD[kind] * gnr.D_NM, typT, "s--", c=c, alpha=.6, label=lab + r"  $e^{\langle \ln T\rangle}$")
    OUT["length_scaling_" + lab] = {"L_nm": (np.array(Ls) * gnr.PERIOD[kind] * gnr.D_NM).tolist(), "mean_T": meanT, "typical_T": typT}
ax[2].set_xlabel("ribbon length L (nm)"); ax[2].set_ylabel("T at E = 1.62 eV"); ax[2].legend(fontsize=7)
ax[2].set_title("Length dependence: beyond ballistic -> localisation")
fig.tight_layout(); fig.savefig("figures/fig4_disorder.png"); plt.close(fig)
json.dump(OUT, open("results/results_transport.json", "w"), indent=1)
print("done", f"{time.time()-t0:.0f}s"); print(OUT["edge_vac_mean_T_at_E0.6"], OUT["anderson_mean_T_at_E0.6"])
