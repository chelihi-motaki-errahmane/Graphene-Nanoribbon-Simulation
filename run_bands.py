"""Figures 1-2: band structures, armchair families, gap vs width, optical cutoff."""
import json, numpy as np, gnr
from common import plt
T = gnr.T_EV
OUT = {}
# ---------- Fig 1: band structures ----------
panels = [("armchair", 11, "AGNR N=11  (3p+2: metallic)"),
          ("armchair", 12, "AGNR N=12  (3p: semiconducting)"),
          ("armchair", 13, "AGNR N=13  (3p+1: semiconducting)"),
          ("zigzag", 12, "ZGNR N=12  (flat edge band at E=0)")]
fig, axs = plt.subplots(1, 4, figsize=(15, 4), sharey=True)
for ax, (kind, N, title) in zip(axs, panels):
    ks, E = gnr.bands(kind, N, nk=401)
    ax.plot(ks / np.pi, E * T, c="k", lw=.8)
    ax.set_ylim(-3.5, 3.5); ax.set_title(title, fontsize=9.5)
    ax.set_xlabel(r"$k\,a/\pi$ (a = period)")
    g = gnr.gap_eV(kind, N)
    if kind == "armchair":
        ax.text(0, 3.0, f"gap = {g:.2f} eV", ha="center", fontsize=9, color="tab:red")
axs[0].set_ylabel("E (eV)")
# highlight zigzag flat band
ks, E = gnr.bands("zigzag", 12, nk=401)   # bands are sorted: indices N-1, N are the two middle bands
for j in (11, 12):
    axs[3].plot(ks / np.pi, E[:, j] * T, c="tab:red", lw=1.8)
axs[3].text(0, 3.0, "gap = 0 (edge band)", ha="center", fontsize=9, color="tab:red")
fig.tight_layout(); fig.savefig("figures/fig1_bands.png"); plt.close(fig)

# ---------- Fig 2: gap vs width ----------
Ns = range(5, 46)
rows = []
for N in Ns:
    rows.append((N, N % 3, gnr.width_nm("armchair", N), gnr.gap_eV("armchair", N),
                 gnr.gap_eV("armchair", N, edge_dimer_delta=0.12)))
rows = np.array(rows)
OUT["armchair_gaps"] = [{"N": int(r[0]), "family": "3p" if r[1]==0 else ("3p+1" if r[1]==1 else "3p+2"),
                         "W_nm": float(r[2]), "Eg_TB_eV": float(r[3]), "Eg_TB_edge12_eV": float(r[4])} for r in rows]
fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
styles = {1: ("tab:blue", "o", "3p+1"), 0: ("tab:orange", "s", "3p"), 2: ("tab:green", "^", "3p+2")}
for fam, (c, m, lab) in styles.items():
    s = rows[:, 1] == fam
    ax[0].plot(rows[s, 2], rows[s, 3], m + "-", c=c, label=lab, ms=4, lw=.8)
    ax[1].plot(rows[s, 2], rows[s, 4], m + "-", c=c, label=lab, ms=4, lw=.8)
ax[0].set_title("Nearest-neighbour tight-binding"); ax[1].set_title(r"+ 12% edge-bond correction ($\delta t_1$ = 0.12 t)")
for a in ax[:2]:
    a.set_xlabel("ribbon width W (nm)"); a.set_ylabel(r"$E_g$ (eV)"); a.legend(title="family")
# scaling fit  E_g = A / W  for the 3p+1 and 3p families
fits = {}
for fam in (1, 0):
    s = (rows[:, 1] == fam) & (rows[:, 2] > 1.5)
    A = np.sum(rows[s, 3] / rows[s, 2]) / np.sum(1 / rows[s, 2] ** 2) if False else \
        np.polyfit(1 / rows[s, 2], rows[s, 3], 1)
    fits["3p+1" if fam == 1 else "3p"] = {"slope_eV_nm": float(A[0]), "intercept_eV": float(A[1])}
    ww = np.linspace(1.5, rows[:, 2].max(), 100)
    ax[0].plot(ww, A[0] / ww + A[1], "--", c=styles[fam][0], lw=1)
OUT["gap_fit_Eg=A/W+B"] = fits
# optical cutoff
for fam in (1, 0):
    s = (rows[:, 1] == fam) & (rows[:, 3] > 0.05)
    lam = 1239.84 / rows[s, 3]      # hc = 1239.84 eV nm
    ax[2].plot(rows[s, 2], lam, styles[fam][1] + "-", c=styles[fam][0], label=styles[fam][2], ms=4, lw=.8)
ax[2].axhspan(400, 700, color="gold", alpha=.15, label="visible")
ax[2].axhspan(1260, 1675, color="tab:red", alpha=.07, label="telecom O-U bands")
ax[2].set_yscale("log"); ax[2].set_xlabel("ribbon width W (nm)"); ax[2].set_ylabel(r"cutoff $\lambda = hc/E_g$ (nm)")
ax[2].set_title("Nanophotonic tie-in: absorption edge"); ax[2].legend(fontsize=8)
fig.tight_layout(); fig.savefig("figures/fig2_gap_vs_width.png"); plt.close(fig)
# a few explicit numbers for the report
for N in (7, 9, 13, 15, 21):
    pass
OUT["checks"] = {
    "hierarchy_Eg(3p+1)>Eg(3p)>Eg(3p+2)=0_for_N=9..14": [
        {"N": int(r[0]), "Eg": float(r[3])} for r in rows if 9 <= r[0] <= 14],
    "metallic_3p+2_max_gap_eV": float(rows[rows[:, 1] == 2, 3].max()),
    "gap_N13_eV": float(rows[rows[:, 0] == 13, 3][0]), "W_N13_nm": float(rows[rows[:, 0] == 13, 2][0]),
}
json.dump(OUT, open("results/results_bands.json", "w"), indent=1)
print(json.dumps(OUT["gap_fit_Eg=A/W+B"]), OUT["checks"]["metallic_3p+2_max_gap_eV"], OUT["checks"]["gap_N13_eV"])
