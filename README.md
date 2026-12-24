# Graphene nanoribbons: band structure and quantum transport (Kwant)

Nearest-neighbour tight-binding armchair (AGNR) and zigzag (ZGNR) ribbons: bands, gaps, Landauer conductance, disorder and a perpendicular magnetic field (Peierls phases).

![QH](figures/fig5_quantum_hall.png)

## Quick start (Kwant 1.5 needs NumPy < 2: use its own environment)
```bash
python -m venv .venv && source .venv/bin/activate
pip install "numpy<2" scipy matplotlib "setuptools<75" wheel "cython<3.1" tinyarray sympy
pip install --no-build-isolation kwant==1.5.0      # or: conda install -c conda-forge kwant
python run_bands.py       # fig1, fig2      ~10 s
python run_transport.py   # fig3a/b, fig4   ~70 s
python run_qh.py          # fig5            ~25 s
```
A "MUMPS is not available" warning is harmless (slower SciPy solver).

## Results
| Check | Result |
|---|---|
| AGNR families | 3p+2 gapless; Eg(3p+1) > Eg(3p). N=12: 0.735 eV, N=13: 0.714 eV (analytic: 0.735, 0.713) |
| Width scaling | Eg ≈ 1.04 eV·nm / W (3p+1), 0.99 (3p) for W > 1.5 nm |
| ZGNR | flat zero-energy edge band |
| Clean conductance | T(E) = number of open modes to 1e-14 |
| Edge vacancies p = 2/5/10 % (E = 1.62 eV, clean T = 5) | ⟨T⟩ = 3.9 / 3.3 / 2.6 |
| Anderson W = 0.3/0.6/1.0 t | ⟨T⟩ = 4.0 / 2.7 / 1.6 |
| Magnetic field | first 1→3 step 0.212 / 0.285 eV (40 / 80 T) vs Landau level 0.200 / 0.284 eV |

## Layout
```
gnr.py              lattice, leads, Peierls phase, disorder, bands, transmission
run_bands.py  run_transport.py  run_qh.py   scripts producing the figures
figures/ results/ report/ (report.tex, report.pdf: 2 pages)
```

## Limitations
Nearest-neighbour π-orbital model: no spin, interactions, edge relaxation (the +12 % edge-dimer bond is a phenomenological, illustrative choice), substrate; 12-16 disorder samples, lengths ≤ 20 nm (crossover, not deep localisation);
40-80 T are far above laboratory fields; optical cutoff λ = hc/Eg is a single-particle estimate (many-body corrections are large).

## References
Son, Cohen, Louie, PRL 97, 216803 (2006) (verified); Yang et al., arXiv:0706.1589 (verified); Groth et al., New J. Phys. 16, 063065 (2014) (Kwant);
Castro Neto et al., RMP 81, 109 (2009); Datta, *Electronic Transport in Mesoscopic Systems* (1995) (last three from memory: check). MIT licence.
