"""
gnr.py -- Tight-binding graphene nanoribbons with Kwant.

Units: carbon-carbon distance d = 1 (1.42 A), hopping t = 1 (2.7 eV).  H = -t sum_<ij> c_i^+ c_j.
  * Armchair ribbon (AGNR), width N = number of dimer lines, period 3 d along x.
  * Zigzag ribbon (ZGNR),   width N = number of zigzag chains, period sqrt(3) d along x.
Both are built from the 4-atom rectangular graphene cell, so the ribbon is
"pick the rows you want", which makes edge vacancies / disorder easy.
"""
import numpy as np
import kwant

T_EV, D_NM = 2.7, 0.142
S3 = np.sqrt(3.0)
PHASE_PER_TESLA = 3.063e-5     # e*B*d^2/hbar for B = 1 T, d = 1.42 A

# rectangular 4-atom cells ---------------------------------------------------
_LAT = {
    "armchair": kwant.lattice.general([(3, 0), (0, S3)],
                [(0, 0), (1, 0), (1.5, S3/2), (2.5, S3/2)], norbs=1, name=["a0", "a1", "a2", "a3"]),
    "zigzag":   kwant.lattice.general([(S3, 0), (0, 3)],
                [(0, 0), (S3/2, .5), (S3/2, 1.5), (0, 2)], norbs=1, name=["z0", "z1", "z2", "z3"]),
}
PERIOD = {"armchair": 3.0, "zigzag": S3}


def _rows(kind, N):
    """list of (sublattice_index, cell_row, row_index) for all atoms of width N.
    armchair: row j = dimer line j (2 atoms);  zigzag: row j = zigzag chain j (2 atoms)."""
    out = []
    for j in range(N):
        m, par = divmod(j, 2)
        subs = (0, 1) if par == 0 else (2, 3)
        for s in subs:
            out.append((s, m, j))
    return out


def width_nm(kind, N):
    """Physical ribbon width (edge-atom to edge-atom)."""
    if kind == "armchair":
        return (N - 1) * (S3 / 2) * D_NM
    return (1.5 * N - 1) * D_NM


def _hopping_factory(t, B, edge_dimer_delta, kind, N):
    ph = PHASE_PER_TESLA * B

    def hop(site1, site2):
        (x1, y1), (x2, y2) = site1.pos, site2.pos
        val = -t
        if edge_dimer_delta and kind == "armchair":
            # Son-Cohen-Louie edge correction: bond inside the outermost dimer lines
            r1, r2 = np.rint(y1 / (S3/2)), np.rint(y2 / (S3/2))
            if r1 == r2 and r1 in (0, N - 1):
                val = -t * (1 + edge_dimer_delta)
        if B:
            val = val * np.exp(-1j * ph * (x1 - x2) * (y1 + y2) / 2)
        return val
    return hop


def make_lead(kind, N, t=1.0, B=0.0, edge_dimer_delta=0.0):
    lat = _LAT[kind]
    lead = kwant.Builder(kwant.TranslationalSymmetry((-PERIOD[kind], 0)))
    for s, m, j in _rows(kind, N):
        lead[lat.sublattices[s](0, m)] = 0.0
    lead[lat.neighbors(1)] = _hopping_factory(t, B, edge_dimer_delta, kind, N) if (B or edge_dimer_delta) else -t
    return lead


def make_system(kind, N, L, t=1.0, B=0.0, edge_dimer_delta=0.0, anderson=0.0,
                edge_vacancy=0.0, seed=None, attach=True):
    """Scattering region of L unit cells with two semi-infinite ribbon leads.
    anderson:    on-site disorder, uniform in [-W/2, W/2] (units of t) inside the region
    edge_vacancy: probability to remove each outermost-row atom inside the region"""
    rng = np.random.default_rng(seed)
    lat = _LAT[kind]
    syst = kwant.Builder()
    for ix in range(L):
        for s, m, j in _rows(kind, N):
            if edge_vacancy and j in (0, N - 1) and rng.random() < edge_vacancy:
                continue
            e = 0.0 if not anderson else anderson * (rng.random() - 0.5)
            syst[lat.sublattices[s](ix, m)] = e
    syst[lat.neighbors(1)] = _hopping_factory(t, B, edge_dimer_delta, kind, N) if (B or edge_dimer_delta) else -t
    if attach:
        lead = make_lead(kind, N, t, B, edge_dimer_delta)
        syst.attach_lead(lead)
        syst.attach_lead(lead.reversed())
    return syst


def bands(kind, N, nk=301, **kw):
    """E(k) of the infinite ribbon; k in units 1/period, from -pi to pi."""
    fl = make_lead(kind, N, **kw).finalized()
    b = kwant.physics.Bands(fl)
    ks = np.linspace(-np.pi, np.pi, nk)
    return ks, np.array([b(k) for k in ks])


def gap_eV(kind, N, **kw):
    ks, E = bands(kind, N, nk=401, **kw)
    # gap = 2 * smallest |E| over all bands and k (particle-hole symmetric spectrum)
    return 2 * np.abs(E).min() * T_EV


def transmission(fsyst, energies, lead_out=1, lead_in=0):
    out = []
    for E in energies:
        sm = kwant.smatrix(fsyst, E)
        out.append(sm.transmission(lead_out, lead_in))
    return np.array(out)
