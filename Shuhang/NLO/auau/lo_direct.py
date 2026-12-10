#!/usr/bin/env python3
"""
Leading-order pQCD direct-photon cross sections in nucleon-nucleon collisions at
sqrt(s_NN) = 200 GeV, |y_gamma| < 0.7, integrated in photon E_T bins, for the
cold-nuclear-matter (isospin and nuclear-PDF) expectation of R_AA in Au+Au.

Processes (Owens, Rev. Mod. Phys. 59 (1987) 465):
  q g -> gamma q :  dsig/dt = (pi alpha alpha_s / s^2) e_q^2 (-1/3) (v/s + s/v)
                    v = (p_quark,in - p_gamma)^2   (t if the quark comes from beam a, u if from beam b)
  q qbar -> gamma g: dsig/dt = (pi alpha alpha_s / s^2) e_q^2 (8/9) (t/u + u/t)
Kinematics:  d^3 sigma / (dy_gamma dy_parton dpT^2) = sum_ab x_a f_a(x_a) x_b f_b(x_b) dsig/dt
  x_a = pT/sqrt(s) (e^{y3}+e^{y4}),  x_b = pT/sqrt(s) (e^{-y3}+e^{-y4})
  t = -x_a sqrt(s) pT e^{-y3},  u = -x_b sqrt(s) pT e^{y3}
At LO the direct photon has no partonic activity in its cone, so all LO direct photons are isolated.

Run inside the LCG_107 view (python lhapdf module):
  source /cvmfs/sft.cern.ch/lcg/views/LCG_107/x86_64-el9-gcc13-opt/setup.sh
"""
import numpy as np
import lhapdf

lhapdf.setVerbosity(0)

SQRTS = 200.0
S = SQRTS ** 2
ALPHA_EM = 1.0 / 137.035999
GEV2PB = 0.3893794e9
Z_AU, A_AU = 79, 197
N_AU = A_AU - Z_AU
EDGES = np.array([16., 18., 20., 22., 24., 26., 28., 32.])
YMAX = 0.7
PIDS = [-5, -4, -3, -2, -1, 1, 2, 3, 4, 5, 21]
EQ2 = {1: 1. / 9., 2: 4. / 9., 3: 1. / 9., 4: 4. / 9., 5: 1. / 9.}

_pdf_cache = {}


def mkpdf(name, mem=0):
    """central members are cached; error members are created on demand (memory)."""
    if mem != 0:
        return lhapdf.mkPDF(name, mem)
    key = (name, mem)
    if key not in _pdf_cache:
        _pdf_cache[key] = lhapdf.mkPDF(name, mem)
    return _pdf_cache[key]


def glnodes(n, a, b):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (b - a) * x + 0.5 * (b + a), 0.5 * (b - a) * w


class BinGrid:
    """Gauss-Legendre points in (pT, y_gamma, y_parton) for one E_T bin and one scale choice."""

    def __init__(self, lo, hi, cmu, alphas_pdf, npt=8, ny3=12, ny4=48, ymax=YMAX):
        pts, wpt = glnodes(npt, lo, hi)
        y3s, wy3 = glnodes(ny3, -ymax, ymax)
        P, Y3, Y4, W = [], [], [], []
        for pt, wp in zip(pts, wpt):
            r = SQRTS / pt
            for y3, w3 in zip(y3s, wy3):
                y4max = np.log(r - np.exp(y3))     # x_a <= 1
                y4min = -np.log(r - np.exp(-y3))   # x_b <= 1
                y4s, wy4 = glnodes(ny4, y4min, y4max)
                P.append(np.full(ny4, pt))
                Y3.append(np.full(ny4, y3))
                Y4.append(y4s)
                W.append(wp * w3 * wy4)
        pt = np.concatenate(P)
        y3 = np.concatenate(Y3)
        y4 = np.concatenate(Y4)
        w = np.concatenate(W)
        self.pt, self.y3, self.y4, self.w = pt, y3, y4, w
        self.xa = pt / SQRTS * (np.exp(y3) + np.exp(y4))
        self.xb = pt / SQRTS * (np.exp(-y3) + np.exp(-y4))
        sh = self.xa * self.xb * S
        th = -self.xa * SQRTS * pt * np.exp(-y3)
        uh = -self.xb * SQRTS * pt * np.exp(y3)
        assert np.allclose(sh + th + uh, 0.0, rtol=1e-9, atol=1e-6 * S)
        self.Q = cmu * pt
        qu, inv = np.unique(self.Q, return_inverse=True)
        als = np.array([alphas_pdf.alphasQ(float(q)) for q in qu])[inv]
        self.alphas = als
        self.Ct = -(1. / 3.) * (th / sh + sh / th)   # quark from beam a
        self.Cu = -(1. / 3.) * (uh / sh + sh / uh)   # quark from beam b
        self.Ann = (8. / 9.) * (th / uh + uh / th)
        self.pref = w * 2.0 * pt * np.pi * ALPHA_EM * als / sh ** 2 * GEV2PB   # pb


def xf_all(pdf, x, Q):
    """dict pid -> array of x f(x,Q) for a single PDF member (zero for x >= 1)."""
    xs = list(np.minimum(x, 1.0 - 1e-12))
    qs = list(Q)
    out = {}
    for pid in PIDS:
        v = np.array(pdf.xfxQ(pid, xs, qs))
        v[x >= 1.0] = 0.0
        out[pid] = v
    return out


def swap_isospin(F):
    """proton -> neutron by u <-> d and ubar <-> dbar."""
    G = dict(F)
    G[1], G[2] = F[2], F[1]
    G[-1], G[-2] = F[-2], F[-1]
    return G


def combine(Fp, Fn, z, a):
    return {pid: (z * Fp[pid] + (a - z) * Fn[pid]) / a for pid in PIDS}


def beam_xf(spec, x, Q):
    """
    spec = (kind, pdf) with pdf an lhapdf.PDF object
      kind 'p'   : free proton
      kind 'n'   : free neutron (isospin swap of the proton)
      kind 'iso' : (Z p + N n)/A with free nucleons (Au)
      kind 'avg' : per-nucleon average nuclear PDF taken directly from the set (EPPS, nNNPDF, TUJU, nCTEQ FullNuc)
      kind 'bp'  : bound-proton set; per-nucleon PDF built as (Z bp + N swap(bp))/A
    """
    kind, pdf = spec
    F = xf_all(pdf, x, Q)
    if kind in ('p', 'avg'):
        return F
    if kind == 'n':
        return swap_isospin(F)
    if kind in ('iso', 'bp'):
        return combine(F, swap_isospin(F), Z_AU, A_AU)
    raise ValueError(kind)


def compton_annihilation_density(g, Fa, Fb):
    comp = np.zeros_like(g.pt)
    ann = np.zeros_like(g.pt)
    for q in range(1, 6):
        e2 = EQ2[q]
        qa = Fa[q] + Fa[-q]
        qb = Fb[q] + Fb[-q]
        comp += e2 * (qa * Fb[21] * g.Ct + Fa[21] * qb * g.Cu)
        ann += e2 * (Fa[q] * Fb[-q] + Fa[-q] * Fb[q]) * g.Ann
    return g.pref * comp, g.pref * ann


class AllBins:
    """All E_T bins concatenated so that each PDF member is evaluated once."""

    def __init__(self, cmu, alphas_pdf, npt=6, ny3=8, ny4=32, edges=EDGES, ymax=YMAX):
        self.edges = np.asarray(edges)
        self.nb = len(self.edges) - 1
        grids = [BinGrid(self.edges[i], self.edges[i + 1], cmu, alphas_pdf, npt=npt, ny3=ny3, ny4=ny4, ymax=ymax)
                 for i in range(self.nb)]
        self.ibin = np.concatenate([np.full(len(g.pt), i) for i, g in enumerate(grids)])
        for attr in ('pt', 'y3', 'y4', 'w', 'xa', 'xb', 'Q', 'alphas', 'Ct', 'Cu', 'Ann', 'pref'):
            setattr(self, attr, np.concatenate([getattr(g, attr) for g in grids]))

    def binsum(self, v):
        return np.bincount(self.ibin, weights=v, minlength=self.nb)

    def sigma(self, spec_a, spec_b, spec_b_same=False):
        """per-bin (total, compton, annihilation) in pb."""
        Fa = beam_xf(spec_a, self.xa, self.Q)
        Fb = beam_xf(spec_b, self.xb, self.Q)
        c, a = compton_annihilation_density(self, Fa, Fb)
        c = self.binsum(c)
        a = self.binsum(a)
        return c + a, c, a

    def mean_x(self, spec_a, spec_b):
        """cross-section weighted <x_quark>, <x_gluon> in Compton, per bin."""
        Fa = beam_xf(spec_a, self.xa, self.Q)
        Fb = beam_xf(spec_b, self.xb, self.Q)
        wa = np.zeros_like(self.pt)
        wb = np.zeros_like(self.pt)
        for q in range(1, 6):
            e2 = EQ2[q]
            wa += e2 * (Fa[q] + Fa[-q]) * Fb[21] * self.Ct
            wb += e2 * Fa[21] * (Fb[q] + Fb[-q]) * self.Cu
        wa *= self.pref
        wb *= self.pref
        den = self.binsum(wa) + self.binsum(wb)
        xq = (self.binsum(wa * self.xa) + self.binsum(wb * self.xb)) / den
        xg = (self.binsum(wa * self.xb) + self.binsum(wb * self.xa)) / den
        return xq, xg


def isospin_ratio(sig_pp, sig_pn, sig_np, sig_nn, z=Z_AU, a=A_AU):
    n = a - z
    return (z * z * sig_pp + z * n * (sig_pn + sig_np) + n * n * sig_nn) / (a * a * sig_pp)


def hessian_asym(x0, xm):
    """asymmetric Hessian (pairs 2k-1, 2k); xm shape (nmem, nbins); returns (plus, minus)."""
    xm = np.asarray(xm)
    up = np.zeros_like(x0)
    dn = np.zeros_like(x0)
    for k in range(0, xm.shape[0], 2):
        a, b = xm[k] - x0, xm[k + 1] - x0
        up += np.maximum(np.maximum(a, b), 0.0) ** 2
        dn += np.maximum(np.maximum(-a, -b), 0.0) ** 2
    return np.sqrt(up), np.sqrt(dn)


def hessian_sym_pairs(x0, xm):
    """symmetric Hessian from pairs: 0.5*sqrt(sum (X+ - X-)^2)."""
    xm = np.asarray(xm)
    s = np.zeros_like(x0)
    for k in range(0, xm.shape[0], 2):
        s += (xm[k] - xm[k + 1]) ** 2
    return 0.5 * np.sqrt(s)
