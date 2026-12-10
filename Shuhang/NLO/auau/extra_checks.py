#!/usr/bin/env python3
"""
Extra LO direct-photon checks:
 1. EPPS21: per-bin R and drop ratio R(28-32)/R(16-18) with nuclear (mem 1-48) and baseline
    (mem 49-106 vs matched CT18ANLO 1-58) Hessian errors, 90% CL and 68% CL (/1.645), at mu = E_T.
 2. Rapidity window |y|<0.35 (as in Arleo et al. 2011) vs |y|<0.7 for isospin and EPPS21.
 3. Isospin with the PDF sets of the literature calculations (cteq66 = CTEQ6.6, cteq6l1 = CTEQ6L1).
Output: extra_checks.json / extra_checks.txt
"""
import json
import numpy as np
import lhapdf
from lo_direct import AllBins, mkpdf, isospin_ratio, hessian_asym, EDGES

lhapdf.setVerbosity(0)
AS = mkpdf('CT18NLO', 0)
G = AllBins(1.0, AS)
out = {}
lines = []


def log(s=''):
    print(s, flush=True)
    lines.append(s)


def fmt(v):
    return ' '.join(f'{x:.4f}' for x in v)


# 1. EPPS21 total error
f0 = mkpdf('CT18ANLO', 0)
n0 = mkpdf('EPPS21nlo_CT18Anlo_Au197', 0)
s0 = G.sigma(('p', f0), ('p', f0))[0]
R0 = G.sigma(('avg', n0), ('avg', n0))[0] / s0
Rn, Rb = [], []
for m in range(1, 49):
    nm = mkpdf('EPPS21nlo_CT18Anlo_Au197', m)
    Rn.append(G.sigma(('avg', nm), ('avg', nm))[0] / s0)
for k in range(1, 59):
    nm = mkpdf('EPPS21nlo_CT18Anlo_Au197', 48 + k)
    fk = mkpdf('CT18ANLO', k)
    Rb.append(G.sigma(('avg', nm), ('avg', nm))[0] / G.sigma(('p', fk), ('p', fk))[0])
Rn, Rb = np.array(Rn), np.array(Rb)
nu, nd = hessian_asym(R0, Rn)
bu, bd = hessian_asym(R0, Rb)
tu, td = np.hypot(nu, bu), np.hypot(nd, bd)
D0 = np.array([R0[-1] / R0[0]])
dnu, dnd = hessian_asym(D0, (Rn[:, -1] / Rn[:, 0])[:, None])
dbu, dbd = hessian_asym(D0, (Rb[:, -1] / Rb[:, 0])[:, None])
dtu, dtd = np.hypot(dnu, dbu), np.hypot(dnd, dbd)
# also ratio of each bin to the first bin (shape)
shape0 = R0 / R0[0]
sn_u, sn_d = hessian_asym(shape0, Rn / Rn[:, :1])
sb_u, sb_d = hessian_asym(shape0, Rb / Rb[:, :1])
log('EPPS21 (CT18ANLO baseline) LO direct, mu=E_T')
log('  R           = ' + fmt(R0))
log('  total 90% + = ' + fmt(tu) + '\n            - = ' + fmt(td))
log('  total 68% + = ' + fmt(tu / 1.645) + '\n            - = ' + fmt(td / 1.645))
log(f'  R(28-32)/R(16-18) = {D0[0]:.4f} +{dtu[0]:.4f} -{dtd[0]:.4f} (90% CL, nuclear+baseline)'
    f'  [nuclear +{dnu[0]:.4f} -{dnd[0]:.4f}, baseline +{dbu[0]:.4f} -{dbd[0]:.4f}]')
log('  R(bin)/R(16-18)    = ' + fmt(shape0) + '\n     90% +            ' + fmt(np.hypot(sn_u, sb_u)) +
    '\n     90% -            ' + fmt(np.hypot(sn_d, sb_d)))
out['EPPS21'] = {'R': R0.tolist(), 'tot90_up': tu.tolist(), 'tot90_dn': td.tolist(),
                 'nuc90_up': nu.tolist(), 'nuc90_dn': nd.tolist(), 'base90_up': bu.tolist(), 'base90_dn': bd.tolist(),
                 'drop': [float(D0[0]), float(dtu[0]), float(dtd[0])],
                 'shape': shape0.tolist(), 'shape90_up': np.hypot(sn_u, sb_u).tolist(),
                 'shape90_dn': np.hypot(sn_d, sb_d).tolist()}

# 2. rapidity window
log()
for ymax in (0.35, 0.7):
    g = AllBins(1.0, AS, ymax=ymax)
    p = mkpdf('CT18NLO', 0)
    pp = g.sigma(('p', p), ('p', p))[0]
    pn = g.sigma(('p', p), ('n', p))[0]
    np_ = g.sigma(('n', p), ('p', p))[0]
    nn = g.sigma(('n', p), ('n', p))[0]
    Ri = isospin_ratio(pp, pn, np_, nn)
    Re = g.sigma(('avg', n0), ('avg', n0))[0] / g.sigma(('p', f0), ('p', f0))[0]
    log(f'|y|<{ymax}: R_iso(CT18NLO) = ' + fmt(Ri) + '   R_EPPS21 = ' + fmt(Re))
    out[f'ymax{ymax}'] = {'R_iso': Ri.tolist(), 'R_EPPS21': Re.tolist()}

# 3. literature PDF sets
log()
for name in ('cteq66', 'cteq6l1', 'CT10nlo', 'CT14lo'):
    try:
        p = mkpdf(name, 0)
    except Exception as e:  # set not installed
        log(f'{name}: not available ({e})')
        continue
    for c in (0.5, 1.0):
        g = G if c == 1.0 else AllBins(c, AS)
        pp = g.sigma(('p', p), ('p', p))[0]
        pn = g.sigma(('p', p), ('n', p))[0]
        np_ = g.sigma(('n', p), ('p', p))[0]
        nn = g.sigma(('n', p), ('n', p))[0]
        Ri = isospin_ratio(pp, pn, np_, nn)
        log(f'{name:8s} mu={c}E_T: R_iso = ' + fmt(Ri))
        out[f'{name}_mu{c}'] = Ri.tolist()

# d/u at the relevant x for a few sets (explains the PDF-set spread of R_iso)
log()
for name in ('CT18NLO', 'CT18ANLO', 'NNPDF40_nlo_as_01180', 'MSHT20nlo_as118', 'cteq66', 'cteq6l1'):
    try:
        p = mkpdf(name, 0)
    except Exception:
        continue
    du = [p.xfxQ(1, x, 20.) / p.xfxQ(2, x, 20.) for x in (0.1, 0.2, 0.3, 0.4, 0.5)]
    log(f'd/u at Q=20 GeV, x=0.1..0.5 ({name:22s}): ' + ' '.join(f'{v:.3f}' for v in du))

with open('extra_checks.json', 'w') as f:
    json.dump(out, f, indent=1)
with open('extra_checks.txt', 'w') as f:
    f.write('\n'.join(lines) + '\n')
