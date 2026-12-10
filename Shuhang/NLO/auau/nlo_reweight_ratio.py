#!/usr/bin/env python3
"""
NLO JETPHOX p+p runs made with the helper set PPG12AuRatio and 'call all PDF error sets = TRUE':
pdf_weight[k] is the full NLO weight of each event with member k in both beams.
  R_iso(CT18NLO)  = S1/S0,  R_EPPS21 = S3/S2,  R_nCTEQ15 = S5/S4,  R_iso(CT18ANLO) = S6/S2
Ratios are computed on the same events (correlated); the statistical error uses the delta method
var(S_k/S_0) = sum_i (w_ik - r w_i0)^2 / S_0^2.
usage: nlo_reweight_ratio.py <dir_run> <frag_run> [ymax (default 0.7)]
"""
import os
import sys
import json
import numpy as np
import uproot

PAW = os.path.join(os.environ.get('AUAU_JETPHOX_WORK', os.getcwd()), 'pawres') + '/'
EDGES = np.array([16., 18., 20., 22., 24., 26., 28., 32.])
NB = len(EDGES) - 1
YMAX = 0.7
RATIOS = {'R_iso_CT18NLO': (1, 0), 'R_EPPS21': (3, 2), 'R_nCTEQ15': (5, 4), 'R_iso_CT18ANLO': (6, 2)}


def read(prefix, name, nmem=7):
    nb, xs = open(PAW + f'{prefix}{name}.res').read().split()[:2]
    nb, xs = float(nb), float(xs.replace('D', 'E'))
    t = uproot.open(PAW + f'{prefix}{name}.root')['t2']
    S = np.zeros((nmem, NB))
    W = []   # per-event weights, kept for the error
    IB = []
    for a in t.iterate(['energy', 'px', 'py', 'pz', 'pdf_weight'], step_size=200000, library='np'):
        e = np.array([v[0] for v in a['energy']])
        px = np.array([v[0] for v in a['px']])
        py = np.array([v[0] for v in a['py']])
        pz = np.array([v[0] for v in a['pz']])
        w = np.stack([v[:nmem] for v in a['pdf_weight']]).astype(float)
        pt = np.hypot(px, py)
        y = 0.5 * np.log((e + pz) / (e - pz))
        ib = np.digitize(pt, EDGES) - 1
        ok = (np.abs(y) < YMAX) & (ib >= 0) & (ib < NB)
        W.append(w[ok])
        IB.append(ib[ok])
    W = np.concatenate(W) * xs / nb
    IB = np.concatenate(IB)
    for k in range(nmem):
        S[k] = np.bincount(IB, weights=W[:, k], minlength=NB)
    return S, W, IB


def ratio_err(S, W, IB, k, j):
    r = S[k] / S[j]
    v = np.bincount(IB, weights=(W[:, k] - r[IB] * W[:, j]) ** 2, minlength=NB)
    return r, np.sqrt(v) / np.abs(S[j])


def abs_err(W, IB, k):
    return np.sqrt(np.bincount(IB, weights=W[:, k] ** 2, minlength=NB))


if __name__ == '__main__':
    dname, fname = sys.argv[1], sys.argv[2]
    if len(sys.argv) > 3:
        YMAX = float(sys.argv[3])
    Sd, Wd, Id = read('ggd', dname)
    Sf, Wf, If = read('ggo', fname)
    # combined direct + fragmentation: concatenate the event lists (independent samples)
    Wt = np.concatenate([Wd, Wf])
    It = np.concatenate([Id, If])
    St = Sd + Sf
    out = {'bins': [f'[{EDGES[i]:.0f},{EDGES[i+1]:.0f})' for i in range(NB)]}
    bw = np.diff(EDGES)
    print(f'NLO p+p (CT18NLO, mu=E_T, BFG II, R=0.3, E_iso<4 GeV, |y|<{YMAX}):')
    print('  dsig/dE_T direct (pb/GeV) = ' + ' '.join(f'{v:.4g}' for v in Sd[0] / bw))
    print('  dsig/dE_T frag   (pb/GeV) = ' + ' '.join(f'{v:.4g}' for v in Sf[0] / bw))
    print('  stat err direct (rel)     = ' + ' '.join(f'{v:.3f}' for v in abs_err(Wd, Id, 0) / Sd[0]))
    print('  stat err frag (rel)       = ' + ' '.join(f'{v:.3f}' for v in abs_err(Wf, If, 0) / Sf[0]))
    print('  frag fraction             = ' + ' '.join(f'{v:.3f}' for v in Sf[0] / St[0]))
    out['pp_dir_pb'] = Sd[0].tolist()
    out['pp_frag_pb'] = Sf[0].tolist()
    out['frag_fraction'] = (Sf[0] / St[0]).tolist()
    for lab, (k, j) in RATIOS.items():
        res = {}
        for part, (S, W, I) in {'dir': (Sd, Wd, Id), 'frag': (Sf, Wf, If), 'tot': (St, Wt, It)}.items():
            r, e = ratio_err(S, W, I, k, j)
            res[part] = r.tolist()
            res[part + '_err'] = e.tolist()
        out[lab] = res
        print(f'{lab}:')
        for part in ('dir', 'frag', 'tot'):
            print(f'   {part:4s} = ' + ' '.join(f'{v:.4f}' for v in res[part]) +
                  '   (+- ' + ' '.join(f'{v:.4f}' for v in res[part + "_err"]) + ')')
    tag = '' if YMAX == 0.7 else f'_y{YMAX}'
    with open(f'nlo_reweight_{dname}_{fname}{tag}.json', 'w') as f:
        json.dump(out, f, indent=1)
