#!/usr/bin/env python3
"""
Robust NLO reweighting ratios. In JETPHOX the member weights are w_k = w_0 * f_k(x)/f_0(x) where f is the
full (not positive-definite) NLO integrand at the sampled phase-space point. Near zeros of f_0 the
factor f_k/f_0 explodes (heavy tail). Events whose reweight factors w_k/w_0 or w_j/w_0 lie outside a window [lo, hi]
are dropped from numerator and denominator; the result is shown for several windows.
Several runs of one component are averaged (weights divided by the number of runs).
Errors: delta method on the kept events, var(N/D) = sum (w_k - R w_j)^2 / D^2.
usage: nlo_trimmed.py --dir run1,run2 --frag run3 [--ymax 0.7] [--tag name]
"""
import argparse
import json
import numpy as np
import nlo_reweight_ratio as m

ap = argparse.ArgumentParser()
ap.add_argument('--dir', default='')
ap.add_argument('--frag', default='')
ap.add_argument('--ymax', type=float, default=0.7)
ap.add_argument('--tag', default='')
a = ap.parse_args()
m.YMAX = a.ymax


def load(prefix, runs):
    Ws, Is = [], []
    runs = [r for r in runs.split(',') if r]
    for r in runs:
        S, W, I = m.read(prefix, r)
        Ws.append(W / len(runs))
        Is.append(I)
    if not runs:
        return None, None
    return np.concatenate(Ws), np.concatenate(Is)


comp = {}
Wd, Id = load('ggd', a.dir)
Wf, If = load('ggo', a.frag)
if Wd is not None:
    comp['dir'] = (Wd, Id)
if Wf is not None:
    comp['frag'] = (Wf, If)
if Wd is not None and Wf is not None:
    comp['tot'] = (np.concatenate([Wd, Wf]), np.concatenate([Id, If]))

WINDOWS = [(-1e9, 1e9), (-100.0, 100.0), (-20.0, 20.0), (-5.0, 10.0), (-2.0, 4.0), (0.0, 2.0), (0.3, 1.5)]
out = {'bins': [f'[{m.EDGES[i]:.0f},{m.EDGES[i+1]:.0f})' for i in range(m.NB)], 'windows': WINDOWS,
       'dir_runs': a.dir, 'frag_runs': a.frag, 'ymax': a.ymax}
bw = np.diff(m.EDGES)
for c, (W, I) in comp.items():
    s0 = np.bincount(I, weights=W[:, 0], minlength=m.NB)
    e0 = np.sqrt(np.bincount(I, weights=W[:, 0] ** 2, minlength=m.NB))
    out[f'{c}_pp_pb'] = s0.tolist()
    out[f'{c}_pp_relerr'] = (e0 / np.abs(s0)).tolist()
    print(f'{c}: p+p dsig/dE_T (pb/GeV) = ' + ' '.join(f'{v:.4g}' for v in s0 / bw) +
          '   rel.stat = ' + ' '.join(f'{v:.3f}' for v in e0 / np.abs(s0)))
if 'tot' in comp:
    ff = np.array(out['frag_pp_pb']) / np.array(out['tot_pp_pb'])
    out['frag_fraction'] = ff.tolist()
    print('frag fraction (p+p, NLO, isolated) = ' + ' '.join(f'{v:.3f}' for v in ff))
for lab, (k, j) in m.RATIOS.items():
    out[lab] = {}
    print(lab)
    for c, (W, I) in comp.items():
        out[lab][c] = {}
        for lo, hi in WINDOWS:
            # window on the reweight factors of BOTH members relative to the sampling member 0
            with np.errstate(divide='ignore', invalid='ignore'):
                rk = np.where(W[:, 0] != 0, W[:, k] / W[:, 0], np.nan)
                rj = np.where(W[:, 0] != 0, W[:, j] / W[:, 0], np.nan)
            keep = (rk >= lo) & (rk <= hi) & (rj >= lo) & (rj <= hi)
            num = np.bincount(I[keep], weights=W[keep, k], minlength=m.NB)
            den = np.bincount(I[keep], weights=W[keep, j], minlength=m.NB)
            R = num / den
            var = np.bincount(I[keep], weights=(W[keep, k] - R[I[keep]] * W[keep, j]) ** 2, minlength=m.NB)
            err = np.sqrt(var) / np.abs(den)
            out[lab][c][f'{lo:g},{hi:g}'] = {'R': R.tolist(), 'err': err.tolist(),
                                             'dropped_event_fraction': float(1 - keep.mean())}
            print(f'  {c:4s} [{lo:g},{hi:g}] drop {100*(1-keep.mean()):.3f}%: ' + ' '.join(f'{v:.4f}' for v in R) +
                  '  +- ' + ' '.join(f'{v:.4f}' for v in err))
tag = a.tag or (a.dir.replace(',', '+') + '_' + a.frag.replace(',', '+'))
if a.ymax != 0.7:
    tag += f'_y{a.ymax}'
with open(f'nlo_trimmed_{tag}.json', 'w') as f:
    json.dump(out, f, indent=1)
