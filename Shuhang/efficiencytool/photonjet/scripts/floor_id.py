#!/usr/bin/env python3
"""Photon ID on shower shapes recomputed from the stored cells with a tower floor (photonjet.floor_score_gev).

The shapes are those of histmakers/PhotonFloorShapes.h, vectorized here over the photons of a part.
    floor_id.py extract <pp|auau> <list> <out.npz> [--floors 0,0.07,0.15,0.2] [--every K] [--first N]
        photons with |eta| < 0.7 above 10 (pp) or 15 (auau) GeV of the listed parts (rows "part-number path" or
        "path"): event, photon and truth records and the shapes at each floor
    floor_id.py train <model.tmva.root> <npz>... --floor 0.2 [--system auau|pp] [--zmax Z]
        Au+Au model on THE-134's 14 inputs at the floor with THE-134's recipe (XGBoost, 450 trees of depth 4,
        rate 0.035), or pp on the 11 inputs of the PPG12 model with the PPG12 base recipe (750 trees of depth 5,
        rate 0.1), both with PPG12-exact class, eta and E_T weights, written for TMVA RBDT and checked against xgboost.
        --zmax: the vertex window of the Au+Au training rows in cm (default 10, the extraction ends at 60)
    floor_id.py lines <pp|auau> <npz>... --floor F --model M [--zmax Z] [--reference L.json]
        working points of model M at floor F with the photon efficiencies of the current ID at 70 MeV: pp per E_T
        bin for the tight line and both non-tight edges (lines in E_T), auau per centrality bin for WP70, WP80 and
        the 0.1 floor of the non-tight band (lines in centrality); --test-only keeps the test events of a pp model
        trained on the same files, --zmax sets the vertex window of the Au+Au photons in cm (default 10),
        --reference takes the efficiencies from the model and lines of an earlier lines file in place of the
        current ID at 70 MeV (a retrained model at the photon efficiency of the one in use)
The training needs xgboost (the FMNP venv of setup.sh), the rest the sPHENIX python.
"""
import argparse
import hashlib
import json
import os
import sys

import numpy as np

FREEZE = '/gpfs/mnt/gpfs02/sphenix/user/patsfan753/g/PhotonID/models'
CURRENT = {'pp': f'{FREEZE}/PP/nominal/model.tmva.root', 'auau': f'{FREEZE}/AuAu/nominal/model.tmva.root'}
# current working points on the stored score: pp the PPG12 lines in E_T (config_pj_pp_ppg12: tight, non-tight low and
# high edge, intercept and slope), auau THE-134's WP70 and WP80 lines in cent_value and the 0.1 floor of the band
PP_LINES = {'tight': (0.815625, -0.0015625), 'nt_low': (0.7333333333333333, -0.01333333333333333), 'nt_high': (0.684375, 0.0015625)}
AU_LINES = {'tight': (0.6927385742113304, 0.0010476808935335573), 'nt_high': (0.6071724560222583, 0.0013019695025559648), 'nt_low': (0.1, 0.0)}
SHAPES = ['weta', 'wphi', 'weta33', 'wphi33', 'e11e33', 'e32e35', 'et1', 'et2', 'et3', 'et4', 'nmember']
EVENT = ['evt_run', 'vtx_z', 'cent_value']
EVENT_OPTIONAL = ['cent_mb_decision', 'evt_reject_reason', 'event_weight', 'trig_scaled', 'gl1_bco']
PHOTON = ['pho_et', 'pho_eta', 'pho_phi', 'pho_bdt_score', 'pho_id_class', 'pho_npb_score', 'pho_presel_active',
          'pho_ppg12_tower_mask_state', 'pho_assoc_state', 'pho_assoc_truthpho']
TRUTH = ['truthpho_pt', 'truthpho_prompt_class', 'truthpho_truth_isolation_r03']
# the stored shower view of the tree's photon-ID model (H70 in pp, H0 in Au+Au), the inputs of the preselection
STORED_VIEW = ['shv_weta_cogx', 'shv_wphi_cogx', 'shv_e11_over_e33', 'shv_e32_over_e35', 'shv_et1', 'shv_et4']
CELL = ['cell_pho', 'cell_ieta', 'cell_iphi', 'cell_e', 'cell_rawcluster_value', 'cell_rawcluster_owned', 'cell_is_good']


def wrap(d):
    d = np.where(d > 128, d - 256, d)
    return np.where(d < -128, d + 256, d)


def shapes(c, n, floor):
    """Shapes at `floor` of n photons from their cells: c holds flat cell arrays, gid (the photon of each cell, in
    the stored cell order) and per photon grid_eta, grid_phi (centre tower of the stored 7x7 grid, the H70 view's
    shv_center_*_index). Centre of gravity and E_T1-E_T4 from all member towers, widths and energy ratios from the
    towers inside the grid. Invalid photons get NaN."""
    g = c['gid']
    owned = c['owned'] == 1
    rawo = np.where(owned, c['raw'], 0.0)
    # highest member tower of each photon, the first in cell order when equal
    order = np.lexsort((np.arange(len(g)), -rawo, g))
    first = np.ones(len(order), bool)
    first[1:] = g[order][1:] != g[order][:-1]
    top = order[first]
    has = np.zeros(n, bool)
    eta0, phi0 = np.zeros(n), np.zeros(n)
    has[g[top]] = rawo[top] > 0
    eta0[g[top]], phi0[g[top]] = c['ieta'][top], c['iphi'][top]
    above = owned & (c['raw'] > floor)
    wr = np.where(above, c['raw'], 0.0)
    deta = c['ieta'] - eta0[g]
    dphi = wrap(c['iphi'] - phi0[g])
    tot = np.bincount(g, wr, n)
    nmember = np.bincount(g, above, n)
    ok = has & (tot > 0)
    safe = np.where(ok, tot, 1.0)
    d1e, d1p = np.bincount(g, wr * deta, n) / safe, np.bincount(g, wr * dphi, n) / safe
    ce, cp = np.floor(d1e + 0.5), np.floor(d1p + 0.5)
    se, sp = np.where(d1e - ce < 0, -1.0, 1.0), np.where(d1p - cp < 0, -1.0, 1.0)

    def tower(de, dp):
        return np.bincount(g, np.where(above & (deta == de[g]) & (dphi == dp[g]), c['raw'], 0.0), n)
    e1, e2, e3, e4 = tower(ce, cp), tower(ce, cp + sp), tower(ce + se, cp + sp), tower(ce + se, cp)
    avg_e, avg_p = d1e + eta0 + 0.5, d1p + phi0 + 0.5
    max_e, max_p = np.floor(avg_e), np.floor(avg_p)
    signphi = np.where(avg_p - np.floor(avg_p) > 0.5, 1.0, -1.0)
    in_grid = (np.abs(c['ieta'] - c['grid_eta'][g]) <= 3) & (np.abs(wrap(c['iphi'] - c['grid_phi'][g])) <= 3)
    E = np.where((c['good'] == 1) & (c['e'] > floor) & in_grid, c['e'], 0.0)
    di, dj = c['ieta'] - max_e[g], wrap(c['iphi'] - max_p[g])
    fe = c['ieta'] - (avg_e[g] - 0.5)
    fp = wrap(c['iphi'] - phi0[g]) - (avg_p[g] - 0.5 - phi0[g])
    centre = (di == 0) & (dj == 0)
    in33 = (np.abs(di) <= 1) & (np.abs(dj) <= 1)
    s = lambda m, w=1.0: np.bincount(g, np.where(m, E * w, 0.0), n)
    den, den33 = s(owned), s(owned & in33)
    with np.errstate(divide='ignore', invalid='ignore'):
        out = {'weta': s(owned & ~centre, fe * fe) / den, 'wphi': s(owned & ~centre, fp * fp) / den,
               'weta33': np.where(den33 > 0, s(owned & in33 & ~centre, fe * fe) / den33, np.nan),
               'wphi33': np.where(den33 > 0, s(owned & in33 & ~centre, fp * fp) / den33, np.nan)}
        e11, e33 = s(centre), s(in33)
        e35 = s((np.abs(di) <= 1) & (np.abs(dj) <= 2))
        e32 = s((np.abs(di) <= 1) & ((dj == 0) | (dj == signphi[g])))
        out['e11e33'] = np.where(e33 > 0, e11 / e33, np.nan)
        out['e32e35'] = np.where(e35 > 0, e32 / e35, np.nan)
        out.update(et1=(e1 + e2 + e3 + e4) / safe, et2=(e1 + e2 - e3 - e4) / safe, et3=(e1 - e2 - e3 + e4) / safe, et4=e3 / safe)
    valid = ok & (den > 0)
    for k in out:
        out[k] = np.where(valid, out[k], np.nan)
    out['nmember'] = np.where(valid, nmember, -1).astype(np.int16)
    return out


def paths(listfile):
    return [l.split()[-1] for l in open(listfile) if l.strip() and not l.startswith('#')]


def read_part(path, system, floors):
    import awkward as ak
    import uproot
    t = uproot.open(path)['eventTree']
    keys = set(t.keys())
    sim = 'pho_assoc_state' in keys and 'truthpho_pt' in keys
    want = EVENT + [k for k in EVENT_OPTIONAL if k in keys] + PHOTON + CELL + ['shv_center_eta_index', 'shv_center_phi_index'] + \
        (TRUTH if sim else [])
    constants = json.loads(str(uproot.open(path)['meta/constants']))
    if 'showerViews.definition_name' not in constants:     # a part without photons carries no layout
        return None
    views = constants['showerViews.definition_name']
    h70, model_view, nv = views.index('H70'), views.index(constants['models.shower_definition_id']), len(views)
    want += STORED_VIEW
    a = t.arrays([k for k in want if k in keys], library='ak')
    npho = ak.to_numpy(ak.num(a.pho_et))
    off = np.concatenate([[0], np.cumsum(npho)])
    et, eta = ak.to_numpy(ak.flatten(a.pho_et)), ak.to_numpy(ak.flatten(a.pho_eta))
    keep = (et > (15.0 if system == 'auau' else 10.0)) & (np.abs(eta) < 0.7)
    if not keep.any():
        return None
    evt = np.repeat(np.arange(len(npho)), npho)
    newid = np.full(len(et), -1)
    newid[keep] = np.arange(keep.sum())
    ncell = ak.to_numpy(ak.num(a.cell_pho))
    cell_evt = np.repeat(np.arange(len(ncell)), ncell)
    cell_pho = ak.to_numpy(ak.flatten(a.cell_pho))
    if np.any(cell_pho < 0) or np.any(cell_pho >= npho[cell_evt]):
        raise RuntimeError(f'cell of no photon in {path}')
    cg = newid[off[cell_evt] + cell_pho]
    cm = cg >= 0
    c = {'gid': cg[cm]}
    for k, name in (('ieta', 'cell_ieta'), ('iphi', 'cell_iphi'), ('e', 'cell_e'), ('raw', 'cell_rawcluster_value'),
                    ('owned', 'cell_rawcluster_owned'), ('good', 'cell_is_good')):
        c[k] = ak.to_numpy(ak.flatten(a[name]))[cm].astype(np.float64 if k in ('e', 'raw', 'ieta', 'iphi') else np.int32)
    n = int(keep.sum())
    c['grid_eta'] = ak.to_numpy(ak.flatten(a.shv_center_eta_index)).reshape(-1, nv)[keep, h70].astype(np.float64)
    c['grid_phi'] = ak.to_numpy(ak.flatten(a.shv_center_phi_index)).reshape(-1, nv)[keep, h70].astype(np.float64)
    e = evt[keep]
    stored = {k: ak.to_numpy(ak.flatten(a[k])).reshape(-1, nv)[keep, model_view] for k in STORED_VIEW}
    out = {'entry': e.astype(np.int32), 'photon': (np.arange(len(et)) - off[evt])[keep].astype(np.int16),
           'ncell': np.bincount(c['gid'], minlength=n).astype(np.int16)}
    for k in EVENT + EVENT_OPTIONAL:
        if k in a.fields:
            out[k] = ak.to_numpy(a[k])[e]
    for k in PHOTON:
        out[k] = ak.to_numpy(ak.flatten(a[k]))[keep]
    for k in STORED_VIEW:
        out[k] = stored[k]
    if sim:
        # the truth photon of the cluster's dominant primary (assoc state 2): pT, prompt class, R = 0.3 isolation
        ti = out['pho_assoc_truthpho'].astype(np.int64)
        nt = ak.to_numpy(ak.num(a.truthpho_pt))
        toff = np.concatenate([[0], np.cumsum(nt)])
        okt = (out['pho_assoc_state'] == 2) & (ti >= 0) & (ti < nt[e])
        flat = {k: ak.to_numpy(ak.flatten(a[k])) for k in TRUTH}
        at = np.where(okt, toff[e] + ti, 0)
        for k in TRUTH:
            vals = flat[k][at] if len(flat[k]) else np.zeros(len(at), flat[k].dtype)   # data parts hold empty truth arrays
            out[k] = np.where(okt, vals, np.nan if flat[k].dtype.kind == 'f' else -1)
    for fl in floors:
        for k, v in shapes(c, n, fl).items():
            out[f'{k}_{int(round(fl * 1000))}'] = v.astype(np.float32) if v.dtype.kind == 'f' else v
    return out


def cmd_extract(args):
    floors = [float(x) for x in args.floors.split(',')]
    files = paths(args.list)[args.first::args.every] if args.every > 1 or args.first else paths(args.list)
    parts, used = [], []
    for k, p in enumerate(files):
        r = read_part(p, args.system, floors)
        if r is None:
            continue
        r['part'] = np.full(len(r['pho_et']), k, np.int32)
        r['sample'] = np.full(len(r['pho_et']), p.rstrip('/').split('/')[-2])
        parts.append(r)
        used.append(p)
        if k % 50 == 0:
            print(f'{k + 1}/{len(files)} {p}', flush=True)
    out = {key: np.concatenate([r[key] for r in parts]) for key in parts[0]}
    np.savez_compressed(args.out, files=np.array(used), floors=np.array(floors), **out)
    print('done', len(out['pho_et']), 'photons from', len(used), 'parts', flush=True)


def load(files):
    parts = [np.load(f, allow_pickle=False) for f in files]
    keys = [k for k in parts[0].files if k not in ('files', 'floors')]
    T = {k: np.concatenate([p[k] for p in parts]) for k in keys}
    # part numbers made unique over the files, for the event-level split
    T['part'] = np.concatenate([p['part'] + 100000 * i for i, p in enumerate(parts)])
    T['sample'] = T['sample'].astype(str)
    return T


def tag(floor):
    return int(round(floor * 1000))


def features(T, system, floor):
    f = tag(floor)
    cols = [T['pho_et'], T[f'weta_{f}'], T[f'wphi_{f}']]
    if system == 'auau':
        cols += [T[f'weta33_{f}'], T[f'wphi33_{f}']]
    cols += [T['vtx_z'], T['pho_eta'], T[f'e11e33_{f}'], T[f'et1_{f}'], T[f'et2_{f}'], T[f'et3_{f}'], T[f'et4_{f}'], T[f'e32e35_{f}']]
    if system == 'auau':
        cols += [T['cent_value']]
    return np.stack(cols, axis=1).astype(np.float32)


def rbdt_score(model, X):
    import ROOT
    bdt = ROOT.TMVA.Experimental.RBDT('myBDT', model)
    out = np.full(len(X), np.nan)
    ok = np.all(np.isfinite(X), axis=1)
    if ok.any():
        out[ok] = np.asarray(bdt.Compute(np.ascontiguousarray(X[ok]))).ravel()
    return out


def signal_photon(T):
    """Truth photon of the cluster: prompt (class 1, or 2 as count_fragmentation_as_signal) and R = 0.3 truth
    isolation below 4 GeV, as the analysis's fiducial signal."""
    return (T['pho_assoc_state'] == 2) & np.isin(T['truthpho_prompt_class'], (1, 2)) & (T['truthpho_truth_isolation_r03'] < 4.0)


def preselection(T, system, zmax=None):
    """The analysis's photon selection before the ID, on the stored view of the tree's model (pp H70, auau H0), as
    the reader: auau photonjet.preselection_* windows, pp the common, tight and non-tight windows of config_pj_pp_ppg12.
    Only photons the producer scored (finite stored score), as the histmaker's floor score. zmax: the Au+Au vertex
    window in cm (default 10)."""
    name = {'weta': 'shv_weta_cogx', 'wphi': 'shv_wphi_cogx', 'e11e33': 'shv_e11_over_e33', 'e32e35': 'shv_e32_over_e35', 'et1': 'shv_et1',
            'et4': 'shv_et4'}
    w = lambda v: T[name[v]]
    if system == 'auau':
        return np.isfinite(T['pho_bdt_score']) & (T['pho_npb_score'] > 0.5) & (np.abs(T['vtx_z']) < (10 if zmax is None else zmax)) & (w('et1') > 0.6) & (w('et1') < 1) & \
               (w('e11e33') > -1) & (w('e11e33') < 0.98) & (w('e32e35') > 0.8) & (w('e32e35') < 1)
    return np.isfinite(T['pho_bdt_score']) & (T['pho_npb_score'] > 0.5) & (np.abs(T['vtx_z']) < 60) & (T['pho_ppg12_tower_mask_state'] <= 0) & \
           (w('e11e33') > 0) & (w('e11e33') < 0.98) & (w('weta') > 0) & (w('weta') < 1) & (w('wphi') > 0) & (w('wphi') < 1) & \
           (w('et1') > 0.6) & (w('et1') < 1) & (w('e32e35') > 0.8) & (w('e32e35') < 1) & (w('et4') > 0) & (w('et4') < 1)


def inverse_pdf_weights(values, n_bins, fixed_range=None, cap=None):
    """PPG12-exact weights (the producer's ppg12_exact_inverse_pdf_weights): 1 / spline of the density, mean one."""
    from scipy.interpolate import UnivariateSpline
    lo, hi = fixed_range if fixed_range else (values.min(), values.max())
    hist, edges = np.histogram(values, bins=np.linspace(lo, hi, n_bins + 1), density=True)
    pdf = UnivariateSpline(0.5 * (edges[1:] + edges[:-1]), hist * n_bins, s=0.0)(values)
    w = 1.0 / np.clip(pdf, 1e-3, None)
    if cap is not None:
        w = np.clip(w, None, cap)
    return w / w.mean()


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


# training recipes: auau THE-134 (train_auau_photon_bdt.py defaults), pp the PPG12 base model (FunWithxgboost/config.yaml
# model.params, the 11 inputs of the frozen pp model); both with the PPG12-exact class, eta and E_T weights
RECIPES = {
    'auau': dict(n_estimators=450, max_depth=4, learning_rate=0.035, subsample=0.85, colsample_bytree=0.85, tree_method='hist'),
    'pp': dict(n_estimators=750, max_depth=5, learning_rate=0.1, subsample=0.5, colsample_bytree=0.6, colsample_bylevel=1.0,
               grow_policy='lossguide', max_bin=256, tree_method='hist'),
}


def test_events(key):
    """A quarter of the events, fixed by the event key (part * 1e7 + entry) through a multiplicative hash."""
    return ((key.astype(np.uint64) * np.uint64(2654435761)) % np.uint64(1 << 32)) < np.uint64(1 << 30)


def cmd_train(args):
    import ROOT
    from sklearn.metrics import roc_auc_score, roc_curve
    from xgboost import XGBClassifier
    AU = args.system == 'auau'
    T = load(args.npz)
    sample = T['sample']
    if AU:
        dom = (T['pho_et'] >= 15) & (T['pho_et'] < 35) & np.isfinite(T['cent_value']) & (T['cent_value'] >= 0) & (T['cent_value'] < 80)
        is_sig = np.char.find(sample, 'Photon') >= 0     # collaborator_v4 names its photon samples PhotonJet*
        is_bkg = (np.char.find(sample, 'Jet') >= 0) & ~is_sig
    else:
        dom = (T['pho_et'] >= 10) & (T['pho_et'] < 35)
        is_sig = np.char.find(sample, 'photonjet') >= 0
        is_bkg = (np.char.find(sample, 'jet') >= 0) & ~is_sig & (np.char.find(sample, '_double') < 0)
        is_sig &= np.char.find(sample, '_double') < 0
    dom &= preselection(T, args.system, args.zmax)
    prompt = (T['pho_assoc_state'] == 2) & np.isin(T['truthpho_prompt_class'], (1, 2))
    sig = dom & signal_photon(T) & is_sig
    bkg = dom & ~prompt & is_bkg
    X = features(T, args.system, args.floor)
    finite = np.all(np.isfinite(X), axis=1)
    sel = (sig | bkg) & finite
    X, y = X[sel], sig[sel].astype(int)
    print(f'training rows: signal {y.sum()}, background {(1 - y).sum()} (dropped non-finite {((sig | bkg) & ~finite).sum()})')
    ieta = 6 if AU else 4
    w = np.ones(len(y))
    for cls in (0, 1):
        m = y == cls
        w[m] *= len(y) / (2.0 * m.sum())
        w[m] *= inverse_pdf_weights(X[m, ieta].astype(np.float64), 20, (-0.7, 0.7))
        w[m] *= inverse_pdf_weights(X[m, 0].astype(np.float64), 20, None, 800.0)
    # split by event, a quarter of the events for the test (pp: fixed by the event alone, the same at every floor)
    key = T['part'][sel].astype(np.int64) * 10000000 + T['entry'][sel]
    if AU:
        ukey = np.unique(key)
        rng = np.random.default_rng(42)
        test_keys = ukey[rng.random(len(ukey)) < 0.25]
        test = np.isin(key, test_keys)
    else:
        test = test_events(key)
    model = XGBClassifier(**RECIPES[args.system], reg_alpha=5.0, reg_lambda=0.3, objective='binary:logistic', base_score=0.5,
                          random_state=42, n_jobs=4, eval_metric='logloss')
    model.fit(X[~test], y[~test], sample_weight=w[~test], eval_set=[(X[test], y[test])], sample_weight_eval_set=[w[test]], verbose=False)
    ROOT.TMVA.Experimental.SaveXGBoost(model, 'myBDT', args.out, num_inputs=X.shape[1])
    p_xgb = model.predict_proba(X[test])[:, 1]
    p_tmva = rbdt_score(args.out, X[test])
    diff = np.max(np.abs(p_xgb - p_tmva))
    fpr, tpr, _ = roc_curve(y[test], p_tmva)
    weights = 'PPG12-exact weights (class balance, inverse pdf in eta 20 bins of +-0.7 and in E_T 20 bins capped at 800)'
    if AU:
        inputs = ['Et', 'weta', 'wphi', 'weta33', 'wphi33', 'vertexz', 'eta', 'e11/e33', 'et1', 'et2', 'et3', 'et4', 'e32/e35', 'centrality']
        recipe = 'THE-134 (train_auau_photon_bdt.py defaults): XGBClassifier 450 trees, depth 4, rate 0.035, subsample 0.85, ' \
                 'colsample 0.85, hist, alpha 5, lambda 0.3, base_score 0.5; ' + weights
        selection = f'E_T 15-35 GeV, |eta| < 0.7, cent_value 0-80, |z| < {10 if args.zmax is None else args.zmax:g} cm, npb > 0.5, ' \
                    'preselection on H0 (0.6 < et1 < 1, e11/e33 < 0.98, ' \
                    '0.8 < e32/e35 < 1); signal: embedded photon samples, assoc state 2, prompt class 1-2, R = 0.3 truth isolation < 4 GeV; ' \
                    'background: embedded jet samples, not a prompt photon'
    else:
        inputs = ['Et', 'weta', 'wphi', 'vertexz', 'eta', 'e11/e33', 'et1', 'et2', 'et3', 'et4', 'e32/e35']
        recipe = 'PPG12 base (FunWithxgboost/config.yaml model.params): XGBClassifier 750 trees, depth 5, rate 0.1, subsample 0.5, ' \
                 'colsample_bytree 0.6, lossguide, max_bin 256, hist, alpha 5, lambda 0.3, base_score 0.5; ' + weights + \
                 '; no background subsampling below 15 GeV (the E_T weights flatten the spectrum)'
        selection = 'E_T 10-35 GeV, |eta| < 0.7, the pp preselection of config_pj_pp_ppg12 on the stored H70 view (|z| < 60 cm, npb > 0.5, ' \
                    'tower mask, shape windows); signal: single-interaction photonjet samples, assoc state 2, prompt class 1-2, ' \
                    'R = 0.3 truth isolation < 4 GeV; background: single-interaction jet samples, not a prompt photon'
    summary = {
        'model': args.out, 'sha256': sha256(args.out), 'floor_gev': args.floor, 'system': args.system,
        'inputs': inputs, 'recipe': recipe, 'selection': selection,
        'npz': [os.path.abspath(f) for f in args.npz], 'n_signal': int(y.sum()), 'n_background': int((1 - y).sum()),
        'test_fraction_events': 0.25, 'max_abs_diff_xgboost_rbdt': float(diff),
        'auc_test_unweighted': float(roc_auc_score(y[test], p_tmva)),
        'background_eff_at_70_signal_test': float(np.interp(0.70, tpr, fpr)),
    }
    json.dump(summary, open(args.out.replace('.root', '.json'), 'w'), indent=1)
    print(json.dumps(summary, indent=1))


def cmd_lines(args):
    T = load(args.npz)
    sample = T['sample']
    system = args.system
    model = args.model
    lines = PP_LINES if system == 'pp' else AU_LINES
    pre = preselection(T, system, args.zmax) & signal_photon(T) & (np.char.find(sample, 'hoton') >= 0)
    if args.test_only:     # only the test events of a model trained on these files (floor_id.py train --system pp)
        pre &= test_events(T['part'].astype(np.int64) * 10000000 + T['entry'])
    if system == 'pp':
        axis, edges = T['pho_et'], np.array([10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 32, 36], float)
    else:
        pre &= (T['pho_et'] >= 15) & (T['pho_et'] < 35) & np.isfinite(T['cent_value']) & (T['cent_value'] >= 0) & (T['cent_value'] < 80)
        axis, edges = T['cent_value'], np.array([0, 10, 20, 30, 40, 50, 60, 80], float)
    s70 = T['pho_bdt_score'].astype(np.float64)
    check = rbdt_score(CURRENT[system], features(T, system, 0.07)[pre])
    print(f'{system}: {pre.sum()} signal photons; stored score vs recomputed at 70 MeV: |diff| > 1e-4 for '
          f'{np.mean(np.abs(check - s70[pre]) > 1e-4):.5f}')
    sF = rbdt_score(model, features(T, system, args.floor))
    s_ref = s70
    if args.reference:     # the efficiencies of an earlier model with its own lines, on its own floor
        ref = json.load(open(args.reference))
        assert ref['system'] == system and ref['axis'] == ('pho_et' if system == 'pp' else 'cent_value'), args.reference
        s_ref = rbdt_score(ref['model'], features(T, system, ref['floor_gev'])).astype(np.float64)
        lines = {name: (ref['lines'][name]['intercept'], ref['lines'][name]['slope']) for name in lines}
        pre &= np.isfinite(s_ref)
    b = np.clip(np.digitize(axis, edges) - 1, 0, len(edges) - 2)
    result = {'system': system, 'floor_gev': args.floor, 'model': model, 'test_only': bool(args.test_only), 'model_sha256': sha256(model), 'axis': 'pho_et' if system == 'pp' else 'cent_value',
              'bins': edges.tolist(), 'npz': [os.path.abspath(f) for f in args.npz], 'lines': {}}
    if args.zmax is not None:
        result['zmax_cm'] = args.zmax
    if args.reference:
        result['reference'] = {'lines': os.path.abspath(args.reference), 'model': ref['model'], 'floor_gev': ref['floor_gev']}
    print('  edge     ' + ' '.join(f'{lo:5.0f}-{hi:<4.0f}' for lo, hi in zip(edges[:-1], edges[1:])))
    for name, (a0, a1) in lines.items():
        cut70 = a0 + a1 * axis
        target, thr, x, nb = [], [], [], []
        for k in range(len(edges) - 1):
            m = pre & (b == k) & np.isfinite(sF)
            target.append(np.mean(s_ref[m] > cut70[m]))
            thr.append(np.quantile(sF[m], 1 - target[-1]) if m.any() else np.nan)
            x.append(np.mean(axis[m]))
            nb.append(m.sum())
        target, thr, x, nb = map(np.array, (target, thr, x, nb))
        if name == 'nt_low' and system == 'auau':
            coef = (float(np.sum(nb * thr) / nb.sum()), 0.0)     # a flat lower edge, as the 0.1 of the band
        else:
            coef = tuple(float(v) for v in np.polyfit(x, thr, 1, w=np.sqrt(nb))[::-1])
        achieved = np.array([np.mean(sF[pre & (b == k)] > coef[0] + coef[1] * axis[pre & (b == k)]) for k in range(len(edges) - 1)])
        result['lines'][name] = {'intercept': coef[0], 'slope': coef[1], 'target_efficiency': target.tolist(),
                                 'achieved_efficiency': achieved.tolist(), 'bin_thresholds': thr.tolist(), 'photons': nb.tolist()}
        print(f'  {name:7s}  target   ' + ' '.join(f'{v:9.3f}' for v in target))
        print(f'           achieved ' + ' '.join(f'{v:9.3f}' for v in achieved) + f'   line {coef[0]:.6f} + {coef[1]:+.7f} x')
    out = args.out or model.replace('.tmva.root', '').replace('.root', '') + f'_lines_{system}_{tag(args.floor)}.json'
    json.dump(result, open(out, 'w'), indent=1)
    print('wrote', out)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    e = sub.add_parser('extract')
    e.add_argument('system', choices=['pp', 'auau'])
    e.add_argument('list')
    e.add_argument('out')
    e.add_argument('--floors', default='0,0.07,0.15,0.2')
    e.add_argument('--every', type=int, default=1)
    e.add_argument('--first', type=int, default=0)
    t = sub.add_parser('train')
    t.add_argument('out')
    t.add_argument('npz', nargs='+')
    t.add_argument('--floor', type=float, required=True)
    t.add_argument('--system', choices=['pp', 'auau'], default='auau')
    t.add_argument('--zmax', type=float, help='auau: the vertex window of the training rows in cm (default 10)')
    li = sub.add_parser('lines')
    li.add_argument('system', choices=['pp', 'auau'])
    li.add_argument('npz', nargs='+')
    li.add_argument('--floor', type=float, required=True)
    li.add_argument('--model', required=True)
    li.add_argument('--out')
    li.add_argument('--test-only', action='store_true', help='pp: only the test events of the training split of these files')
    li.add_argument('--zmax', type=float, help='auau: the vertex window of the photons in cm (default 10)')
    li.add_argument('--reference', help='lines file of an earlier model: its efficiencies are the targets')
    args = ap.parse_args()
    if getattr(args, 'zmax', None) is not None and args.system != 'auau':
        sys.exit('--zmax is an Au+Au option')
    {'extract': cmd_extract, 'train': cmd_train, 'lines': cmd_lines}[args.cmd](args)


if __name__ == '__main__':
    main()
