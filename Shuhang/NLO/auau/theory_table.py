#!/usr/bin/env python3
"""
The cold-nuclear rows read by efficiencytool/photonjet/plotting/plot_raa_cnm_nlo.C and plot_theory_xsec.C, one
'name v1 v2 ...' row per E_T bin list:
  nlo_iso, nlo_epps   JETPHOX NLO Au+Au / p+p per NN collision (isolated direct + fragmentation), isospin alone and
                      isospin + EPPS21, from nlo_trimmed.py (events whose reweight factors lie outside [-5, 10] dropped),
  *_elo, *_ehi        their spread over the windows [0, 2], [-5, 10], [-20, 20] plus the statistical error,
  epps_lo, epps_band_lo, epps_band_hi   the LO EPPS21 ratio and its 90 % CL (nuclear and baseline error sets) from
                      extra_checks.py, drawn as a band relative to epps_lo around nlo_epps.
usage: theory_table.py [nlo_trimmed_nlo_nominal.json] [extra_checks.json] > theory_table.txt
"""
import json
import sys
import numpy as np

EDGES = [16, 18, 20, 22, 24, 26, 28, 32]
WINS = ('0,2', '-5,10', '-20,20')
nlo = json.load(open(sys.argv[1] if len(sys.argv) > 1 else 'nlo_trimmed_nlo_nominal.json'))
ex = json.load(open(sys.argv[2] if len(sys.argv) > 2 else 'extra_checks.json'))
assert nlo['bins'] == [f'[{a},{b})' for a, b in zip(EDGES[:-1], EDGES[1:])], nlo['bins']

rows = {'edges': EDGES}
for lab, key in (('R_iso_CT18NLO', 'nlo_iso'), ('R_EPPS21', 'nlo_epps')):
    d = nlo[lab]['tot']
    vals = np.array([d[w]['R'] for w in WINS])
    c, stat = np.array(d['-5,10']['R']), np.array(d['-5,10']['err'])
    rows[key] = c
    rows[key + '_elo'] = c - vals.min(0) + stat
    rows[key + '_ehi'] = vals.max(0) - c + stat
E = ex['EPPS21']
R_e = np.array(E['R'])
rows['epps_lo'] = R_e
rows['epps_band_lo'] = R_e - np.array(E['tot90_dn'])
rows['epps_band_hi'] = R_e + np.array(E['tot90_up'])
for k, v in rows.items():
    sys.stdout.write(k + ' ' + ' '.join(f'{x:.6g}' for x in v) + '\n')
