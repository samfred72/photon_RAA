#!/usr/bin/env python3
"""
Build an LHAPDF set 'PPG12AuRatio' whose members are per-nucleon PDFs, so that one JETPHOX p+p run
with 'call all PDF error sets = TRUE' gives, event by event, the weights of every member
(pdf_weight[k] = full NLO integrand with member k in both beams). Ratios of members are then
computed on the same events (correlated statistics).
  mem 0 : CT18NLO free proton                      (copy of CT18NLO_0000.dat)
  mem 1 : CT18NLO Au isospin average (79 p + 118 n)/197, exact linear combination on the knots
  mem 2 : CT18ANLO free proton                     (copy, baseline of EPPS21)
  mem 3 : EPPS21nlo_CT18Anlo_Au197 central         (copy, per-nucleon Au PDF incl. isospin)
  mem 4 : nCTEQ15_1_1 free proton                  (copy, baseline of nCTEQ15)
  mem 5 : nCTEQ15FullNuc_197_79 central            (copy, per-nucleon Au PDF incl. isospin)
  mem 6 : CT18ANLO Au isospin average              (exact linear combination on the knots)
alpha_s is the set-level CT18NLO interpolation for every member (it cancels in the ratios).
"""
import os

SRC = '/cvmfs/sft.cern.ch/lcg/external/lhapdfsets/current'
OUT = os.path.join(os.environ.get('AUAU_JETPHOX_WORK', os.getcwd()), 'lhapdf_custom', 'PPG12AuRatio')
Z, A = 79, 197
os.makedirs(OUT, exist_ok=True)


def member_file(setname, mem=0):
    return f'{SRC}/{setname}/{setname}_{mem:04d}.dat'


def copy_member(src, dst):
    txt = open(src).read()
    # normalise the header (some sets indent it)
    head, rest = txt.split('---', 1)
    head = '\n'.join(l.strip() for l in head.strip().splitlines())
    open(dst, 'w').write(head + '\n---' + rest)


def isospin_member(src, dst):
    txt = open(src).read()
    blocks = txt.split('---')
    head = '\n'.join(l.strip() for l in blocks[0].strip().splitlines())
    out = [head + '\n']
    for blk in blocks[1:]:
        lines = [l for l in blk.strip().splitlines() if l.strip()]
        if len(lines) < 4:
            out.append(blk)
            continue
        xs, qs, fl = lines[0], lines[1], lines[2]
        pids = [int(p) for p in fl.split()]
        iu, idd, iub, idb = pids.index(2), pids.index(1), pids.index(-2), pids.index(-1)
        newrows = []
        for row in lines[3:]:
            v = [float(t.replace('D', 'E')) for t in row.split()]
            u, d, ub, db = v[iu], v[idd], v[iub], v[idb]
            v[iu] = (Z * u + (A - Z) * d) / A
            v[idd] = (Z * d + (A - Z) * u) / A
            v[iub] = (Z * ub + (A - Z) * db) / A
            v[idb] = (Z * db + (A - Z) * ub) / A
            newrows.append(' '.join(f'{x: .8E}' for x in v))
        out.append('\n' + '\n'.join([xs, qs, fl] + newrows) + '\n')
    open(dst, 'w').write('---'.join(out))


members = [
    ('copy', member_file('CT18NLO')),
    ('iso', member_file('CT18NLO')),
    ('copy', member_file('CT18ANLO')),
    ('copy', member_file('EPPS21nlo_CT18Anlo_Au197')),
    ('copy', member_file('nCTEQ15_1_1')),
    ('copy', member_file('nCTEQ15FullNuc_197_79')),
    ('iso', member_file('CT18ANLO')),
]
for k, (kind, src) in enumerate(members):
    dst = f'{OUT}/PPG12AuRatio_{k:04d}.dat'
    (copy_member if kind == 'copy' else isospin_member)(src, dst)

info = open(f'{SRC}/CT18NLO/CT18NLO.info').read().splitlines()
new = []
for l in info:
    if l.startswith('SetDesc:'):
        l = ('SetDesc: "PPG12 helper set: 0 CT18NLO p, 1 CT18NLO Au isospin avg, 2 CT18ANLO p, 3 EPPS21 Au, '
             '4 nCTEQ15 p, 5 nCTEQ15FullNuc Au, 6 CT18ANLO Au isospin avg; alpha_s of CT18NLO"')
    elif l.startswith('SetIndex:'):
        l = 'SetIndex: 99990000'
    elif l.startswith('NumMembers:'):
        l = f'NumMembers: {len(members)}'
    elif l.startswith('ErrorType:'):
        l = 'ErrorType: replicas'
    elif l.startswith('ErrorConfLevel:'):
        continue
    new.append(l)
open(f'{OUT}/PPG12AuRatio.info', 'w').write('\n'.join(new) + '\n')
print('written', OUT)
