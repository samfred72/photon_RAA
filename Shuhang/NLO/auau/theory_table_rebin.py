#!/usr/bin/env python3
"""
theory_table.txt in other E_T bins, such as the PPG19 note's 15-17 ... 23-25, 25-35 GeV (user, 2026-10-26: "use note's
binning"). Every row is interpolated linearly in E_T through the centres of its bins, extrapolated linearly past the first and
last centre, and averaged over each new bin with the JETPHOX p+p spectrum as weight (mu = E_T, ../rootFiles/
jetPHOX_ct18_10_chunked.root, a cubic in ln E_T fitted to ln dsigma/dE_T). Over 16-32 GeV the ratios fall smoothly, 0.85 -> 0.79
(isospin) and 0.84 -> 0.67 (isospin + EPPS21), so the interpolation is far inside their 0.2-2 % statistical errors and the
EPPS21 band. New JETPHOX runs over the new range (README.md) would give the bins exactly.
usage: theory_table_rebin.py <edge> <edge> ... < theory_table.txt > theory_table_notebins.txt
"""
import os
import sys
import numpy as np
import uproot

new = np.array([float(x) for x in sys.argv[1:]])
assert len(new) >= 2 and np.all(np.diff(new) > 0), "give ascending bin edges"
rows = {}
for line in sys.stdin:
    if line.strip():
        key, *values = line.split()
        rows[key] = np.array([float(v) for v in values])
old = rows.pop('edges')
centres = 0.5 * (old[1:] + old[:-1])

h = uproot.open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../rootFiles/jetPHOX_ct18_10_chunked.root'))['h_truth_pT']
e, y = h.axes[0].edges(), h.values()
c = 0.5 * (e[1:] + e[:-1])
use = (c > 10) & (y > 0)
spectrum = np.polyfit(np.log(c[use]), np.log(y[use]), 3)


def interpolate(x, values):
    """Linear through the bin centres, extrapolated with the slope of the two outermost centres."""
    out = np.interp(x, centres, values)
    low, high = x < centres[0], x > centres[-1]
    out[low] = values[0] + (x[low] - centres[0]) * (values[1] - values[0]) / (centres[1] - centres[0])
    out[high] = values[-1] + (x[high] - centres[-1]) * (values[-1] - values[-2]) / (centres[-1] - centres[-2])
    return out


sys.stdout.write('edges ' + ' '.join(f'{x:g}' for x in new) + '\n')
for key, values in rows.items():
    assert len(values) == len(centres), key
    averaged = []
    for lo, hi in zip(new[:-1], new[1:]):
        x = np.linspace(lo, hi, 2001)
        w = np.exp(np.polyval(spectrum, np.log(x)))
        averaged.append(np.trapezoid(interpolate(x, values) * w, x) / np.trapezoid(w, x))
    sys.stdout.write(key + ' ' + ' '.join(f'{v:.6g}' for v in averaged) + '\n')
