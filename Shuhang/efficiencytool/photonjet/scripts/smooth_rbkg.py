#!/usr/bin/env python3
"""R_bkg smoothed in E_T for PhotonXsec.C's xsec.rbkg_file. Each h_rbkg_<class> of a PhotonClosure.C output is fitted with a
polynomial in E_T (bin centres, its bin errors) and written back on the same bins as the fit at the bin centre, with the fit
uncertainty there as the error. The per-bin input is kept as h_rbkg_<class>_points, the fit as f_rbkg_<class>.

    python3 scripts/smooth_rbkg.py <closure_<var>.root> <rbkgsmooth_<var>.root> [--form pol1]"""
import argparse
import re

import numpy as np
import ROOT


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('closure', help='PhotonClosure.C output with h_rbkg_<class>')
    ap.add_argument('out', help='output file for xsec.rbkg_file')
    ap.add_argument('--form', default='pol1', help='TF1 formula of the fit (default pol1)')
    a = ap.parse_args()
    fin = ROOT.TFile.Open(a.closure)
    names = sorted(k.GetName() for k in fin.GetListOfKeys() if re.fullmatch(r'h_rbkg_\d+', k.GetName()))
    if not names:
        raise SystemExit(f'no h_rbkg_<class> in {a.closure}')
    fout = ROOT.TFile(a.out, 'RECREATE')
    for name in names:
        h = fin.Get(name)
        f = ROOT.TF1('f_rbkg_' + name.split('_')[-1], a.form, h.GetXaxis().GetXmin(), h.GetXaxis().GetXmax())
        r = h.Fit(f, 'QNS0')
        cov = r.GetCovarianceMatrix()
        C = np.array([[cov(i, j) for j in range(f.GetNpar())] for i in range(f.GetNpar())])
        s = h.Clone(name)
        for b in range(1, h.GetNbinsX() + 1):
            x = h.GetBinCenter(b)
            g = np.zeros(f.GetNpar())
            f.GradientPar(np.array([x]), g)
            s.SetBinContent(b, f.Eval(x))
            s.SetBinError(b, float(np.sqrt(g @ C @ g)))
        print(f'{name}: {a.form} chi2/ndf {f.GetChisquare():.1f}/{f.GetNDF()}, parameters '
              + ' '.join(f'{f.GetParameter(i):.5f}+-{f.GetParError(i):.5f}' for i in range(f.GetNpar())))
        print('   per bin ' + ' '.join(f'{h.GetBinContent(b):.3f}' for b in range(1, h.GetNbinsX() + 1)))
        print('   smoothed ' + ' '.join(f'{s.GetBinContent(b):.3f}+-{s.GetBinError(b):.3f}' for b in range(1, h.GetNbinsX() + 1)))
        fout.cd()
        s.Write()
        h.Clone(name + '_points').Write()
        f.Write()
    fout.Close()


if __name__ == '__main__':
    main()
