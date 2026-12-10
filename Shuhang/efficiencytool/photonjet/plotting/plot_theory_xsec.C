// Au+Au isolated-photon cross section per binary nucleon-nucleon collision, (1/N_evt) dN/dE_T / <T_AA>, of the working
// point (|z| < 10 cm, preselection, tower mask, bounded purity fit in both systems) against JETPHOX NLO: PPG12's p+p
// prediction (CT18NLO, BFG II, isolated R = 0.3 E_iso < 4 GeV, |eta| < 0.7, mu = E_T, jetPHOX_ct18_*_chunked.root) times
// the cold-nuclear ratios of the same JETPHOX setup (isospin, isospin + EPPS21, NLO/auau/theory_table.txt).
// Band: scale (mu = E_T/2, 2 E_T envelope) and the EPPS21 90 % CL of the LO calculation, in quadrature. Three long panels,
// one per class: cross sections on top, data / (isospin + EPPS21) below. Statistical errors, preliminary R_bkg boxes,
// <T_AA> boxes at unity in the ratio.
//
// From efficiencytool/photonjet, after PhotonXsec.C on the _pfit config and its _pfit_rbkg twin:
//   root -l -b -q plotting/plot_theory_xsec.C
// The boxes come from xsec_<var_type><varied_suffix>.root, the R_bkg variation (_rbkg constants, _rbkgbin bin by bin).
#include <TCanvas.h>
#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TSpline.h>
#include <TStyle.h>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include "../../../plotting/sPhenixStyle.C"
#include "../../../plotting/BlairUtils.C"

namespace {
// The helpers of efficiencytool/photonjet/plotting/plot_auau_raa.C (panel shapes, frames, labels, legends).
constexpr int kLongW = 600, kLongH = 800;
constexpr double kAxis = 0.05, kText = 0.045, kRow = 36;
const std::string kInternal = "#bf{#it{sPHENIX}} Internal", kAuAu = "Au+Au #kern[-0.05]{#sqrt{#it{s}_{NN}} = 200 GeV}";
double PadW() { return gPad->GetWw() * gPad->GetAbsWNDC(); }
double PadH() { return gPad->GetWh() * gPad->GetAbsHNDC(); }
double Size(double s) { return s * 600. / std::min(PadW(), PadH()); }
void Margins(double left, double right, double bottom, double top)
{
    gPad->SetLeftMargin(left / PadW());
    gPad->SetRightMargin(right / PadW());
    gPad->SetBottomMargin(bottom / PadH());
    gPad->SetTopMargin(top / PadH());
}
std::vector<TPad *> Figure(const std::string &name, int columns)
{
    TCanvas *c = new TCanvas(name.c_str(), "", columns * kLongW, kLongH);
    c->SetCanvasSize(columns * kLongW, kLongH);
    std::vector<TPad *> panels;
    for (int i = 0; i < columns; ++i) {
        c->cd();
        TPad *p = new TPad(Form("%s_%d", name.c_str(), i), "", double(i) / columns, 0, double(i + 1) / columns, 1);
        p->Draw();
        p->cd();
        panels.push_back(p);
    }
    return panels;
}
std::pair<TPad *, TPad *> Stack(TPad *panel, double lower)
{
    panel->cd();
    TPad *up = new TPad(Form("%s_up", panel->GetName()), "", 0, lower, 1, 1);
    TPad *down = new TPad(Form("%s_down", panel->GetName()), "", 0, 0, 1, lower);
    up->Draw();
    down->Draw();
    up->cd();
    Margins(125, 30, 8, 30);
    down->cd();
    Margins(125, 30, 100, 8);
    return {up, down};
}
TH1F *Frame(double x1, double y1, double x2, double y2, const std::string &x_title, const std::string &y_title, bool x_axis = true)
{
    TH1F *f = gPad->DrawFrame(x1, y1, x2, y2);
    f->GetXaxis()->SetTitle(x_title.c_str());
    f->GetYaxis()->SetTitle(y_title.c_str());
    const double k = Size(1.);
    for (TAxis *a : {f->GetXaxis(), f->GetYaxis()}) {
        a->SetLabelSize(kAxis * k);
        a->SetTitleSize(kAxis * k);
    }
    f->GetXaxis()->SetTickLength(18. / PadH());
    f->GetYaxis()->SetTickLength(18. / PadW());
    f->GetXaxis()->SetTitleOffset(75. / (1.6 * kAxis * k * PadH()));
    f->GetYaxis()->SetTitleOffset(85. / (1.6 * kAxis * k * PadW()));
    f->GetXaxis()->SetNdivisions(505);
    if (PadH() < 450) f->GetYaxis()->SetNdivisions(505);
    if (!x_axis) {
        f->GetXaxis()->SetLabelSize(0);
        f->GetXaxis()->SetTitleSize(0);
    }
    return f;
}
double FrameX(double x_px) { return x_px >= 0 ? gPad->GetLeftMargin() + x_px / PadW() : 1 - gPad->GetRightMargin() + x_px / PadW(); }
double FrameY(double y_px) { return 1 - gPad->GetTopMargin() - y_px / PadH(); }
void Lines(const std::vector<std::string> &lines, double x_px = 24, double y_px = 14, bool bottom = false)
{
    for (size_t i = 0; i < lines.size(); ++i) {
        const double y = bottom ? gPad->GetBottomMargin() + (y_px + kRow * (lines.size() - 1 - i)) / PadH() : FrameY(y_px + 27 + kRow * i);
        if (!lines[i].empty()) myText(FrameX(x_px), y, 1, lines[i].c_str(), Size(kText), x_px < 0);
    }
}
TLegend *Legend(double x_px, double y_px, double width_px, int rows, bool bottom = false)
{
    const double w = PadW(), h = PadH();
    const double x1 = x_px >= 0 ? gPad->GetLeftMargin() + x_px / w : 1 - gPad->GetRightMargin() + (x_px - width_px) / w;
    const double y1 = bottom ? gPad->GetBottomMargin() + y_px / h : FrameY(y_px + rows * kRow);
    TLegend *l = new TLegend(x1, y1, x1 + width_px / w, y1 + rows * kRow / h);
    legStyle(l, 40. / width_px, Size(kText));
    return l;
}
// A JETPHOX histogram averaged over [lo, hi). The integral above E_T is exact at its bin edges and, between them, the cubic
// spline of its logarithm through the edges, so a range of JETPHOX bins gives their plain average and other edges, such as the
// PPG19 note's odd ones, a smooth interpolation.
double Average(const TH1 *h, double lo, double hi)
{
    const int n = h->GetNbinsX();
    const double top = h->GetXaxis()->GetXmax();
    if (lo < h->GetXaxis()->GetXmin() - 1e-6 || hi > top + 1e-6 || !(hi > lo)) throw std::runtime_error(Form("%g-%g GeV is outside the JETPHOX histogram", lo, hi));
    std::vector<double> x(n), log_tail(n);
    double tail = 0;
    for (int i = n; i >= 1; --i) {
        tail += h->GetBinContent(i) * h->GetBinWidth(i);
        if (!(tail > 0)) throw std::runtime_error("JETPHOX histogram without a positive integral above its bin " + std::to_string(i));
        x[i - 1] = h->GetBinLowEdge(i);
        log_tail[i - 1] = std::log(tail);
    }
    TSpline3 spline("jetphox_tail", x.data(), log_tail.data(), n);
    auto above = [&](double e) { return e >= top - 1e-6 ? 0. : std::exp(spline.Eval(e)); };
    return (above(lo) - above(hi)) / (hi - lo);
}
}   // namespace

void plot_theory_xsec(const char *xsec = "/sphenix/user/shuhangli/ppg12/efficiencytool/results/photonjet/xsec_pj_auau_xsec_z10_presel_mask_pfit",
                      const char *out_dir = "figures/auau_raa_pj_auau_xsec_z10_presel_mask_pfit", const char *table_path = "../../NLO/auau/theory_table.txt",
                      const char *varied_suffix = "_rbkg")
{
    SetsPhenixStyle();
    const std::string R = xsec;
    const std::string jetphox = "../../NLO/rootFiles/jetPHOX_ct18_%s_chunked.root";
    const std::string table = table_path;
    const double x_lo = 15, x_hi = 33;
    const double taa_rel[3] = {0.099, 0.103, 0.166};   // <T_AA> uncertainty of the PHENIX Run 7 classes

    std::map<std::string, std::vector<double>> th;
    {
        std::ifstream in(table);
        if (!in) throw std::runtime_error("cannot read " + table);
        std::string line, key;
        while (std::getline(in, line)) {
            std::stringstream ss(line);
            ss >> key;
            for (double v; ss >> v;) th[key].push_back(v);
        }
    }
    const std::vector<double> edges = th.at("edges");
    const int nb = edges.size() - 1;

    // p+p JETPHOX per bin at mu = E_T, E_T/2, 2 E_T
    std::vector<double> pp(nb), scale_up(nb), scale_dn(nb);
    {
        std::map<std::string, std::vector<double>> v;
        for (const char *mu : {"05", "10", "20"}) {
            TFile f(Form(jetphox.c_str(), mu));
            const TH1 *h = (const TH1 *)f.Get("h_truth_pT");
            if (!h) throw std::runtime_error(Form("no h_truth_pT in jetPHOX_ct18_%s_chunked.root", mu));
            for (int i = 0; i < nb; ++i) v[mu].push_back(Average(h, edges[i], edges[i + 1]));
        }
        for (int i = 0; i < nb; ++i) {
            pp[i] = v["10"][i];
            scale_up[i] = std::max({v["05"][i], v["20"][i], pp[i]}) / pp[i] - 1;
            scale_dn[i] = 1 - std::min({v["05"][i], v["20"][i], pp[i]}) / pp[i];
        }
    }
    // Au+Au per NN collision: p+p times the JETPHOX NLO ratios. Band: scale and the EPPS21 LO 90 % CL (relative) in quadrature.
    auto steps = [&](const std::vector<double> &y, int color, int style) {
        TH1D *h = new TH1D(Form("h_%d_%d", color, style), "", nb, edges.data());
        for (int i = 0; i < nb; ++i) h->SetBinContent(i + 1, y[i]);
        h->SetLineColor(color);
        h->SetLineStyle(style);
        h->SetLineWidth(3);
        return h;
    };
    std::vector<double> iso(nb), epps(nb), rel_up(nb), rel_dn(nb);
    for (int i = 0; i < nb; ++i) {
        iso[i] = pp[i] * th.at("nlo_iso")[i];
        epps[i] = pp[i] * th.at("nlo_epps")[i];
        const double lo = th.at("epps_lo")[i];
        const double e_up = (th.at("epps_band_hi")[i] - lo) / lo, e_dn = (lo - th.at("epps_band_lo")[i]) / lo;
        rel_up[i] = std::hypot(scale_up[i], e_up);
        rel_dn[i] = std::hypot(scale_dn[i], e_dn);
        std::printf("%2.0f-%2.0f GeV: pp %.4g (+%.1f/-%.1f %% scale), iso %.4g, EPPS21 %.4g (+%.1f/-%.1f %% total)\n", edges[i], edges[i + 1],
                    pp[i], 100 * scale_up[i], 100 * scale_dn[i], iso[i], epps[i], 100 * rel_up[i], 100 * rel_dn[i]);
    }
    TH1D *h_pp = steps(pp, kGray + 2, 3), *h_iso = steps(iso, kAzure + 2, 7), *h_epps = steps(epps, kRed + 1, 1);
    TGraphAsymmErrors *band = new TGraphAsymmErrors(), *band_ratio = new TGraphAsymmErrors();
    for (int i = 0; i < nb; ++i)
        for (double x : {edges[i], edges[i + 1]}) {
            const int n = band->GetN();
            band->SetPoint(n, x, epps[i]);
            band->SetPointError(n, 0, 0, epps[i] * rel_dn[i], epps[i] * rel_up[i]);
            band_ratio->SetPoint(n, x, 1);
            band_ratio->SetPointError(n, 0, 0, rel_dn[i], rel_up[i]);
        }
    for (TGraphAsymmErrors *g : {band, band_ratio}) {
        g->SetFillColorAlpha(kRed - 9, 0.45);
        g->SetLineColor(kRed + 1);
        g->SetLineWidth(3);
    }

    const char *labels[3] = {"0-20%", "20-50%", "50-80%"};
    std::vector<TPad *> panel = Figure("theory_xsec", 3);
    TFile nominal((R + ".root").c_str()), varied((R + varied_suffix + ".root").c_str());   // the R_bkg variation
    TGraphErrors *pts_style = nullptr, *box_style = nullptr, *taa_style = nullptr;
    for (int c = 0; c < 3; ++c) {
        auto [up, down] = Stack(panel[c], 0.34);
        TH1 *h = (TH1 *)nominal.Get(Form("h_yield_taa_unfolded_%d", c)), *v = (TH1 *)varied.Get(Form("h_yield_taa_unfolded_%d", c));
        if (!h || !v) throw std::runtime_error("missing h_yield_taa_unfolded");
        TGraphErrors *pts = new TGraphErrors(), *box = new TGraphErrors(), *rpts = new TGraphErrors(), *rbox = new TGraphErrors();
        std::printf("%s data / (isospin + EPPS21):", labels[c]);
        for (int i = 0; i < nb; ++i) {
            const int bin = h->FindFixBin(0.5 * (edges[i] + edges[i + 1]));
            if (std::fabs(h->GetBinLowEdge(bin) - edges[i]) > 1e-6) throw std::runtime_error("bin edges differ from the theory table");
            const double x = 0.5 * (edges[i] + edges[i + 1]), y = h->GetBinContent(bin), e = h->GetBinError(bin);
            const double d = std::fabs(v->GetBinContent(bin) - y);
            pts->SetPoint(i, x, y);
            pts->SetPointError(i, 0, e);
            box->SetPoint(i, x, y);
            box->SetPointError(i, 0.4, d);
            rpts->SetPoint(i, x, y / epps[i]);
            rpts->SetPointError(i, 0, e / epps[i]);
            rbox->SetPoint(i, x, y / epps[i]);
            rbox->SetPointError(i, 0.4, d / epps[i]);
            std::printf(" %.2f", y / epps[i]);
        }
        std::printf("\n");
        for (TGraphErrors *b : {box, rbox}) {
            b->SetFillColorAlpha(kGray + 1, 0.6);
            b->SetLineWidth(0);
        }
        for (TGraphErrors *p : {pts, rpts}) {
            p->SetMarkerStyle(20);
            p->SetMarkerSize(1.4);
            p->SetMarkerColor(kBlack);
            p->SetLineColor(kBlack);
            p->SetLineWidth(2);
        }

        up->cd();
        gPad->SetLogy();
        Frame(x_lo, 0.3, x_hi, 2000, "", "d#sigma_{NN}/d#it{E}_{T} [pb/GeV]", false);
        band->Draw("3");
        h_epps->Draw("hist same ][");
        h_iso->Draw("hist same ][");
        h_pp->Draw("hist same ][");
        box->Draw("2");
        pts->Draw("P0");
        std::vector<std::string> lines = {kAuAu, std::string(labels[c]) + ", |#it{z}| < 10 cm"};
        if (c == 0) lines.insert(lines.begin(), kInternal);
        Lines(lines);
        if (c == 0) {
            TLegend *l = Legend(-16, 14 + 3 * kRow + 10, 300, 2);
            l->AddEntry(pts, "Data, stat.", "pe");
            l->AddEntry(box, "#it{R}_{bkg} syst. (prelim.)", "f");
            l->Draw();
        }
        if (c == 1) {
            TLegend *l = Legend(-16, 14 + 2 * kRow + 10, 300, 4);
            l->AddEntry((TObject *)nullptr, "JETPHOX NLO", "");
            l->AddEntry(h_pp, "#it{p}+#it{p} (CT18)", "l");
            l->AddEntry(h_iso, "Au+Au, isospin", "l");
            l->AddEntry(band, "Au+Au, + EPPS21", "lf");
            l->Draw();
        }
        gPad->RedrawAxis();

        down->cd();
        Frame(x_lo, 0, x_hi, 2, "#it{E}_{T}^{#gamma} [GeV]", "Data / theory");
        band_ratio->Draw("3");
        TLine *one = new TLine(x_lo, 1, x_hi, 1);
        one->SetLineStyle(7);
        one->Draw();
        rbox->Draw("2");
        rpts->Draw("P0");
        TGraphErrors *taa = new TGraphErrors(1);
        taa->SetPoint(0, 32.4, 1);
        taa->SetPointError(0, 0.3, taa_rel[c]);
        taa->SetFillColor(kGray + 3);
        taa->SetLineWidth(0);
        taa->Draw("2");
        if (c == 0) {
            TLegend *l = Legend(16, 10, 300, 1, true);
            l->AddEntry(taa, "#LT#it{T}_{AA}#GT norm.", "f");
            l->Draw();
        }
        gPad->RedrawAxis();
        pts_style = pts;
        box_style = box;
        taa_style = taa;
    }
    gSystem->mkdir(out_dir, true);
    panel[0]->GetCanvas()->SaveAs(Form("%s/theory_xsec.pdf", out_dir));
    panel[0]->GetCanvas()->SaveAs(Form("%s/theory_xsec.png", out_dir));
}
