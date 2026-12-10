// Au+Au R_AA at |z| < 10 cm (preselection, tower mask, PPG12's purity fit bounded inside [0, 1] in Au+Au and the p+p
// reference's fit, 0.49-0.96) against the JETPHOX NLO cold-nuclear expectation of isolated prompt photons (direct +
// fragmentation, |y| < 0.7, R = 0.3, E_iso < 4 GeV): isospin alone and isospin + EPPS21, the band the EPPS21 90 % CL
// (nuclear + baseline) of the LO calculation relative to its central value. Unfolded, statistical uncertainties, the
// preliminary R_bkg boxes of the _pfit_rbkg twin, <T_AA> boxes at unity. Four long panels: one per class and 0-80 %
// (all photons over the summed N_evt <T_AA>, = sigma_AA / (A^2 sigma_pp) to 0.6 %, so it has no <T_AA> box: its
// normalization is the Au+Au luminosity (sigma_MB), whose uncertainty is not evaluated yet).
//
// From efficiencytool/photonjet, after PhotonXsec.C on the _pfit config and its _pfit_rbkg twin, with the theory rows of
// NLO/auau/theory_table.txt (NLO/auau/README.md):
//   root -l -b -q plotting/plot_raa_cnm_nlo.C
// The boxes come from xsec_<var_type><varied_suffix>.root, the R_bkg variation (_rbkg constants, _rbkgbin bin by bin).
// classes, taa_uncertainty and vertex_cut name the centrality classes of the xsec file, their <T_AA> uncertainties and the
// |z| window of the labels, e.g. "0-10,10-20,20-40,40-80", "0.100,0.098,0.099,0.141", "30" for the four-class result at 30 cm.
// box_label names the boxes in the legend, for a varied file that holds the nominal plus a combined uncertainty.
#include <TCanvas.h>
#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TStyle.h>
#include <TSystem.h>
#include <fstream>
#include <map>
#include <sstream>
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
        Margins(125, 30, 100, 30);
        panels.push_back(p);
    }
    return panels;
}
TH1F *Frame(double x1, double y1, double x2, double y2, const std::string &x_title, const std::string &y_title)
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
    const double x1 = gPad->GetLeftMargin() + x_px / w;
    const double y1 = bottom ? gPad->GetBottomMargin() + y_px / h : FrameY(y_px + rows * kRow);
    TLegend *l = new TLegend(x1, y1, x1 + width_px / w, y1 + rows * kRow / h);
    legStyle(l, 40. / width_px, Size(kText));
    return l;
}
}   // namespace

void plot_raa_cnm_nlo(const char *xsec = "/sphenix/user/shuhangli/ppg12/efficiencytool/results/photonjet/xsec_pj_auau_xsec_z10_presel_mask_pfit",
                      const char *out_dir = "figures/auau_raa_pj_auau_xsec_z10_presel_mask_pfit", const char *table = "../../NLO/auau/theory_table.txt",
                      const char *varied_suffix = "_rbkg", const char *classes = "0-20,20-50,50-80",
                      const char *taa_uncertainty = "0.099,0.103,0.166", const char *vertex_cut = "10",
                      const char *box_label = "#it{R}_{bkg} syst. (prelim.)")
{
    SetsPhenixStyle();
    const std::string R = xsec;
    const double x_lo = 15, x_hi = 33;
    // The centrality classes of the xsec file ("0-20,20-50,50-80") and their <T_AA> uncertainties (PHENIX Run 7 classes)
    auto split = [](const std::string &list) {
        std::vector<std::string> out;
        std::stringstream ss(list);
        for (std::string item; std::getline(ss, item, ',');) out.push_back(item);
        return out;
    };
    std::vector<std::string> labels = split(classes);
    std::vector<double> taa_rel;
    for (const std::string &u : split(taa_uncertainty)) taa_rel.push_back(std::stod(u));
    const int n_class = labels.size();
    if ((int)taa_rel.size() != n_class) throw std::runtime_error("one <T_AA> uncertainty per class");
    labels.push_back(labels.front().substr(0, labels.front().find('-')) + labels.back().substr(labels.back().find('-')));   // all classes
    for (std::string &l : labels) l += "%";

    std::map<std::string, std::vector<double>> th;
    {
        std::ifstream in(table);
        if (!in) throw std::runtime_error(std::string("cannot read ") + table);
        std::string line, key;
        while (std::getline(in, line)) {
            std::stringstream ss(line);
            ss >> key;
            for (double v; ss >> v;) th[key].push_back(v);
        }
    }
    const std::vector<double> edges = th.at("edges");
    const int nb = edges.size() - 1;

    // JETPHOX NLO, isolated direct + fragmentation: isospin, and isospin + EPPS21 with the EPPS21 90 % CL of the LO
    // calculation relative to its central value
    auto steps = [&](const std::string &key, int color, int style) {
        TH1D *h = new TH1D(("h_" + key).c_str(), "", nb, edges.data());
        for (int i = 0; i < nb; ++i) h->SetBinContent(i + 1, th.at(key)[i]);
        h->SetLineColor(color);
        h->SetLineStyle(style);
        h->SetLineWidth(3);
        return h;
    };
    TH1D *iso = steps("nlo_iso", kAzure + 2, 7), *epps = steps("nlo_epps", kRed + 1, 1);
    TGraphAsymmErrors *band = new TGraphAsymmErrors();
    for (int i = 0; i < nb; ++i)
        for (double x : {edges[i], edges[i + 1]}) {
            const int n = band->GetN();
            const double c = th.at("nlo_epps")[i], lo = th.at("epps_lo")[i];
            band->SetPoint(n, x, c);
            band->SetPointError(n, 0, 0, c * (lo - th.at("epps_band_lo")[i]) / lo, c * (th.at("epps_band_hi")[i] - lo) / lo);
        }
    band->SetFillColorAlpha(kRed - 9, 0.45);
    band->SetLineColor(kRed + 1);
    band->SetLineWidth(3);

    std::vector<TPad *> panel = Figure("raa_cnm_nlo", n_class + 1);
    TFile nominal((R + ".root").c_str()), varied((R + varied_suffix + ".root").c_str());   // the R_bkg variation, or nominal + total
    TGraphErrors *pts_style = nullptr, *box_style = nullptr, *taa_style = nullptr;
    for (int c = 0; c <= n_class; ++c) {
        panel[c]->cd();
        Frame(x_lo, 0, x_hi, 2, "#it{E}_{T}^{#gamma} [GeV]", "#it{R}_{AA}");
        TLine *one = new TLine(x_lo, 1, x_hi, 1);
        one->SetLineStyle(7);
        one->Draw();
        band->Draw("3");
        epps->Draw("hist same ][");
        iso->Draw("hist same ][");

        const std::string name = c < n_class ? Form("h_raa_unfolded_%d", c) : "h_raa_all_unfolded";
        TH1 *h = (TH1 *)nominal.Get(name.c_str()), *v = (TH1 *)varied.Get(name.c_str());
        if (!h || !v) throw std::runtime_error("missing " + name);
        TGraphErrors *pts = new TGraphErrors(), *box = new TGraphErrors();
        std::vector<double> ratio, corrected;   // data / (isospin + EPPS21), and R_AA of the varied file
        for (int i = 0; i < nb; ++i) {
            const int bin = h->FindFixBin(0.5 * (edges[i] + edges[i + 1]));
            if (std::fabs(h->GetBinLowEdge(bin) - edges[i]) > 1e-6 || std::fabs(v->GetBinLowEdge(bin) - edges[i]) > 1e-6)
                throw std::runtime_error("bin edges differ from the theory table");
            const double x = 0.5 * (edges[i] + edges[i + 1]), y = h->GetBinContent(bin);
            pts->SetPoint(i, x, y);
            pts->SetPointError(i, 0, h->GetBinError(bin));
            box->SetPoint(i, x, y);
            box->SetPointError(i, 0.4, std::fabs(v->GetBinContent(bin) - y));
            ratio.push_back(y / th.at("nlo_epps")[i]);
            corrected.push_back(v->GetBinContent(bin));
        }
        std::printf("%-7s R_AA %.2f -> %.2f (fall %.2f), varied %.2f -> %.2f (fall %.2f), data / (iso + EPPS21) %.2f -> %.2f\n", labels[c].c_str(),
                    pts->GetY()[0], pts->GetY()[nb - 1], pts->GetY()[nb - 1] / pts->GetY()[0], corrected[0], corrected[nb - 1],
                    corrected[nb - 1] / corrected[0], ratio[0], ratio[nb - 1]);
        box->SetFillColorAlpha(kGray + 1, 0.6);
        box->SetLineWidth(0);
        box->Draw("2");
        pts->SetMarkerStyle(20);
        pts->SetMarkerSize(1.4);
        pts->SetMarkerColor(kBlack);
        pts->SetLineColor(kBlack);
        pts->SetLineWidth(2);
        pts->Draw("P0");
        pts_style = pts;
        box_style = box;
        if (c < n_class) {
            TGraphErrors *taa = new TGraphErrors(1);
            taa->SetPoint(0, 32.4, 1);
            taa->SetPointError(0, 0.3, taa_rel[c]);
            taa->SetFillColor(kGray + 3);
            taa->SetLineWidth(0);
            taa->Draw("2");
            taa_style = taa;
        }

        std::vector<std::string> lines = {kAuAu, labels[c] + ", |#it{z}| < " + vertex_cut + " cm"};
        if (c == 0) lines.insert(lines.begin(), kInternal);
        Lines(lines);
        if (c == 0) {
            TLegend *l = Legend(16, 10, 400, 3, true);
            l->AddEntry(pts_style, "Data, stat.", "pe");
            l->AddEntry(box_style, box_label, "f");
            l->AddEntry(taa_style, "#LT#it{T}_{AA}#GT norm.", "f");
            l->Draw();
        }
        if (c == 1) {
            TLegend *l = Legend(16, 10, 420, 3, true);
            l->AddEntry((TObject *)nullptr, "JETPHOX NLO, isolated photons", "");
            l->AddEntry(iso, "Isospin", "l");
            l->AddEntry(band, "Isospin + EPPS21 (90% CL)", "lf");
            l->Draw();
        }
        if (c == 2) Lines({"Energy-scale and other", "systematics not shown"}, 24, 14, true);
        if (c == n_class) Lines({"#sigma_{AA}/(#it{A}^{2}#sigma_{#it{pp}}), no", "#LT#it{T}_{AA}#GT uncertainty"}, 24, 14, true);
        gPad->RedrawAxis();
    }
    gSystem->mkdir(out_dir, true);
    panel[0]->GetCanvas()->SaveAs(Form("%s/raa_cnm_nlo.pdf", out_dir));
    panel[0]->GetCanvas()->SaveAs(Form("%s/raa_cnm_nlo.png", out_dir));
}
