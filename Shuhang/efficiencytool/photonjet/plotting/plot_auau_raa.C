// Au+Au photon R_AA and R_CP, step by step: the normalization, the raw ABCD counts and the prompt yield, purity and
// signal leakage, the efficiencies, the response and the unfolding (with its iteration dependence), the pp reference,
// the corrected spectra, R_AA, R_CP and, when PhotonClosure.C has run, the closure in the inclusive simulation, the
// underlying event around tight clusters in data and simulation (isolation energy below its peak), the size of the
// unfolding correction per system with the factor it brings into R_CP, the background correlation R_bkg per ET bin
// with its constant fit, and the isolation energy of signal and background in the inclusive simulation.
// One PDF per figure in the sPHENIX style of the PPG12 paper figures (the shared plotting/sPhenixStyle.C, the paper's
// colors and markers) with two panel shapes: long panels of 600 x 800 px, one per system side by side (p+p, then the
// Au+Au classes from central to peripheral), and wide panels of 800 x 600 px, in pairs or in a 2 x 2 grid. values.txt
// lists R_AA and R_CP. Reads the merged spectrum files and the PhotonXsec.C output of the Au+Au config and of its pp
// reference config, so run PhotonXsec.C on both first:
//   root -l -b -q 'plotting/plot_auau_raa.C("configs/auau/config_pj_auau_xsec.yaml", "configs/pp/config_pj_pp_ppg12.yaml")'
// (a fourth argument names the output directory, default figures/auau_raa_<Au+Au var_type>)
// The corrected results are the unfolded ones; 12_raa_unfolded_vs_bbb compares them once with the bin-by-bin ones.
// Uncertainties are statistical, except for the preliminary R_bkg systematic when the fifth argument names the R_bkg
// variation (configs/auau/config_pj_auau_xsec_rbkg.yaml, whose p+p reference is the p+p variation
// configs/pp/config_pj_pp_ppg12_rbkg.yaml, the sixth argument, after PhotonXsec.C on both): the inclusive simulation's
// background correlation in place of R = 1 in the ABCD relation of both systems. The systematic is the change of R_AA
// (or R_CP) with the R correction against without it, symmetrized to +-.
#include <RooUnfoldResponse.h>
#include <RooUnfoldBayes.h>
#include "../histmakers/PhotonJetIO.h"
#include <TBox.h>
#include <TCanvas.h>
#include <TEfficiency.h>
#include <TFitResult.h>
#include <TGraphAsymmErrors.h>
#include <TGraphErrors.h>
#include <TH2.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMarker.h>
#include <TPaletteAxis.h>
#include <TRandom3.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>
#include <fstream>
#include "../../../plotting/sPhenixStyle.C"
#include "../../../plotting/BlairUtils.C"

namespace {
// Panel shapes in px. Text sizes are in units of the 600 px panel side (sPHENIX style: 0.05 for the axes); kRow is the
// line spacing of label blocks and legends in px.
constexpr int kLongW = 600, kLongH = 800, kWideW = 800, kWideH = 600;
constexpr double kAxis = 0.05, kText = 0.045, kRow = 36;
const std::string kInternal = "#bf{#it{sPHENIX}} Internal", kSimInternal = "#bf{#it{sPHENIX}} Simulation Internal";
const std::string kPP = "#it{p}+#it{p} #kern[-0.1]{#sqrt{#it{s}} = 200 GeV}", kAuAu = "Au+Au #kern[-0.05]{#sqrt{#it{s}_{NN}} = 200 GeV}";
// The PPG12 paper's colors (plotting/paper/plot_paper_*.C), in order of use within a panel.
const int kColor[6] = {kBlack, kPink + 5, kAzure + 2, kGreen - 2, kOrange + 7, kViolet + 1};

template <class T> T *Get(TFile &file, const std::string &name)
{
    T *object = dynamic_cast<T *>(file.Get(name.c_str()));
    if (!object) throw std::runtime_error("missing " + name + " in " + file.GetName());
    return object;
}

// Geometry of the current pad in px. ROOT text sizes are fractions of the smaller side of the pad, so Size() turns a
// size in units of the 600 px panel side into the size for the current pad.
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

// A canvas of columns x rows panels of one shape; the panels row by row.
std::vector<TPad *> Figure(const std::string &name, int columns, int rows, bool long_panels)
{
    const int w = long_panels ? kLongW : kWideW, h = long_panels ? kLongH : kWideH;
    TCanvas *c = new TCanvas(name.c_str(), "", columns * w, rows * h);
    c->SetCanvasSize(columns * w, rows * h);
    std::vector<TPad *> panels;
    for (int j = 0; j < rows; ++j)
        for (int i = 0; i < columns; ++i) {
            c->cd();
            TPad *p = new TPad(Form("%s_%d", name.c_str(), j * columns + i), "", double(i) / columns, 1. - double(j + 1) / rows,
                               double(i + 1) / columns, 1. - double(j) / rows);
            p->Draw();
            p->cd();
            Margins(125, 30, 100, 30);
            panels.push_back(p);
        }
    return panels;
}
// Splits a panel into an upper and a lower pad sharing the x axis; the lower pad takes the fraction `lower` of it.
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
void Save(const std::string &dir, const std::string &name)
{
    gPad->GetCanvas()->SaveAs((dir + "/" + name + ".pdf").c_str());
}

// An empty frame with the sPHENIX axis sizes in px; x_axis = false leaves the x labels and title to the pad below.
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
    // ROOT puts the x title 1.6 x offset x title size x pad height below the axis and the y title the same with the pad
    // width left of it: 75 and 85 px.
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
// NDC of a point x_px, y_px from the frame's top-left corner; x_px < 0 measures from its right edge.
double FrameX(double x_px) { return x_px >= 0 ? gPad->GetLeftMargin() + x_px / PadW() : 1 - gPad->GetRightMargin() + x_px / PadW(); }
double FrameY(double y_px) { return 1 - gPad->GetTopMargin() - y_px / PadH(); }
// Lines of text whose first baseline sits y_px + 27 px below the frame's top, left-aligned at x_px from its left edge,
// or right-aligned at -x_px from its right edge when x_px < 0. bottom = true counts y_px up from the frame's bottom to
// the baseline of the last line.
void Lines(const std::vector<std::string> &lines, double x_px = 24, double y_px = 14, bool bottom = false)
{
    for (size_t i = 0; i < lines.size(); ++i) {
        const double y = bottom ? gPad->GetBottomMargin() + (y_px + kRow * (lines.size() - 1 - i)) / PadH() : FrameY(y_px + 27 + kRow * i);
        if (!lines[i].empty()) myText(FrameX(x_px), y, 1, lines[i].c_str(), Size(kText), x_px < 0);
    }
}
// A legend of `rows` rows whose top-left corner sits x_px, y_px from the frame's top-left corner (x_px < 0: its right
// edge -x_px from the frame's right edge; bottom = true: its bottom y_px above the frame's bottom).
TLegend *Legend(double x_px, double y_px, double width_px, int rows, int columns = 1, bool bottom = false)
{
    const double w = PadW(), h = PadH();
    const double x1 = x_px >= 0 ? gPad->GetLeftMargin() + x_px / w : 1 - gPad->GetRightMargin() + (x_px - width_px) / w;
    const double y1 = bottom ? gPad->GetBottomMargin() + y_px / h : FrameY(y_px + rows * kRow);
    TLegend *l = new TLegend(x1, y1, x1 + width_px / w, y1 + rows * kRow / h);
    legStyle(l, 40. * columns / width_px, Size(kText));
    l->SetNColumns(columns);
    return l;
}

double MarkerSize(int marker)
{
    switch (marker) {
    case 33: case 27: return 1.9;
    case 34: case 28: return 1.7;
    case 29: case 30: return 2.1;
    case 21: case 25: return 1.25;
    default: return 1.4;
    }
}
template <class T> T *Style(T *o, int color, int marker)
{
    o->SetLineColor(color);
    o->SetMarkerColor(color);
    o->SetMarkerStyle(marker);
    o->SetMarkerSize(MarkerSize(marker));
    o->SetLineWidth(2);
    return o;
}
// The bins with content inside [lo, hi] as points with vertical statistical error bars, shifted by dx so that series
// side by side stay readable.
TGraphErrors *Points(const TH1 *h, int color, int marker, double dx = 0, double lo = -1e9, double hi = 1e9)
{
    TGraphErrors *g = new TGraphErrors();
    for (int i = 1; i <= h->GetNbinsX(); ++i) {
        const double x1 = h->GetXaxis()->GetBinLowEdge(i), x2 = h->GetXaxis()->GetBinUpEdge(i);
        if (h->GetBinContent(i) == 0 || x1 < lo - 1e-6 || x2 > hi + 1e-6) continue;
        const int n = g->GetN();
        g->SetPoint(n, 0.5 * (x1 + x2) + dx, h->GetBinContent(i));
        g->SetPointError(n, 0, h->GetBinError(i));
    }
    return Style(g, color, marker);
}
TGraphErrors *Points(const std::vector<double> &edges, const std::vector<double> &y, int color, int marker, double dx = 0)
{
    TGraphErrors *g = new TGraphErrors();
    for (size_t i = 0; i < y.size(); ++i) g->SetPoint(i, 0.5 * (edges[i] + edges[i + 1]) + dx, y[i]);
    return Style(g, color, marker);
}
TGraphAsymmErrors *EffPoints(TFile &file, const std::string &name, int color, int marker, double dx = 0)
{
    TGraphAsymmErrors *g = Get<TEfficiency>(file, name)->CreateGraph();
    for (int i = 0; i < g->GetN(); ++i) {
        g->SetPointX(i, g->GetPointX(i) + dx);
        g->SetPointEXlow(i, 0);
        g->SetPointEXhigh(i, 0);
    }
    return Style(g, color, marker);
}
// num / den in the bins of num whose edges den also has.
TH1 *Divide(const TH1 *num, const TH1 *den, const std::string &name)
{
    TH1 *r = (TH1 *)num->Clone(name.c_str());
    r->Reset();
    for (int i = 1; i <= num->GetNbinsX(); ++i) {
        const int b = den->GetXaxis()->FindFixBin(num->GetBinCenter(i));
        const double n = num->GetBinContent(i), d = den->GetBinContent(b);
        if (std::fabs(den->GetXaxis()->GetBinLowEdge(b) - num->GetXaxis()->GetBinLowEdge(i)) > 1e-6 || n <= 0 || d <= 0) continue;
        r->SetBinContent(i, n / d);
        r->SetBinError(i, n / d * std::hypot(num->GetBinError(i) / n, den->GetBinError(b) / d));
    }
    return r;
}
// The value of `nominal` in the bin of `h` with the same edges, 0 if `h` has no such bin.
double SameBin(const TH1 *h, const TH1 *nominal, int i)
{
    const int b = h->GetXaxis()->FindFixBin(nominal->GetBinCenter(i));
    if (std::fabs(h->GetXaxis()->GetBinLowEdge(b) - nominal->GetXaxis()->GetBinLowEdge(i)) > 1e-6 ||
        std::fabs(h->GetXaxis()->GetBinUpEdge(b) - nominal->GetXaxis()->GetBinUpEdge(i)) > 1e-6)
        return 0;
    return h->GetBinContent(b);
}
// The preliminary R_bkg systematic of a ratio (R_AA or R_CP): the nominal values with the shift under the R_bkg
// variation (`varied`, same quantity) as the bin errors.
TH1 *RbkgSyst(const TH1 *nominal, const TH1 *varied, const std::string &name)
{
    TH1 *s = (TH1 *)nominal->Clone(name.c_str());
    s->Reset();
    for (int i = 1; i <= nominal->GetNbinsX(); ++i) {
        const double n = nominal->GetBinContent(i), v = SameBin(varied, nominal, i);
        if (n <= 0) continue;
        s->SetBinContent(i, n);
        s->SetBinError(i, v > 0 ? std::fabs(v - n) : 0);
    }
    return s;
}
// Systematic boxes of `syst` (values and their errors) in [lo, hi]: translucent boxes of half width `half` [GeV] at the
// bin centre shifted by dx, as the PPG12 paper draws its systematic uncertainties.
TGraphErrors *Boxes(const TH1 *syst, int color, double dx, double half, double lo, double hi)
{
    TGraphErrors *g = new TGraphErrors();
    for (int i = 1; i <= syst->GetNbinsX(); ++i) {
        const double x1 = syst->GetXaxis()->GetBinLowEdge(i), x2 = syst->GetXaxis()->GetBinUpEdge(i);
        if (syst->GetBinContent(i) <= 0 || x1 < lo - 1e-6 || x2 > hi + 1e-6) continue;
        const int n = g->GetN();
        g->SetPoint(n, 0.5 * (x1 + x2) + dx, syst->GetBinContent(i));
        g->SetPointError(n, half > 0 ? half : 0.5 * (x2 - x1), syst->GetBinError(i));
    }
    g->SetLineColor(color);
    g->SetLineWidth(0);
    g->SetFillColorAlpha(color, 0.35);
    return g;
}
void Unity(double x1, double x2)
{
    TLine *l = new TLine(x1, 1, x2, 1);
    l->SetLineStyle(7);
    l->SetLineColor(kBlack);
    l->Draw();
}
// The value of each cell in the middle of it, white on the dark half of the palette and black on the light half, when
// the cells leave room for 13 px text.
void CellText(const TH2 *h, double x1, double x2, double y1, double y2)
{
    double cell = 1e9;
    for (int i = 1; i <= h->GetNbinsX(); ++i)
        for (int j = 1; j <= h->GetNbinsY(); ++j) {
            if (h->GetXaxis()->GetBinLowEdge(i) < x1 - 1e-6 || h->GetXaxis()->GetBinUpEdge(i) > x2 + 1e-6) continue;
            if (h->GetYaxis()->GetBinLowEdge(j) < y1 - 1e-6 || h->GetYaxis()->GetBinUpEdge(j) > y2 + 1e-6) continue;
            const double w = h->GetXaxis()->GetBinWidth(i) / (x2 - x1) * PadW() * (1 - gPad->GetLeftMargin() - gPad->GetRightMargin());
            const double t = h->GetYaxis()->GetBinWidth(j) / (y2 - y1) * PadH() * (1 - gPad->GetTopMargin() - gPad->GetBottomMargin());
            cell = std::min({cell, 0.3 * w, 0.7 * t});
        }
    if (cell < 13) return;   // too small to read
    TLatex text;
    text.SetTextAlign(22);
    text.SetTextSize(std::min(cell, 20.) / std::min(PadW(), PadH()));
    for (int i = 1; i <= h->GetNbinsX(); ++i)
        for (int j = 1; j <= h->GetNbinsY(); ++j) {
            const double v = h->GetBinContent(i, j);
            if (v <= 0 || h->GetXaxis()->GetBinLowEdge(i) < x1 - 1e-6 || h->GetXaxis()->GetBinUpEdge(i) > x2 + 1e-6 ||
                h->GetYaxis()->GetBinUpEdge(j) > y2 + 1e-6)
                continue;
            text.SetTextColor(v < 0.5 ? kWhite : kBlack);
            text.DrawLatex(h->GetXaxis()->GetBinCenter(i), h->GetYaxis()->GetBinCenter(j), Form("%.2f", v));
        }
}
} // namespace

void plot_auau_raa(const std::string &auau_config = "configs/auau/config_pj_auau_xsec.yaml",
                   const std::string &pp_config = "configs/pp/config_pj_pp_ppg12.yaml",
                   const std::string &ppg12_final = "/sphenix/user/shuhangli/ppg12/efficiencytool/results/Photon_final_bdt_nom.root",
                   std::string outdir = "", const std::string &auau_rbkg_config = "", const std::string &pp_rbkg_config = "")
{
    try {
        TH1::AddDirectory(false);
        SetsPhenixStyle();
        const PJ::ConfigFile aa_file = PJ::ReadConfigFile(auau_config), pp_file = PJ::ReadConfigFile(pp_config);
        const PJ::Config aa = PJ::LoadConfig(aa_file.yaml);
        const std::string var_type = PJ::RequiredString(aa_file.yaml["output"], "var_type");
        if (outdir.empty()) outdir = "figures/auau_raa_" + var_type;
        gSystem->mkdir(outdir.c_str(), true);
        // The spectra (and the closure built from them) of xsec.spectra_var_type when the config names one, as PhotonXsec.C
        // reads them, the xsec file of the config's own var_type.
        auto spectra_type = [](const PJ::ConfigFile &f) {
            const YAML::Node x = f.yaml["xsec"];
            return x && x["spectra_var_type"] ? x["spectra_var_type"].as<std::string>() : PJ::RequiredString(f.yaml["output"], "var_type");
        };
        auto path = [&](const PJ::ConfigFile &f, const std::string &stem) {
            const std::string type = stem == "xsec" ? PJ::RequiredString(f.yaml["output"], "var_type") : spectra_type(f);
            return PJ::RequiredString(f.yaml["output"], "directory") + "/" + stem + "_" + type + ".root";
        };
        auto open = [&](const PJ::ConfigFile &f, const std::string &stem) { return PJ::OpenRoot(path(f, stem)); };
        std::unique_ptr<TFile> aa_data = open(aa_file, "spectrum_data"), aa_sim = open(aa_file, "spectrum_sim_signal"), aa_x = open(aa_file, "xsec");
        std::unique_ptr<TFile> pp_data = open(pp_file, "spectrum_data"), pp_sim = open(pp_file, "spectrum_sim_signal"), pp_x = open(pp_file, "xsec");
        std::unique_ptr<TFile> ppg12 = PJ::OpenRoot(ppg12_final);
        // The R_bkg variation, when given: its PhotonXsec.C output, whose R_AA must take the p+p variation as reference.
        std::unique_ptr<TFile> aa_rbkg = auau_rbkg_config.empty() ? nullptr : open(PJ::ReadConfigFile(auau_rbkg_config), "xsec");
        if (aa_rbkg) {
            const std::string reference = PJ::RequiredString(PJ::ReadConfigFile(auau_rbkg_config).yaml["xsec"], "pp_reference");
            // A reference re-integrated into other bins by histmakers/RebinReference.C names its source, which must be that output.
            std::string source = reference;
            if (std::unique_ptr<TFile> r = PJ::OpenRoot(reference); const TNamed *n = dynamic_cast<const TNamed *>(r->Get("rebin_reference_source")))
                source = n->GetTitle();
            auto same = [](const std::string &a, const std::string &b) { return std::filesystem::weakly_canonical(a) == std::filesystem::weakly_canonical(b); };
            if (pp_rbkg_config.empty() || !same(source, path(PJ::ReadConfigFile(pp_rbkg_config), "xsec")))
                throw std::runtime_error(auau_rbkg_config + ": xsec.pp_reference " + reference + " is not the output of the p+p variation (sixth argument)");
        }
        const bool syst = aa_rbkg != nullptr;
        // The unfolded R_AA of a class (or all classes, "all") and R_CP with the R_bkg systematic as the bin errors.
        auto raa_syst = [&](const std::string &c) {
            const std::string name = c == "all" ? "h_raa_all_unfolded" : "h_raa_unfolded_" + c;
            return RbkgSyst(Get<TH1>(*aa_x, name), Get<TH1>(*aa_rbkg, name), "syst_" + name);
        };
        auto rcp_syst = [&](const std::string &c) {
            const std::string name = "h_rcp_unfolded_" + c;
            return RbkgSyst(Get<TH1>(*aa_x, name), Get<TH1>(*aa_rbkg, name), "syst_" + name);
        };
        const std::string syst_label = "Boxes:#kern[0.35]{#it{R}_{bkg}} non-closure (preliminary)";
        const YAML::Node xsec = aa_file.yaml["xsec"];
        const std::vector<double> &cent = aa.centrality_bins, &pt = aa.pT_bins;
        // xsec.report_range: the reported bins, without the unfolding's under- and overflow bins (PhotonXsec.C)
        const std::vector<double> report = xsec["report_range"] ? xsec["report_range"].as<std::vector<double>>() : std::vector<double>{pt.front(), pt.back()};
        const double et_lo = report.front(), et_hi = report.back();
        const int n_class = cent.size() - 1, peripheral = n_class - 1;
        const double pp_lumi = pp_file.yaml["analysis"]["lumi"].as<double>();

        // One panel per system and class: pp first, then the Au+Au classes from central to peripheral. Classes keep
        // their color and marker (filled: unfolded, open: bin-by-bin) in every figure.
        struct System {
            std::string key, name;
            std::vector<std::string> label;
            TFile *data, *sim, *x;
            std::string c;
            int color, marker, open;
            double lo, hi;
        };
        const int class_color[3] = {kPink + 5, kGreen - 2, kAzure + 2}, class_marker[3] = {20, 21, 33}, class_open[3] = {24, 25, 27};
        std::vector<System> systems = {{"pp", "#it{p}+#it{p}", {kPP}, pp_data.get(), pp_sim.get(), pp_x.get(), "0", kBlack, 20, 24, 10, 36}};
        for (int ic = 0; ic < n_class; ++ic) {
            const std::string key = Form("%g-%g", cent[ic], cent[ic + 1]);
            systems.push_back({key, "Au+Au " + key + "%", {kAuAu, key + "%"}, aa_data.get(), aa_sim.get(), aa_x.get(), std::to_string(ic),
                               class_color[ic % 3], class_marker[ic % 3], class_open[ic % 3], et_lo, et_hi});
        }
        const int all_color = kViolet + 1, all_marker = 34, all_open = 28;
        const std::string all_key = Form("%g-%g%%", cent.front(), cent.back());
        // The label block of a panel: the status line in the first panel only.
        auto label = [&](size_t k, const std::string &status) {
            std::vector<std::string> lines = systems[k].label;
            if (k == 0) lines.insert(lines.begin(), status);
            return lines;
        };

        /////////////////////////////////////
        // Normalization summary (stdout)
        /////////////////////////////////////
        TH1 *exposure = Get<TH1>(*aa_data, "h_exposure_run");
        int runs = 0;
        for (int i = 1; i <= exposure->GetNbinsX(); ++i) runs += exposure->GetBinContent(i) > 0;
        const double sigma_mb = xsec["sigma_mb_b"].as<double>(), sigma_inel = xsec["sigma_inel_b"].as<double>(), n_mb = exposure->Integral(0, -1);
        const double lumi_nb = n_mb / sigma_mb * 1e-9;
        printf("Au+Au %s: %d runs with the photon trigger, MB exposure %.4g, sigma_MB %.4g b -> L = %.3g nb^-1, sigma_inel %.4g b\n",
               var_type.c_str(), runs, n_mb, sigma_mb, lumi_nb, sigma_inel);
        const YAML::Node trigger = xsec["trigger_efficiency"];   // one value or one per class, as in PhotonXsec.C
        for (int ic = 0; ic < n_class; ++ic) {
            const double w = (cent[ic + 1] - cent[ic]) / 100., taa = xsec["taa_per_mb"][ic].as<double>();
            const double vertex = xsec["vertex_fraction"] ? xsec["vertex_fraction"][ic].as<double>() : 1.;   // as in PhotonXsec.C
            printf("  %g-%g%%: N_evt = %.3g (vertex fraction %.4f), <T_AA> = %.4g mb^-1, share of binary collisions = %.3f, trigger efficiency %.3f\n",
                   cent[ic], cent[ic + 1], n_mb / sigma_mb * sigma_inel * w * vertex, vertex, taa, sigma_inel * 1e3 * w * taa / (197. * 197.),
                   (trigger.IsSequence() ? trigger[ic] : trigger).as<double>());
        }
        printf("<T_AA>: %s; p+p: %s, L = %.4g pb^-1\n", xsec["taa_source"].as<std::string>("config").c_str(),
               PJ::RequiredString(pp_file.yaml["output"], "var_type").c_str(), pp_lumi);

        /////////////////////////////////////
        // Normalization: MB-equivalent exposure per run and the cumulative luminosity (two wide panels)
        /////////////////////////////////////
        {
            std::vector<TPad *> panel = Figure("exposure", 2, 1, false);
            int first = 1, last = exposure->GetNbinsX();
            while (first < last && exposure->GetBinContent(first) <= 0) ++first;
            while (last > first && exposure->GetBinContent(last) <= 0) --last;
            const double x1 = exposure->GetXaxis()->GetBinLowEdge(first), x2 = exposure->GetXaxis()->GetBinUpEdge(last);
            panel[0]->cd();
            TH1 *e = (TH1 *)exposure->Clone("exposure_runs");
            e->Scale(1e-6);
            Frame(x1, 0, x2, 1.5 * e->GetMaximum(), "Run", "MB-equivalent events [10^{6}]");
            e->SetLineColor(kAzure + 2);
            e->SetLineWidth(1);
            e->SetFillColor(kAzure + 2);
            e->Draw("hist same");
            Lines({kInternal, kAuAu});
            gPad->RedrawAxis();
            panel[1]->cd();
            TH1 *cumulative = exposure->GetCumulative();
            cumulative->Scale(1e-9 / sigma_mb);
            Frame(x1, 0, x2, 1.4 * lumi_nb, "Run", "Cumulative#kern[0.35]{#it{L}} [nb^{-1}]");
            cumulative->SetLineColor(kAzure + 2);
            cumulative->SetLineWidth(3);
            cumulative->Draw("hist same");
            Lines({Form("#it{L} = %.2f nb^{-1}", lumi_nb), Form("#sigma_{MB} = %.4g b, %d runs", sigma_mb, runs)});
            gPad->RedrawAxis();
            Save(outdir, "01_exposure");
        }

        /////////////////////////////////////
        // Raw data counts in A, B, C, D and the prompt yield S (long panels)
        /////////////////////////////////////
        {
            std::vector<TPad *> panel = Figure("abcd", systems.size(), 1, true);
            const char *regions[4] = {"h_tight_iso_cluster", "h_tight_noniso_cluster", "h_nontight_iso_cluster", "h_nontight_noniso_cluster"};
            const char *names[5] = {"A", "B", "C", "D", "#it{S}"};
            const int markers[5] = {20, 21, 33, 34, 29};
            for (size_t k = 0; k < systems.size(); ++k) {
                const System &p = systems[k];
                panel[k]->cd();
                gPad->SetLogy();
                double top = 0;
                for (const char *r : regions) top = std::max(top, Get<TH1>(*p.data, std::string(r) + "_" + p.c)->GetMaximum());
                Frame(p.lo, 0.5, p.hi, top * std::pow(top / 0.5, 0.55), "#it{E}_{T}^{#gamma} [GeV]", "Clusters per bin");
                std::vector<TGraphErrors *> g;
                for (int r = 0; r < 4; ++r) g.push_back(Points(Get<TH1>(*p.data, std::string(regions[r]) + "_" + p.c), kColor[r], markers[r], 0, p.lo, p.hi));
                g.push_back(Points(Get<TH1>(*p.x, "h_prompt_" + p.c), kColor[4], markers[4], 0, p.lo, p.hi));
                for (TGraphErrors *s : g) s->Draw("P");
                Lines(label(k, kInternal));
                if (k == 0) {
                    TLegend *l = Legend(-10, 14 + 2 * kRow + 10, 150, 5);
                    for (int r = 0; r < 5; ++r) l->AddEntry(g[r], names[r], "p");
                    l->Draw();
                }
                gPad->RedrawAxis();
            }
            Save(outdir, "02_abcd");
        }

        /////////////////////////////////////
        // Purity in the format of the PPG12 paper (plotting/paper/plot_paper_purity.C): PPG12's per-bin points (the
        // Gaussian cores of the toys) with and without the signal-leakage correction and, with xsec.purity_fit, the fit
        // and its 68 % band (long panels)
        /////////////////////////////////////
        {
            std::vector<TPad *> panel = Figure("purity", systems.size(), 1, true);
            for (size_t k = 0; k < systems.size(); ++k) {
                const System &p = systems[k];
                panel[k]->cd();
                Frame(p.lo, 0, p.hi, 1.5, "#it{E}_{T}^{#gamma} [GeV]", "Purity");
                TF1 *fit = dynamic_cast<TF1 *>(p.x->Get(("f_purity_fit_" + p.c).c_str()));
                TGraphErrors *band = dynamic_cast<TGraphErrors *>(p.x->Get(("g_purity_fit_band_" + p.c).c_str()));
                TGraphErrors *raw = Points(Get<TH1>(*p.x, "h_purity_toy_raw_" + p.c), kBlack, 24, 0, p.lo, p.hi);
                TGraphErrors *corr = Points(Get<TH1>(*p.x, "h_purity_toy_" + p.c), kAzure + 2, 20, 0, p.lo, p.hi);
                if (fit && band) {
                    band->SetFillColorAlpha(kAzure + 2, 0.2);
                    band->SetLineColor(kAzure + 2);
                    band->SetLineWidth(0);
                    band->Draw("3");
                    fit->SetLineColor(kAzure + 2);
                    fit->SetLineWidth(2);
                    fit->Draw("same");
                }
                Unity(p.lo, p.hi);
                for (TGraphErrors *g : {raw, corr}) g->Draw("P");
                // Au+Au: short lines below the points, clear of the 50-80 % errors that span the frame above 24 GeV
                if (k == 0) Lines(label(k, kInternal));
                else Lines({"Au+Au", "#sqrt{#it{s}_{NN}} = 200 GeV", p.label[1]}, 24, 14, true);
                if (k == 0) {
                    TLegend *l = Legend(16, 10, 430, fit ? 3 : 2, 1, true);
                    l->AddEntry(corr, "w/ signal leakage correction", "p");
                    l->AddEntry(raw, "w/o signal leakage correction", "p");
                    if (fit && band) l->AddEntry(band, "fit w/ 68% C.L.", "f");
                    l->Draw();
                }
                gPad->RedrawAxis();
            }
            Save(outdir, "03_purity");
        }

        /////////////////////////////////////
        // Signal leakage f_X = S_X / S_A from signal simulation (long panels)
        /////////////////////////////////////
        {
            std::vector<TPad *> panel = Figure("leakage", systems.size(), 1, true);
            for (size_t k = 0; k < systems.size(); ++k) {
                const System &p = systems[k];
                panel[k]->cd();
                Frame(p.lo, 0, p.hi, 0.75, "#it{E}_{T}^{#gamma} [GeV]", "Leakage#kern[0.35]{#it{f}_{X}}");
                TLegend *l = k == 0 ? Legend(16, 10 + 3 * kRow, 300, 1, 3) : nullptr;
                for (int r = 0; r < 3; ++r) {
                    TGraphErrors *g = Points(Get<TH1>(*p.x, std::string("h_leak_") + "BCD"[r] + "_" + p.c), kColor[r], 20, 0.15 * (r - 1), p.lo, p.hi);
                    g->Draw("P");
                    if (l) l->AddEntry(g, Form("#it{f}_{%c}", "BCD"[r]), "p");
                }
                if (l) l->Draw();
                Lines(label(k, kSimInternal));
                gPad->RedrawAxis();
            }
            Save(outdir, "03_leakage");
        }

        /////////////////////////////////////
        // Efficiencies in truth pT (long panels)
        /////////////////////////////////////
        {
            std::vector<TPad *> panel = Figure("efficiency", systems.size(), 1, true);
            const char *names[4] = {"eff_reco_cent", "eff_iso_cent", "eff_id_cent", "eff_all_cent"};
            const char *labels[4] = {"#varepsilon_{reco}", "#varepsilon_{iso}", "#varepsilon_{ID}", "#varepsilon_{all}"};
            const int colors[4] = {kBlack, kAzure + 2, kPink + 5, kGreen - 2}, markers[4] = {21, 33, 20, 34};
            for (size_t k = 0; k < systems.size(); ++k) {
                const System &p = systems[k];
                panel[k]->cd();
                const double lo = k == 0 ? 8 : 12, hi = k == 0 ? 40 : 35;
                Frame(lo, 0, hi, 1.55, "#it{p}_{T}^{#gamma, truth} [GeV]", "Efficiency");
                std::vector<TObject *> ours;
                for (int r = 0; r < 4; ++r) {
                    TGraphAsymmErrors *g = EffPoints(*p.sim, names[r] + p.c, colors[r], markers[r]);
                    g->Draw("P");
                    ours.push_back(g);
                }
                TGraphErrors *u = Points(Get<TH1>(*p.x, "h_eff_unfold_" + p.c), kOrange + 7, 29, -0.2);
                u->Draw("P");
                Lines(label(k, kSimInternal));
                if (k == 0) {
                    TLegend *l = Legend(16, 14 + 2 * kRow + 12, 420, 3, 2);
                    for (int r = 0; r < 4; ++r) l->AddEntry(ours[r], labels[r], "p");
                    l->AddEntry(u, "#varepsilon_{unfold}", "p");
                    l->Draw();
                }
                gPad->RedrawAxis();
            }
            Save(outdir, "04_efficiency");
        }

        /////////////////////////////////////
        // Response: P(reco ET | truth pT) of the matched tight isolated photons (2 x 2 wide panels)
        /////////////////////////////////////
        {
            std::vector<TPad *> panel = Figure("response", 2, 2, false);
            for (size_t k = 0; k < systems.size() && k < 4; ++k) {
                const System &p = systems[k];
                panel[k]->cd();
                Margins(125, 150, 100, 30);
                TH2 *r = (TH2 *)Get<TH2>(*p.sim, "h_response_full_" + p.c)->Clone(("response_" + p.key).c_str());
                for (int j = 0; j <= r->GetNbinsY() + 1; ++j) {
                    double sum = 0;
                    for (int i = 1; i <= r->GetNbinsX(); ++i) sum += r->GetBinContent(i, j);
                    for (int i = 0; i <= r->GetNbinsX() + 1; ++i) {
                        const double v = sum > 0 && i >= 1 && i <= r->GetNbinsX() ? r->GetBinContent(i, j) / sum : 0;
                        r->SetBinContent(i, j, v >= 0.005 ? v : 0);
                        r->SetBinError(i, j, 0);
                    }
                }
                const double y1 = r->GetYaxis()->GetXmin(), y2 = r->GetYaxis()->GetXmax();
                TH1F *f = Frame(p.lo, y1, p.hi, y2, "Reco#kern[0.35]{#it{E}_{T}^{#gamma}} [GeV]", "Truth#kern[0.35]{#it{p}_{T}^{#gamma}} [GeV]");
                f->GetYaxis()->SetNdivisions(505);
                r->SetMinimum(0);
                r->SetMaximum(1);
                r->GetZaxis()->SetTitle("Fraction of the truth bin");
                r->GetZaxis()->SetLabelSize(Size(kAxis));
                r->GetZaxis()->SetTitleSize(Size(kAxis));
                r->GetZaxis()->SetTitleOffset(1.3);
                r->Draw("COLZ SAME");
                gPad->Update();
                if (TPaletteAxis *palette = dynamic_cast<TPaletteAxis *>(r->GetListOfFunctions()->FindObject("palette"))) {
                    palette->SetX1NDC(1 - gPad->GetRightMargin() + 14. / PadW());
                    palette->SetX2NDC(1 - gPad->GetRightMargin() + 40. / PadW());
                    palette->SetY1NDC(gPad->GetBottomMargin());
                    palette->SetY2NDC(1 - gPad->GetTopMargin());
                }
                CellText(r, p.lo, p.hi, y1, y2);
                std::vector<std::string> lines = p.label;
                if (k == 0) lines.insert(lines.begin(), kSimInternal);
                Lines(lines, -18, 14, true);
                gPad->RedrawAxis();
            }
            Save(outdir, "05_response");
        }

        /////////////////////////////////////
        // Reco-range acceptance of the unfolding and the bin-by-bin correction (two wide panels)
        /////////////////////////////////////
        {
            std::vector<TPad *> panel = Figure("in_range", 2, 1, false);
            panel[0]->cd();
            Frame(8, 0, 40, 1.45, "#it{p}_{T}^{#gamma, truth} [GeV]", "In-range fraction");
            Unity(8, 40);
            TLegend *l = Legend(-16, 10, 420, 2, 2, true);
            for (size_t k = 0; k < systems.size(); ++k) {
                const System &p = systems[k];
                TH1 *f = Divide(Get<TH1>(*p.sim, "h_truth_pT_in_range_" + p.c), Get<TH1>(*p.sim, "h_truth_pT_identified_" + p.c), "in_range_" + p.key);
                TGraphErrors *g = Points(f, p.color, p.marker, 0.15 * k - 0.2);
                g->Draw("P");
                l->AddEntry(g, p.name.c_str(), "p");
            }
            l->Draw();
            Lines({kSimInternal, "Identified photons with smeared#kern[0.35]{#it{E}_{T}} in the reco range"});
            gPad->RedrawAxis();
            panel[1]->cd();
            Frame(10, 0, 36, 11, "#it{E}_{T}^{#gamma} [GeV]", "Bin-by-bin correction");
            TLegend *m = Legend(16, 14 + 2 * kRow + 10, 470, 2, 2);
            for (size_t k = 0; k < systems.size(); ++k) {
                TGraphErrors *g = Points(Get<TH1>(*systems[k].x, "h_correction_" + systems[k].c), systems[k].color, systems[k].marker, 0.15 * k - 0.2);
                g->Draw("P");
                m->AddEntry(g, systems[k].name.c_str(), "p");
            }
            m->Draw();
            Lines({kSimInternal, "Truth photons / tight isolated candidates"});
            gPad->RedrawAxis();
            Save(outdir, "06_in_range_correction");
        }

        /////////////////////////////////////
        // Unfolding: measured S and unfolded counts, and the dependence on the number of iterations (long panels)
        /////////////////////////////////////
        {
            std::vector<TPad *> panel = Figure("unfolding", systems.size(), 1, true);
            const int iterations[4] = {1, 3, 4, 6}, colors[4] = {kOrange + 7, kViolet + 1, kCyan + 3, kGray + 2}, markers[4] = {20, 21, 33, 34};
            for (size_t k = 0; k < systems.size(); ++k) {
                const System &p = systems[k];
                TH1 *measured = Get<TH1>(*p.x, "h_prompt_" + p.c), *unfolded = Get<TH1>(*p.x, "h_unfolded_" + p.c);
                auto [up, down] = Stack(panel[k], 0.4);
                up->cd();
                gPad->SetLogy();
                const double top = std::max(measured->GetMaximum(), unfolded->GetMaximum()), bottom = std::max(1., 0.3 * unfolded->GetMinimum(0));
                Frame(p.lo, bottom, p.hi, top * std::pow(top / bottom, 0.7), "", "Photons per bin", false);
                TGraphErrors *gm = Points(measured, kBlack, 24, -0.15, p.lo, p.hi), *gu = Points(unfolded, p.color, p.marker, 0.15, p.lo, p.hi);
                gm->Draw("P");
                gu->Draw("P");
                Lines(label(k, kInternal));
                TLegend *l = Legend(-10, 14 + 3 * kRow, 260, 2);
                l->AddEntry(gm, "measured#kern[0.35]{#it{S}}", "p");
                l->AddEntry(gu, "unfolded", "p");
                l->Draw();
                gPad->RedrawAxis();
                const int nominal = (k == 0 ? pp_file : aa_file).yaml["analysis"]["unfold"]["resultit"].as<int>();
                down->cd();
                Frame(p.lo, 0.75, p.hi, 1.3, "#it{E}_{T}^{#gamma} [GeV]", Form("#it{n} iterations / %d", nominal));
                Unity(p.lo, p.hi);
                TLegend *m = k == 0 ? Legend(10, 4, 440, 1, 4) : nullptr;
                RooUnfoldResponse *response = Get<RooUnfoldResponse>(*p.sim, "response_matrix_full_" + p.c);
                for (int it = 0; it < 4; ++it) {
                    RooUnfoldBayes bayes(response, measured, iterations[it]);
                    bayes.SetVerbose(0);
                    TH1 *ratio = Divide(bayes.Hunfold(), unfolded, Form("ratio_%s_%d", p.key.c_str(), iterations[it]));
                    for (int j = 1; j <= ratio->GetNbinsX(); ++j) ratio->SetBinError(j, 0);   // same data: fully correlated
                    TGraphErrors *g = Points(ratio, colors[it], markers[it], 0.1 * it - 0.15, p.lo, p.hi);
                    g->Draw("P");
                    if (m) m->AddEntry(g, Form(it == 0 ? "#it{n} = %d" : "%d", iterations[it]), "p");
                }
                if (m) m->Draw();
                gPad->RedrawAxis();
            }
            Save(outdir, "07_unfolding");
        }

        /////////////////////////////////////
        // pp reference against PPG12's nominal unfolded result (one long panel)
        /////////////////////////////////////
        {
            std::vector<TPad *> panel = Figure("pp_reference", 1, 1, true);
            auto [up, down] = Stack(panel[0], 0.35);
            TH1 *unf = Get<TH1>(*pp_x, "h_xsec_unfolded_0"), *ref = Get<TH1>(*ppg12, "h_unfold_sub_result");
            up->cd();
            gPad->SetLogy();
            Frame(10, 0.01, 36, 3e4, "", "d#sigma/d#it{E}_{T} [pb/GeV]", false);
            TGraphErrors *gr = Points(ref, kAzure + 2, 20, -0.15, 10, 36), *gu = Points(unf, kBlack, 21, 0.15, 10, 36);
            for (TGraphErrors *g : {gr, gu}) g->Draw("P");
            Lines({kInternal, Form("%s, %.4g pb^{-1}", kPP.c_str(), pp_lumi), "|#it{#eta}^{#gamma}| < 0.7"}, -16);
            TLegend *l = Legend(16, 10, 300, 2, 1, true);
            l->AddEntry(gr, "PPG12 nominal, unfolded", "p");
            l->AddEntry(gu, "this chain, unfolded", "p");
            l->Draw();
            gPad->RedrawAxis();
            down->cd();
            Frame(10, 0.9, 36, 1.1, "#it{E}_{T}^{#gamma} [GeV]", "Ratio to PPG12");
            Unity(10, 36);
            TH1 *ratio = Divide(unf, ref, "pp_unf_ratio");
            for (int j = 1; j <= ratio->GetNbinsX(); ++j) ratio->SetBinError(j, 0);   // same data: fully correlated
            // from 12 GeV: PPG12's unreported 10-12 GeV buffer bin divides by eps_all, we by the in-range efficiency
            Points(ratio, kBlack, 21, 0, 12, 36)->Draw("P");
            gPad->RedrawAxis();
            Save(outdir, "08_pp_reference");
        }

        /////////////////////////////////////
        // Corrected spectra (two wide panels)
        /////////////////////////////////////
        {
            std::vector<TPad *> panel = Figure("spectra", 2, 1, false);
            panel[0]->cd();
            gPad->SetLogy();
            Frame(et_lo, 2e-10, et_hi, 2e-5, "#it{E}_{T}^{#gamma} [GeV]", "(1/#it{N}_{evt}) d#it{N}/d#it{E}_{T} [GeV^{-1}]");
            TLegend *l = Legend(16, 10, 230, 3, 1, true);
            for (int ic = 0; ic < n_class; ++ic) {
                const System &p = systems[ic + 1];
                TGraphErrors *gu = Points(Get<TH1>(*aa_x, "h_yield_unfolded_" + p.c), p.color, p.marker, 0, et_lo, et_hi);
                gu->Draw("P");
                l->AddEntry(gu, p.name.c_str(), "p");
            }
            l->Draw();
            Lines({kInternal, kAuAu, "Unfolded"}, -16);
            gPad->RedrawAxis();
            panel[1]->cd();
            gPad->SetLogy();
            Frame(et_lo, 0.1, et_hi, 3e3, "#it{E}_{T}^{#gamma} [GeV]", "d#sigma/d#it{E}_{T} [pb/GeV]");
            TLegend *m = Legend(16, 10, 230, 5, 1, true);
            for (int ic = 0; ic < n_class; ++ic) {
                const System &p = systems[ic + 1];
                TGraphErrors *gu = Points(Get<TH1>(*aa_x, "h_yield_taa_unfolded_" + p.c), p.color, p.marker, -0.15 + 0.1 * ic, et_lo, et_hi);
                gu->Draw("P");
                m->AddEntry(gu, p.name.c_str(), "p");
            }
            TGraphErrors *gall = Points(Get<TH1>(*aa_x, "h_yield_taa_all_unfolded"), all_color, all_marker, 0.15, et_lo, et_hi);
            gall->Draw("P");
            m->AddEntry(gall, ("Au+Au " + all_key).c_str(), "p");
            TGraphErrors *gpp = Points(Get<TH1>(*pp_x, "h_xsec_unfolded_0"), kBlack, 20, 0, et_lo, et_hi);
            gpp->Draw("P");
            m->AddEntry(gpp, "#it{p}+#it{p}", "p");
            m->Draw();
            Lines({kInternal, "Au+Au: (1/#it{N}_{evt}#LT#it{T}_{AA}#GT) d#it{N}/d#it{E}_{T}", "Unfolded"}, -16);
            gPad->RedrawAxis();
            Save(outdir, "09_spectra");
        }

        /////////////////////////////////////
        // R_AA, unfolded: the classes together and all classes (two wide panels), with the R_bkg systematic when given
        /////////////////////////////////////
        {
            std::vector<TPad *> panel = Figure("raa", 2, 1, false);
            panel[0]->cd();
            Frame(et_lo, 0, et_hi, 2, "#it{E}_{T}^{#gamma} [GeV]", "#it{R}_{AA}");
            Unity(et_lo, et_hi);
            TLegend *l = Legend(16, 56, 300, (n_class + 1) / 2, 2, true);
            for (int ic = 0; ic < n_class; ++ic) {
                const System &p = systems[ic + 1];
                const double dx = 0.3 * (ic - 0.5 * (n_class - 1));
                if (syst) Boxes(raa_syst(p.c), p.color, dx, 0.14, et_lo, et_hi)->Draw("2");
                TGraphErrors *g = Points(Get<TH1>(*aa_x, "h_raa_unfolded_" + p.c), p.color, p.marker, dx);
                g->Draw("P0");
                l->AddEntry(g, (p.key + "%").c_str(), "p");
            }
            l->Draw();
            Lines({kInternal, kAuAu, "Unfolded"});
            Lines({syst ? syst_label : "Statistical uncertainties only"}, 24, 30, true);
            gPad->RedrawAxis();
            panel[1]->cd();
            Frame(et_lo, 0, et_hi, 2, "#it{E}_{T}^{#gamma} [GeV]", "#it{R}_{AA}");
            Unity(et_lo, et_hi);
            if (syst) Boxes(raa_syst("all"), all_color, 0, 0, et_lo, et_hi)->Draw("2");
            Points(Get<TH1>(*aa_x, "h_raa_all_unfolded"), all_color, all_marker)->Draw("P0");
            Lines({kAuAu, all_key + ": #sigma_{AA}/(#it{A}^{2}#sigma_{#it{pp}}), unfolded"});
            Lines({syst ? syst_label : "Statistical uncertainties only"}, 24, 30, true);
            gPad->RedrawAxis();
            Save(outdir, "10_raa");
        }

        /////////////////////////////////////
        // R_CP, unfolded (wide panels, one per class against the peripheral one), with the R_bkg systematic when given
        /////////////////////////////////////
        {
            std::vector<TPad *> panel = Figure("rcp", peripheral, 1, false);
            for (int ic = 0; ic < peripheral; ++ic) {
                const System &p = systems[ic + 1];
                panel[ic]->cd();
                Frame(et_lo, 0, et_hi, 2, "#it{E}_{T}^{#gamma} [GeV]", "#it{R}_{CP}");
                Unity(et_lo, et_hi);
                if (syst) Boxes(rcp_syst(p.c), p.color, 0, 0, et_lo, et_hi)->Draw("2");
                Points(Get<TH1>(*aa_x, "h_rcp_unfolded_" + p.c), p.color, p.marker)->Draw("P0");
                std::vector<std::string> lines = {kAuAu, Form("%g-%g%% / %g-%g%%, unfolded", cent[ic], cent[ic + 1], cent[peripheral], cent[peripheral + 1])};
                if (ic == 0) lines.insert(lines.begin(), kInternal);
                Lines(lines);
                Lines({syst ? syst_label : "Statistical uncertainties only"}, 24, 30, true);
                gPad->RedrawAxis();
            }
            Save(outdir, "11_rcp");
        }

        /////////////////////////////////////
        // R_AA unfolded against bin-by-bin, statistical uncertainties (2 x 2 wide panels)
        /////////////////////////////////////
        {
            std::vector<TPad *> panel = Figure("raa_unfolded_vs_bbb", 2, 2, false);
            for (int k = 0; k <= n_class; ++k) {
                const bool all = k == n_class;
                const std::string unfolded = all ? "h_raa_all_unfolded" : "h_raa_unfolded_" + std::to_string(k), bbb = all ? "h_raa_all" : "h_raa_" + std::to_string(k);
                const int color = all ? all_color : systems[k + 1].color, marker = all ? all_marker : systems[k + 1].marker, open = all ? all_open : systems[k + 1].open;
                panel[k]->cd();
                Frame(et_lo, 0, et_hi, 2, "#it{E}_{T}^{#gamma} [GeV]", "#it{R}_{AA}");
                Unity(et_lo, et_hi);
                TGraphErrors *gu = Points(Get<TH1>(*aa_x, unfolded), color, marker, -0.12), *gb = Points(Get<TH1>(*aa_x, bbb), color, open, 0.12);
                gb->Draw("P0");
                gu->Draw("P0");
                std::vector<std::string> lines = {all ? all_key + ": #sigma_{AA}/(#it{A}^{2}#sigma_{#it{pp}})" : systems[k + 1].label[1]};
                if (k == 0) lines.insert(lines.begin(), {kInternal, kAuAu});
                Lines(lines);
                TLegend *l = Legend(16, 10, 250, 2, 1, true);
                l->AddEntry(gu, "unfolded", "p");
                l->AddEntry(gb, "bin-by-bin", "p");
                l->Draw();
                gPad->RedrawAxis();
            }
            Save(outdir, "12_raa_unfolded_vs_bbb");
        }

        /////////////////////////////////////
        // Closure in the inclusive simulation (PhotonClosure.C), when it has been run (long panels)
        /////////////////////////////////////
        auto closure_path = [&](const PJ::ConfigFile &f) { return path(f, "closure"); };
        if (!gSystem->AccessPathName(closure_path(aa_file).c_str())) {
            std::unique_ptr<TFile> aa_closure = PJ::OpenRoot(closure_path(aa_file));
            std::unique_ptr<TFile> pp_closure = gSystem->AccessPathName(closure_path(pp_file).c_str()) ? nullptr : PJ::OpenRoot(closure_path(pp_file));
            std::vector<TPad *> panel = Figure("closure", systems.size(), 1, true);
            for (size_t k = 0; k < systems.size(); ++k) {
                const System &p = systems[k];
                TFile *closure = k == 0 ? pp_closure.get() : aa_closure.get();
                if (!closure) continue;
                auto [up, down] = Stack(panel[k], 0.45);
                up->cd();
                Frame(p.lo, 0, p.hi, 2.8, "", "Purity,#kern[0.35]{#it{R}_{bkg}}", false);
                Unity(p.lo, p.hi);
                const std::pair<const char *, const char *> top[3] = {{"h_purity_true_", "true purity"}, {"h_purity_abcd_", "ABCD purity"}, {"h_rbkg_", "#it{R}_{bkg}"}};
                const int top_colors[3] = {kBlack, kAzure + 2, kPink + 5}, top_markers[3] = {24, 20, 21};
                TLegend *l = k == 0 ? Legend(16, 14 + 2 * kRow + 8, 250, 3) : nullptr;
                for (int r = 0; r < 3; ++r) {
                    TGraphErrors *g = Points(Get<TH1>(*closure, top[r].first + p.c), top_colors[r], top_markers[r], 0.15 * r - 0.15, p.lo, p.hi);
                    g->Draw("P");
                    if (l) l->AddEntry(g, top[r].second, "p");
                }
                if (l) l->Draw();
                Lines(label(k, kSimInternal));
                gPad->RedrawAxis();
                down->cd();
                Frame(p.lo, 0.2, p.hi, 2.4, "#it{E}_{T}^{#gamma} [GeV]", "Reconstructed / truth");
                Unity(p.lo, p.hi);
                const std::pair<const char *, const char *> bottom[3] = {{"h_closure_prompt_", "ABCD#kern[0.35]{#it{S}}"}, {"h_closure_correction_", "correction only"},
                                                                       {"h_closure_unfolded_", "unfolded"}};
                const int bottom_colors[3] = {kAzure + 2, kGreen - 2, kPink + 5}, bottom_markers[3] = {20, 34, 21};
                TLegend *m = k == 0 ? Legend(16, 8, 440, 2, 2) : nullptr;
                for (int r = 0; r < 3; ++r) {
                    TGraphErrors *g = Points(Get<TH1>(*closure, bottom[r].first + p.c), bottom_colors[r], bottom_markers[r], 0.15 * r - 0.15, p.lo, p.hi);
                    g->Draw("P");
                    if (m) m->AddEntry(g, bottom[r].second, "p");
                }
                if (m) m->Draw();
                gPad->RedrawAxis();
            }
            Save(outdir, "13_closure");
        }

        /////////////////////////////////////
        // Underlying event around tight clusters: the UE-subtracted R = 0.3 isolation energy of tight clusters at
        // 16-24 GeV in data and in the simulations, when the inclusive simulation's spectra exist (long panels, Au+Au
        // classes). Below the peak only downward UE fluctuations contribute, for signal and background alike.
        /////////////////////////////////////
        const std::string aa_inclusive_path = path(aa_file, "spectrum_sim_inclusive");
        if (!gSystem->AccessPathName(aa_inclusive_path.c_str())) {
            std::unique_ptr<TFile> aa_inclusive = PJ::OpenRoot(aa_inclusive_path);
            const double iso_et_lo = 16, iso_et_hi = 24, core_lo = -3, core_hi = 1;
            // Summed over the reco ET bins inside [iso_et_lo, iso_et_hi], 0.5 GeV bins, per GeV and normalized to unit
            // integral over the core [core_lo, core_hi].
            auto iso = [&](TFile &file, const std::string &stem, int ic, const std::string &name) {
                TH1 *sum = nullptr;
                for (size_t i = 0; i + 1 < pt.size(); ++i) {
                    if (pt[i] < iso_et_lo - 1e-6 || pt[i + 1] > iso_et_hi + 1e-6) continue;
                    TH1 *h = Get<TH1>(file, Form("%s_cent%d_pt%zu", stem.c_str(), ic, i));
                    if (sum) sum->Add(h);
                    else sum = (TH1 *)h->Clone(name.c_str());
                }
                if (!sum) throw std::runtime_error("no reco ET bin inside the isolation figure's range");
                sum->Rebin(5);
                const double core = sum->Integral(sum->FindFixBin(core_lo + 1e-6), sum->FindFixBin(core_hi - 1e-6));
                sum->Scale(1. / core, "width");
                return sum;
            };
            std::vector<TPad *> panel = Figure("isolation_ue", n_class, 1, true);
            for (int ic = 0; ic < n_class; ++ic) {
                const System &p = systems[ic + 1];
                panel[ic]->cd();
                gPad->SetLogy();
                Frame(-15, 1e-4, 15, 1e2, "#it{E}_{T}^{iso} (#it{R} = 0.3) [GeV]", "(1/#it{N}_{core}) d#it{N}/d#it{E}_{T}^{iso} [GeV^{-1}]");
                TH1 *signal = iso(*aa_sim, "h_tight_isoET_signal", ic, "iso_signal_" + p.key), *inclusive = iso(*aa_inclusive, "h_tight_isoET", ic, "iso_inclusive_" + p.key);
                const std::pair<TH1 *, int> simulated[2] = {{signal, kAzure + 2}, {inclusive, kPink + 5}};
                for (const auto &[h, color] : simulated) {
                    h->GetXaxis()->SetRangeUser(-15, 15);
                    h->SetLineColor(color);
                    h->SetLineWidth(3);
                    h->Draw("hist same ][");
                }
                TGraphErrors *nontight = Points(iso(*aa_data, "h_nontight_isoET", ic, "iso_nontight_" + p.key), kGreen - 2, 25, 0, -15, 15);
                TGraphErrors *tight = Points(iso(*aa_data, "h_tight_isoET", ic, "iso_tight_" + p.key), kBlack, 20, 0, -15, 15);
                nontight->Draw("P");
                tight->Draw("P");
                std::vector<std::string> lines = p.label;
                if (ic == 0) {
                    lines.insert(lines.begin(), kInternal);
                    lines.push_back(Form("%g <#kern[0.35]{#it{E}_{T}^{#gamma}} < %g GeV", iso_et_lo, iso_et_hi));
                }
                if (ic == n_class - 1) lines.push_back(Form("#it{N}_{core}:#kern[0.35]{#it{E}_{T}^{iso}}#in [#minus%g, %g] GeV", -core_lo, core_hi));
                Lines(lines);
                if (ic == std::min(1, n_class - 1)) {
                    TLegend *l = Legend(24, 14 + (ic == 0 ? 4 : 2) * kRow + 10, 330, 4);
                    l->AddEntry(tight, "Data, tight", "p");
                    l->AddEntry(nontight, "Data, non-tight", "p");
                    l->AddEntry(signal, "Signal sim., tight", "l");
                    l->AddEntry(inclusive, "Inclusive sim., tight", "l");
                    l->Draw();
                }
                gPad->RedrawAxis();
            }
            Save(outdir, "14_isolation_ue");
        }

        /////////////////////////////////////
        // Size of the unfolding (two wide panels): the unfolding correction F = U / (f_in S), what the unfolding gives
        // back in a bin over the measured S with the reco-range acceptance f_in of 06_in_range_correction divided out,
        // so that the corrected yield is F S over the identification efficiency at any reco ET. Data: S unfolded as in
        // PhotonXsec.C, statistical errors from Gaussian toys of S through the same unfolding (half the 16-84 % range).
        // Simulation: identified photons per truth pT bin over tight isolated signal candidates per reco ET bin, the
        // bin-by-bin migration. Right: each Au+Au class over the most peripheral one, the factor F brings into R_CP.
        /////////////////////////////////////
        {
            const int toys = 500;
            TRandom3 rng(aa.random_seed);
            std::vector<TH1 *> f_data, f_sim;
            printf("Unfolding correction F = U / (f_in S), data (toy error) and simulation:\n");
            for (size_t k = 0; k < systems.size(); ++k) {
                const System &p = systems[k];
                TH1 *measured = Get<TH1>(*p.x, "h_prompt_" + p.c), *unfolded = Get<TH1>(*p.x, "h_unfolded_" + p.c);
                TH1 *in_range = Get<TH1>(*p.sim, "h_truth_pT_in_range_" + p.c), *identified = Get<TH1>(*p.sim, "h_truth_pT_identified_" + p.c);
                TH1 *candidates = Get<TH1>(*p.sim, "h_tight_iso_cluster_signal_" + p.c);
                RooUnfoldResponse *response = Get<RooUnfoldResponse>(*p.sim, "response_matrix_full_" + p.c);
                const int nominal = (k == 0 ? pp_file : aa_file).yaml["analysis"]["unfold"]["resultit"].as<int>();
                // F of the unfolded spectrum u of the measured m, in the bins of m
                auto factor = [&](const TH1 *u, const TH1 *m, const std::string &name) {
                    TH1 *f = (TH1 *)m->Clone(name.c_str());
                    f->Reset();
                    for (int i = 1; i <= m->GetNbinsX(); ++i) {
                        const double s = m->GetBinContent(i), n_in = SameBin(in_range, m, i), n_id = SameBin(identified, m, i), n_u = SameBin(u, m, i);
                        if (s > 0 && n_in > 0 && n_id > 0 && n_u > 0) f->SetBinContent(i, n_u / (s * n_in / n_id));
                    }
                    return f;
                };
                TH1 *fd = factor(unfolded, measured, "factor_data_" + p.key);
                std::vector<std::vector<double>> samples(fd->GetNbinsX() + 1);
                for (int t = 0; t < toys; ++t) {
                    TH1 *toy = (TH1 *)measured->Clone(Form("toy_%s_%d", p.key.c_str(), t));
                    for (int i = 1; i <= toy->GetNbinsX(); ++i)
                        if (measured->GetBinContent(i) > 0) toy->SetBinContent(i, std::max(0., rng.Gaus(measured->GetBinContent(i), measured->GetBinError(i))));
                    RooUnfoldBayes bayes(response, toy, nominal);
                    bayes.SetVerbose(-1);   // 0 still prints the prior message per unfolding
                    TH1 *f = factor(bayes.Hunfold(), toy, "factor_toy");
                    for (int i = 1; i <= f->GetNbinsX(); ++i)
                        if (f->GetBinContent(i) > 0) samples[i].push_back(f->GetBinContent(i));
                }
                TH1 *fs = (TH1 *)candidates->Clone(("factor_sim_" + p.key).c_str());
                fs->Reset();
                printf("  %s\n", p.key.c_str());
                for (int i = 1; i <= fd->GetNbinsX(); ++i) {
                    std::vector<double> &v = samples[i];
                    if (fd->GetBinContent(i) > 0 && v.size() > 10) {
                        std::sort(v.begin(), v.end());
                        fd->SetBinError(i, 0.5 * (v[size_t(0.84 * (v.size() - 1))] - v[size_t(0.16 * (v.size() - 1))]));
                    }
                    const int b = candidates->GetXaxis()->FindFixBin(fd->GetBinCenter(i));
                    const double n = SameBin(identified, fd, i), c = candidates->GetBinContent(b);
                    if (n > 0 && c > 0) fs->SetBinContent(b, n / c);
                    printf("    %4g-%-4g data %.3f +- %.3f, simulation %.3f\n", fd->GetXaxis()->GetBinLowEdge(i), fd->GetXaxis()->GetBinUpEdge(i),
                           fd->GetBinContent(i), fd->GetBinError(i), fs->GetBinContent(b));
                }
                f_data.push_back(fd);
                f_sim.push_back(fs);
            }
            std::vector<TPad *> panel = Figure("unfolding_factor", 2, 1, false);
            panel[0]->cd();
            Frame(10, 0.4, 36, 3.2, "#it{E}_{T}^{#gamma} [GeV]", "Unfolding correction");
            Unity(10, 36);
            TLegend *l = Legend(24, 14 + 4 * kRow + 10, 280, 4);
            for (size_t k = 0; k < systems.size(); ++k) {
                f_sim[k]->SetLineColor(systems[k].color);
                f_sim[k]->SetLineWidth(2);
                f_sim[k]->Draw("hist same ][");
                TGraphErrors *g = Points(f_data[k], systems[k].color, systems[k].marker, 0.15 * k - 0.2);
                g->Draw("P");
                l->AddEntry(g, systems[k].name.c_str(), "p");
            }
            l->Draw();
            Lines({kInternal, "#it{p}+#it{p} and Au+Au #kern[-0.05]{#sqrt{#it{s}_{NN}} = 200 GeV}", "Unfolded / (#it{f}_{in}#kern[-0.6]{ }#times measured)", "Points: data, lines: simulation"});
            gPad->RedrawAxis();
            panel[1]->cd();
            Frame(et_lo, 0.2, et_hi, 2.0, "#it{E}_{T}^{#gamma} [GeV]", Form("Unfolding correction / %g-%g%%", cent[peripheral], cent[peripheral + 1]));
            Unity(et_lo, et_hi);
            TLegend *m = Legend(24, 14 + 3 * kRow + 10, 280, peripheral);
            printf("  over %g-%g%%:\n", cent[peripheral], cent[peripheral + 1]);
            for (int ic = 0; ic < peripheral; ++ic) {
                const System &p = systems[ic + 1];
                TH1 *rs = Divide(f_sim[ic + 1], f_sim[peripheral + 1], "factor_sim_ratio_" + p.key), *rd = Divide(f_data[ic + 1], f_data[peripheral + 1], "factor_data_ratio_" + p.key);
                rs->SetLineColor(p.color);
                rs->SetLineWidth(2);
                rs->Draw("hist same ][");
                TGraphErrors *g = Points(rd, p.color, p.marker, 0.15 * ic - 0.1);
                g->Draw("P");
                m->AddEntry(g, p.name.c_str(), "p");
                for (int i = 1; i <= rd->GetNbinsX(); ++i)
                    printf("    %s %4g-%-4g data %.3f +- %.3f, simulation %.3f\n", p.key.c_str(), rd->GetXaxis()->GetBinLowEdge(i), rd->GetXaxis()->GetBinUpEdge(i),
                           rd->GetBinContent(i), rd->GetBinError(i), rs->GetBinContent(i));
            }
            m->Draw();
            Lines({kInternal, kAuAu, "Points: data, lines: simulation"});
            gPad->RedrawAxis();
            Save(outdir, "15_unfolding_factor");
        }

        /////////////////////////////////////
        // Background correlation R_bkg = A_bkg D_bkg / (B_bkg C_bkg) of the inclusive simulation per ET bin
        // (PhotonClosure.C) with its constant fit over the Au+Au ET range, the R of the R_bkg variations (long panels), and
        // without the fit when the variations take R_bkg bin by bin (xsec.rbkg_file)
        /////////////////////////////////////
        if (!gSystem->AccessPathName(closure_path(aa_file).c_str()) && !gSystem->AccessPathName(closure_path(pp_file).c_str())) {
            std::unique_ptr<TFile> aa_closure = PJ::OpenRoot(closure_path(aa_file)), pp_closure = PJ::OpenRoot(closure_path(pp_file));
            // xsec.rbkg of a variation config, -1 without one
            auto varied = [](const std::string &config, size_t i) {
                const YAML::Node r = config.empty() ? YAML::Node() : PJ::ReadConfigFile(config).yaml["xsec"]["rbkg"];
                return r && r.size() > i ? r[i].as<double>() : -1.;
            };
            // a variation with xsec.rbkg_file takes R_bkg bin by bin, so its panel shows the points without the fit
            auto per_bin = [](const std::string &config) {
                return !config.empty() && static_cast<bool>(PJ::ReadConfigFile(config).yaml["xsec"]["rbkg_file"]);
            };
            std::vector<TPad *> panel = Figure("rbkg", systems.size(), 1, true);
            printf("R_bkg of the inclusive simulation, constant fits over %g-%g GeV:\n", et_lo, et_hi);
            for (size_t k = 0; k < systems.size(); ++k) {
                const System &p = systems[k];
                panel[k]->cd();
                Frame(p.lo, 0, p.hi, 2.5, "#it{E}_{T}^{#gamma} [GeV]", "#it{R}_{bkg}");
                Unity(p.lo, p.hi);
                TH1 *h = Get<TH1>(k == 0 ? *pp_closure : *aa_closure, "h_rbkg_" + p.c);
                const TFitResultPtr fit = h->Fit("pol0", "QNS", "", et_lo, et_hi);
                const double r = fit->Parameter(0), e = fit->ParError(0);
                const bool bin_by_bin = per_bin(k == 0 ? pp_rbkg_config : auau_rbkg_config);
                if (!bin_by_bin) {
                    TBox *band = new TBox(et_lo, r - e, et_hi, r + e);
                    band->SetFillColorAlpha(p.color, 0.25);
                    band->SetLineWidth(0);
                    band->Draw();
                    TLine *line = new TLine(et_lo, r, et_hi, r);
                    line->SetLineColor(p.color);
                    line->SetLineWidth(2);
                    line->Draw();
                }
                Points(h, p.color, p.marker, 0, p.lo, p.hi)->Draw("P0");
                std::vector<std::string> lines = label(k, kSimInternal);
                if (!bin_by_bin) lines.push_back(Form("Fit %g-%g GeV: %.2f#kern[0.2]{#pm %.2f}", et_lo, et_hi, r, e));
                if (k == 0) lines.insert(lines.begin() + 2, "#it{R}_{bkg} =#kern[0.1]{#it{A}_{bkg}#it{D}_{bkg}} / (#it{B}_{bkg}#it{C}_{bkg})");
                Lines(lines);
                gPad->RedrawAxis();
                const double v = varied(k == 0 ? pp_rbkg_config : auau_rbkg_config, k == 0 ? 0 : k - 1);
                printf("  %-6s %.3f +- %.3f, chi2/ndf %.1f/%d%s\n", p.key.c_str(), r, e, fit->Chi2(), fit->Ndf(),
                       bin_by_bin ? ", the variation uses R_bkg bin by bin" : v > 0 && std::fabs(v - r) > 0.005 ? Form(", the variation uses %.3f", v) : "");
            }
            Save(outdir, "16_rbkg");
        }

        /////////////////////////////////////
        // Isolation energy of signal and background in the inclusive simulation at 16-24 GeV (long panels, Au+Au
        // classes): tight candidates (top) and non-tight ones (bottom), the signal (matched to a fiducial truth photon)
        // stacked on the background, per GeV and normalized to the candidates of the pad. An event of centrality label c
        // is isolated below a + b c GeV and non-isolated from gap above that, with photonjet.isolation_line [a, b, gap]
        // when the config sets one, else the producer's isolation class (its auau_isolation_wp80.json, 3.219 - 0.02459 c,
        // gap 0.8 GeV), so left of the left dashed line a candidate is isolated in every event of the class and right of
        // the right one non-isolated. The isolated share of the background comes from the ABCD region counts (stdout also
        // gives their R_bkg pooled over the range, which weights the lowest bin most).
        /////////////////////////////////////
        if (!gSystem->AccessPathName(aa_inclusive_path.c_str())) {
            std::unique_ptr<TFile> aa_inclusive = PJ::OpenRoot(aa_inclusive_path);
            const bool iso_line = aa.isolation_line.size() == 3;
            const double et1 = 16, et2 = 24, x1 = -10, x2 = 20, cut_b = iso_line ? aa.isolation_line[0] : 3.219, cut_s = iso_line ? -aa.isolation_line[1] : 0.02459,
                         gap = iso_line ? aa.isolation_line[2] : 0.8;
            const int signal_color = kAzure + 2, background_color = kOrange + 7;
            // The sum of stem_cent<ic>_pt<i> over the reco ET bins inside [et1, et2].
            auto summed = [&](const std::string &stem, int ic, const std::string &name) {
                TH1 *sum = nullptr;
                for (size_t i = 0; i + 1 < pt.size(); ++i) {
                    if (pt[i] < et1 - 1e-6 || pt[i + 1] > et2 + 1e-6) continue;
                    TH1 *h = Get<TH1>(*aa_inclusive, Form("%s_cent%d_pt%zu", stem.c_str(), ic, i));
                    if (sum) sum->Add(h);
                    else sum = (TH1 *)h->Clone(name.c_str());
                }
                if (!sum) throw std::runtime_error("no reco ET bin inside the isolation stack's range");
                return sum;
            };
            // The weighted candidates of a region histogram in ET inside [et1, et2].
            auto counts = [&](const std::string &name) {
                TH1 *h = Get<TH1>(*aa_inclusive, name);
                return h->Integral(h->FindFixBin(et1 + 1e-6), h->FindFixBin(et2 - 1e-6));
            };
            const char *regions[4] = {"h_tight_iso_cluster", "h_tight_noniso_cluster", "h_nontight_iso_cluster", "h_nontight_noniso_cluster"};
            std::vector<TPad *> panel = Figure("isolation_stack", n_class, 1, true);
            printf("Inclusive simulation at %g-%g GeV: isolated share of the background in tight / non-tight, R_bkg, signal share of A / C\n", et1, et2);
            for (int ic = 0; ic < n_class; ++ic) {
                const System &p = systems[ic + 1];
                double bkg[4], all[4];
                for (int r = 0; r < 4; ++r) {
                    bkg[r] = counts(std::string(regions[r]) + "_background_" + p.c);
                    all[r] = counts(std::string(regions[r]) + "_" + p.c);
                }
                const double share[2] = {bkg[0] / (bkg[0] + bkg[1]), bkg[2] / (bkg[2] + bkg[3])}, rbkg = bkg[0] * bkg[3] / (bkg[1] * bkg[2]);
                printf("  %-6s %.3f / %.3f, R_bkg %.3f, signal %.3f / %.3f\n", p.key.c_str(), share[0], share[1], rbkg, 1 - bkg[0] / all[0], 1 - bkg[2] / all[2]);
                // The class [lo, hi) % holds the labels lo + 1 ... hi.
                const double iso_below = cut_b - cut_s * cent[ic + 1], noniso_above = cut_b - cut_s * (cent[ic] + 1) + gap;
                auto [up, down] = Stack(panel[ic], 0.5);
                for (int t = 0; t < 2; ++t) {
                    const bool tight = t == 0;
                    const std::string kind = tight ? "tight" : "nontight";
                    (tight ? up : down)->cd();
                    TH1 *total = summed("h_" + kind + "_isoET", ic, "stack_total_" + kind + "_" + p.key);
                    TH1 *background = (TH1 *)total->Clone(("stack_background_" + kind + "_" + p.key).c_str());
                    background->Add(summed("h_" + kind + "_isoET_signal", ic, "stack_signal_" + kind + "_" + p.key), -1);
                    const double n = total->Integral(0, -1);
                    for (TH1 *h : {total, background}) {
                        h->Rebin(10);
                        h->Scale(1. / n, "width");
                        for (int i = 0; i <= h->GetNbinsX() + 1; ++i) h->SetBinContent(i, std::max(0., h->GetBinContent(i)));
                        h->GetXaxis()->SetRangeUser(x1, x2);
                    }
                    const double peak = total->GetMaximum();
                    Frame(x1, 0, x2, 2.1 * peak, tight ? "" : "#it{E}_{T}^{iso} (#it{R} = 0.3) [GeV]", "(1/#it{N}) d#it{N}/d#it{E}_{T}^{iso} [GeV^{-1}]", !tight);
                    const std::pair<TH1 *, int> layers[2] = {{total, signal_color}, {background, background_color}};
                    for (const auto &[h, color] : layers) {
                        h->SetFillColor(color);
                        h->SetLineColor(color);
                        h->SetLineWidth(1);
                        h->Draw("hist same");
                    }
                    for (double x : {iso_below, noniso_above}) {
                        TLine *line = new TLine(x, 0, x, peak);
                        line->SetLineStyle(7);
                        line->SetLineWidth(2);
                        line->Draw();
                    }
                    std::vector<std::string> lines = {Form("%s: background %.0f%% isolated", tight ? "Tight" : "Non-tight", 100 * share[t])};
                    if (tight) lines.insert(lines.begin(), ic == 0 ? p.key + Form("%%, %g <#kern[0.35]{#it{E}_{T}^{#gamma}} < %g GeV", et1, et2) : p.key + "%");
                    if (tight && ic == 0) lines.insert(lines.begin(), {kSimInternal, kAuAu});
                    Lines(lines);
                    if (tight && ic == std::min(1, n_class - 1)) {
                        TLegend *l = Legend(-10, 14 + 2 * kRow + 10, 240, 2);
                        l->AddEntry(total, "Signal", "f");
                        l->AddEntry(background, "Background", "f");
                        l->Draw();
                    }
                    gPad->RedrawAxis();
                }
            }
            Save(outdir, "17_isolation_stack");
        }

        /////////////////////////////////////
        // Values
        /////////////////////////////////////
        {
            std::vector<std::string> headers;
            for (int ic = 0; ic < n_class; ++ic) headers.push_back(Form("R_AA %g-%g%%", cent[ic], cent[ic + 1]));
            headers.push_back(Form("R_AA %g-%g%%", cent.front(), cent.back()));
            for (int ic = 0; ic < peripheral; ++ic) headers.push_back(Form("R_CP %g-%g/%g-%g%%", cent[ic], cent[ic + 1], cent[peripheral], cent[peripheral + 1]));
            std::ofstream values(outdir + "/values.txt");
            values << "R_AA and R_CP of " << var_type << " with statistical uncertainties";
            if (syst) values << " and, unfolded, the preliminary R_bkg systematic, the change with the R correction in both systems (value +- stat +- syst; " << auau_rbkg_config << " with the p+p reference of " << pp_rbkg_config << ")";
            values << "\n";
            for (const bool unfolded : {true, false}) {
                std::vector<TH1 *> hs, ss;   // values with statistical errors, and with the R_bkg systematic
                for (int ic = 0; ic < n_class; ++ic) {
                    hs.push_back(Get<TH1>(*aa_x, (unfolded ? "h_raa_unfolded_" : "h_raa_") + std::to_string(ic)));
                    ss.push_back(unfolded && syst ? raa_syst(std::to_string(ic)) : nullptr);
                }
                hs.push_back(Get<TH1>(*aa_x, unfolded ? "h_raa_all_unfolded" : "h_raa_all"));
                ss.push_back(unfolded && syst ? raa_syst("all") : nullptr);
                for (int ic = 0; ic < peripheral; ++ic) {
                    hs.push_back(Get<TH1>(*aa_x, (unfolded ? "h_rcp_unfolded_" : "h_rcp_") + std::to_string(ic)));
                    ss.push_back(unfolded && syst ? rcp_syst(std::to_string(ic)) : nullptr);
                }
                const int width = unfolded && syst ? 27 : 20;
                values << "\n" << Form("%-12s", unfolded ? "unfolded" : "bin-by-bin");
                for (const std::string &h : headers) values << Form("%-*s", width, h.c_str());
                values << "\n";
                for (size_t i = 0; i + 1 < pt.size(); ++i) {
                    values << Form("%-12s", Form("%g-%g GeV", pt[i], pt[i + 1]));
                    for (size_t k = 0; k < hs.size(); ++k) {
                        const int b = hs[k]->GetXaxis()->FindFixBin(0.5 * (pt[i] + pt[i + 1]));
                        std::string cell = "-";
                        if (hs[k]->GetBinContent(b) > 0) {
                            cell = Form("%.2f +- %.2f", hs[k]->GetBinContent(b), hs[k]->GetBinError(b));
                            if (ss[k]) cell += Form(" +- %.2f", ss[k]->GetBinError(b));
                        }
                        values << Form("%-*s", width, cell.c_str());
                    }
                    values << "\n";
                }
            }
        }
        printf("written %s\n", outdir.c_str());
    } catch (const std::exception &error) { PJ::Fail(error); }
}
