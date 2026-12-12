// PlotStyle.h — one look for every plot: dark colours readable on a projector, text in black, gray reference lines.
//   versions : version 4 blue #0033CC filled circle, version 3 dark red #A50F15 filled square, version 2 dark green
//              #00441B open triangle; the marker shape also separates them in black-and-white print.
//   methods  : unfolded = filled marker, bin-by-bin = open marker of the same colour.
//   other series: colQuantity(k) = deep orange, dark red, dark green, blue, black.
#ifndef PLOT_STYLE_H
#define PLOT_STYLE_H

#include <TAttMarker.h>
#include <TBox.h>
#include <TColor.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TLatex.h>
#include <TLine.h>
#include <TROOT.h>
#include <TStyle.h>

#include <string>

namespace pst {
inline int color(const char* hex) { return TColor::GetColor(hex); }
inline int colVersion(int v) { return v == 4 ? color("#0033CC") : v == 3 ? color("#A50F15") : color("#00441B"); }
inline int colOrange() { return color("#E65100"); }
// the other series (factors, tests, several quantities in one panel): orange, dark red, dark green, blue, black
inline int colQuantity(int k)
{
  const char* c[5] = {"#E65100", "#A50F15", "#00441B", "#0033CC", "#000000"};
  return color(c[((k % 5) + 5) % 5]);
}
inline int mkVersion(int v, bool open = false)
{
  if (v == 4) return open ? 24 : 20;   // circle
  if (v == 3) return open ? 25 : 21;   // square
  return open ? 26 : 22;               // triangle (version 2: open by default in comparisons)
}
// a light tint of a color (f = share of the color, the rest white): fills behind dark markers
inline int tint(int col, double f)
{
  TColor* c = gROOT->GetColor(col);
  if (!c) return col;
  return TColor::GetColor((float)(1 - f + f * c->GetRed()), (float)(1 - f + f * c->GetGreen()), (float)(1 - f + f * c->GetBlue()));
}
inline int gray() { return color("#8a8a8a"); }
inline int lightGray() { return color("#d9d9d9"); }

inline void setup()
{
  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(0);
  gStyle->SetTextFont(42);
  gStyle->SetLabelFont(42, "xyz");
  gStyle->SetTitleFont(42, "xyz");
  gStyle->SetFrameLineColor(kBlack);
  gStyle->SetEndErrorSize(0);
  gStyle->SetPadTickX(1);
  gStyle->SetPadTickY(1);
  gStyle->SetLegendBorderSize(0);
  gStyle->SetLegendFillColor(0);
}

// a graph of the bins with content > 0 (points at the bin centres, x error = 0), shifted by dx in x
inline TGraphErrors* graph(const TH1* h, double dx = 0)
{
  auto* g = new TGraphErrors();
  if (!h) return g;
  for (int i = 1; i <= h->GetNbinsX(); ++i) {
    if (!(h->GetBinContent(i) > 0)) continue;
    const int n = g->GetN();
    g->SetPoint(n, h->GetBinCenter(i) + dx, h->GetBinContent(i));
    g->SetPointError(n, 0, h->GetBinError(i));
  }
  return g;
}
inline void styleVersion(TGraphErrors* g, int v, bool open = false, double size = 1.4)
{
  g->SetMarkerStyle(mkVersion(v, open));
  g->SetMarkerColor(colVersion(v));
  g->SetLineColor(colVersion(v));
  g->SetLineWidth(2);
  g->SetMarkerSize(size);
}
// the <T_AA> normalization uncertainty: a gray box at y = 1 at the right end of the x range
inline void taaBox(double xHi, double rel, double width = 0.8)
{
  auto* b = new TBox(xHi - width, 1 - rel, xHi, 1 + rel);
  b->SetFillColor(lightGray());
  b->SetLineColor(gray());
  b->Draw();
}
inline void unityLine(double xLo, double xHi)
{
  auto* l = new TLine(xLo, 1, xHi, 1);
  l->SetLineStyle(2);
  l->SetLineColor(gray());
  l->Draw();
}
inline void text(double x, double y, const std::string& s, double size = 0.05, int align = 11)
{
  TLatex t;
  t.SetNDC();
  t.SetTextFont(42);
  t.SetTextSize(size);
  t.SetTextAlign(align);
  t.SetTextColor(kBlack);
  t.DrawLatex(x, y, s.c_str());
}
}  // namespace pst

#endif
