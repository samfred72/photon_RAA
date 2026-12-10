// The p+p nominal of the PPG12 chain (Photon_final_<var_type>.root, h_unfold_sub_result: unfolded, efficiency-corrected
// dsigma/dE_T in pb/GeV over |eta| < 0.7) written under the names PhotonXsec.C reads from xsec.pp_reference.
// The PPG12 chain has no bin-by-bin twin, so h_xsec_0 and h_xsec_unfolded_0 both hold the unfolded result.
void nn_reference(const char *in, const char *out)
{
    TFile *f = TFile::Open(in);
    TH1 *h = (TH1 *)f->Get("h_unfold_sub_result");
    if (!h) { printf("no h_unfold_sub_result\n"); gSystem->Exit(1); }
    TFile o(out, "CREATE");
    if (o.IsZombie()) { printf("cannot create %s\n", out); gSystem->Exit(1); }
    for (const char *name : {"h_xsec_0", "h_xsec_unfolded_0"}) {
        TH1D *c = new TH1D(name, ";E_{T}^{#gamma} [GeV];d#sigma/dE_{T} [pb/GeV]", h->GetNbinsX(), h->GetXaxis()->GetXbins()->GetArray());
        for (int i = 1; i <= h->GetNbinsX(); ++i) { c->SetBinContent(i, h->GetBinContent(i)); c->SetBinError(i, h->GetBinError(i)); }
        c->Write();
    }
    TNamed("reference_source", in).Write();
    TNamed("reference_note", "h_unfold_sub_result of the PPG12 chain in both histograms").Write();
    o.Close();
    printf("wrote %s\n", out);
}
