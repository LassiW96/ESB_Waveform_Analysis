// fit_hist.C
// Root script to fit histograms from the analyzed ROOT tree
// (process_waveforms.C). Made by Lasitha G. Welianga (lassiw@jlab.org) for
// MOLLER Trigger Scintillator cosmic testing at ESB (Nov. 2026).
//
// 1) Build a histogram directly from the corresponding branch of the "events"
//    tree in a ROOT file (user-specified number of bins over [xmin, xmax]),
//    fit a Gaussian in a chosen range, and draw it with the statistics and
//    fit-results box.
// 2) Optionally also save the charge-integral and amplitude histograms
//    (charge_ch1/2, amp_ch1/2 branches), without any fit.
//
// Only events with a pulse above threshold (has_pulse_chN == 1) and a valid
// value (not the -999 placeholder) are filled, exactly like the histograms
// written by process_waveforms.C.
//
// Arguments:
//   hname          histogram / quantity name. Either the histogram name used by
//                  process_waveforms.C or the branch name itself:
//                    h_tthr_chN  -> t_thr_chN      threshold-crossing time
//                    h_tmin_chN  -> t_min_chN      pulse-minimum time
//                    h_rise_chN  -> risetime_chN   10-90% risetime
//                    h_charge_chN-> charge_chN     charge integral
//                    h_amp_chN   -> amp_chN        pulse amplitude
//                  (N = 1 or 2; any other branch name of the tree also works)
//   xmin, xmax     histogram range (and display range)
//   fitMin, fitMax Gaussian fit range
//   nbins          number of histogram bins over [xmin, xmax]
//   saveAs         (optional) output image name for the fitted plot;
//                  "" = "<kOutputFilePath><hname>_fit<kOutSuffix>.png"
//   saveOthers     (optional) also save charge & amplitude plots (default no)
//                  (these use nbins bins over [0, 1.05 * maximum value])
//
// Output images:
//   <hname>_fit<kOutSuffix>.png                     fitted plot
//   h_charge_ch1<kOutSuffix>.png, h_charge_ch2<kOutSuffix>.png
//   h_amp_ch1<kOutSuffix>.png,    h_amp_ch2<kOutSuffix>.png
//
// Usage:
//   root -l 'fit_hist.C("h_tthr_ch1", -120, -40, -90, -70, 100, "", true)'
//   root -l -b -q 'fit_hist.C("h_tmin_ch2", -100, -20, -70, -50, 80)'

#include <TCanvas.h>
#include <TF1.h>
#include <TFile.h>
#include <TH1.h>
#include <TROOT.h>
#include <TString.h>
#include <TStyle.h>
#include <TTree.h>

#include <algorithm>
#include <cstdio>
#include <cstring>
#include <iostream>

// ---- input file / output tag: change as needed ------------------------------
const char *kInputFile = "100m_cable/cut/pos7_good/analyzed_cut.root";
const char *kOutputFilePath = "100m_cable/cut/pos7_good/";
const char *kOutSuffix =
    "_MOLLERTS1_pos7_good_cut"; // appended to every output image name
const char *kTreeName = "events";

// Quantities saved as-is (no fit) when saveOthers = true
const char *kPlainHists[] = {"h_charge_ch1", "h_charge_ch2", "h_amp_ch1",
                             "h_amp_ch2"};

// ---------------------------------------------------------------------------
// Map a histogram name from process_waveforms.C to its tree branch name
// (names that are not histogram names are returned unchanged, so a branch
// name can be given directly).
// ---------------------------------------------------------------------------
TString BranchFromName(const TString &name) {
  struct Map {
    const char *prefix, *branch;
  };
  static const Map maps[] = {{"h_tthr_", "t_thr_"},
                             {"h_tmin_", "t_min_"},
                             {"h_rise_", "risetime_"},
                             {"h_charge_", "charge_"},
                             {"h_amp_", "amp_"}};
  for (const auto &m : maps)
    if (name.BeginsWith(m.prefix))
      return TString(m.branch) + name(strlen(m.prefix), name.Length());
  return name;
}

// Channel suffix ("ch1" / "ch2") of a branch name, "" if none
TString ChannelOf(const TString &branch) {
  if (branch.EndsWith("_ch1"))
    return "ch1";
  if (branch.EndsWith("_ch2"))
    return "ch2";
  return "";
}

// Axis title for the common quantities
const char *AxisTitle(const TString &branch) {
  if (branch.BeginsWith("t_thr_"))
    return "t_{thr} [ns]";
  if (branch.BeginsWith("t_min_"))
    return "t_{min} [ns]";
  if (branch.BeginsWith("risetime_"))
    return "t_{rise} [ns]";
  if (branch.BeginsWith("charge_"))
    return "Q [pC]";
  if (branch.BeginsWith("amp_"))
    return "Amplitude [mV]";
  return branch.Data();
}

// ---------------------------------------------------------------------------
// Fill a new histogram named 'hname' from branch 'branch' of the tree.
// If xmin >= xmax the range is chosen automatically: [0, 1.05 * max].
// Returns nullptr if the branch does not exist.
// ---------------------------------------------------------------------------
TH1 *HistFromBranch(TTree *tree, const char *hname, const TString &branch,
                    int nbins, double xmin, double xmax) {
  if (!tree->GetBranch(branch)) {
    std::cerr << "Branch '" << branch << "' not found in tree '" << kTreeName
              << "'. Available branches:" << std::endl;
    tree->Print("toponly");
    return nullptr;
  }

  // valid pulse and valid value only
  TString cut = TString::Format("%s > -900", branch.Data());
  TString ch = ChannelOf(branch);
  if (ch != "" && tree->GetBranch("has_pulse_" + ch))
    cut += TString::Format(" && has_pulse_%s == 1", ch.Data());

  if (xmin >= xmax) {
    tree->Draw(branch, cut, "goff");
    const Long64_t n = tree->GetSelectedRows();
    double mx = 0.;
    for (Long64_t i = 0; i < n; ++i)
      mx = std::max(mx, tree->GetV1()[i]);
    xmin = 0.;
    xmax = mx > 0 ? 1.05 * mx : 1.;
  }

  // Let TTree::Draw create the histogram (in the current directory = the
  // input file), then detach it so it survives closing the file.
  const TString spec = TString::Format("%s>>%s(%d,%.10g,%.10g)", branch.Data(),
                                       hname, nbins, xmin, xmax);
  tree->Draw(spec, cut, "goff");
  TH1 *h =
      dynamic_cast<TH1 *>(gDirectory->Get(hname)); // TTree::Draw makes a TH1F
  if (!h) {
    std::cerr << "Could not fill histogram from branch '" << branch << "'"
              << std::endl;
    return nullptr;
  }
  h->SetDirectory(nullptr);
  h->SetTitle(TString::Format("%s;%s;Counts", hname, AxisTitle(branch)));
  return h;
}

// ---------------------------------------------------------------------------
// Histogram from branch (auto range), no fit, saved as PNG
// ---------------------------------------------------------------------------
void SavePlain(TTree *tree, const char *name, int nbins) {
  TH1 *h = HistFromBranch(tree, name, BranchFromName(name), nbins, 0., 0.);
  if (!h)
    return;
  h->SetLineColor(kBlue + 1);
  h->SetLineWidth(2);
  TCanvas *c = new TCanvas(Form("c_%s_plain", name), name, 900, 650);
  h->Draw();
  c->Update();
  c->SaveAs(TString::Format("%s%s%s.png", kOutputFilePath, name, kOutSuffix));
}

// ===========================================================================
void fit_hist(const char *hname, double xmin, double xmax, double fitMin,
              double fitMax, int nbins = 100, const char *saveAs = "",
              bool saveOthers = false) {
  TFile *f = TFile::Open(kInputFile, "READ");
  if (!f || f->IsZombie()) {
    std::cerr << "Cannot open " << kInputFile << std::endl;
    return;
  }
  TTree *tree = dynamic_cast<TTree *>(f->Get(kTreeName));
  if (!tree) {
    std::cerr << "Tree '" << kTreeName << "' not found in " << kInputFile
              << ". Available objects:" << std::endl;
    f->ls();
    return;
  }
  if (nbins < 1) {
    std::cerr << "nbins must be >= 1" << std::endl;
    return;
  }

  gStyle->SetOptStat(1111); // name, entries, mean, std dev
  gStyle->SetOptFit(1111);  // chi2/ndf, probability, parameters with errors

  // ---- charge-integral and amplitude histograms, no fit --------------------
  if (saveOthers)
    for (const char *name : kPlainHists)
      SavePlain(tree, name, nbins);

  // ---- histogram to fit: filled directly from the branch -------------------
  TH1 *h =
      HistFromBranch(tree, hname, BranchFromName(hname), nbins, xmin, xmax);
  if (!h) {
    f->Close();
    return;
  }

  TCanvas *c = new TCanvas(Form("c_%s", hname), hname, 900, 650);

  // Gaussian fit, restricted to [fitMin, fitMax]
  TF1 *g = new TF1(Form("gaus_%s", hname), "gaus", fitMin, fitMax);
  // Starting values taken from the data inside the fit range
  h->GetXaxis()->SetRangeUser(fitMin, fitMax);
  g->SetParameters(h->GetMaximum(), h->GetMean(),
                   h->GetRMS() > 0 ? h->GetRMS() : 1.);
  h->GetXaxis()->SetRange(0, 0); // reset
  g->SetLineColor(kRed);
  g->SetLineWidth(2);
  h->Fit(g,
         "RQ0"); // R = use the function's range, Q = quiet, 0 = don't draw yet

  // Hide the copy of the fit stored in the histogram (it is still used for the
  // fit box), and draw our own copy that exists only on [fitMin, fitMax].
  TF1 *gStored = h->GetFunction(g->GetName());
  if (gStored)
    gStored->SetBit(TF1::kNotDraw);
  g->SetRange(fitMin, fitMax);
  g->SetNpx(1000); // smooth curve

  h->SetLineColor(kBlue + 1);
  h->SetLineWidth(2);

  c->cd();
  h->Draw();       // histogram + stats/fit box
  g->Draw("SAME"); // Gaussian only between fitMin and fitMax
  c->Update();

  // ---- report --------------------------------------------------------------
  printf("\n%s  (branch %s, file %s)\n", hname, BranchFromName(hname).Data(),
         kInputFile);
  printf("  Histogram    : %d bins over [%g, %g] (bin width %g)\n", nbins, xmin,
         xmax, h->GetBinWidth(1));
  printf("  Fit range    : [%g, %g]\n", fitMin, fitMax);
  printf("  Constant     : %g +/- %g\n", g->GetParameter(0), g->GetParError(0));
  printf("  Mean         : %g +/- %g\n", g->GetParameter(1), g->GetParError(1));
  printf("  Sigma        : %g +/- %g\n", g->GetParameter(2), g->GetParError(2));
  printf("  chi2 / ndf   : %g / %d\n", g->GetChisquare(), g->GetNDF());

  TString out = (saveAs && saveAs[0])
                    ? TString(saveAs)
                    : TString::Format("%s%s_fit%s.png", kOutputFilePath, hname,
                                      kOutSuffix);
  c->SaveAs(out);
  f->Close();
}
