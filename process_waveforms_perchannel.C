// process_waveforms.C
//
// Reads segmented oscilloscope waveforms (CHn-m.CSV / CHn_m.csv, n = channel,
// m = segment / cosmic event) and produces a single ROOT file containing:
//
//   TTree "events"  (one entry per segment)
//     segment                         segment number
//     time, ch1, ch2, ch3             raw waveforms (ns, mV)
//     [std::vector<double>] For CH1 and CH2 (suffix _ch1 / _ch2):
//       ped        average pedestal of first N_PED samples       [mV]
//       t_thr      first time the pulse crosses threshold         [ns]
//       t_min      time of the pulse minimum                      [ns]
//       v_min      pulse minimum (raw)                            [mV]
//       amp        pulse amplitude = ped - v_min (positive)       [mV]
//       t10, t90   10% / 90% amplitude times on leading edge      [ns]
//       risetime   t90 - t10                                      [ns]
//       has_pulse  1 if threshold was crossed, 0 otherwise
//     (quantities that cannot be computed are set to -999)
//
//   Histograms
//     h_tthr_ch1, h_tthr_ch2   threshold-crossing time
//     h_tmin_ch1, h_tmin_ch2   pulse-minimum time
//     h_rise_ch1, h_rise_ch2   10-90% risetime (bonus)
//
// Pulses are negative-going. By default the threshold is applied to the
// pedestal-subtracted signal, (V - ped) <= -THR, and the crossing is taken on
// the leading edge of the main pulse (see thrRelPed / leadingEdge arguments).
// Crossing times are linearly interpolated between samples.
//
// Usage:
//   root -l -b -q
//   'process_waveforms.C("csv_files/code_test","waveform_analysis.root")' root
//   -l -b -q 'process_waveforms.C("csv_files/code_test","out.root",16.,100)'

#include <TFile.h>
#include <TH1D.h>
#include <TString.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

namespace {

const double kNoValue = -999.;

// ---------------------------------------------------------------------------
// Find the CSV file for a given channel / segment (tries several name styles)
// ---------------------------------------------------------------------------
TString FindFile(const char *dir, int ch, int seg) {
  const char *seps[] = {"-", "_"};
  const char *exts[] = {".CSV", ".csv"};
  for (auto s : seps)
    for (auto e : exts) {
      TString f = TString::Format("%s/CH%d%s%d%s", dir, ch, s, seg, e);
      if (!gSystem->AccessPathName(f))
        return f; // AccessPathName: false = exists
    }
  return "";
}

// ---------------------------------------------------------------------------
// Read one waveform: time [s] -> ns, voltage [V] -> mV
// ---------------------------------------------------------------------------
bool ReadWaveform(const TString &fname, std::vector<double> &t,
                  std::vector<double> &v) {
  t.clear();
  v.clear();
  std::ifstream in(fname.Data());
  if (!in.is_open())
    return false;
  std::string line;
  while (std::getline(in, line)) {
    double x, y;
    if (std::sscanf(line.c_str(), "%lf,%lf", &x, &y) ==
        2) { // header line is skipped
      t.push_back(x * 1e9);
      v.push_back(y * 1e3);
    }
  }
  return !t.empty();
}

// Linear interpolation of the time at which v crosses 'level' between i-1 and i
double Interp(const std::vector<double> &t, const std::vector<double> &v, int i,
              double level) {
  if (i <= 0)
    return t[0];
  double dv = v[i] - v[i - 1];
  if (dv == 0)
    return t[i];
  return t[i - 1] + (level - v[i - 1]) * (t[i] - t[i - 1]) / dv;
}

struct PulseInfo {
  double ped = kNoValue, t_thr = kNoValue, t_min = kNoValue, v_min = kNoValue;
  double amp = kNoValue, t10 = kNoValue, t90 = kNoValue, risetime = kNoValue;
  int has_pulse = 0;
};

// ---------------------------------------------------------------------------
// Analyse one negative-going PMT pulse
// ---------------------------------------------------------------------------
PulseInfo Analyse(const std::vector<double> &t, const std::vector<double> &v,
                  int nPed, double thr, bool thrRelPed, bool leadingEdge) {
  PulseInfo p;
  const int n = v.size();
  if (n == 0)
    return p;
  if (nPed > n)
    nPed = n;

  // 1. Pedestal
  double sum = 0;
  for (int i = 0; i < nPed; ++i)
    sum += v[i];
  p.ped = sum / nPed;

  // 2. Pulse minimum
  int iMin = 0;
  for (int i = 1; i < n; ++i)
    if (v[i] < v[iMin])
      iMin = i;
  p.v_min = v[iMin];
  p.t_min = t[iMin];
  p.amp = p.ped - p.v_min;

  // 3. Threshold crossing (negative pulse)
  //    thrRelPed  : level = ped - thr   (else absolute level = -thr)
  //    leadingEdge: crossing on the leading edge of the main pulse, found by
  //                 walking back from the minimum (immune to noise spikes
  //                 earlier in the trace); otherwise the very first sample
  //                 of the trace that goes below the level.
  const double thrLevel = thrRelPed ? p.ped - thr : -thr;
  int iThr = -1;
  if (leadingEdge) {
    if (v[iMin] <= thrLevel) {
      iThr = 0;
      for (int i = iMin; i > 0; --i)
        if (v[i - 1] > thrLevel) {
          iThr = i;
          break;
        }
    }
  } else {
    for (int i = 0; i < n; ++i)
      if (v[i] <= thrLevel) {
        iThr = i;
        break;
      }
  }

  if (iThr < 0) {       // no pulse above threshold
    p.t_min = kNoValue; // minimum of pure noise is meaningless
    return p;
  }
  p.has_pulse = 1;
  p.t_thr = Interp(t, v, iThr, thrLevel);

  // 4. 10% - 90% risetime: walk backwards from the minimum along the leading
  // edge
  const double l10 = p.ped - 0.10 * p.amp;
  const double l90 = p.ped - 0.90 * p.amp;
  int i90 = -1, i10 = -1;
  for (int i = iMin; i > 0; --i)
    if (v[i - 1] > l90) {
      i90 = i;
      break;
    } // v[i] <= l90 < v[i-1]
  if (i90 > 0)
    for (int i = i90; i > 0; --i)
      if (v[i - 1] > l10) {
        i10 = i;
        break;
      } // v[i] <= l10 < v[i-1]

  if (i90 > 0 && i10 > 0) {
    p.t90 = Interp(t, v, i90, l90);
    p.t10 = Interp(t, v, i10, l10);
    p.risetime = p.t90 - p.t10;
  }
  return p;
}

} // namespace

// ===========================================================================
void process_waveforms_perchannel(
    const char *dir = "csv_files/code_test",
    const char *outName = "waveform_analysis.root",
    double thr_mV = 16.,  // threshold [mV]
    int nPed = 100,       // pedestal samples
    double binW_ns = 0.4, // time-histogram bin width [ns]
    bool thrRelPed =
        true, // threshold relative to pedestal (false: absolute -thr)
    bool leadingEdge = true) // true: crossing on main-pulse leading edge
                             // false: first sample below level anywhere
{
  // ---- count segments -----------------------------------------------------
  int nSeg = 0;
  while (FindFile(dir, 1, nSeg + 1) != "")
    ++nSeg;
  if (nSeg == 0) {
    std::cerr << "No CH1 files found in " << dir << std::endl;
    return;
  }
  std::cout << "Found " << nSeg << " segments in " << dir << std::endl;

  // ---- time window from first waveform (for histogram ranges) ------------
  std::vector<double> t0, v0;
  ReadWaveform(FindFile(dir, 1, 1), t0, v0);
  const double tLo = t0.front(), tHi = t0.back();
  const int nBins = std::max(1, (int)std::lround((tHi - tLo) / binW_ns));

  // ---- output -------------------------------------------------------------
  TFile *fout = TFile::Open(outName, "RECREATE");
  if (!fout || fout->IsZombie()) {
    std::cerr << "Cannot create " << outName << std::endl;
    return;
  }

  TTree *tree = new TTree(
      "events", "PMT waveform analysis (times in ns, voltages in mV)");

  int segment;
  std::vector<double> time, w1, w2, w3;
  PulseInfo P[2];

  tree->Branch("segment", &segment, "segment/I");
  tree->Branch("time", &time);
  tree->Branch("ch1", &w1);
  tree->Branch("ch2", &w2);
  tree->Branch("ch3", &w3);
  for (int c = 0; c < 2; ++c) {
    TString s = TString::Format("_ch%d", c + 1);
    tree->Branch("ped" + s, &P[c].ped, "ped" + s + "/D");
    tree->Branch("t_thr" + s, &P[c].t_thr, "t_thr" + s + "/D");
    tree->Branch("t_min" + s, &P[c].t_min, "t_min" + s + "/D");
    tree->Branch("v_min" + s, &P[c].v_min, "v_min" + s + "/D");
    tree->Branch("amp" + s, &P[c].amp, "amp" + s + "/D");
    tree->Branch("t10" + s, &P[c].t10, "t10" + s + "/D");
    tree->Branch("t90" + s, &P[c].t90, "t90" + s + "/D");
    tree->Branch("risetime" + s, &P[c].risetime, "risetime" + s + "/D");
    tree->Branch("has_pulse" + s, &P[c].has_pulse, "has_pulse" + s + "/I");
  }

  TH1D *hThr[2], *hMin[2], *hRise[2];
  for (int c = 0; c < 2; ++c) {
    hThr[c] = new TH1D(
        Form("h_tthr_ch%d", c + 1),
        Form("CH%d threshold (%.0f mV) crossing time;t_{thr} [ns];Counts",
             c + 1, thr_mV),
        nBins, tLo, tHi);
    hMin[c] =
        new TH1D(Form("h_tmin_ch%d", c + 1),
                 Form("CH%d pulse minimum time;t_{min} [ns];Counts", c + 1),
                 nBins, tLo, tHi);
    hRise[c] =
        new TH1D(Form("h_rise_ch%d", c + 1),
                 Form("CH%d 10-90%% risetime;t_{rise} [ns];Counts", c + 1), 200,
                 0., 20.);
  }

  // ---- event loop ---------------------------------------------------------
  std::vector<double> tt;
  for (int seg = 1; seg <= nSeg; ++seg) {
    segment = seg;
    bool ok = ReadWaveform(FindFile(dir, 1, seg), time, w1);
    ok &= ReadWaveform(FindFile(dir, 2, seg), tt, w2);
    if (!ReadWaveform(FindFile(dir, 3, seg), tt, w3))
      w3.clear(); // trigger optional
    if (!ok) {
      std::cerr << "Segment " << seg << ": missing CH1/CH2 file, skipped"
                << std::endl;
      continue;
    }

    P[0] = Analyse(time, w1, nPed, thr_mV, thrRelPed, leadingEdge);
    P[1] = Analyse(time, w2, nPed, thr_mV, thrRelPed, leadingEdge);

    for (int c = 0; c < 2; ++c) {
      if (!P[c].has_pulse)
        continue;
      hThr[c]->Fill(P[c].t_thr);
      hMin[c]->Fill(P[c].t_min);
      if (P[c].risetime != kNoValue)
        hRise[c]->Fill(P[c].risetime);
    }
    tree->Fill();

    printf("seg %3d | CH1 ped %6.2f t_thr %8.2f t_min %8.2f rise %6.2f | "
           "CH2 ped %6.2f t_thr %8.2f t_min %8.2f rise %6.2f\n",
           seg, P[0].ped, P[0].t_thr, P[0].t_min, P[0].risetime, P[1].ped,
           P[1].t_thr, P[1].t_min, P[1].risetime);
  }

  fout->Write();
  fout->Close();
  std::cout << "Wrote " << outName << std::endl;
}
