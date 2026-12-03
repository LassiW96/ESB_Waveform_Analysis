// process_waveforms.C
// Processes cosmic data from R&S RTA 40044 oscilloscope (csv format) and
// creates ROOT tree. Made by Lasitha G. Welianga (lassiw@jlab.org) for MOLLER
// Trigger Scintillator cosmic testing at ESB (Nov. 2026).
//
// Reads segmented oscilloscope waveforms where each segment (cosmic event) is
// one CSV file containing all channels:
//
//     in s,C1 in V,C2 in V,C3 in V
//     -2.468E-07,3.92422E-02,2.54766E-02,3.90039E-02
//     ...
//
// The files to process are taken from the "Filename" column of INDEX.CSV
// (paths relative to the data directory, sub-directories allowed, e.g.
// C1_1000/C1_1234.CSV). Segment number = the N in <prefix>_<N>.CSV; segments
// are processed sorted by that number, so the number of segments is arbitrary.
// The trigger time of each segment is also taken from INDEX.CSV. If there is
// no INDEX.CSV, all <prefix>_<N>.CSV files in the directory are used instead
// (trig_time is then -999).
//
// CH1 = PMT1 (C1), CH2 = PMT2 (C2), CH3 = NIM trigger (C3).
//
// Output: a single ROOT file containing
//
//   TTree "events"  (one entry per segment)
//     segment                         segment number from the file name
//     trig_time                       trigger time from INDEX.CSV [s since
//     epoch], -999 if absent time, ch1, ch2, ch3             raw waveforms (ns,
//     mV)  [std::vector<double>] For CH1 and CH2 (suffix _ch1 / _ch2):
//       ped        average pedestal of first N_PED samples       [mV]
//       t_thr      threshold-crossing time                        [ns]
//       t_min      time of the pulse minimum                      [ns]
//       v_min      pulse minimum (raw)                            [mV]
//       amp        pulse amplitude = ped - v_min (positive)       [mV]
//       t10, t90   10% / 90% amplitude times on leading edge      [ns]
//       risetime   t90 - t10                                      [ns]
//       has_pulse  1 if threshold was crossed, 0 otherwise
//       charge     charge integral Q = (1/R) * integral (ped - V) dt  [pC]
//       t_int_lo, t_int_hi   integration window used for charge     [ns]
//     (quantities that cannot be computed are set to -999)
//
//   Histograms
//     h_tthr_ch1, h_tthr_ch2   threshold-crossing time
//     h_tmin_ch1, h_tmin_ch2   pulse-minimum time
//     h_rise_ch1, h_rise_ch2   10-90% risetime (bonus)
//     h_charge_ch1, h_charge_ch2  charge integral [pC]
//
// Charge integration window: the region around the pulse peak where the
// signal is beyond threshold (from the last sample above threshold before the
// peak to the first sample above threshold after it), optionally widened by
// intPre_ns / intPost_ns. mV * ns / Ohm = pC.
//
// Pulses are negative-going. By default the threshold is applied to the
// pedestal-subtracted signal, (V - ped) <= -THR, and the crossing is taken on
// the leading edge of the main pulse (see thrRelPed / leadingEdge arguments).
// Crossing times are linearly interpolated between samples.
//
// Usage:
//   root -l -b -q 'process_waveforms.C("csv_files/TS1_AT01","TS1_AT01.root")'
//   root -l -b -q
//   'process_waveforms.C("csv_files/TS1_AT01","out.root",16.,100)'
//

#include <TDatime.h>
#include <TFile.h>
#include <TH1D.h>
#include <TString.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

const double kNoValue = -999.;

// ---------------------------------------------------------------------------
// Return segment number if name looks like <prefix>_<N>.csv, else -1
// ---------------------------------------------------------------------------
int SegmentFromName(const TString &name) {
  if (!name.EndsWith(".csv", TString::kIgnoreCase))
    return -1;
  Ssiz_t u = name.Last('_');
  Ssiz_t d = name.Last('.');
  if (u == kNPOS || d <= u + 1)
    return -1;
  TString num = name(u + 1, d - u - 1);
  if (!num.IsDigit())
    return -1;
  return num.Atoi();
}

// ---------------------------------------------------------------------------
// List all segment files in a directory, sorted by segment number
// ---------------------------------------------------------------------------
std::vector<std::pair<int, TString>> ListSegments(const char *dir) {
  std::vector<std::pair<int, TString>> files;
  void *dh = gSystem->OpenDirectory(dir);
  if (!dh)
    return files;
  while (const char *e = gSystem->GetDirEntry(dh)) {
    TString name(e);
    int seg = SegmentFromName(name);
    if (seg >= 0)
      files.emplace_back(seg, name);
  }
  gSystem->FreeDirectory(dh);
  std::sort(files.begin(), files.end(),
            [](const std::pair<int, TString> &a,
               const std::pair<int, TString> &b) { return a.first < b.first; });
  return files;
}

// Split a CSV line, stripping '\r'
std::vector<std::string> SplitCSV(std::string line) {
  line.erase(std::remove(line.begin(), line.end(), '\r'), line.end());
  std::vector<std::string> out;
  std::stringstream ss(line);
  std::string item;
  while (std::getline(ss, item, ','))
    out.push_back(item);
  return out;
}

// ---------------------------------------------------------------------------
// List the segment files named in the "Filename" column (5th column) of
// INDEX.CSV, sorted by segment number. The filename may include a
// sub-directory relative to 'dir' (e.g. "C1_1000/C1_1234.CSV"); the segment
// number is taken from the file's base name (<prefix>_<N>.CSV). Rows whose
// file does not exist are skipped with a warning. Returns an empty list if
// INDEX.CSV is missing/empty (the caller then falls back to ListSegments).
// ---------------------------------------------------------------------------
std::vector<std::pair<int, TString>> ListSegmentsFromIndex(const char *dir) {
  std::vector<std::pair<int, TString>> files;
  TString iname = TString::Format("%s/INDEX.CSV", dir);
  if (gSystem->AccessPathName(iname))
    iname = TString::Format("%s/index.csv", dir);
  std::ifstream in(iname.Data());
  if (!in.is_open())
    return files;

  std::string line;
  std::getline(in, line); // header
  int row = 0, nMissing = 0;
  while (std::getline(in, line)) {
    auto c = SplitCSV(line);
    if (c.size() < 5)
      continue;
    std::string fn = c[4];
    // trim whitespace, use '/' as separator
    fn.erase(0, fn.find_first_not_of(" \t"));
    fn.erase(fn.find_last_not_of(" \t") + 1);
    std::replace(fn.begin(), fn.end(), '\\', '/');
    if (fn.empty())
      continue;

    TString name(fn.c_str());
    if (gSystem->AccessPathName(TString::Format("%s/%s", dir, name.Data()))) {
      if (nMissing++ < 5)
        std::cerr << "INDEX.CSV: file not found, skipped: " << name
                  << std::endl;
      ++row;
      continue;
    }
    int seg = SegmentFromName(TString(gSystem->BaseName(name)));
    if (seg < 0)
      seg = row; // base name has no _<N>: use the row number
    files.emplace_back(seg, name);
    ++row;
  }
  if (nMissing > 5)
    std::cerr << "INDEX.CSV: ... " << nMissing << " files missing in total"
              << std::endl;
  std::sort(files.begin(), files.end(),
            [](const std::pair<int, TString> &a,
               const std::pair<int, TString> &b) { return a.first < b.first; });
  return files;
}

// ---------------------------------------------------------------------------
// Read INDEX.CSV:  Number,Date,Time,Thousandths in ms,Filename
// Returns map filename -> trigger time [s since epoch, local time]
// ---------------------------------------------------------------------------
std::map<std::string, double> ReadIndex(const char *dir) {
  std::map<std::string, double> idx;
  TString fname = TString::Format("%s/INDEX.CSV", dir);
  if (gSystem->AccessPathName(fname))
    fname = TString::Format("%s/index.csv", dir);
  std::ifstream in(fname.Data());
  if (!in.is_open())
    return idx;
  std::string line;
  std::getline(in, line); // header
  while (std::getline(in, line)) {
    auto c = SplitCSV(line);
    if (c.size() < 5)
      continue;
    TDatime dt((c[1] + " " + c[2]).c_str()); // "YYYY-MM-DD HH:MM:SS"
    idx[c[4]] = dt.Convert() + std::atof(c[3].c_str());
  }
  return idx;
}

// ---------------------------------------------------------------------------
// Read one segment file: time [s] -> ns, voltages [V] -> mV.
// Column for channel n is found from the header ("Cn in V"); falls back to
// column n if the header cannot be interpreted.
// ---------------------------------------------------------------------------
bool ReadSegment(const TString &fname, std::vector<double> &t,
                 std::vector<double> (&v)[3]) {
  t.clear();
  for (auto &w : v)
    w.clear();
  std::ifstream in(fname.Data());
  if (!in.is_open())
    return false;

  int col[3] = {1, 2, 3};
  std::string line;
  if (!std::getline(in, line))
    return false;
  auto hdr = SplitCSV(line);
  for (size_t i = 1; i < hdr.size(); ++i)
    for (int c = 0; c < 3; ++c)
      if (hdr[i].find(Form("C%d ", c + 1)) == 0)
        col[c] = i;
  const int nCol = 1 + *std::max_element(col, col + 3);

  while (std::getline(in, line)) {
    auto f = SplitCSV(line);
    if ((int)f.size() < nCol)
      continue;
    char *end;
    double x = std::strtod(f[0].c_str(), &end);
    if (end == f[0].c_str())
      continue; // non-numeric line
    t.push_back(x * 1e9);
    for (int c = 0; c < 3; ++c)
      v[c].push_back(std::atof(f[col[c]].c_str()) * 1e3);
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
  double charge = kNoValue, t_int_lo = kNoValue, t_int_hi = kNoValue;
  int has_pulse = 0;
};

struct IntegrationCfg {
  double pre_ns =
      0.; // extend window before the leading-edge threshold crossing [ns]
  double post_ns =
      0.; // extend window after the trailing-edge threshold crossing [ns]
  double R_ohm = 50.; // input impedance [Ohm]
};

// ---------------------------------------------------------------------------
// Analyse one negative-going PMT pulse
// ---------------------------------------------------------------------------
PulseInfo Analyse(const std::vector<double> &t, const std::vector<double> &v,
                  int nPed, double thr, bool thrRelPed, bool leadingEdge,
                  const IntegrationCfg &ic, bool cut) {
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

  // Optional 2*threshold cut: the pulse must also reach 2*thr
  if (iThr >= 0 && cut) {
    const double cutLevel = thrRelPed ? p.ped - 2. * thr : -2. * thr;
    if (v[iMin] > cutLevel)
      iThr = -1;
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

  // 5. Charge integral Q = (1/R) * integral of (ped - V) dt  over the pulse.
  //    Window: from the last sample above threshold before the peak to the
  //    first sample above threshold after the peak (i.e. the region where
  //    the pulse is beyond threshold, including the bracketing samples),
  //    optionally extended by pre_ns / post_ns.
  //    Units: mV * ns / Ohm = pC.  Positive for negative-going pulses.
  int iLo = iMin, iHi = iMin;
  while (iLo > 0 && v[iLo] <= thrLevel)
    --iLo;
  while (iHi < n - 1 && v[iHi] <= thrLevel)
    ++iHi;
  const double tLoInt = t[iLo] - ic.pre_ns, tHiInt = t[iHi] + ic.post_ns;
  while (iLo > 0 && t[iLo - 1] >= tLoInt)
    --iLo;
  while (iHi < n - 1 && t[iHi + 1] <= tHiInt)
    ++iHi;

  double integral = 0; // trapezoidal rule
  for (int i = iLo; i < iHi; ++i)
    integral += 0.5 * ((p.ped - v[i]) + (p.ped - v[i + 1])) * (t[i + 1] - t[i]);
  p.charge = integral / ic.R_ohm;
  p.t_int_lo = t[iLo];
  p.t_int_hi = t[iHi];

  return p;
}

} // namespace

// ===========================================================================
void process_waveforms(
    const char *dir = "csv_files/TS1_AT1",
    const char *outName = "waveform_analysis.root",
    double thr_mV = 16.,  // threshold [mV]
    bool cut = false,     // true: has_pulse only if pulse crosses 2*threshold
    int nPed = 100,       // pedestal samples
    double binW_ns = 0.4, // time-histogram bin width [ns]
    bool thrRelPed =
        true, // threshold relative to pedestal (false: absolute -thr)
    bool leadingEdge = true, // true: crossing on main-pulse leading edge
                             // false: first sample below level anywhere
    bool verbose = false,    // print per-segment results
    double qMax_pC = 0.,    // charge-histogram upper edge [pC] (<=0: automatic)
    int qBins = 100,        // charge-histogram bins
    double intPre_ns = 0.,  // extend integration window before pulse [ns]
    double intPost_ns = 0., // extend integration window after pulse [ns]
    double R_ohm = 50.      // input impedance [Ohm]
) {
  IntegrationCfg ic;
  ic.pre_ns = intPre_ns;
  ic.post_ns = intPost_ns;
  ic.R_ohm = R_ohm;
  // ---- find segment files -------------------------------------------------
  // The file list comes from the Filename column of INDEX.CSV; if there is no
  // usable INDEX.CSV, fall back to scanning the directory for <prefix>_<N>.CSV
  auto files = ListSegmentsFromIndex(dir);
  if (files.empty()) {
    std::cout << "No usable INDEX.CSV in " << dir
              << ", scanning directory for <prefix>_<N>.CSV" << std::endl;
    files = ListSegments(dir);
  }
  if (files.empty()) {
    std::cerr << "No segment files found in " << dir << std::endl;
    return;
  }
  std::cout << "Found " << files.size() << " segment files in " << dir
            << " (segments " << files.front().first << " - "
            << files.back().first << ")" << std::endl;

  auto index = ReadIndex(dir);
  if (!index.empty())
    std::cout << "Read " << index.size() << " timestamps from INDEX.CSV"
              << std::endl;

  // ---- time window from first waveform (for histogram ranges) ------------
  std::vector<double> time, w[3];
  if (!ReadSegment(TString::Format("%s/%s", dir, files.front().second.Data()),
                   time, w)) {
    std::cerr << "Cannot read " << files.front().second << std::endl;
    return;
  }
  const double tLo = time.front(), tHi = time.back();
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
  double trig_time;
  PulseInfo P[2];

  tree->Branch("segment", &segment, "segment/I");
  tree->Branch("trig_time", &trig_time, "trig_time/D");
  tree->Branch("time", &time);
  tree->Branch("ch1", &w[0]);
  tree->Branch("ch2", &w[1]);
  tree->Branch("ch3", &w[2]);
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
    tree->Branch("charge" + s, &P[c].charge, "charge" + s + "/D");
    tree->Branch("t_int_lo" + s, &P[c].t_int_lo, "t_int_lo" + s + "/D");
    tree->Branch("t_int_hi" + s, &P[c].t_int_hi, "t_int_hi" + s + "/D");
  }

  TH1D *hThr[2], *hMin[2], *hRise[2], *hAmp[2];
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
                 Form("CH%d 10-90%% risetime;t_{rise} [ns];Counts", c + 1), 100,
                 0., 50.);
    hAmp[c] =
        new TH1D(Form("h_amp_ch%d", c + 1),
                 Form("CH%d pulse amplitude;Amplitude [mV];Counts", c + 1), 100,
                 0., 2000.);
  }

  // ---- event loop ---------------------------------------------------------
  int nGood = 0, nPulse[2] = {0, 0};
  std::vector<double> charges[2]; // filled into histograms after the loop
  for (const auto &f : files) {
    segment = f.first;
    if (!ReadSegment(TString::Format("%s/%s", dir, f.second.Data()), time, w)) {
      std::cerr << "Cannot read " << f.second << ", skipped" << std::endl;
      continue;
    }
    auto it = index.find(f.second.Data());
    trig_time = (it != index.end()) ? it->second : kNoValue;

    for (int c = 0; c < 2; ++c) {
      P[c] = Analyse(time, w[c], nPed, thr_mV, thrRelPed, leadingEdge, ic, cut);
      if (!P[c].has_pulse)
        continue;
      ++nPulse[c];
      hThr[c]->Fill(P[c].t_thr);
      hMin[c]->Fill(P[c].t_min);
      hAmp[c]->Fill(P[c].amp);
      if (P[c].risetime != kNoValue)
        hRise[c]->Fill(P[c].risetime);
      charges[c].push_back(P[c].charge);
    }
    tree->Fill();
    ++nGood;

    if (verbose)
      printf("seg %4d | CH1 ped %6.2f t_thr %8.2f t_min %8.2f rise %6.2f Q "
             "%8.2f | "
             "CH2 ped %6.2f t_thr %8.2f t_min %8.2f rise %6.2f Q %8.2f\n",
             segment, P[0].ped, P[0].t_thr, P[0].t_min, P[0].risetime,
             P[0].charge, P[1].ped, P[1].t_thr, P[1].t_min, P[1].risetime,
             P[1].charge);
  }

  // ---- charge histograms (range chosen after seeing all events if automatic)
  double qHi = qMax_pC;
  if (qHi <= 0) {
    for (auto &q : charges)
      for (double x : q)
        qHi = std::max(qHi, x);
    qHi = (qHi > 0) ? 1.1 * qHi : 1.;
  }
  for (int c = 0; c < 2; ++c) {
    fout->cd();
    TH1D *hQ =
        new TH1D(Form("h_charge_ch%d", c + 1),
                 Form("CH%d charge integral (R = %.0f #Omega);Q [pC];Counts",
                      c + 1, R_ohm),
                 qBins, 0., qHi);
    for (double x : charges[c])
      hQ->Fill(x);
  }

  fout->Write();
  fout->Close();
  std::cout << "Processed " << nGood
            << " segments; pulses above threshold: CH1 " << nPulse[0]
            << ", CH2 " << nPulse[1] << std::endl;
  if (cut)
    std::cout << "2*threshold cut applied (" << 2. * thr_mV << " mV)"
              << std::endl;
  if (nGood > 0)
    for (int c = 0; c < 2; ++c)
      printf("CH%d: detected pulses / triggers = %d / %d = %.2f %%\n", c + 1,
             nPulse[c], nGood, 100. * nPulse[c] / nGood);
  std::cout << "Wrote " << outName << std::endl;
}
