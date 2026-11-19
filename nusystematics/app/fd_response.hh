#ifndef NUSYST_APP_FD_RESPONSE_HH_SEEN
#define NUSYST_APP_FD_RESPONSE_HH_SEEN

// FD reco block for generator-level CAFs, in the format the DUNE TDR CAFAna reads:
//   cvnnue, cvnnumu, Ev_reco_nue/numu, RecoLepEnNue/Numu, RecoHadEnNue/Numu, eReco*, eDep*
//
// Two modes:
//   truth   : perfect detector. CC nue/nuebar pass the nue selection, CC numu/numubar pass the
//             numu selection, everything else (NC, nutau) fails both. Reco energies are true.
//   library : the reco of a random DUNE TDR v4 FD CAF event from the same cell of
//             (horn, interacting flavour, CC/NC, GENIE mode group, true-Ev bin, true-y bin)
//             is transferred. The CVN scores are copied. The reco energies are scaled by
//             Ev / Ev_library (both events are in the same Ev and y bins, so their lepton and
//             hadronic fractions are close). Scaling the lepton and hadronic parts separately by
//             their own true values was tried and biases Ev_reco high by ~8% for numu CC,
//             because the per-event reco/true ratio has a long tail when the true hadronic
//             (or lepton) energy is small.
//             The per-particle eReco_k / eDep_k share the library event's sum(eReco) and
//             sum(eDep) (times Ev / Ev_library) over this event's particles, in proportion to
//             their true energies e_k (again avoiding per-event ratios with small denominators).
//             The library is the `fd_response` tree made by lblpwgtools
//             analysis/make_fd_response.C.
//
// The TDR CAFAna selections (CAFAna/Cuts/AnaCuts.h):
//   nue : cvnnue > 0.85 && cvnnumu < 0.5
//   numu: cvnnumu > 0.5 && cvnnue < 0.85

#include "CAF.h"

#include "TFile.h"
#include "TRandom3.h"
#include "TTree.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <unordered_map>
#include <vector>

namespace fdresp {

// GENIE ScatteringType_t -> group: 0 QE, 1 MEC, 2 RES, 3 DIS, 4 COH, 5 other
inline int ModeGroup(int genieMode) {
  switch (genieMode) {
  case 1: return 0;
  case 10: return 1;
  case 4: return 2;
  case 3: return 3;
  case 5: return 4;
  default: return 5;
  }
}
static const int kAny = 7; // wildcard for the mode group or the y bin

// 0.25 GeV bins up to 10 GeV, 1 GeV bins up to 20 GeV, then one bin
inline int EBin(double E) {
  if (E < 0.)
    return 0;
  if (E < 10.)
    return int(E / 0.25);
  if (E < 20.)
    return 40 + int(E - 10.);
  return 50;
}
static const int kNEBins = 51;

// y = 1 - LepE/Ev in 5 bins (for NC, LepE is the outgoing neutrino: y is the visible fraction)
inline int YBin(double Ev, double LepE) {
  if (!(Ev > 0.))
    return 0;
  double y = 1. - LepE / Ev;
  if (y < 0.)
    y = 0.;
  int b = int(y * 5.);
  return (b > 4 ? 4 : b);
}

inline int FlavIndex(int pdg) {
  switch (pdg) {
  case 12: return 0;
  case -12: return 1;
  case 14: return 2;
  case -14: return 3;
  case 16: return 4;
  case -16: return 5;
  default: return -1;
  }
}

inline long CellKey(int isFHC, int flav, int isCC, int mgroup, int ebin, int ybin) {
  return (((((long(isFHC != 0) * 8 + flav) * 2 + (isCC != 0)) * 8 + mgroup) * 64 + ebin) * 8) +
         ybin;
}

struct Entry {
  float Ev, LepE, cvnnue, cvnnumu;
  float RecoLepEnNue, RecoHadEnNue, RecoLepEnNumu, RecoHadEnNumu;
  float Ev_reco_nue, Ev_reco_numu;
  float sumE, sumEReco, sumEDep;
};

class FDResponse {
public:
  enum Mode { kTruth, kLibrary };

  FDResponse(Mode m, std::string const &responseFile = "") : fMode(m) {
    if (fMode == kLibrary)
      Load(responseFile);
  }

  // genieMode: GENIE ScatteringType_t of the event (caf.mode holds the simb code)
  void Fill(CAF &caf, int genieMode, TRandom3 &rng) {
    if (fMode == kTruth)
      FillTruth(caf);
    else
      FillLibrary(caf, genieMode, rng);
  }

  void PrintStats() const {
    if (fMode == kTruth) {
      std::printf("[RECO]: truth mode, %ld events\n", fNTruth);
      return;
    }
    std::printf("[RECO]: library mode: %ld exact cell, %ld without y bin, %ld without mode, "
                "%ld widened Ev bin, %ld no match (left unselected)\n",
                fNExact, fNNoY, fNNoMode, fNWidened, fNFailed);
  }

private:
  Mode fMode;
  std::vector<Entry> fEntries;
  std::unordered_map<long, std::vector<int>> fCells;
  long fNTruth = 0, fNExact = 0, fNNoY = 0, fNNoMode = 0, fNWidened = 0, fNFailed = 0;

  static void ScaleParticles(CAF &caf, double rReco, double rDep) {
    caf.eRecoP = caf.eP * rReco;
    caf.eRecoN = caf.eN * rReco;
    caf.eRecoPip = caf.ePip * rReco;
    caf.eRecoPim = caf.ePim * rReco;
    caf.eRecoPi0 = caf.ePi0 * rReco;
    caf.eRecoOther = caf.eOther * rReco;
    caf.eDepP = caf.eP * rDep;
    caf.eDepN = caf.eN * rDep;
    caf.eDepPip = caf.ePip * rDep;
    caf.eDepPim = caf.ePim * rDep;
    caf.eDepPi0 = caf.ePi0 * rDep;
    caf.eDepOther = caf.eOther * rDep;
  }

  void FillTruth(CAF &caf) {
    ++fNTruth;
    int apdg = std::abs(caf.neutrinoPDG);
    bool cc = (caf.isCC == 1);
    caf.cvnnue = (cc && apdg == 12) ? 1. : 0.;
    caf.cvnnumu = (cc && apdg == 14) ? 1. : 0.;
    caf.RecoLepEnNue = caf.RecoLepEnNumu = (cc ? caf.LepE : 0.);
    caf.RecoHadEnNue = caf.RecoHadEnNumu = caf.Ev - caf.LepE;
    caf.Ev_reco_nue = caf.RecoLepEnNue + caf.RecoHadEnNue;
    caf.Ev_reco_numu = caf.RecoLepEnNumu + caf.RecoHadEnNumu;
    ScaleParticles(caf, 1., 1.);
  }

  void Load(std::string const &fname) {
    if (fname.empty()) {
      std::printf("[ERROR]: --reco library needs --response <file.root>\n");
      std::exit(1);
    }
    TFile f(fname.c_str(), "READ");
    TTree *t = (f.IsZombie() ? nullptr : (TTree *)f.Get("fd_response"));
    if (!t) {
      std::printf("[ERROR]: no fd_response tree in %s\n", fname.c_str());
      std::exit(1);
    }
    int isFHC, nuPDG, isCC, gmode;
    Entry e;
    t->SetBranchAddress("isFHC", &isFHC);
    t->SetBranchAddress("nuPDG", &nuPDG);
    t->SetBranchAddress("isCC", &isCC);
    t->SetBranchAddress("gmode", &gmode);
    t->SetBranchAddress("Ev", &e.Ev);
    t->SetBranchAddress("LepE", &e.LepE);
    t->SetBranchAddress("cvnnue", &e.cvnnue);
    t->SetBranchAddress("cvnnumu", &e.cvnnumu);
    t->SetBranchAddress("RecoLepEnNue", &e.RecoLepEnNue);
    t->SetBranchAddress("RecoHadEnNue", &e.RecoHadEnNue);
    t->SetBranchAddress("RecoLepEnNumu", &e.RecoLepEnNumu);
    t->SetBranchAddress("RecoHadEnNumu", &e.RecoHadEnNumu);
    // In the TDR CAFs Ev_reco_* is not always RecoLep + RecoHad (both parts can be 0 with a valid
    // Ev_reco), so it must come from the library itself. Libraries made before this was added
    // would give Ev_reco = 0 for those events, so refuse them.
    if (!t->GetBranch("Ev_reco_nue") || !t->GetBranch("Ev_reco_numu")) {
      std::printf("[ERROR]: %s has no Ev_reco_nue/Ev_reco_numu branches; rebuild it with the "
                  "current make_fd_response.C\n", fname.c_str());
      std::exit(1);
    }
    t->SetBranchAddress("Ev_reco_nue", &e.Ev_reco_nue);
    t->SetBranchAddress("Ev_reco_numu", &e.Ev_reco_numu);
    t->SetBranchAddress("sumE", &e.sumE);
    t->SetBranchAddress("sumEReco", &e.sumEReco);
    t->SetBranchAddress("sumEDep", &e.sumEDep);

    long n = t->GetEntries();
    fEntries.reserve(n);
    for (long i = 0; i < n; ++i) {
      t->GetEntry(i);
      int flav = FlavIndex(nuPDG);
      if (flav < 0 || !(e.Ev > 0.))
        continue;
      int idx = int(fEntries.size());
      fEntries.push_back(e);
      int eb = EBin(e.Ev), yb = YBin(e.Ev, e.LepE), mg = ModeGroup(gmode);
      fCells[CellKey(isFHC, flav, isCC, mg, eb, yb)].push_back(idx);
      fCells[CellKey(isFHC, flav, isCC, mg, eb, kAny)].push_back(idx);
      fCells[CellKey(isFHC, flav, isCC, kAny, eb, kAny)].push_back(idx);
    }
    std::printf("[RECO]: loaded %zu library events in %zu cells from %s\n", fEntries.size(),
                fCells.size(), fname.c_str());
  }

  int Pick(long key, TRandom3 &rng) const {
    auto it = fCells.find(key);
    if (it == fCells.end() || it->second.empty())
      return -1;
    return it->second[rng.Integer(it->second.size())];
  }

  void FillLibrary(CAF &caf, int genieMode, TRandom3 &rng) {
    int flav = FlavIndex(caf.neutrinoPDG);
    bool cc = (caf.isCC == 1);
    int eb = EBin(caf.Ev), yb = YBin(caf.Ev, caf.LepE), mg = ModeGroup(genieMode);
    int idx = -1;
    if (flav >= 0) {
      if ((idx = Pick(CellKey(caf.isFHC, flav, cc, mg, eb, yb), rng)) >= 0) {
        ++fNExact;
      } else if ((idx = Pick(CellKey(caf.isFHC, flav, cc, mg, eb, kAny), rng)) >= 0) {
        ++fNNoY;
      } else if ((idx = Pick(CellKey(caf.isFHC, flav, cc, kAny, eb, kAny), rng)) >= 0) {
        ++fNNoMode;
      } else {
        for (int d = 1; d <= 4 && idx < 0; ++d) {
          int lo = eb - d, hi = eb + d;
          int first = (rng.Rndm() < 0.5) ? lo : hi;
          int second = (first == lo) ? hi : lo;
          if (first >= 0 && first < kNEBins)
            idx = Pick(CellKey(caf.isFHC, flav, cc, kAny, first, kAny), rng);
          if (idx < 0 && second >= 0 && second < kNEBins)
            idx = Pick(CellKey(caf.isFHC, flav, cc, kAny, second, kAny), rng);
        }
        if (idx >= 0)
          ++fNWidened;
      }
    }

    if (idx < 0) {
      ++fNFailed;
      // fails both selections (setToBS left cvn = -4); keep true energies for completeness
      caf.RecoLepEnNue = caf.RecoLepEnNumu = (cc ? caf.LepE : 0.);
      caf.RecoHadEnNue = caf.RecoHadEnNumu = caf.Ev - caf.LepE;
      caf.Ev_reco_nue = caf.Ev_reco_numu = caf.Ev;
      ScaleParticles(caf, 1., 1.);
      return;
    }

    Entry const &e = fEntries[idx];
    caf.cvnnue = e.cvnnue;
    caf.cvnnumu = e.cvnnumu;

    double f = caf.Ev / e.Ev;
    caf.RecoLepEnNue = f * e.RecoLepEnNue;
    caf.RecoHadEnNue = f * e.RecoHadEnNue;
    caf.RecoLepEnNumu = f * e.RecoLepEnNumu;
    caf.RecoHadEnNumu = f * e.RecoHadEnNumu;
    caf.Ev_reco_nue = f * e.Ev_reco_nue;
    caf.Ev_reco_numu = f * e.Ev_reco_numu;

    // per-particle reco/deposited energies: the library event's totals (scaled by f), shared
    // over this event's particles in proportion to their true energies
    double totReco = f * e.sumEReco, totDep = f * e.sumEDep;
    double sumTrue = caf.eP + caf.eN + caf.ePip + caf.ePim + caf.ePi0 + caf.eOther;
    if (sumTrue > 1e-6) {
      ScaleParticles(caf, totReco / sumTrue, totDep / sumTrue);
    } else {
      ScaleParticles(caf, 0., 0.);
      caf.eRecoOther = totReco;
      caf.eDepOther = totDep;
    }
  }
};

} // namespace fdresp

#endif
