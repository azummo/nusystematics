#ifndef NUSYST_APP_CAF_POT_HH_SEEN
#define NUSYST_APP_CAF_POT_HH_SEEN

// POT normalization for CAFs made from gevgen runs on a point target with a TH1D flux.
//
// gevgen (GENIE v2.12, src/Apps/gEvGen.cxx) clones the flux histogram as is and draws
// neutrino energies with TH1::GetRandom (bin chosen by content, energy uniform within the
// bin), then accepts interactions in proportion to the total cross section. So the expected
// number of events per POT for a detector holding N_t nuclei of each target t is
//
//   R = sum_t N_t * sum_bins Phi_b * <sigma_t>_b
//
// where Phi_b is the bin content (nu / m^2 / POT, *per bin*: the DUNE TDR flux files from
// arXiv:2103.04797 have variable bins and per-bin contents), and <sigma_t>_b is the total
// cross section for the event generator list, averaged over the bin. Each generated event
// then corresponds to 1/R POT.
//
// N_t = M * f_t / m_t, with M the detector mass the file represents (default 1.13 kt: the
// LAr inside CAFAna's FD fiducial box, which CAFAna scales to 40 kt with pot_fd = 40/1.13),
// f_t the target mass fraction (gevgen -t syntax) and m_t the nucleus mass.

#include "Conventions/Units.h"
#include "EVGDrivers/GEVGDriver.h"
#include "Interaction/InitialState.h"
#include "PDG/PDGLibrary.h"
#include "Utils/AppInit.h"

#include "TDatabasePDG.h"
#include "TFile.h"
#include "TH1.h"
#include "TLorentzVector.h"
#include "TParticlePDG.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace cafpot {

struct TargetFraction {
  int pdg;
  double frac; // mass fraction
};

// "1000180400" or "1000080160[0.888],1000010010[0.112]" (same as gevgen -t)
inline std::vector<TargetFraction> ParseTargets(std::string const &spec) {
  std::vector<TargetFraction> out;
  std::stringstream ss(spec);
  std::string item;
  while (std::getline(ss, item, ',')) {
    if (item.empty())
      continue;
    TargetFraction t;
    size_t lb = item.find('[');
    if (lb == std::string::npos) {
      t.pdg = std::atoi(item.c_str());
      t.frac = 1.;
    } else {
      size_t rb = item.find(']', lb);
      if (rb == std::string::npos) {
        std::printf("[ERROR]: bad target spec '%s'\n", item.c_str());
        std::exit(1);
      }
      t.pdg = std::atoi(item.substr(0, lb).c_str());
      t.frac = std::atof(item.substr(lb + 1, rb - lb - 1).c_str());
    }
    out.push_back(t);
  }
  if (out.empty()) {
    std::printf("[ERROR]: empty target spec\n");
    std::exit(1);
  }
  double sum = 0.;
  for (auto const &t : out)
    sum += t.frac;
  if (std::fabs(sum - 1.) > 0.01)
    std::printf("[WARN]: target mass fractions sum to %g; normalizing to 1\n", sum);
  for (auto &t : out)
    t.frac /= sum;
  return out;
}

// "file.root,hist" (same as gevgen -f)
inline std::pair<std::string, std::string> SplitFluxSpec(std::string const &spec) {
  size_t c = spec.find(',');
  if (c == std::string::npos || c == 0 || c + 1 >= spec.size()) {
    std::printf("[ERROR]: --flux must be 'file.root,histogram' (as for gevgen -f), got '%s'\n",
                spec.c_str());
    std::exit(1);
  }
  return std::make_pair(spec.substr(0, c), spec.substr(c + 1));
}

// Flux flavour from the DUNE TDR flux histogram name; 0 if not recognized
inline int FluxPdgFromHistName(std::string const &h) {
  if (h == "numu_flux") return 14;
  if (h == "numubar_flux") return -14;
  if (h == "nue_flux") return 12;
  if (h == "nuebar_flux") return -12;
  if (h == "nutau_flux") return 16;
  if (h == "nutaubar_flux") return -16;
  return 0;
}

// Nucleus mass in grams
inline double NucleusMassGrams(int pdg) {
  TParticlePDG *p = genie::PDGLibrary::Instance()->Find(pdg);
  double m_GeV = 0.;
  if (p) {
    m_GeV = p->Mass();
  } else {
    int A = (pdg / 10) % 1000; // 10LZZZAAAI
    std::printf("[WARN]: target %d not in the GENIE PDG table; using A*u with A=%d\n", pdg, A);
    m_GeV = A * 0.9314941;
  }
  return m_GeV * 1.78266192e-24; // 1 GeV/c^2 = 1.78266192e-24 g
}

// Expected events per POT for the given flux histogram, probe and targets. Loads the spline
// file into GENIE's XSecSplineList (required, so no slow on-the-fly calculation).
inline double EventsPerPOT(std::string const &fluxSpec, std::string const &xsecFile,
                           std::string const &evgenList, int probe,
                           std::vector<TargetFraction> const &targets, double fvMassKt,
                           double emin, double emax, int nsub = 10) {

  std::pair<std::string, std::string> fs = SplitFluxSpec(fluxSpec);
  TFile ff(fs.first.c_str(), "READ");
  if (ff.IsZombie()) {
    std::printf("[ERROR]: cannot open flux file %s\n", fs.first.c_str());
    std::exit(1);
  }
  TH1 *hflux = dynamic_cast<TH1 *>(ff.Get(fs.second.c_str()));
  if (!hflux) {
    std::printf("[ERROR]: no TH1 '%s' in %s\n", fs.second.c_str(), fs.first.c_str());
    std::exit(1);
  }

  genie::utils::app_init::XSecTable(xsecFile, true);

  double const massGrams = fvMassKt * 1e9;
  double rate = 0.;

  std::printf("[POT]: flux %s, probe %d, event generator list %s, mass %g kt, E range [%g, %g] GeV\n",
              fluxSpec.c_str(), probe, evgenList.c_str(), fvMassKt, emin, emax);

  for (auto const &t : targets) {
    genie::GEVGDriver driver;
    driver.SetEventGeneratorList(evgenList);
    driver.Configure(genie::InitialState(t.pdg, probe));
    driver.UseSplines();

    double const nNuclei = massGrams * t.frac / NucleusMassGrams(t.pdg);

    double sumPhiSigma = 0.; // m^2 * (nu/m^2/POT) = per POT per nucleus
    double sumPhi = 0.;
    for (int ib = 1; ib <= hflux->GetNbinsX(); ++ib) {
      double lo = hflux->GetBinLowEdge(ib);
      double w = hflux->GetBinWidth(ib);
      // gevgen zeroes bins with (lo + w > emax || lo < emin)
      if (lo + w > emax || lo < emin)
        continue;
      double phi = hflux->GetBinContent(ib);
      if (phi <= 0.)
        continue;
      double xs = 0.;
      for (int is = 0; is < nsub; ++is) {
        double e = lo + (is + 0.5) * w / nsub;
        TLorentzVector p4(0., 0., e, e);
        xs += driver.XSecSum(p4);
      }
      xs /= nsub;
      sumPhiSigma += phi * xs / genie::units::m2;
      sumPhi += phi;
    }

    double r = nNuclei * sumPhiSigma;
    std::printf("[POT]:   target %d mass fraction %.4f: %.6e nuclei, flux %.6e /m2/POT, "
                "<sigma> %.6e cm2, %.6e events/POT\n",
                t.pdg, t.frac, nNuclei, sumPhi,
                (sumPhi > 0. ? sumPhiSigma / sumPhi * 1e4 : 0.), r);
    rate += r;
  }

  std::printf("[POT]: total %.6e events/POT -> %.6e POT per event\n", rate,
              (rate > 0. ? 1. / rate : 0.));
  if (!(rate > 0.)) {
    std::printf("[ERROR]: zero event rate; check the flux histogram and targets\n");
    std::exit(1);
  }
  return rate;
}

} // namespace cafpot

#endif
