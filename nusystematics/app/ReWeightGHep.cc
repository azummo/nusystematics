#include "nusystematics/app/response_helper.hh"

#include "nusystematics/utility/GENIEUtils.hh"
#include "nusystematics/utility/enumclass2int.hh"

#include "EVGCore/EventRecord.h"
#include "GHEP/GHepUtils.h"
#include "Messenger/Messenger.h"
#include "Ntuple/NtpMCEventRecord.h"

#include "systematicstools/interface/types.hh"
#include "systematicstools/interface/EventResponse_product.hh"
#include "systematicstools/interpreters/ParamHeaderHelper.hh"
#include "systematicstools/utility/md5.hh"

#include "TTree.h"

#include "TFile.h"
#include "TTree.h"

#include <iostream>

using namespace fhicl;
using namespace systtools;
using namespace nusyst;

int main(int argc, char const *argv[]) {

  if ((argc == 2) &&
      ((std::string("--help") == argv[1]) || (std::string("-?") == argv[1]))) {
    std::cout << "[USAGE]: " << argv[0]
              << " <syst configuration fhicl> <GHEP file> <output file> [NMax] [Verbose = "
                 "true/false]"
              << std::endl;
    return 0;
  }

  if (argc < 4) {
    std::cout << "[ERROR]: Expected to be passed 3 parameters." << std::endl;
    std::cout << "[USAGE]: " << argv[0]
              << " <syst configuration fhicl> <GHEP file> <output file> [NMax] [Verbose = "
                 "true/false]"
              << std::endl;
    return 1;
  }

  size_t NMax = std::numeric_limits<size_t>::max();
  if (argc >= 5) {
    NMax = (size_t) atoi(argv[4]);
  }

  size_t verbose = false;
  if (argc >= 6) {
    verbose = (bool) atoi(argv[5]);
  }

  size_t NStart = 0;
  if (argc >= 7) {
    std::cout << "Setting NStart = " << atoi(argv[6]) << std::endl;
    NStart = (size_t) atoi(argv[6]);
  }

  response_helper nrh(argv[1]);
  std::cout << "[INFO]: Loaded parameters: " << std::endl
            << nrh.GetHeaderInfo() << std::endl;

  TFile *f = TFile::Open(argv[2]);
  if (!f || !f->IsOpen()) {
    std::cout << "[ERROR]: Failed to open " << argv[2] << " for reading."
              << std::endl;
    return 2;
  }

  // Set up the output file and tree
  TFile *output = TFile::Open(argv[3], "RECREATE");
  if (!output || !output->IsOpen()) {
    std::cout << "[ERROR]: Failed to create " << argv[3] << " for writing." << std::endl;
    return 2;
  }

  TTree *output_tree = new TTree("output", "output");

  // Set up the parameter names
  std::vector<std::string> param_names = {
    "MaCCQE", "VecFFCCQEshape", "MaNCEL", "EtaNCEL",
    "MaCCRES", "MvCCRES", "MaNCRES", "MvNCRES",
    "RDecBR1gamma", "RDecBR1eta", "Theta_Delta2Npi",
    "AhtBY", "BhtBY", "CV1uBY", "CV2uBY",
    "FormZone", "MFP_pi", "FrCEx_pi", "FrElas_pi",
    "FrInel_pi", "FrAbs_pi", "FrPiProd_pi", "MFP_N",
    "FrCEx_N", "FrElas_N", "FrInel_N", "FrAbs_N",
    "FrPiProd_N", "CCQEPauliSupViaKF", "Mnv2p2hGaussEnhancement",
    "MKSPP_ReWeight", "E2p2h_A_nu", "E2p2h_B_nu",
    "E2p2h_A_nubar", "E2p2h_B_nubar", "NR_nu_n_CC_2Pi",
    "NR_nu_n_CC_3Pi", "NR_nu_p_CC_2Pi", "NR_nu_p_CC_3Pi",
    "NR_nu_np_CC_1Pi", "NR_nu_n_NC_1Pi", "NR_nu_n_NC_2Pi",
    "NR_nu_n_NC_3Pi", "NR_nu_p_NC_1Pi", "NR_nu_p_NC_2Pi",
    "NR_nu_p_NC_3Pi", "NR_nubar_n_CC_1Pi", "NR_nubar_n_CC_2Pi",
    "NR_nubar_n_CC_3Pi", "NR_nubar_p_CC_1Pi", "NR_nubar_p_CC_2Pi",
    "NR_nubar_p_CC_3Pi", "NR_nubar_n_NC_1Pi", "NR_nubar_n_NC_2Pi",
    "NR_nubar_n_NC_3Pi", "NR_nubar_p_NC_1Pi", "NR_nubar_p_NC_2Pi",
    "NR_nubar_p_NC_3Pi", "BeRPA_A", "BeRPA_B", "BeRPA_D",
    "BeRPA_E", "EbFSLepMomShift", "C12ToAr40_2p2hScaling_nu",
    "C12ToAr40_2p2hScaling_nubar", "nuenuebar_xsec_ratio",
    "nuenumu_xsec_ratio", "SPPLowQ2Suppression",
    "FSILikeEAvailSmearing"
  };

  // Set up the maps for the parameters
  std::map<std::string, int> nshifts;
  std::map<std::string, double> cvwgt;
  std::map<std::string, std::vector<double>> wgt;
  std::map<std::string, std::vector<double>> var;

  // Set up the default values for the parameters
  for (const auto& name : param_names) {
    nshifts[name] = 7;
    cvwgt[name] = 1;
    wgt[name] = {1,1,1,1,1,1,1};
    var[name] = {0,0,0,0,0,0,0};
  }

  // Set up the output tree branches
  for (auto const& [name, cv] : cvwgt) {
    (void)cv;
    std::string nshifts_name = name + "_nshifts";
    std::string cvwgt_name = name + "_cvwgt";
    std::string wgt_name = "wgt_" + name;
    std::string var_name = "var_" + name;
    if (name == "EbFSLepMomShift") {
      output_tree->Branch((name + "_nshifts").c_str(), &nshifts[name], (nshifts_name + "/I").c_str());
      output_tree->Branch((name + "_cvvar").c_str(), &cvwgt[name], (name + "_cvvar/D").c_str());
      output_tree->Branch(("var_" + name).c_str(), &wgt[name], ("var_" + name + "/D").c_str());
    } else {
      output_tree->Branch(nshifts_name.c_str(), &nshifts[name], (nshifts_name + "/I").c_str());
      output_tree->Branch(cvwgt_name.c_str(), &cvwgt[name], (cvwgt_name + "/D").c_str());
      output_tree->Branch(wgt_name.c_str(), &wgt[name]);
      output_tree->Branch(var_name.c_str(), &var[name]);
    }
  }
    
  TTree *gevs = dynamic_cast<TTree *>(f->Get("gtree"));
  if (!gevs) {
    std::cout << "[ERROR]: Failed to read TTree, " << std::quoted("gtree")
              << ", from " << argv[2] << "." << std::endl;
    return 3;
  }

  genie::NtpMCEventRecord *GenieNtpl = nullptr;

  if (gevs->SetBranchAddress("gmcrec", &GenieNtpl) != TTree::kMatch) {
    std::cout << "[ERROR]: Failed to set branch address on ghep tree."
              << std::endl;
    return 4;
  }

  size_t NEvs = gevs->GetEntries();

  genie::Messenger::Instance()->SetPrioritiesFromXmlFile(
      "Messenger_whisper.xml");

  param_list_t params = nrh.GetParameters();
  size_t NToRead = std::min(NEvs - NStart, NMax);
  size_t NToShout = 100; //NToRead / 20;
  NToShout = NToShout ? NToShout : 1;
  for (size_t ev_it = NStart; ev_it < NStart + NToRead; ++ev_it) {
    gevs->GetEntry(ev_it);
    genie::EventRecord *GenieGHep = GenieNtpl->event;
    if (!(ev_it % NToShout)) {
      std::cout << (ev_it ? "\r" : "") << "Event #" << ev_it << "/" << NStart + NToRead
                << ", Interaction: " << GenieGHep->Summary()->AsString()
                << std::flush;
    }
    // Set all parameters to their default values
    for (auto& [name, val] : nshifts) {
      (void)name;
      val = 7;
    }
    for (auto& [name, val] : cvwgt) {
      (void)name;
      val = 1;
    }
    for (auto& [name, val] : wgt) {
      (void)name;
      val = {1,1,1,1,1,1,1};
    }
    for (auto& [name, val] : var) {
      (void)name;
      val = {0,0,0,0,0,0,0};
    }

    // Get the event responses
    event_unit_response_w_cv_t resp = nrh.GetEventVariationAndCVResponse(*GenieGHep);
    if (verbose) {
/*
      std::cout << "[INFO]: Response =  " << std::endl
                << nrh.GetEventResponseInfo(resp) << std::endl;
*/
      for (auto resp_i : resp) {
        SystParamHeader header = nrh.GetHeader(resp_i.pid);
        nshifts[header.prettyName] = resp_i.responses.size();
/*        if (header.responses.empty()) {
          cvwgt[header.prettyName] = 1;
        } else {
          cvwgt[header.prettyName] = header.responses[0];
        }
*/
        cvwgt[header.prettyName] = resp_i.CV_response;
        wgt[header.prettyName].clear();
        for (auto r : resp_i.responses) {
          wgt[header.prettyName].push_back(r);
        }
        var[header.prettyName].clear();
        for (auto n : header.paramVariations) {
          var[header.prettyName].push_back(n);
        }
      }
      output_tree->Fill();
    }
//    EventResponse er = { resp };
  }
  output_tree->Write();
  output->Close();
  f->Close();
}
