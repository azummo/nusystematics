#include "CAF.C"
#include "TFile.h"
#include "TObjArray.h"
#include "TTree.h"
#include "TVector3.h"
#include "TLorentzVector.h"
#include "Ntuple/NtpMCEventRecord.h"
#include "EVGCore/EventRecord.h"
#include "GHEP/GHepParticle.h"
#include "response_helper.hh"
#include <stdio.h>

#define FHC 1

void loop( CAF &caf, TTree * gtree, std::string fhicl_filename, int start=0, int N=0 )
{
  // DUNE reweight getter
  nusyst::response_helper rh( fhicl_filename );
  std::cout << "[INFO]: Loaded parameters: " << std::endl
            << rh.GetHeaderInfo() << std::endl;

  // Get list of variations, and make CAF branch for each one

  std::vector<unsigned int> parIds = rh.GetParameters();
  for( unsigned int i = 0; i < parIds.size(); ++i ) {
    systtools::SystParamHeader head = rh.GetHeader(parIds[i]);
    printf( "Adding reweight branch %u for %s with %lu shifts\n", parIds[i], head.prettyName.c_str(), head.paramVariations.size() );
    bool is_wgt = head.isWeightSystematicVariation;
    std::string wgt_var = ( is_wgt ? "wgt" : "var" );
    caf.addRWbranch( parIds[i], head.prettyName, wgt_var, head.paramVariations );
    caf.iswgt[parIds[i]] = is_wgt;
  }

  caf.pot = gtree->GetWeight();
  gtree->SetBranchAddress( "gmcrec", &caf.mcrec );

  // Main event loop
  if(N==0 or N>gtree->GetEntries()) N=gtree->GetEntries();
  for( int ii = start; ii < start+N; ii++ ) {

    if( ii % 100 == 0 ) printf( "Event %d of %d...\n", ii, N );

    caf.setToBS();

    // set defaults
    for( int j = 0; j < 100; ++j ) {
      caf.nwgt[j] = 7;
      caf.cvwgt[j] = ( caf.iswgt[j] ? 1. : 0. );
      for( unsigned int k = 0; k < 100; ++k ) {
        caf.wgt[j][k] = ( caf.iswgt[j] ? 1. : 0. );
      }
    }

    caf.vtx_x = 0; //vtx[0];
    caf.vtx_y = 0; //vtx[1];
    caf.vtx_z = 0; //vtx[2]; 
    caf.det_x = 0;

    // configuration variables in CAF file; we don't use mvaresult so just set it to zero
    caf.run = 0;
    caf.subrun = 0;
    caf.event = ii;
    caf.isFD = 0;
    caf.isFHC = FHC;

    // get GENIE event record
    gtree->GetEntry( ii );
    genie::EventRecord * event = caf.mcrec->event;
    genie::Interaction * in = event->Summary();

    // Get truth stuff out of GENIE ghep record
    caf.neutrinoPDG = in->InitState().ProbePdg();
    caf.neutrinoPDGunosc = in->InitState().ProbePdg(); // fill this for similarity with FD, but no oscillations
    caf.mode = in->ProcInfo().ScatteringTypeId();
    caf.Ev = in->InitState().ProbeE(genie::kRfLab);
    caf.LepPDG = in->FSPrimLeptonPdg();
    caf.isCC = (abs(caf.LepPDG) == 13 || abs(caf.LepPDG) == 11);
    
    TLorentzVector lepP4;
    TLorentzVector nuP4nuc = *(in->InitState().GetProbeP4(genie::kRfHitNucRest));
    TLorentzVector nuP4 = *(in->InitState().GetProbeP4(genie::kRfLab));

    caf.nP = 0;
    caf.nN = 0;
    caf.nipip = 0;
    caf.nipim = 0;
    caf.nipi0 = 0;
    caf.nikp = 0;
    caf.nikm = 0;
    caf.nik0 = 0;
    caf.niem = 0;
    caf.niother = 0;
    caf.nNucleus = 0;
    caf.nUNKNOWN = 0; // there is an "other" category so this never gets used
    caf.eP = 0.;
    caf.eN = 0.;
    caf.ePip = 0.;
    caf.ePim = 0.;
    caf.ePi0 = 0.;
    caf.eOther = 0.;
    caf.eRecoP = 0.;
    caf.eRecoN = 0.;
    caf.eRecoPip = 0.;
    caf.eRecoPim = 0.;
    caf.eRecoPi0 = 0.;
    caf.eOther = 0.;

    TObjArrayIter iter(event);
    genie::GHepParticle * p = 0;
    // loop over event particles
    while((p = dynamic_cast<genie::GHepParticle *>(iter.Next()))) {

      if (p->Status() != genie::kIStStableFinalState) continue;

      int fsPdg = p->Pdg();
      double fsE = p->E();
      double fsPx = p->Px();
      double fsPy = p->Py();
      double fsPz = p->Pz();
      double ke = p->KinE();

      if( fsPdg == caf.LepPDG ) {
        lepP4.SetPxPyPzE( fsPx*0.001, fsPy*0.001, fsPz*0.001, fsE*0.001 );
        caf.LepE = fsE*0.001;
      }

      else if( fsPdg == 2212 ) {caf.nP++; caf.eP += ke;}
      else if( fsPdg == 2112 ) {caf.nN++; caf.eN += ke;}
      else if( fsPdg ==  211 ) {caf.nipip++; caf.ePip += ke;}
      else if( fsPdg == -211 ) {caf.nipim++; caf.ePim += ke;}
      else if( fsPdg ==  111 ) {caf.nipi0++; caf.ePi0 += ke;}
      else if( fsPdg ==  321 ) {caf.nikp++; caf.eOther += ke;}
      else if( fsPdg == -321 ) {caf.nikm++; caf.eOther += ke;}
      else if( fsPdg == 311 || fsPdg == -311 || fsPdg == 130 || fsPdg == 310 ) {caf.nik0++; caf.eOther += ke;}
      else if( fsPdg ==   22 ) {caf.niem++; caf.eOther += ke;}
      else if( fsPdg > 1000000000 ) caf.nNucleus++;
      else {caf.niother++; caf.eOther += ke;}
    }

    // true 4-momentum transfer
    TLorentzVector q = nuP4-lepP4;

    // Q2, W, x, y frequently do not get filled in GENIE Kinematics object, so calculate manually
    caf.Q2 = -q.Mag2();
    caf.W = sqrt(0.939*0.939 + 2.*q.E()*0.939 + q.Mag2()); // "Wexp"
    caf.X = -q.Mag2()/(2*0.939*q.E());
    caf.Y = q.E()/caf.Ev;

    caf.theta_reco = -1.; // default value

    caf.NuMomX = nuP4.X();
    caf.NuMomY = nuP4.Y();
    caf.NuMomZ = nuP4.Z();
    caf.LepMomX = lepP4.X();
    caf.LepMomY = lepP4.Y();
    caf.LepMomZ = lepP4.Z();
    caf.LepE = lepP4.E();
    caf.LepNuAngle = nuP4.Angle( lepP4.Vect() );

    // Add DUNErw weights to the CAF
    bool xs_syst = true;
    if(xs_syst) {
      systtools::event_unit_response_w_cv_t resp = rh.GetEventVariationAndCVResponse(*event);
      for(auto resp_i : resp) {
        caf.nwgt[(resp_i).pid] = (resp_i).responses.size();
        caf.cvwgt[(resp_i).pid] = (resp_i).CV_response;
        for( unsigned int i = 0; i < (resp_i).responses.size(); ++i ) {
          caf.wgt[(resp_i).pid][i] = (resp_i).responses[i];
        }
      }
    }
    caf.fill();
  }

  // set POT
  caf.meta_run = 0;
  caf.meta_subrun = 0;

}

int main( int argc, char const *argv[] ) 
{

  if( (argc == 2) && ((std::string("--help") == argv[1]) || (std::string("-h") == argv[1])) ) {
    std::cout << "Help yourself by looking at the source code to see what the options are." << std::endl;
    return 0;
  }

  // get command line options
  std::string gfile;
  std::string infile;
  std::string outfile;
  std::string fhicl_filename;
  int start = 0;
  int N = 0;

  int i = 0;
  while( i < argc ) {
    if( argv[i] == std::string("--gfile") ) {
      gfile = argv[i+1];
      i += 2;
    } else if( argv[i] == std::string("--outfile") ) {
      outfile = argv[i+1];
      i += 2;
    } else if( argv[i] == std::string("--fhicl") ) {
      fhicl_filename = argv[i+1];
      i += 2;
    } else if( argv[i] == std::string("--start") ) {
      start = atoi(argv[i+1]);
      i += 2;
    } else if( argv[i] == std::string("--N") ) {
      N = atoi(argv[i+1]);
      i += 2;
    } else i += 1; // look for next thing
  }

  CAF caf( outfile, 0 );

  TFile * gf = new TFile( gfile.c_str() );
  TTree * gtree = (TTree*) gf->Get( "gtree" );

  loop( caf, gtree, fhicl_filename, start, N );

  caf.version = 4;
  printf( "Run %d POT %g\n", caf.meta_run, caf.pot );
  caf.fillPOT();

  caf.cafFile->cd();

  std::cout << "Writing CAF" << std::endl;
  caf.write();
}

