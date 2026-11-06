// makeCAF: GENIE GHEP (point target, TH1D flux, from gevgen) -> FD CAF in the DUNE TDR format,
// with nusystematics weights, readable by the DUNE TDR CAFAna (tag TDRAnalysisVersion).
//
// Required:
//   --gfile <ghep.root or wildcard>   GENIE GHEP file(s) (tree gtree)
//   --outfile <caf.root>
//   --fhicl <reproduce_dune_tdr.fcl>  nusystematics configuration
//   --horn fhc|rhc                    sets isFHC
//   --flux <file.root,hist>           the flux given to gevgen -f (POT normalization)
//   --xsec <gxspl.xml>                the spline file given to gevgen --cross-sections
//   --reco truth|library              FD reco block (see fd_response.hh)
// Optional:
//   --response <fd_response.root>     library for --reco library (make_fd_response.C)
//   --flux-pdg <pdg>                  flux (unoscillated) flavour -> nuPDGunosc; default from the
//                                     histogram name (numu_flux -> 14, ...)
//   --evgen-list <list>               default Default+CCMEC (gevgen --event-generator-list)
//   --erange <emin,emax>              default 0,118 (gevgen -e)
//   --target <spec>                   gevgen -t syntax, e.g. 1000080160[0.888],1000010010[0.112];
//                                     default: target of the first event
//   --fv-mass <kt>                    detector mass the file represents, default 1.13 (the LAr in
//                                     CAFAna's FD fiducial box; CAFAna scales by 40/1.13)
//   --start <i> --N <n>               event range (default: all events)
//   --pot <X>                         process round(X / POT-per-event) events from --start
//   --pot-share <K>                   divide the meta POT by K: use K = number of flux components
//                                     merged into one swap file, so the merged file has the
//                                     common POT once (CAFAna sums meta POT over a loader)
//   --run <r>                         run number (caf and meta), default 0
//   --seed <s>                        vertex/reco random seed, default hash(gfile, start)
//   --save-genie                      also write the genieEvt tree (large; CAFAna ignores it)
//   --dry-run                         print the POT per event and the events/POT available, exit

#include "CAF.C"
#include "TChain.h"
#include "TFile.h"
#include "TObjArray.h"
#include "TRandom3.h"
#include "TTree.h"
#include "TVector3.h"
#include "TLorentzVector.h"
#include "Ntuple/NtpMCEventRecord.h"
#include "EVGCore/EventRecord.h"
#include "GHEP/GHepParticle.h"
#include "response_helper.hh"
#include "caf_pot.hh"
#include "fd_response.hh"
#include <cmath>
#include <functional>
#include <stdio.h>
#include <string>

// CAFAna FD fiducial volume (CAFAna/Cuts/TruthCuts.h IsInFDFV), shrunk by 1 cm per side
static const double kFVxHalf = 309., kFVyHalf = 549., kFVzMin = 51., kFVzMax = 1243.;

// GENIE ScatteringType_t -> simb::int_type_ (FD CAFs store simb; CAFAna converts back when
// isFD = 1, CAFAna/Core/ModeConversionUtilities.h). Single kaon and IMD have no simb code.
int GenieToSimbMode( int g )
{
  switch( g ) {
    case 1:  return 0;  // QE
    case 2:  return -1; // single kaon
    case 3:  return 2;  // DIS
    case 4:  return 1;  // RES
    case 5:  return 3;  // COH
    case 6:  return 11; // diffractive
    case 7:  return 5;  // nu-e elastic
    case 8:  return -1; // inverse muon decay
    case 9:  return 9;  // AMnuGamma
    case 10: return 10; // MEC
    case 11: return 4;  // COH elastic
    case 12: return 7;  // IBD
    case 13: return 8;  // Glashow resonance
    case 14: return 6;  // IMD annihilation
    default: return -1;
  }
}

struct Options {
  std::string gfile, outfile, fhicl, horn, flux, xsec, reco, response;
  std::string evgenList = "Default+CCMEC";
  std::string target;
  double emin = 0., emax = 118.;
  double fvMassKt = 1.13;
  long long start = 0, N = 0;
  double pot = 0.;
  int potShare = 1;
  int fluxPdg = 0;
  int run = 0;
  long long seed = -1;
  bool saveGenie = false, dryRun = false;
};

void Usage()
{
  std::cout << "See the comment block at the top of makeCAF.cc for the options." << std::endl;
}

Options ParseArgs( int argc, char const *argv[] )
{
  Options o;
  auto need = [&]( int i ) {
    if( i + 1 >= argc ) { printf( "[ERROR]: option %s needs a value\n", argv[i] ); exit(1); }
    return std::string( argv[i+1] );
  };
  int i = 1;
  while( i < argc ) {
    std::string a = argv[i];
    if( a == "--help" || a == "-h" ) { Usage(); exit(0); }
    else if( a == "--save-genie" ) { o.saveGenie = true; i += 1; }
    else if( a == "--dry-run" ) { o.dryRun = true; i += 1; }
    else if( a == "--gfile" ) { o.gfile = need(i); i += 2; }
    else if( a == "--outfile" ) { o.outfile = need(i); i += 2; }
    else if( a == "--fhicl" ) { o.fhicl = need(i); i += 2; }
    else if( a == "--horn" ) { o.horn = need(i); i += 2; }
    else if( a == "--flux" ) { o.flux = need(i); i += 2; }
    else if( a == "--xsec" ) { o.xsec = need(i); i += 2; }
    else if( a == "--reco" ) { o.reco = need(i); i += 2; }
    else if( a == "--response" ) { o.response = need(i); i += 2; }
    else if( a == "--flux-pdg" ) { o.fluxPdg = atoi( need(i).c_str() ); i += 2; }
    else if( a == "--evgen-list" ) { o.evgenList = need(i); i += 2; }
    else if( a == "--erange" ) {
      std::string v = need(i); size_t c = v.find(',');
      if( c == std::string::npos ) { printf( "[ERROR]: --erange emin,emax\n" ); exit(1); }
      o.emin = atof( v.substr(0, c).c_str() ); o.emax = atof( v.substr(c+1).c_str() ); i += 2;
    }
    else if( a == "--target" ) { o.target = need(i); i += 2; }
    else if( a == "--fv-mass" ) { o.fvMassKt = atof( need(i).c_str() ); i += 2; }
    else if( a == "--start" ) { o.start = atoll( need(i).c_str() ); i += 2; }
    else if( a == "--N" ) { o.N = atoll( need(i).c_str() ); i += 2; }
    else if( a == "--pot" ) { o.pot = atof( need(i).c_str() ); i += 2; }
    else if( a == "--pot-share" ) { o.potShare = atoi( need(i).c_str() ); i += 2; }
    else if( a == "--run" ) { o.run = atoi( need(i).c_str() ); i += 2; }
    else if( a == "--seed" ) { o.seed = atoll( need(i).c_str() ); i += 2; }
    else { printf( "[ERROR]: unknown option %s\n", a.c_str() ); Usage(); exit(1); }
  }

  auto require = [&]( std::string const &v, char const *name ) {
    if( v.empty() ) { printf( "[ERROR]: %s is required\n", name ); exit(1); }
  };
  require( o.gfile, "--gfile" );
  require( o.flux, "--flux" );
  require( o.xsec, "--xsec" );
  require( o.horn, "--horn" );
  if( o.horn != "fhc" && o.horn != "rhc" ) { printf( "[ERROR]: --horn must be fhc or rhc\n" ); exit(1); }
  if( !o.dryRun ) {
    require( o.outfile, "--outfile" );
    require( o.fhicl, "--fhicl" );
    require( o.reco, "--reco" );
    if( o.reco != "truth" && o.reco != "library" ) { printf( "[ERROR]: --reco must be truth or library\n" ); exit(1); }
  }
  if( o.potShare < 1 ) { printf( "[ERROR]: --pot-share must be >= 1\n" ); exit(1); }
  if( o.start < 0 || o.N < 0 ) { printf( "[ERROR]: --start and --N must be >= 0\n" ); exit(1); }
  return o;
}

void loop( CAF &caf, TChain &gtree, Options const &opt, int probe0, int fluxPdg,
           long long N, fdresp::FDResponse &resp, TRandom3 &rng )
{
  // DUNE reweight getter
  nusyst::response_helper rh( opt.fhicl );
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

  gtree.SetBranchAddress( "gmcrec", &caf.mcrec );

  long long nProbeMismatch = 0;

  // Main event loop
  for( long long ii = opt.start; ii < opt.start + N; ii++ ) {

    if( (ii - opt.start) % 1000 == 0 ) printf( "Event %lld (%lld of %lld)...\n", ii, ii - opt.start, N );

    caf.setToBS();

    // set defaults
    for( int j = 0; j < 100; ++j ) {
      caf.nwgt[j] = 7;
      caf.cvwgt[j] = ( caf.iswgt[j] ? 1. : 0. );
      for( unsigned int k = 0; k < 100; ++k ) {
        caf.wgt[j][k] = ( caf.iswgt[j] ? 1. : 0. );
      }
    }

    // Point-target events: put the vertex uniformly inside the CAFAna FD fiducial volume, so
    // every event passes kIsTrueFV. The fiducial mass is in the POT normalization (--fv-mass).
    caf.vtx_x = rng.Uniform( -kFVxHalf, kFVxHalf );
    caf.vtx_y = rng.Uniform( -kFVyHalf, kFVyHalf );
    caf.vtx_z = rng.Uniform( kFVzMin, kFVzMax );
    caf.det_x = 0;

    // configuration variables in CAF file
    caf.run = opt.run;
    caf.subrun = 0;
    caf.event = ii;
    caf.isFD = 1;
    caf.isFHC = ( opt.horn == "fhc" ? 1 : 0 );

    // get GENIE event record
    gtree.GetEntry( ii );
    genie::EventRecord * event = caf.mcrec->event;
    genie::Interaction * in = event->Summary();

    // Get truth stuff out of GENIE ghep record
    caf.neutrinoPDG = in->InitState().ProbePdg();
    if( caf.neutrinoPDG != probe0 ) ++nProbeMismatch;
    caf.neutrinoPDGunosc = fluxPdg; // flux flavour: differs from nuPDG in the swap samples
    int genieMode = in->ProcInfo().ScatteringTypeId();
    caf.mode = GenieToSimbMode( genieMode );
    caf.Ev = in->InitState().ProbeE(genie::kRfLab);
    caf.LepPDG = in->FSPrimLeptonPdg();
    caf.isCC = ( in->ProcInfo().IsWeakCC() ? 1 : 0 ); // includes nutau CC

    // GENIE GHEP momenta and energies are in GeV
    TLorentzVector lepP4( 0., 0., 0., 0. );
    TLorentzVector * nuP4ptr = in->InitState().GetProbeP4(genie::kRfLab); // new'd by GENIE
    TLorentzVector nuP4 = *nuP4ptr;
    delete nuP4ptr;
    genie::GHepParticle * lep = event->FinalStatePrimaryLepton();
    int lepIdx = event->FinalStatePrimaryLeptonPosition();
    if( lep ) {
      lepP4 = *(lep->P4());
      caf.LepE = lep->E();
    }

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
    caf.eRecoOther = 0.;

    TObjArrayIter iter(event);
    genie::GHepParticle * p = 0;
    int ip = -1;
    // loop over event particles, skipping the primary lepton
    while((p = dynamic_cast<genie::GHepParticle *>(iter.Next()))) {
      ++ip;

      if (p->Status() != genie::kIStStableFinalState) continue;
      if (ip == lepIdx) continue;

      int fsPdg = p->Pdg();
      double ke = p->KinE();

      if( fsPdg == 2212 ) {caf.nP++; caf.eP += ke;}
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

    // FD reco block
    resp.Fill( caf, genieMode, rng );

    // Add DUNErw weights to the CAF
    bool xs_syst = true;
    if(xs_syst) {
      systtools::event_unit_response_w_cv_t resp_w = rh.GetEventVariationAndCVResponse(*event);
      for(auto resp_i : resp_w) {
        caf.nwgt[(resp_i).pid] = (resp_i).responses.size();
        caf.cvwgt[(resp_i).pid] = (resp_i).CV_response;
        for( unsigned int i = 0; i < (resp_i).responses.size(); ++i ) {
          caf.wgt[(resp_i).pid][i] = (resp_i).responses[i];
        }
      }
    }
    caf.fill();
    caf.mcrec->Clear();
  }

  if( nProbeMismatch > 0 )
    printf( "[WARN]: %lld events had a probe PDG different from the first event's (%d); "
            "the POT normalization assumes a single probe\n", nProbeMismatch, probe0 );
  resp.PrintStats();
}

int main( int argc, char const *argv[] )
{
  Options opt = ParseArgs( argc, argv );

  TChain gtree( "gtree" );
  int nfiles = gtree.Add( opt.gfile.c_str() );
  long long nEntries = gtree.GetEntries();
  if( nfiles == 0 || nEntries == 0 ) {
    printf( "[ERROR]: no gtree entries in %s\n", opt.gfile.c_str() );
    return 1;
  }
  if( opt.start >= nEntries ) {
    printf( "[ERROR]: --start %lld but only %lld events\n", opt.start, nEntries );
    return 1;
  }

  // Probe and target from the first event of the range
  int probe0 = 0, target0 = 0;
  {
    genie::NtpMCEventRecord * peek = 0;
    gtree.SetBranchAddress( "gmcrec", &peek );
    gtree.GetEntry( opt.start );
    genie::Interaction * in = peek->event->Summary();
    probe0 = in->InitState().ProbePdg();
    target0 = in->InitState().Tgt().Pdg();
    peek->Clear();
    gtree.ResetBranchAddresses();
    delete peek;
  }

  // Flux (unoscillated) flavour
  std::pair<std::string,std::string> fs = cafpot::SplitFluxSpec( opt.flux );
  int fluxPdg = ( opt.fluxPdg != 0 ? opt.fluxPdg : cafpot::FluxPdgFromHistName( fs.second ) );
  if( fluxPdg == 0 ) {
    printf( "[ERROR]: cannot infer the flux flavour from histogram '%s'; use --flux-pdg\n", fs.second.c_str() );
    return 1;
  }

  // Targets
  std::vector<cafpot::TargetFraction> targets;
  if( opt.target.empty() ) {
    targets.push_back( cafpot::TargetFraction{ target0, 1. } );
    printf( "[INFO]: target %d from the first event (use --target for a target mix)\n", target0 );
  } else {
    targets = cafpot::ParseTargets( opt.target );
  }

  printf( "[INFO]: probe %d, flux flavour %d, horn %s, %lld events in %d file(s)\n",
          probe0, fluxPdg, opt.horn.c_str(), nEntries, nfiles );

  // POT normalization
  double evtsPerPOT = cafpot::EventsPerPOT( opt.flux, opt.xsec, opt.evgenList, probe0, targets,
                                            opt.fvMassKt, opt.emin, opt.emax );
  double potPerEvent = 1. / evtsPerPOT;

  long long nAvail = nEntries - opt.start;
  long long N = opt.N;
  if( opt.pot > 0. ) {
    N = llround( opt.pot / potPerEvent );
    if( !opt.dryRun && N > nAvail ) {
      printf( "[ERROR]: --pot %g needs %lld events but only %lld are available from --start %lld\n",
              opt.pot, N, nAvail, opt.start );
      return 1;
    }
  }
  else if( N == 0 || N > nAvail ) N = nAvail;

  if( opt.dryRun ) {
    printf( "[DRYRUN] pot_per_event=%.9e events_available=%lld pot_available=%.9e events_requested=%lld\n",
            potPerEvent, nAvail, nAvail * potPerEvent, N );
    return 0;
  }

  // Random numbers for the vertex and the reco library
  unsigned int seed;
  if( opt.seed >= 0 ) seed = (unsigned int)( opt.seed % 4294967295LL ) + 1;
  else seed = (unsigned int)( std::hash<std::string>()( opt.gfile + ":" + std::to_string( opt.start ) ) % 2147483646UL ) + 1;
  TRandom3 rng( seed );
  printf( "[INFO]: random seed %u\n", seed );

  fdresp::FDResponse resp( opt.reco == "library" ? fdresp::FDResponse::kLibrary : fdresp::FDResponse::kTruth,
                           opt.response );

  CAF caf( opt.outfile, false, opt.saveGenie );

  loop( caf, gtree, opt, probe0, fluxPdg, N, resp, rng );

  // meta: one entry per job; hadd keeps them and CAFAna sums them
  caf.pot = N * potPerEvent / opt.potShare;
  caf.meta_run = opt.run;
  caf.meta_subrun = 0;
  caf.version = 4;
  printf( "Run %d: %lld events, POT %g (pot-share %d)\n", caf.meta_run, N, caf.pot, opt.potShare );
  caf.fillPOT();

  caf.cafFile->cd();

  std::cout << "Writing CAF" << std::endl;
  caf.write();
  return 0;
}
