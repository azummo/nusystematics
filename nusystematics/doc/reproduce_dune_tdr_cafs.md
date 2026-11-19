# FD CAFs for the DUNE TDR CPV fit (branch `tdr_cpv`)

This follows "Reproducing the DUNE TDR Cross Section Systematics" (GENIE v2_12_10d via dunetpc
v08_27_02, `gevgen` with the arXiv:2103.04797 FD flux, then `makeCAF` with
`fcl/reproduce_dune_tdr.fcl`). The additions below make the `makeCAF` output loadable by the DUNE
TDR CAFAna (lblpwgtools tag `TDRAnalysisVersion`) for `MakePredInterps` and the CPV fit.

## What CAFAna needs and what makeCAF now writes

| CAFAna needs | Before | Now |
|---|---|---|
| `meta` tree with the POT (the loader asserts without it) | POT = 1 (`gtree->GetWeight()`) | POT computed from flux × cross section × target mass (below) |
| `isFD = 1`, vertex in the FD fiducial box (`kIsTrueFV`) | `isFD = 0`, `vtx = 0` (every event cut) | `isFD = 1`, vertex uniform in the box |
| `isFHC` (flux systematics) | hard-coded 1 | `--horn fhc\|rhc` |
| `nuPDGunosc` = flux flavour (picks the oscillation channel) | = interacting flavour | `--flux-pdg`, or from the flux histogram name |
| `isCC` | lepton PDG 11/13 only (ντ CC counted as NC) | `ProcInfo().IsWeakCC()` |
| `mode` in simb numbering (CAFAna converts back when `isFD = 1`) | GENIE numbering | simb |
| Lepton kinematics in GeV | ×0.001 (copied from the ND CAFMaker, which uses MeV) | GeV, from `FinalStatePrimaryLepton()` |
| `cvnnue`, `cvnnumu`, `Ev_reco_nue/numu`, `RecoLepEn*`, `RecoHadEn*`, `eReco*`, `eDep*` | absent / 0 | `--reco truth` or `--reco library` |

The `wgt_*` branches were already in the TDR format (`wgt_X[X_nshifts]/D`), and all fitted xsec
dial names match the tag's list. The `genieEvt` tree is now written only with `--save-genie`.

## POT normalization

gevgen (v2.12) samples a TH1D flux by bin content (energy uniform within a bin) and accepts
interactions in proportion to the total cross section. So

    events per POT = sum_targets N_t * sum_bins Phi_b * <sigma_t>_b,     POT per event = 1 / that

- `Phi_b`: flux histogram bin content. The arXiv:2103.04797 histograms are **per bin**
  (ν / m² / POT) with variable bins (0.125 GeV to 8 GeV, 0.5 GeV to 20 GeV, 2 GeV to 118 GeV).
- `<sigma_t>_b`: GENIE total cross section from the same spline file and event generator list,
  averaged over the bin (`GEVGDriver::XSecSum`).
- `N_t = M f_t / m_t`: `M = --fv-mass` (default 1.13 kt), `f_t` the target mass fraction
  (`--target`, gevgen `-t` syntax), `m_t` the nucleus mass.

1.13 kt is the LAr inside CAFAna's FD fiducial box (620 × 1100 × 1194 cm³ at 1.39 g/cm³), and
CAFAna scales FD POT by 40/1.13 (`pot_fd`). So with the default, the files are normalized like the
TDR CAFs. Expected check against the TDR v4 CAFs (FV events per POT, FHC):
νμ flux 3.26e-19, ν̄μ 1.60e-20, νe 5.01e-21, ν̄e 8.25e-22.

For another detector (e.g. Theia) choose `--fv-mass` so that CAFAna's fixed 40/1.13 factor gives
the intended fiducial mass: `--fv-mass = 1.13 × (intended fiducial mass) / 40 kt`. For water,
generate on a mix (`gevgen -t 1000080160[0.888],1000010010[0.112]`) and pass the same `--target`.

## Samples

Files are named `caf.<tgt>.<horn>.<interacting>.<flux>`. For each target and horn, 12 gevgen
runs: the probe (`-p`) is the interacting flavour and the flux histogram is the original flavour
(`flux_dune_neutrino_FD.root` for FHC, `flux_dune_antineutrino_FD.root` for RHC; same histogram
names in both).

| CAFAna file | flux histogram → `-p` |
|---|---|
| `FD_<HORN>_nonswap` | `numu_flux`→14, `numubar_flux`→−14, `nue_flux`→12, `nuebar_flux`→−12 |
| `FD_<HORN>_nueswap` | `numu_flux`→12, `numubar_flux`→−12, `nue_flux`→16 (new), `nuebar_flux`→−16 (new) |
| `FD_<HORN>_tauswap` | `numu_flux`→16 (new), `numubar_flux`→−16 (new), `nue_flux`→14, `nuebar_flux`→−14 |

The 4 "new" samples per target and horn (ντ appearance) did not exist before. For new gevgen
jobs, give each job its own `--seed` and run number `-r`, e.g.

    gevgen -n $NEVENTS -o $OUTFILE -p 16 -t 1000180400 \
      -f flux_dune_neutrino_FD.root,numu_flux -e 0,118 \
      --cross-sections $GENIE_XSEC_DIR/data/gxspl-FNALsmall.xml \
      --event-generator-list Default+CCMEC --seed $SEED -r $RUN \
      --message-thresholds $GENIE/config/Messenger_laconic.xml

## FD reco

- `--reco truth`: perfect detector, for end-to-end tests. CC νe/ν̄e pass the νe selection, CC
  νμ/ν̄μ pass the νμ selection, NC and ντ pass neither, and the reco energies are the true ones.
- `--reco library --response fd_response_v4.root`: each event takes the reco of a random TDR v4
  FD CAF event from the same (horn, interacting flavour, CC/NC, GENIE mode group, Ev bin, y bin).
  The CVN scores are copied, and the reco energies are scaled by Ev / Ev_library. Ev_reco_nue and
  Ev_reco_numu are taken from the library event itself, not rebuilt from RecoLep + RecoHad: in the
  TDR CAFs about 0.6% of selected νμ events have both parts 0 but a valid Ev_reco_numu. Make the
  library with lblpwgtools `analysis/make_fd_response.C` (TDR tree):

      root -l -b -q 'make_fd_response.C+("'$IN'","fd_response_v4.root")'

  A closure test on TDR FHC nonswap events reproduced the selection efficiencies (νμ CC → νμ
  selection 0.912, νe CC → νe selection 0.71), the mean Ev_reco/Ev (0.977 vs 0.980) and its
  y dependence, and the mean summed `eReco`.

## Running makeCAF

    makeCAF --gfile 'ghep/*.ghep.root' --outfile caf.root --fhicl reproduce_dune_tdr.fcl \
      --horn fhc --flux flux_dune_neutrino_FD.root,numu_flux \
      --xsec $GENIE_XSEC_DIR/data/gxspl-FNALsmall.xml --reco library --response fd_response_v4.root

`--dry-run` prints the POT per event and the POT available without processing events. Other
options (`--start`, `--N`, `--pot`, `--pot-share`, `--target`, `--fv-mass`, `--seed`, `--run`,
`--erange`, `--evgen-list`, `--save-genie`) are described at the top of `app/makeCAF.cc`.

## Building one CAFAna file

CAFAna adds up the meta POT of every file in a loader, and each swap file holds 4 flux components.
So the 4 components must be at one common POT, and the merged file must carry it once.
`scripts/make_tdr_fd_caf.sh` does this: dry runs, common POT = the smallest POT available, makeCAF
on round(POT / POT-per-event) events of each component with `--pot-share 4`, then `hadd`.

    scripts/make_tdr_fd_caf.sh -o FD_FHC_nonswap.root -H fhc -F flux_dune_neutrino_FD.root \
      -x $XSEC -f reproduce_dune_tdr.fcl -r library -R fd_response_v4.root -j 8 -c 50000 \
      "$G/ar40.fhc.num.num/*.ghep.root:numu_flux"   "$G/ar40.fhc.nbm.nbm/*.ghep.root:numubar_flux" \
      "$G/ar40.fhc.nue.nue/*.ghep.root:nue_flux"    "$G/ar40.fhc.nbe.nbe/*.ghep.root:nuebar_flux"

Run it 6 times per target (FHC/RHC × nonswap/nueswap/tauswap), then give the directory to
`MakePredInterps` (with `--no-fakedata-dials`) like the TDR CAFs.
