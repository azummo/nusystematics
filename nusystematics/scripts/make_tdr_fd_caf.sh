#!/bin/bash
# Build one DUNE-TDR-format FD CAF (e.g. FD_FHC_nonswap.root) from the GHEP files of its flux
# components, with a common POT.
#
# CAFAna sums the meta POT of every file in a loader, and each swap file holds several flux
# components (nonswap: numu, numubar, nue, nuebar). So every component must be processed at the
# same POT, and the merged file must carry that POT once. This script:
#   1. runs `makeCAF --dry-run` on each component to get its POT per event,
#   2. picks the common POT = min over components of (events available x POT per event),
#      unless -P is given,
#   3. runs makeCAF on round(POT / POT-per-event) events of each component (in chunks, -j in
#      parallel) with --pot-share <number of components>,
#   4. hadds everything into the output file (hadd keeps the meta tree).
#
# Usage:
#   make_tdr_fd_caf.sh -o FD_FHC_nonswap.root -H fhc -F flux_dune_neutrino_FD.root \
#       -x $GENIE_XSEC_DIR/data/gxspl-FNALsmall.xml -f reproduce_dune_tdr.fcl -r library \
#       -R fd_response_v4.root [-t TARGET] [-m FVMASS] [-P POT] [-j NPAR] [-c CHUNK] \
#       [-w WORKDIR] [-n RUN] PIECE [PIECE ...]
#
#   PIECE = 'GHEP_GLOB:HIST' or 'GHEP_GLOB:HIST:FLUXPDG'
#           GHEP_GLOB: GHEP file(s) for one gevgen sample (quote wildcards)
#           HIST     : the flux histogram given to gevgen -f (numu_flux, numubar_flux, ...)
#           FLUXPDG  : optional, overrides the flux flavour inferred from HIST
#
# Example (FHC nonswap on Ar40; files named caf.<tgt>.<horn>.<interacting>.<flux>):
#   make_tdr_fd_caf.sh -o FD_FHC_nonswap.root -H fhc -F $FLUX/flux_dune_neutrino_FD.root \
#     -x $XSEC -f $FCL -r library -R fd_response_v4.root -j 8 \
#     "$G/ar40.fhc.num.num/*.ghep.root:numu_flux"   "$G/ar40.fhc.nbm.nbm/*.ghep.root:numubar_flux" \
#     "$G/ar40.fhc.nue.nue/*.ghep.root:nue_flux"    "$G/ar40.fhc.nbe.nbe/*.ghep.root:nuebar_flux"
#
# Environment: MAKECAF (default: makeCAF on PATH).

set -euo pipefail

MAKECAF=${MAKECAF:-makeCAF}
OUT="" HORN="" FLUXFILE="" XSEC="" FHICL="" RECO="" RESP="" TARGET="" FVMASS="" POT=""
NPAR=1 CHUNK=0 WORK="" RUN=0

usage() { sed -n '2,36p' "$0"; exit 1; }

while getopts "o:H:F:x:f:r:R:t:m:P:j:c:w:n:h" opt; do
  case $opt in
    o) OUT=$OPTARG ;;
    H) HORN=$OPTARG ;;
    F) FLUXFILE=$OPTARG ;;
    x) XSEC=$OPTARG ;;
    f) FHICL=$OPTARG ;;
    r) RECO=$OPTARG ;;
    R) RESP=$OPTARG ;;
    t) TARGET=$OPTARG ;;
    m) FVMASS=$OPTARG ;;
    P) POT=$OPTARG ;;
    j) NPAR=$OPTARG ;;
    c) CHUNK=$OPTARG ;;
    w) WORK=$OPTARG ;;
    n) RUN=$OPTARG ;;
    *) usage ;;
  esac
done
shift $((OPTIND - 1))
PIECES=("$@")

[[ -n $OUT && -n $HORN && -n $FLUXFILE && -n $XSEC && -n $FHICL && -n $RECO ]] || usage
[[ ${#PIECES[@]} -ge 1 ]] || usage
[[ $RECO != library || -n $RESP ]] || { echo "-r library needs -R <response file>"; exit 1; }

WORK=${WORK:-$(dirname "$OUT")/work_$(basename "$OUT" .root)}
mkdir -p "$WORK"
K=${#PIECES[@]}

COMMON=(--horn "$HORN" --xsec "$XSEC")
[[ -n $TARGET ]] && COMMON+=(--target "$TARGET")
[[ -n $FVMASS ]] && COMMON+=(--fv-mass "$FVMASS")

declare -a GLOBS HISTS PDGS PPE AVAIL
for i in "${!PIECES[@]}"; do
  IFS=':' read -r glob hist pdg <<< "${PIECES[$i]}"
  GLOBS[$i]=$glob; HISTS[$i]=$hist; PDGS[$i]=${pdg:-}
  args=(--gfile "$glob" --flux "$FLUXFILE,$hist" "${COMMON[@]}" --dry-run)
  [[ -n ${PDGS[$i]} ]] && args+=(--flux-pdg "${PDGS[$i]}")
  log="$WORK/dryrun_$i.log"
  "$MAKECAF" "${args[@]}" > "$log" 2>&1 || { echo "dry run failed for piece $i, see $log"; exit 1; }
  line=$(grep '^\[DRYRUN\]' "$log")
  PPE[$i]=$(sed -n 's/.*pot_per_event=\([^ ]*\).*/\1/p' <<< "$line")
  AVAIL[$i]=$(sed -n 's/.*events_available=\([^ ]*\).*/\1/p' <<< "$line")
  echo "piece $i: $hist  ${AVAIL[$i]} events  POT/event ${PPE[$i]}  POT available $(awk -v a="${AVAIL[$i]}" -v p="${PPE[$i]}" 'BEGIN{printf "%.4e", a*p}')"
done

if [[ -z $POT ]]; then
  POT=$(for i in "${!PIECES[@]}"; do awk -v a="${AVAIL[$i]}" -v p="${PPE[$i]}" 'BEGIN{printf "%.9e\n", a*p}'; done | sort -g | head -1)
  # stay one event below the limiting component's total, against rounding
  POT=$(awk -v x="$POT" 'BEGIN{printf "%.9e", x*(1-1e-9)}')
fi
echo "common POT: $POT (each piece's meta POT is divided by $K)"

JOBS="$WORK/jobs.txt"
: > "$JOBS"
for i in "${!PIECES[@]}"; do
  N=$(awk -v x="$POT" -v p="${PPE[$i]}" 'BEGIN{printf "%d", x/p + 0.5}')
  if (( N > ${AVAIL[$i]} )); then echo "piece $i needs $N events, only ${AVAIL[$i]}"; exit 1; fi
  echo "piece $i: using $N events ($(awk -v n="$N" -v p="${PPE[$i]}" 'BEGIN{printf "%.4e", n*p}') POT)"
  # each piece's POT is N x POT-per-event, which differs from the common POT by rounding
  if (( N < 1000 )); then
    echo "WARNING: piece $i has only $N events; its POT differs from the common POT by up to $(awk -v n="$N" 'BEGIN{printf "%.2g", 50/n}')%"
  fi
  C=$CHUNK; (( C > 0 )) || C=$N
  s=0; j=0
  while (( s < N )); do
    n=$(( N - s < C ? N - s : C ))
    args=(--gfile "'${GLOBS[$i]}'" --flux "$FLUXFILE,${HISTS[$i]}" "${COMMON[@]}" --fhicl "$FHICL"
          --reco "$RECO" --start $s --N $n --pot-share $K --run "$RUN"
          --outfile "$WORK/piece${i}_chunk${j}.root")
    [[ -n $RESP ]] && args+=(--response "$RESP")
    [[ -n ${PDGS[$i]} ]] && args+=(--flux-pdg "${PDGS[$i]}")
    echo "$MAKECAF ${args[*]} > $WORK/piece${i}_chunk${j}.log 2>&1" >> "$JOBS"
    s=$(( s + n )); j=$(( j + 1 ))
  done
done

echo "running $(wc -l < "$JOBS") makeCAF job(s), $NPAR in parallel; logs in $WORK"
# NUL-separated so xargs does no quote processing (the GHEP wildcard stays quoted for bash -c)
tr '\n' '\0' < "$JOBS" | xargs -0 -P "$NPAR" -I{} bash -c '{}'

for f in "$WORK"/piece*_chunk*.log; do
  grep -q '^Writing CAF' "$f" || { echo "job failed: $f"; exit 1; }
done

hadd -f "$OUT" "$WORK"/piece*_chunk*.root
echo "wrote $OUT (POT $POT)"
