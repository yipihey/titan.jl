#!/bin/bash
# The Pop III run launcher (docs/POPIII_STACK.md): one run from the initial condition on the fixed log mesh (GRIDEQ moving mesh), the
# physics stack of julia/popiii_stack.jl, in segments of SEG steps (each segment restarts the previous one's final checkpoint with
# the same settings; the first one starts from the IC).
#
# Usage: iceulrun.sh <run> [<checkpoint to continue>] [threads]
# The grey -> MG start (docs/POPIII_MULTIGROUP.md §43; stack key MGSTART=criterion): the run starts grey. After every grey segment (and for a grey checkpoint given
#   to continue) the launcher runs the probe `MGROUPS=<MGN> MGSTART=probe RESTART=<save>` (exits at the first step call, status 0 = the criterion holds, 3 = it does not);
#   when it holds, this and all later segments run with MGROUPS=<MGN> (the first of them takes the one implicit-Euler radiation step, mg_radsolve!). A checkpoint
#   written by an MG run has the sidecar m2c_<name>.mgswitch (MGROUPS=<n>); a restart from it stays MG. MGN (launch.env, default 4) is the group count of the switch.
# <run directory>/phaseB.env (optional; default: phaseB.env next to this script, which sets nothing): settings that differ from the
#   stack; <run directory>/run.env: the run's own settings (mesh ENVEUL/ENVCORE, MCLOUD, ...), appended after it (later entries win);
#   <run directory>/launch.env: NZ (IC shells for the tabulated profile set-up, default 128), TH, PIN, SEG
HERE=$(cd "$(dirname "$0")" && pwd); JLENV=${JLENV:?set JLENV to a julia project with the repository packages}; DATA=${DATA:-/zpool/nvme/data/tabel_scratch/titan_popiii}
RUN=$1; ck=${2:-}; R=$DATA/runs/$RUN; CK=$R/ck; mkdir -p $CK
[ -f $R/launch.env ] && . $R/launch.env
TH=${3:-${TH:-8}}; SEG=${SEG:-1000}; NZ=${NZ:-128}; PIN=${PIN:-}; MGN=${MGN:-4}; MGON=
sf() { if [ -f $R/$1 ]; then cat $R/$1; else cat $HERE/$1; fi; }
COMMON="TITAN_LAUNCHER=iceulrun RUNREC=$R POPIII_OUT=$R CKDIR=$CK EQEOS_CACHE=$R/eqeos_he_xe.jls TIMING=1 DTDIAG=1 TAG=_$RUN $([ -f $R/run.env ] && cat $R/run.env)"
cd $HERE/../../julia
log() { echo "$(date '+%F %T') $*" >> $R/procedure.log; }
# (MGROUPS is read at load: a TitanStack image is built per variant; JLENV_MG / DEPOT_MG name the MG image's project and depot when the run uses images)
run() { local out=$1; shift; local pj=$JLENV dp=${JULIA_DEPOT_PATH:-}
  case " $* " in *" MGROUPS="*) pj=${JLENV_MG:-$JLENV}; dp=${DEPOT_MG:-$dp};; esac
  env ${dp:+JULIA_DEPOT_PATH=$dp} "$@" setsid $PIN julia -t $TH --project=$pj popiii_m2c.jl lines $NZ > $out 2>&1 < /dev/null; }
fresh() { local b=$1 n=1; while [ -e $CK/m2c_${b}${n}.aux ] || [ -e $CK/m2c_${b}${n}_auto0.aux ]; do n=$((n+1)); done; echo ${b}${n}; }
B="$(sf phaseB.env | grep -v '^#')"
mgstate() {   # <checkpoint name>: sets MGON from the sidecar of an MG checkpoint, else probes the grey one (MGSTART=criterion, the stack's value)
  local c=$1
  if [ -f $CK/m2c_$c.mgswitch ]; then MGON=$(sed -n 's/^MGROUPS=//p' $CK/m2c_$c.mgswitch); log "MG checkpoint $c: stays MG (MGROUPS=$MGON)"; return; fi
  [ "${MGSTART:-criterion}" = criterion ] || return
  local pout=$R/probe_$c.out
  run $pout $B $COMMON MGROUPS=$MGN MGSTART=probe RESTART=$c MAXSTEPS=1; local rc=$?
  log "criterion probe at $c: exit $rc: $(grep 'MGSWITCH: step' $pout | tail -1 | cut -c1-200)"
  if [ $rc = 0 ]; then MGON=$MGN; log "SWITCH grey -> MG (MGROUPS=$MGON) from $c"; elif [ $rc != 3 ]; then log "probe FAILED ($c)"; exit 1; fi
}
log "launch (iceulrun.sh): $NZ IC shells, $TH threads${PIN:+, $PIN}, commit $(git -C $HERE rev-parse --short HEAD 2>/dev/null)${ck:+, from $ck}"
[ -n "$ck" ] && mgstate $ck
while true; do
  save=$(fresh z19${RUN}S); out=$R/seg_$save.out
  if [ -z "$ck" ]; then start="(from the IC)"; st=; else start="RESTART=$ck"; st=$start; fi
  log "segment start ($start) as $save: $B $COMMON"
  run $out $B $COMMON ${MGON:+MGROUPS=$MGON} $st SAVE=$save MAXSTEPS=$SEG
  end=$(grep -E 'run ended|stopped' $out | tail -1)
  if ! echo "$end" | grep -q ':maxsteps'; then log "segment FAILED ($save): $(grep -E 'stopped|run ended' $out | tail -2 | tr '\n' ' ')"; exit 1; fi
  log "segment done ($save): $end"; ck=$save
  [ -n "$MGON" ] || mgstate $ck
done
