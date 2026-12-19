#!/bin/bash
# lane.sh <pinc> job... ; job = "label|tree|run|steps|variant|env words"  (OUT=stage4)
P=/zpool/nvme/data/tabel_scratch/titan_popiii; D=$P/proto/tdcmg; S=$P/proto/stage4; PIN=$1; shift
for j in "$@"; do IFS='|' read -r L T RUN N V W <<< "$j"
  export OUT=$S; unset CKSRC
  case "$W" in *icdom*) export CKSRC=$S/repro_ck;; *S16_tdc*) export CKSRC=$P/cklib/zie1/S16_tdc;; esac
  echo "$(date +%T) start $L" >> $S/lane_$PIN.log
  $D/run.sh $L $D/trees/$T $RUN $N $PIN $V $W > $S/$L.launch 2>&1
  echo "$(date +%T) done $L" >> $S/lane_$PIN.log
done
