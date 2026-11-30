#!/bin/bash
# Stage 3 gate driver: runs the queue of one node (13/14/15; cpus 8n..8n+7) of the gates T (213c78f) and R (bd54a03).
# usage: run_stage3.sh <node> <job> ...   job = <T|R>:<name>
D=/zpool/nvme/data/tabel_scratch/titan_popiii; S=$D/proto/stage3; REPO=/home/tabel/Projects/titan.jl/.claude/worktrees/g2fix
node=$1; shift
for j in "$@"; do
  w=${j%%:*}; n=${j##*:}; sha=213c78f; [ $w = R ] && sha=bd54a03; tree=$S/trees/$sha
  case $n in
    nkg)  run=zie1; st=5;  var=grey; ex="RESTART=z19zie1S6_auto1 NKCHECK=2 NKCHECKN=1 NKROWPROBE=0"; ck=$D/cklib/zie1/ck;;
    nkm)  run=zie1; st=5;  var=mg;   ex="RESTART=c5_dA NKCHECK=2 NKCHECKN=1 NKROWPROBE=0 MGROUPS=4"; ck=$D/cklib/zie1/ck;;
    s16c) run=zie1; st=50; var=grey; ex="RESTART=z19zie1S16_tdc SAVE=sv ETOTMON=1 CONVDIAG=1 ETOTLOG=$S/$w/s16c_50/etot.log"; ck=$D/cklib/zie1/S16_tdc;;
    s16)  run=zie1; st=50; var=grey; ex="RESTART=z19zie1S16_tdc SAVE=sv ETOTMON=1 ETOTLOG=$S/$w/s16_50/etot.log"; ck=$D/cklib/zie1/S16_tdc;;
    s8c)  run=zie3; st=50; var=grey; ex="RESTART=z19zie3S8 SAVE=sv ETOTMON=1 CONVDIAG=1 ETOTLOG=$S/$w/s8c_50/etot.log"; ck=$D/cklib/zie3/ck;;
    s8)   run=zie3; st=50; var=grey; ex="RESTART=z19zie3S8 SAVE=sv ETOTMON=1 ETOTLOG=$S/$w/s8_50/etot.log"; ck=$D/cklib/zie3/ck;;
    mgz3) run=zie3; st=40; var=mg;   ex="RESTART=fp3a1 MGROUPS=4 PRINTEVERY=1"; ck=$D/cklib/zie3/ck;;
  esac
  lab=${n}_$st; [ -f $S/$w/$lab/run.out ] && grep -aq "^===== EXIT 0 " $S/$w/$lab/run.out && continue
  name=tree-$sha; [ $var = mg ] && name=$name-mg
  export JLENV=$D/images/$name/env JULIA_DEPOT_PATH=$D/images/$name/depot:/home/tabel/.julia TITAN_PKG=1
  mkdir -p $S/$w
  OUT=$S/$w CKSRC=$ck REFENV=$D/cklib EQEOS=$D/cklib/eqeos_he_xe.jls PINC=$((8*node))-$((8*node+7)) TH=8 \
    $REPO/scripts/proto/gate_run.sh $lab $tree $run $st proto $ex
  echo "$w:$lab node $node done $(date +%T) $(tail -1 $S/$w/$lab/run.out | cut -c1-70)" >> $S/driver.log
done
