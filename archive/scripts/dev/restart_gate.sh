#!/bin/bash
# restart_gate.sh <tree> [--nodes 8,9] [--out DIR]      gate 6: restart bit-identity (C26, docs/POPIII_MULTIGROUP.md §46.3)
# For each case: run A = 40 steps from a checkpoint-library state, writing full checkpoints at steps N..N+20 (CKDUMP);
# run B = 20 steps restarted from A's checkpoint at step N. Every step N+1..N+20 must have the same decompressed tstate (md5) in A and B.
# Cases: grey zie3 S8 (N = 32020) and MG zie3 fp3a1 (N = 5760, MGROUPS=4). Runs through scripts/proto/gate_run.sh (proto mode, include path).
# Prints one line per case and "GATE6 PASS|FAIL"; exit 1 on FAIL.
set -u
TREE=$(cd "$1" && pwd); shift; NODES=8,9; OUTARG=
while [ $# -gt 0 ]; do case $1 in --nodes) NODES=$2; shift 2;; --out) OUTARG=$2; shift 2;; *) echo "restart_gate: unknown $1" >&2; exit 2;; esac; done
DATA=/zpool/nvme/data/tabel_scratch/titan_popiii; SHA=$(git -C $TREE rev-parse --short HEAD)
OUT=${OUTARG:-$DATA/dev/restart/$SHA}; mkdir -p $OUT
GR=$TREE/scripts/proto/gate_run.sh
IFS=, read -r -a ND <<< "$NODES"
export REFENV=$DATA/cklib EQEOS=$DATA/cklib/eqeos_he_xe.jls TH=8 OUT JLENV=${JLENV:-$DATA/subconv/jlenv}
pair() {   # <tag> <node> <run> <ck name> <N> [extra env]
  local tg=$1 nd=$2 run=$3 src=$4 n=$5; shift 5
  PINC=$((8*nd))-$((8*nd+7)) CKSRC=$DATA/cklib/$run/ck $GR ${tg}_a $TREE $run 40 proto RESTART=$src SAVE=a CKDUMP=$n:$((n+20)) PRINTEVERY=1 CKEVERY=100000 "$@"
  PINC=$((8*nd))-$((8*nd+7)) CKSRC=$OUT/${tg}_a/ck $GR ${tg}_b $TREE $run 20 proto RESTART=a_k$n SAVE=b CKDUMP=$((n+1)):$((n+20)) PRINTEVERY=1 CKEVERY=100000 "$@"
}
cmp_pair() {   # <tag> <N>
  local tg=$1 n=$2 same=0 tot=0
  for i in $(seq 1 20); do k=$((n+i)); fa=$OUT/${tg}_a/ck/m2c_a_k$k.tstate.gz; fb=$OUT/${tg}_b/ck/m2c_b_k$k.tstate.gz
    [ -f $fa ] && [ -f $fb ] || break; tot=$((tot+1))
    [ "$(gzip -dc $fa | md5sum)" = "$(gzip -dc $fb | md5sum)" ] && same=$((same+1)); done
  echo "$tg: $same of $tot steps identical (of 20)"; [ $tot = 20 ] && [ $same = 20 ]
}
pair grey_s8 ${ND[0]} zie3 z19zie3S8 32020 &
pair mg_fp3a1 ${ND[1]:-${ND[0]}} zie3 fp3a1 5760 MGROUPS=4 &
wait
ok=0; cmp_pair grey_s8 32020 || ok=1; cmp_pair mg_fp3a1 5760 || ok=1
[ $ok = 0 ] && echo "GATE6 PASS ($SHA)" || echo "GATE6 FAIL ($SHA)"; exit $ok
