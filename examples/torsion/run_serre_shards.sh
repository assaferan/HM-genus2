#!/bin/bash
# Run examples/torsion/serre_unique.m per curve and bank the output as evidence/serre/serre_<idx>.out.
# Run from the repository root.
#
#   IDXS="1 2 28 29" MAXJOBS=2 bash examples/torsion/run_serre_shards.sh
#
# Memory grows roughly like dim^2 (about 4.5 GB at dim 6827). On a 48 GB machine keep
# dim <= ~8.3k at 3-4 jobs, and run dim 11-15k one at a time. dim 22719 (idx 26, 27) needs a larger
# machine; the Q(sqrt3) spaces idx 34-39 (dim 31774-76606, 3.4-38 h, up to ~400 GB) are covered by
# the banked kernel_torsion.m output instead (examples/torsion/serre_gate.m).
set -u
cd "$(dirname "$0")/../.." || exit 1
MAGMA=${MAGMA:-magma}
IDXS=${IDXS:-"1 2 28 29"}
MAXJOBS=${MAXJOBS:-3}
mkdir -p evidence/serre
for i in $IDXS; do
  while [ "$(jobs -rp | wc -l)" -ge "$MAXJOBS" ]; do sleep 10; done
  echo "  [$(date +%H:%M:%S)] start idx $i"
  ( "$MAGMA" -b idx:="$i" examples/torsion/serre_unique.m < /dev/null > "evidence/serre/serre_$i.out.tmp" 2>&1 \
      && mv "evidence/serre/serre_$i.out.tmp" "evidence/serre/serre_$i.out" ) &
done
wait
echo "all done at $(date)"
grep -h "^SERRE-UNIQUE" evidence/serre/serre_*.out | sort -t= -k2 -n
