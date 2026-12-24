#!/bin/bash
# run.sh k nA nB [T]
k=$1; nA=$2; nB=$3
read L U T0 < <(python3 -c "from bounds import ceil_e;from claims import claims;print(ceil_e($k),ceil_e($k+1)-1,claims[$k][0])")
T=${4:-$T0}
./mitm $k $L $U $T $nA $nB > out_k${k}_T${T}.txt 2> log_k${k}_T${T}.txt
cat log_k${k}_T${T}.txt; echo "sols:"; cat out_k${k}_T${T}.txt
