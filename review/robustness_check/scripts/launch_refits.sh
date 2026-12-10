#!/bin/bash
cd /home/gencore/gas361/3_DATA/VF/nm1_check; mkdir -p refit/logs
P=/home/gencore/gas361/decipher/bin/python
( for s in "interneuron 0" "interneuron 1" "interneuron 2" "interneuron 0 --nomicro" "astrocyte 0" "astrocyte 1" "astrocyte 0 --nomicro"; do set -- $s; $P -u refit.py --lineage $1 --seed $2 $3 --threads 4 > refit/logs/$1_seed$2$3.log 2>&1; done ) &
$P -u refit.py --lineage excitatory --seed 0 --threads 7 > refit/logs/excitatory_seed0.log 2>&1 &
$P -u refit.py --lineage excitatory --seed 1 --threads 7 > refit/logs/excitatory_seed1.log 2>&1 &
$P -u refit.py --lineage excitatory --seed 0 --nomicro --threads 7 > refit/logs/excitatory_seed0--nomicro.log 2>&1 &
wait
