#!/usr/bin/env bash
# optional second worker for quant_pairs.sh, from the end of the list. Safe because each run is claimed by an atomic lock directory.
cd ~/data/platform-footprint; sed -n "/^cd /,/^  if grep/p" ~/code/platform-footprint/quant_pairs.sh > work/fn.sh; ! grep -q xargs work/fn.sh || exit 1; source work/fn.sh; export -f one
tac runs.txt | xargs -P 14 -I{} bash -c "one {}"; echo MOREDONE
