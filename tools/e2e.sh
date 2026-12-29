#!/bin/bash
cd /d/iCAMP-Cpp; . ./env.sh; D=${1:-D:/iCAMP-Cpp/tmp/e2e}; mkdir -p $D
for side in orig new; do [ $side = orig ] && [ "$2" = new ] && continue
for g in 1,5,9,13 2,6,10 3,7,11 4,8,12,14; do Rscript tests/lib/e2e_side.R $side $g $D 2>&1 | grep -v "^Read\|^$" | tail -4 & done; wait; done
Rscript tests/lib/compare.R $D
