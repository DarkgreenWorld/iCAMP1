#!/bin/bash
# 用法：fuzz.sh <目录> <起始> <结束> [new|both]，4 个进程并行
cd /d/iCAMP-Cpp; . ./env.sh; D=$1; A=$2; B=$3; W=${4:-both}; mkdir -p "$D"; n=$(( (B-A+4)/4 ))
for side in orig new; do [ $side = orig ] && [ $W = new ] && continue
  for k in 0 1 2 3; do s=$((A+k*n)); e=$((s+n-1)); [ $e -gt $B ] && e=$B; [ $s -le $B ] && Rscript tests/lib/run_side.R $side $s $e "$D" 2>&1 | tail -3 & done; wait
done
Rscript tests/lib/compare.R "$D"
