#!/bin/bash
# 只编译检查 C++（不装包）
cd /d/iCAMP-Cpp; . ./env.sh; mkdir -p tmp/obj; cd iCAMP/src
INC="-I../../tools/R/include -isystem ../../Rlib/Rcpp/include -isystem ../../Rlib/BH/include -isystem ../../Rlib/bigmemory/include"
for f in tree kernels exports; do g++ -std=gnu++17 $INC -O2 -Wall -Wextra -Wno-unused-parameter -Wno-ignored-attributes -Wno-cast-function-type -fopenmp -ffp-contract=off -c $f.cpp -o ../../tmp/obj/$f.o 2>&1 | grep -E "error|warning" | head -20 & done; wait
