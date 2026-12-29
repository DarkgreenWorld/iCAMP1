#!/bin/bash
# 编译并把新包装到 D:/iCAMP-Cpp/Rlib-new
cd /d/iCAMP-Cpp; . ./env.sh
Rscript -e 'Rcpp::compileAttributes("D:/iCAMP-Cpp/iCAMP")' >/dev/null
export MAKEFLAGS=-j4
touch /d/iCAMP-Cpp/iCAMP/src/*.cpp      # make 不跟踪头文件，每次都全部重编
R CMD INSTALL --no-docs --no-multiarch --no-test-load --library="$NEW" iCAMP 2>&1 | grep -E "error|kernels|exports.cpp.*warning|tree.cpp.*warning|DONE|ERROR|Error" | tail -${1:-15}

