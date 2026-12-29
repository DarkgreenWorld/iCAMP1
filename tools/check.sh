#!/bin/bash
# R CMD check --as-cran（含帮助页示例；不建 PDF 手册，本机没有 LaTeX）：check.sh <空目录，里面有 pkg/>
# 示例 big.mantel.correlog 是没有重写的原版代码，30 个物种也要占 3 GB 以上内存；电脑空闲内存不到 7 GB 时别跑
. /d/iCAMP-Cpp/env.sh; cd "$1" || exit 1; export _R_CHECK_FORCE_SUGGESTS_=false MAKEFLAGS=-j2 R_MAX_VSIZE=${R_MAX_VSIZE:-6000M}
R CMD build pkg > build.log 2>&1; R CMD check --as-cran --no-manual iCAMP_1.9.1.9001.tar.gz > check.log 2>&1; grep -v "OK$" check.log
