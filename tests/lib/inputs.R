# 合成测试输入：write 固化一份副本；check 用脚本 + 种子重新生成并逐位比较
root <- Sys.getenv("ICAMP_ROOT", "D:/iCAMP-Cpp"); source(file.path(root, "tests/lib/cases.R")); f <- file.path(root, "tests/fixtures/fuzz_inputs.rds"); suppressPackageStartupMessages(library(iCAMP, lib.loc = file.path(root, "Rlib-orig"))); source(file.path(root, "tests/lib/arg_cases.R"))
x <- c(lapply(c(1001:2300, 3001:4053, 5001:5480), make_case), list(list(A0 = A0, list = ARG_LIST)))
if (commandArgs(TRUE)[1] == "write") saveRDS(x, f) else { y <- readRDS(f); ok <- isTRUE(all.equal(x, y, tolerance = 0)) && all(mapply(function(a, b) identical(a$args$comm, b$args$comm) && identical(a$dis, b$dis), x, y)) && identical(ARG_LIST, y[[length(y)]]$list); cat(length(x) - 1 + ARG_N, "组输入一致:", ok, "\n"); if (!ok) quit(status = 1) }
