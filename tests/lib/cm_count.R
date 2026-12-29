# 打印带元群落用例的最后一个编号（三行：模糊、边角、逐个参数），供 run_all_verification.R 决定范围
root <- Sys.getenv("ICAMP_ROOT", "D:/iCAMP-Cpp"); lib <- Sys.getenv("ICAMP_TESTLIB", file.path(root, "tests/lib")); for (f in c("fake_cluster.R", "cases.R")) source(file.path(lib, f))
suppressPackageStartupMessages(library(iCAMP, lib.loc = file.path(root, "Rlib-orig"))); source(file.path(lib, "arg_cases.R")); source(file.path(lib, "cm_cases.R")); cat("\n最后编号", 21000 + 80 * length(CM_F), "\n最后编号", 23000 + 3 * length(CM_EDGES) * length(CM_F), "\n最后编号", 30000 + CM_N, "\n"); print(table(CM_LIST$f))
