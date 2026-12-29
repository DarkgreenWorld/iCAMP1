# 打印参数用例的最后一个编号，供 run_all_verification.R 决定范围：用例加了多少就跑多少，不写死
root <- Sys.getenv("ICAMP_ROOT", "D:/iCAMP-Cpp"); source(file.path(root, "tests/lib/fake_cluster.R")); source(file.path(root, "tests/lib/cases.R"))
suppressPackageStartupMessages(library(iCAMP, lib.loc = file.path(root, "Rlib-orig"))); source(file.path(root, "tests/lib/arg_cases.R")); cat("\n最后编号", 6000 + ARG_N, "\n")
