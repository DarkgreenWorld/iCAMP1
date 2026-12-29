# 帮助页示例：逐位相同；和其余对拍用同一条规则，只有 βNRI/βNTI/NRI/NTI 各函数返回的 SES（$index）允许末位差（strict.R，<= 1e-14）
source(file.path(Sys.getenv("ICAMP_ROOT", "D:/iCAMP-Cpp"), "tests/lib/strict.R")); dir <- commandArgs(TRUE)[1]; rd <- function(p) { x <- unlist(lapply(list.files(dir, p, full.names = TRUE), readRDS), recursive = FALSE); names(x) <- sapply(x, `[[`, "f"); x }
o <- rd("^orig_"); n <- rd("^new_"); man <- sub("[.]Rd$", "", list.files(file.path(Sys.getenv("ICAMP_ROOT", "D:/iCAMP-Cpp"), "bundle/iCAMP_Cpp_Rewrite_Bundle/source_code/iCAMP_v1.9.1/man"), "Rd$"))
if (!setequal(names(o), man) || !setequal(names(n), man) || anyDuplicated(names(o)) || anyDuplicated(names(n))) { cat("示例集合与帮助页清单不同\n"); quit(status = 1) }
# RC.bin.bigc、RC.bin.cm 的示例用 loop 模式，原版在主进程里抽随机群落，数值不可比（由 loop_case.R 对拍）：这里核对能跑、结构与名称相同、观测值以外的数值在合理范围
blank <- function(x) if (is.list(x)) { x[] <- lapply(x, blank); x } else if (is.double(x)) { x[!is.na(x)] <- 0; x } else x
nums <- function(x) if (is.list(x)) unlist(lapply(x, nums)) else if (is.double(x)) as.vector(x)
res <- do.call(rbind, lapply(sort(man), function(f) { x <- o[[f]]; y <- n[[f]]; ex <- x$r$err; ey <- y$r$err; d <- ""
  st <- if (is.null(x$r) || is.null(y$r)) { if (is.null(x$r) && is.null(y$r)) "无示例" else "只有一边有示例" } else if (!is.null(ex) && !is.null(ey)) { if (identical(ex, ey)) "报错相同" else "报错内容不同" } else if (!is.null(ey)) "新版报错" else if (!is.null(ex)) "原版报错新版可用"
    else if (f %in% c("RC.bin.bigc", "RC.bin.cm")) { z <- strict(blank(x$r), blank(y$r)); d <- z$where; v <- nums(y$r$obj$RCbin); if (z$status == "逐位相同" && length(v) && all(abs(v[!is.na(v)]) <= 1)) "loop 模式：结构相同、取值合理，数值由 loop_case.R 对拍" else "不同" }
    else { z <- strict(x$r, y$r, if (grepl("^b?N[RT]I(n?[.]p|[.])", f)) "^\\$obj\\$[^$@]+\\$index(\\$[^$@]+)?$" else FALSE); d <- z$where; z$status }
  data.frame(f = f, status = st, info = x$info, sec = paste(round(x$sec, 1), round(y$sec, 1)), detail = substr(paste(c(ex, ey, d), collapse = " | "), 1, 230)) }))
write.csv(res, file.path(dir, "compare.csv"), row.names = FALSE, fileEncoding = "UTF-8"); print(table(res$status)); print(res[!(res$status %in% c("逐位相同", "无示例")), ], right = FALSE)
if (!all(res$status %in% c("逐位相同", "SES 末位差") | grepl("^loop 模式", res$status))) quit(status = 1)
