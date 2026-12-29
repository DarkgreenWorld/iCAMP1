# 用法：Rscript compare.R <目录> [显示几条] [应有的编号，如 1001:2300]；逐例比较原版与新版输出（标准见 strict.R）
a <- commandArgs(TRUE); dir <- a[1]; root <- Sys.getenv("ICAMP_ROOT", "D:/iCAMP-Cpp"); source(file.path(Sys.getenv("ICAMP_TESTLIB", file.path(root, "tests/lib")), "strict.R"))
rd <- function(p) { x <- unlist(lapply(list.files(dir, p, full.names = TRUE), readRDS), recursive = FALSE); names(x) <- sapply(x, `[[`, "id"); x }
o <- rd("^orig_"); n <- rd("^new_")
# 两边的用例必须一一对应：编号不重复、不缺（按应有清单核对，两边同时少了也算错）、函数和说明都相同
bad_set <- c(if (!length(o)) "没有用例", if (anyDuplicated(names(o)) || anyDuplicated(names(n))) "编号重复", if (!setequal(names(o), names(n))) paste("两边用例不同：", paste(head(c(setdiff(names(o), names(n)), setdiff(names(n), names(o))), 10), collapse = " ")))
if (length(a) > 2) { r <- as.integer(strsplit(a[3], ":")[[1]]); if (!setequal(names(n), as.character(r[1]:r[2]))) bad_set <- c(bad_set, paste("应有", a[3], "，实际", length(n), "组")) }
if (length(bad_set)) { cat("用例集合有误：", bad_set, "\n"); quit(status = 1) }
# 原版报错的，新版必须报同样的错；原版报错而新版不报，一律算未过
tidy <- function(s) gsub("^(one node produced an error|[0-9]+ nodes produced errors; first error): ", "", gsub("(Mon|Tue|Wed|Thu|Fri|Sat|Sun) [A-Z][a-z]{2} +[0-9]+ [0-9:]{8} [0-9]{4}", "<时间>", gsub("[^ \"']*(wd|e2e)_(orig|new)_[0-9]+/", "<目录>/", s)))      # 真集群会在工作进程的报错前加一句“one node produced an error: ”； 报错信息里的时间
caught <- function(x) inherits(x, "caseerror")
warn <- function(w) { w <- tidy(gsub("TempSave[.][0-9]{14}", "TempSave.<时间>", w)); w <- w[!grepl("restarting interrupted promise evaluation", w)]; k <- grepl("coercion to integer range", w); c(w[!k], unique(w[k])) }      # 警告连条数一起比；例外：R 提示“参数上次求值没成功”的那句不比，“超出整数范围”只比有没有
plain <- function(x) { if (is.list(x) && !is.null(x$warned)) x$warned <- warn(x$warned); if (is.list(x) && is.character(x$files)) x$files <- sub("TempSave[.][0-9]{14}", "TempSave.<时间>", x$files); if (caught(x)) x$msg <- tidy(x$msg) else if (is.list(x) && !is.data.frame(x)) for (k in seq_along(x)) if (caught(x[[k]])) x[[k]]$msg <- tidy(x[[k]]$msg); x }
top <- function(x) if (caught(x)) x$msg else if (is.list(x) && caught(x$res)) x$res$msg
res <- do.call(rbind, lapply(names(n), function(i) {
  x <- o[[i]]; y <- n[[i]]; if (!identical(x$f, y$f) || !identical(x$info, y$info) || !identical(isTRUE(x$ses), isTRUE(y$ses))) stop("用例说明不一致：", i); x$r <- plain(x$r); y$r <- plain(y$r)
  eo <- top(x$r); en <- top(y$r); d <- ""
  st <- if (!is.null(eo) && !is.null(en)) { d <- paste0(if (eo == en) eo else paste("原版:", eo, "/ 新版:", en), if (!identical(x$r$after, y$r$after)) "（报错前用掉的随机数个数不同）"); if (eo == en) { if (!identical(x$r$after, y$r$after)) "报错相同，用掉的随机数个数不同" else if (grepl("cannot allocate|memory limit|No space left|Cannot allocate", eo)) "内存或磁盘不足，不作数" else if (grepl("reached elapsed time limit", eo)) { if (grepl(" rand Inf_ ", x$info)) "两边都没算完，不能比较" else "两边都超时" } else if (!grepl("elapsed time", eo) && !identical(x$r[c("files", "path", "warned")], y$r[c("files", "path", "warned")])) "报错相同，留下的文件或警告不同" else "报错相同" } else if (grepl("reached elapsed time limit", eo) && grepl("the tree has a cycle, a wrong node number, or a node without a path", en)) { if (isTRUE(x$r$proof)) "原版停不下来，新版给出报错" else "原版只是超时，没有证实停不下来" } else "报错内容不同" }
    else if (!is.null(eo)) { d <- paste("原版:", eo); "原版报错新版不报" }
    else if (!is.null(en)) { d <- paste("新版:", en); "新版报错" } else { z <- strict(x$r, y$r, if (isTRUE(x$ses)) ses_path(x$f, x$info) else FALSE); d <- z$where; z$status }
  data.frame(id = as.integer(i), f = x$f, status = st, fallback = paste(y$fallback, collapse = " "), info = x$info, detail = substr(d, 1, 300))
}))
write.csv(res, file.path(dir, "compare.csv"), row.names = FALSE, fileEncoding = "UTF-8")
print(table(res$f, res$status)); if (k <- sum(grepl("替身集群：", res$detail))) cat("其中", k, "组停在创建集群那一步（nworker 不合法），由真实集群核对第 10 项另外核对\n"); cat("走回退代码的用例：\n"); print(table(res$f, ifelse(res$fallback == "", "C++", "回退"))); bad <- res[!(res$status %in% c("逐位相同", "原版停不下来，新版给出报错", "两边都没算完，不能比较")), ]
for (i in head(seq_len(nrow(bad)), as.integer(c(a[2], 25)[1 + is.na(a[2])]))) cat(paste(bad[i, ], collapse = " ; "), "\n")
# 每个用例走的是 C++ 还是哪段回退代码，与固化的清单逐例核对：应该走 C++ 的不许悄悄退回去，反过来也不行
f <- file.path(root, "tests/fixtures/expected_path.csv"); ok <- TRUE
if (length(a) > 2 && res$id[1] < 1000) { off <- res$fallback != "" & res$status != "报错相同" & !grepl("taxo.metric jaccard|omit.option omit ds 2$", res$info); if (any(off)) { ok <- FALSE; cat("端到端、大群落用例都应走 C++，这些走了回退（报错的、jaccard、去掉小 bin 后有空样本的除外）：", res$id[off], "\n") } } else if (length(a) > 2) { p <- read.csv(f, fileEncoding = "UTF-8", colClasses = c("integer", "character")); p <- p[match(res$id, p$id), 2]; w <- which(is.na(p) | p != res$fallback)
  cat("执行路径与清单一致：", length(w) == 0, "\n"); if (length(w)) { ok <- FALSE; print(head(data.frame(res[w, c("id", "f", "info")], 应为 = p[w], 实际 = res$fallback[w]), 10)) } }
if (!ok || any(!(res$status %in% c("逐位相同", "SES 末位差", "报错相同", "原版停不下来，新版给出报错", "两边都没算完，不能比较")))) quit(status = 1)      # 只有随机次数为无穷大的几组允许两边都没算完
