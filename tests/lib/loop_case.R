# RC.bin.bigc、RC.bin.cm 的 loop 模式（直接调用时的默认值）：原版在主进程里抽随机群落。
# 原版 loop 跑一遍；再用同一随机起点跑原版 "no" 模式录下群落（两种模式抽样代码相同），注入新版比较。
root <- Sys.getenv("ICAMP_ROOT", "D:/iCAMP-Cpp"); lib <- Sys.getenv("ICAMP_TESTLIB", file.path(root, "tests/lib")); source(file.path(lib, "fake_cluster.R")); source(file.path(lib, "strict.R")); a <- commandArgs(TRUE); f <- file.path(a[2], "loop.rds")
suppressPackageStartupMessages(library(iCAMP, lib.loc = file.path(root, if (a[1] == "orig") "Rlib-orig" else Sys.getenv("ICAMP_NEWLIB", "Rlib-new")))); install_fake(); skip_gc()
data("example.data"); X <- example.data; q <- function(e) suppressWarnings(suppressMessages(e))
g <- expand.grid(sig = c("RC", "Confidence", "SES"), w = c(TRUE, FALSE), us = c("null", "sum"), dn = c(FALSE, TRUE), dir = c(FALSE, TRUE), stringsAsFactors = FALSE)
g <- rbind(cbind(f = "RC.bin.bigc", g), cbind(f = "RC.bin.cm", g), cbind(f = "RC.bin.cm", g)); g$pool <- rep(c("", "分组", "分组+给定频率"), each = nrow(g) / 3); mg <- data.frame(g = rep_len(c("a", "b"), nrow(X$comm)), row.names = rownames(X$comm))
if (!requireNamespace("DirichletReg", quietly = TRUE)) g <- g[!g$dir, ]
ref <- if (a[1] == "new") readRDS(f); res <- vector("list", nrow(g))
for (i in seq_len(nrow(g))) { z <- g[i, ]; cm <- as.matrix(X$comm); if (z$dir) cm <- cm / rowSums(cm)
  arg <- list(com = cm, sp.bin = X$sp.bin, rand = 12, nworker = 2, weighted = z$w, unit.sum = if (z$us == "sum") rowSums(cm), sig.index = z$sig, detail.null = z$dn, output.bray = TRUE, dirichlet = z$dir)
  if (z$f == "RC.bin.cm") arg$meta.group <- mg
  if (z$pool == "分组+给定频率") { set.seed(900 + i); fr <- t(sapply(c("a", "b"), function(k) colSums(X$comm[mg$g == k, ] > 0))); fr[fr == 0 & runif(length(fr)) < .3] <- 1; ab <- fr * rexp(length(fr)); arg <- c(arg, list(meta.frequency = fr, meta.ab = ab / rowSums(ab))) }
  run <- function(m) tryCatch(q(do.call(z$f, c(arg, big.method = m))), error = function(e) paste("报错:", conditionMessage(e)))
  if (a[1] == "orig") { spy_reset(1); set.seed(50 + i); s0 <- .Random.seed; loop <- run("loop"); spy$wseed <- s0; no <- run("no"); res[[i]] <- list(loop = loop, no = no, com = spy$com)
  } else { use_spied(list(com = ref[[i]]$com, perm = list())); y <- run("loop"); r <- ref[[i]]$loop
    st <- if (is.character(r)) { if (identical(r, y)) "报错相同" else "不同" } else if (is.character(y)) paste("不同:", y) else { k <- strict(list(res = r), list(res = y), if (z$sig == "SES") ses_path(z$f) else FALSE); if (k$status == "不同") paste("不同:", k$where) else k$status }
    res[[i]] <- cbind(z, status = st) } }
if (a[1] == "orig") saveRDS(res, f) else { res <- do.call(rbind, res); print(table(res$status)); if (nrow(res) != length(ref)) stop("用例个数不符"); print(res[res$status != "逐位相同", ], right = FALSE); write.csv(res, file.path(a[2], "loop.csv"), row.names = FALSE, fileEncoding = "UTF-8"); if (!all(res$status == "逐位相同" | res$status == "SES 末位差" | res$status == "报错相同")) quit(status = 1) }
