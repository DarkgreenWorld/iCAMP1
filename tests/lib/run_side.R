# 用法：Rscript run_side.R orig|new <起始id> <结束id> <目录>
a <- commandArgs(TRUE); side <- a[1]; ids <- as.integer(a[2]):as.integer(a[3]); dir <- a[4]
root <- Sys.getenv("ICAMP_ROOT", "D:/iCAMP-Cpp")
lib <- Sys.getenv("ICAMP_TESTLIB", file.path(root, "tests/lib")); source(file.path(lib, "fake_cluster.R")); source(file.path(lib, "cases.R"))
suppressPackageStartupMessages(library(iCAMP, lib.loc = file.path(root, if (side == "orig") "Rlib-orig" else Sys.getenv("ICAMP_NEWLIB", "Rlib-new"))))
stopifnot(as.character(packageVersion("iCAMP")) == if (side == "orig") "1.9.1" else "1.9.1.9002")
if (max(ids) > 6000 && min(ids) < 20000 || max(ids) > 30000) source(file.path(lib, "arg_cases.R"))
if (max(ids) > 20000) source(file.path(lib, "cm_cases.R"))
wd <- file.path(root, "tmp", paste0("wd_", side, "_", ids[1])); unlink(wd, recursive = TRUE); dir.create(wd, recursive = TRUE)
install_fake()      # 新版的回退路径也走同一个替身
skip_gc()
fell <- new.env(); fell$n <- character(0)      # 新版哪些用例走了回退（保留的原版代码）
if (side == "new") for (n in ls(asNamespace("iCAMP"), all.names = TRUE, pattern = "^[.]v191_")) local({
  m <- n; f0 <- get(m, asNamespace("iCAMP")); assignInNamespace(m, function(...) { fell$n <- c(fell$n, m); f0(...) }, "iCAMP")
})
ref <- if (side == "new") unlist(lapply(list.files(dir, "^orig_", full.names = TRUE), readRDS), recursive = FALSE)
if (side == "new") names(ref) <- sapply(ref, function(x) x$id)
out <- lapply(ids, function(i) {
  cs <- make_case(i)
  spy_reset(500000 + i)
  if (side == "new") { z <- ref[[as.character(i)]]$r; spy$loose <- inherits(z, "caseerror") || inherits(z$res, "caseerror") || (isTRUE(cs$loop) && grepl("^icamp", cs$f)); use_spied(ref[[as.character(i)]]$spy); options(iCAMP.legacy = TRUE) }
  fell$n <- character(0); t0 <- proc.time()[[3]]
  r <- run_case(cs, wd)
  ses <- if (cs$f == "qpen.cm") TRUE else if (cs$f %in% c("bNTI.big", "bNTI.big.cm")) !isTRUE(cs$args$RC) || isTRUE(cs$args$output.dtail) else if (isTRUE(cs$arg)) grepl("^icamp", cs$f) || (is.null(cs$args$sig.index) && !grepl("^RC", cs$f)) || isTRUE(is.character(cs$args$sig.index) && cs$args$sig.index[1] %in% c("SES", "all", "NRI", "NTI", "bNRI", "bNTI")) else any(cs$args$sig.index %in% c("SES", "all", if (isTRUE(cs$cm)) c("NRI", "NTI", "bNRI", "bNTI")))
  c(list(id = i, f = cs$f, info = cs$info, ses = ses, r = r, fallback = unique(fell$n), sec = proc.time()[[3]] - t0), if (side == "orig") list(spy = list(com = spy$com, perm = spy$perm, pool = spy$pool)))
})
saveRDS(out, file.path(dir, sprintf("%s_%05d.rds", side, ids[1])))
invisible(gc0()); unlink(wd, recursive = TRUE)
