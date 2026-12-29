# 大群落（S=1200）对拍：βMNTD 走最近邻表的路径。Rscript big_case.R orig|new <k> <n> <目录>
a <- commandArgs(TRUE); side <- a[1]; k <- as.integer(a[2]); n <- as.integer(a[3]); dir <- a[4]; root <- Sys.getenv("ICAMP_ROOT", "D:/iCAMP-Cpp")
source(file.path(root, "tests/lib/fake_cluster.R")); source(file.path(root, "tests/lib/cases.R"))
suppressPackageStartupMessages(library(iCAMP, lib.loc = file.path(root, if (side == "orig") "Rlib-orig" else Sys.getenv("ICAMP_NEWLIB", "Rlib-new")))); install_fake(); skip_gc()
g <- expand.grid(f = c("bNTIn.p", "bNTI.big", "bmntd", "bmntd.big", "mntdn", "NTI.p"), w = c(TRUE, FALSE), ex = c(FALSE, TRUE), tie = c("random", "equal"), dens = c(0.12, 0.5), stringsAsFactors = FALSE)
g <- g[!(g$ex & g$f %in% c("mntdn", "NTI.p")), ]; sel <- which(seq_len(nrow(g)) %% n == k %% n)
fell <- new.env(); if (side == "new") for (m in ls(asNamespace("iCAMP"), all.names = TRUE, pattern = "^[.]v191_")) local({ m <- m; f0 <- get(m, asNamespace("iCAMP")); assignInNamespace(m, function(...) { fell$n <- c(fell$n, m); f0(...) }, "iCAMP") })
ref <- if (side == "new") unlist(lapply(list.files(dir, "^orig_", full.names = TRUE), readRDS), recursive = FALSE); if (side == "new") names(ref) <- sapply(ref, `[[`, "id")
out <- lapply(sel, function(i) { z <- g[i, ]; set.seed(100 * (z$tie == "equal") + 10 * (z$dens > 0.3)); S <- 1200; N <- 5
  t <- rand_tree(S, z$tie); m <- matrix(rbinom(N * S, 1, z$dens) * (1L + rpois(N * S, 3)), N, S, dimnames = list(paste0("s", 1:N), t$tip.label)); m <- m[, colSums(m) > 0]
  d <- cophenetic(t)[colnames(m), colnames(m)]; wd <- file.path(root, "tmp", paste0("big_", side, i)); unlink(wd, recursive = TRUE); dir.create(wd)
  arg <- switch(z$f, bNTIn.p = list(m, d, nworker = 2, weighted = z$w, exclude.consp = z$ex, rand = 6, sig.index = "SES", output.bMNTD = TRUE, detail.null = TRUE, correct.special = FALSE),
    bNTI.big = list(m, pd.desc = "pd.desc", pd.spname = colnames(d), pd.wd = wd, nworker = 2, weighted = z$w, exclude.consp = z$ex, rand = 6, output.dtail = TRUE, RC = FALSE, trace = FALSE),
    bmntd = list(m, d, abundance.weighted = z$w, exclude.conspecifics = z$ex), bmntd.big = list(m, pd.desc = "pd.desc", pd.spname = colnames(d), pd.wd = wd, abundance.weighted = z$w, exclude.conspecifics = z$ex),
    mntdn = list(m, d, abundance.weighted = z$w), NTI.p = list(m, d, nworker = 2, weighted = z$w, rand = 6, output.MNTD = TRUE, sig.index = "all"))
  if (grepl("big", z$f)) { p <- bigmemory::big.matrix(nrow(d), ncol(d), type = "double", backingfile = "pd.bin", backingpath = wd, descriptorfile = "pd.desc"); p[, ] <- d; bigmemory::flush(p); rm(p) }
  spy_reset(i); if (side == "new") use_spied(ref[[as.character(i)]]$spy); fell$n <- character(0); set.seed(i)
  r <- tryCatch(suppressWarnings(suppressMessages(do.call(getExportedValue("iCAMP", z$f), arg))), error = function(e) structure(list(msg = conditionMessage(e)), class = "caseerror"))
  after <- runif(1); gc(); unlink(wd, recursive = TRUE)
  c(list(id = i, f = z$f, info = paste(names(z), z, collapse = " "), ses = z$f %in% c("bNTIn.p", "bNTI.big", "NTI.p"), r = list(res = r, after = after), fallback = unique(fell$n)), if (side == "orig") list(spy = list(com = spy$com, perm = spy$perm))) })
saveRDS(out, file.path(dir, sprintf("%s_%02d.rds", side, k)))
