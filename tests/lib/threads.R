# 线程数不影响结果：nworker = 1 与 8 逐比特一致（同一个种子）
root <- Sys.getenv("ICAMP_ROOT", "D:/iCAMP-Cpp"); suppressPackageStartupMessages(library(iCAMP, lib.loc = file.path(root, Sys.getenv("ICAMP_NEWLIB", "Rlib-new")))); source(file.path(root, "tests/lib/cases.R"))
q <- function(e) { sink(nullfile()); on.exit(sink()); suppressWarnings(suppressMessages(e)) }
data("example.data"); X <- example.data; set.seed(1); t <- rand_tree(1500, "random"); m <- matrix(rbinom(12 * 1500, 1, .3) * (1L + rpois(12 * 1500, 5)), 12, 1500, dimnames = list(paste0("s", 1:12), t$tip.label))
run <- function(nw) { options(iCAMP.threads = nw); wd <- file.path(root, "tmp", paste0("thr", nw)); unlink(wd, recursive = TRUE); dir.create(wd); pd <- q(pdist.big(t, wd = file.path(wd, "pd"), nworker = nw))
  pdm <- bigmemory::attach.big.matrix(dget(file.path(wd, "pd", "pd.desc")))[, ]; dimnames(pdm) <- list(pd$tip.label, pd$tip.label); dg <- list(m, pd.desc = pd$pd.file, pd.spname = pd$tip.label, pd.wd = pd$pd.wd)
  r <- list(pd = pdm, droot = q(tree.droot(t, nworker = nw)), root = q(midpoint.root.big(t, pd$pd.file, pd$tip.label, pd$pd.wd, nworker = nw)))
  set.seed(9); r$bNTI.big <- q(do.call(bNTI.big, c(dg, nworker = nw, rand = 50, output.dtail = TRUE, trace = FALSE)))
  set.seed(9); r$bNTIn <- q(bNTIn.p(m, pdm, nworker = nw, rand = 50, sig.index = "SES", detail.null = TRUE)); set.seed(9); r$bNRIn <- q(bNRIn.p(m, pdm, nworker = nw, rand = 50, sig.index = "SES", detail.null = TRUE))
  set.seed(9); r$NTI <- q(NTI.p(m, pdm, nworker = nw, rand = 50, sig.index = "all")); r$bmntd.big <- q(do.call(bmntd.big, dg)); r$bmntd <- q(bmntd(m, pdm))
  for (s in c("RC", "SES", "Confidence")) { set.seed(9); r[[paste0("RC.", s)]] <- q(RC.pc(m, rand = 200, nworker = nw, sig.index = s, detail.null = TRUE)) }
  # 190 个样本 = 17,955 个样本对，超过一个 RC 分块（16,384）
  set.seed(4); m2 <- matrix(rpois(190 * 60, .8), 190, 60, dimnames = list(paste0("s", 1:190), paste0("sp", 1:60))); m2[, 1] <- m2[, 1] + 1; b2 <- data.frame(b = rep(1:3, 20), row.names = colnames(m2))
  for (s in c("RC", "SES")) { set.seed(9); r[[paste0("RC190.", s)]] <- q(RC.pc(m2, rand = 60, nworker = nw, sig.index = s, detail.null = TRUE)); set.seed(9); r[[paste0("RCbin190.", s)]] <- q(RC.bin.bigc(m2, b2, rand = 60, nworker = nw, sig.index = s, detail.null = TRUE)) }
  set.seed(9); r$RC.dirichlet <- q(RC.pc(m / rowSums(m), rand = 100, nworker = nw, sig.index = "RC", detail.null = TRUE, dirichlet = TRUE))
  for (s in c("SES.RC", "Confidence")) { set.seed(9); z <- q(icamp.big(X$comm, X$tree, pd.wd = file.path(wd, paste0("i", s)), output.wd = wd, rand = 100, nworker = nw, bin.size.limit = 5, sig.index = s, phylo.metric = "both", phylo.rand.scale = "both", taxa.rand.scale = "both", detail.null = TRUE)); z$detail$setting <- NULL; r[[paste0("icamp.", s)]] <- z }
  gc(); r }
a <- run(1); b <- run(8); a$root$pd.wd <- b$root$pd.wd <- NULL; st <- data.frame(项目 = names(a), 逐比特一致 = mapply(identical, a, b), row.names = NULL); print(st); out <- commandArgs(TRUE)[1]; if (!is.na(out)) write.csv(st, out, row.names = FALSE, fileEncoding = "UTF-8"); if (!all(st[[2]])) quit(status = 1)
