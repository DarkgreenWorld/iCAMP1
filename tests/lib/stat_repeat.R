# 独立重复实验：原版与新版各自用自己的随机数，跑 icamp.big（官方示例数据，rand = 1000）。
# Rscript stat_repeat.R orig|new <起> <止> <目录>
a <- commandArgs(TRUE); side <- a[1]; ids <- as.integer(a[2]):as.integer(a[3]); dir <- a[4]; root <- Sys.getenv("ICAMP_ROOT", "D:/iCAMP-Cpp"); rand <- 1000
source(file.path(root, "tests/lib/fake_cluster.R"))
suppressPackageStartupMessages(library(iCAMP, lib.loc = file.path(root, if (side == "orig") "Rlib-orig" else Sys.getenv("ICAMP_NEWLIB", "Rlib-new")))); if (side == "orig") { install_fake(); skip_gc() }
data("example.data")
for (i in ids) { wd <- file.path(root, "tmp", paste0("rep_", side, i)); unlink(wd, recursive = TRUE); dir.create(wd); if (side == "orig") spy_reset(70000 + i); set.seed((if (side == "orig") 10000 else 20000) + i); sink(nullfile())
  r <- suppressWarnings(suppressMessages(icamp.big(example.data$comm, example.data$tree, pd.wd = file.path(wd, "pd"), output.wd = wd, rand = rand, nworker = 2, bin.size.limit = 5, sig.index = "SES.RC", phylo.metric = "bMPD"))); sink()
  saveRDS(list(proc = as.matrix(r[[1]][, 3:7]), nri = as.matrix(r$detail$SigbMPDi[, -(1:2)]), rc = as.matrix(r$detail$SigBCa[, -(1:2)])), file.path(dir, sprintf("%s_%03d.rds", side, i))); gc(); unlink(wd, recursive = TRUE) }
