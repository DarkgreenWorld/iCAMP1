# 真实数据（Publication2：100WS 地下水，28,644 OTU × 91 样本）端到端。
# 用法：Rscript tests/realdata_bench.R <nworker> <输出目录>
a <- commandArgs(TRUE); nw <- as.integer(a[1]); wd <- a[2]
R <- file.path(Sys.getenv("ICAMP_ROOT", "D:/iCAMP-Cpp"), "tests/fixtures/realdata")
suppressPackageStartupMessages({ library(ape); library(iCAMP, lib.loc = file.path(Sys.getenv("ICAMP_ROOT", "D:/iCAMP-Cpp"), "Rlib-new")) })
mode <- if (length(a) > 2) a[3] else "default"     # paper：发表结果的设置（special.method = "Simple"，meta.ab = NULL）；script：仓库脚本里另带 meta.ab
prof <- length(a) > 3
unlink(wd, recursive = TRUE); dir.create(wd, recursive = TRUE)
meta <- if (mode == "script") as.matrix(read.csv(file.path(R, "100WSc.estimateLog.meta.abs.csv"), row.names = 1, check.names = FALSE))[, 1]
comm <- t(as.matrix(read.csv(file.path(R, "100WSc.OTUtable.csv"), row.names = 1, check.names = FALSE)))
tree <- read.tree(file.path(R, "100WSc.Tree.nwk")); tree$tip.label <- gsub("'", "", tree$tip.label)
cat("样本", nrow(comm), "OTU", ncol(comm), "树叶", length(tree$tip.label), "有根", is.rooted(tree), "\n")
tm <- list(); tic <- function(n, e) { t0 <- proc.time()[[3]]; v <- force(e); tm[[n]] <<- proc.time()[[3]] - t0; cat(sprintf("%-28s %8.1f 秒\n", n, tm[[n]])); v }
q <- function(e) suppressMessages(e)
pd <- tic("谱系距离 pdist.big", q(pdist.big(tree, wd = file.path(wd, "pd"), nworker = nw)))
rt <- tic("中点定根 midpoint.root.big", q(midpoint.root.big(tree, pd.desc = pd$pd.file, pd.spname = pd$tip.label, pd.wd = pd$pd.wd, nworker = nw)))
set.seed(as.integer(Sys.getenv("BENCH_SEED", "1"))); if (prof) Rprof(file.path(wd, "prof.out"), interval = 0.02)
log <- character(0)
res <- tic("icamp.big（rand=1000）", withCallingHandlers(icamp.big(comm = comm, tree = rt$tree, pd.desc = pd$pd.file, pd.spname = pd$tip.label, pd.wd = pd$pd.wd,
  rand = 1000, ds = 0.2, pd.cut = 0.72, bin.size.limit = 48, phylo.rand.scale = "within.bin", taxa.rand.scale = "across.all", phylo.metric = "bMPD",
  sig.index = "SES.RC", nworker = nw, output.wd = wd, unit.sum = rowSums(comm), special.method = if (mode != "default") "Simple" else "depend", meta.ab = meta),
  message = function(m) { log <<- c(log, paste(format(Sys.time(), "%H:%M:%S"), conditionMessage(m))); invokeRestart("muffleMessage") }))
if (prof) { Rprof(NULL); s <- summaryRprof(file.path(wd, "prof.out")); print(head(s$by.self, 12)); print(head(s$by.total, 45)) }
writeLines(log, file.path(wd, "messages.log"))
saveRDS(list(res = res, time = tm), file.path(wd, "result.rds"))
mem <- system2("powershell", c("-NoProfile", "-Command", shQuote(sprintf("(Get-Process -Id %d).PeakWorkingSet64/1MB; (Get-Process -Id %d).PeakPagedMemorySize64/1MB", Sys.getpid(), Sys.getpid()))), stdout = TRUE)
cat("峰值工作集 / 私有内存 (MB):", mem, "\n")
