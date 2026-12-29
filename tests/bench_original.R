# 先跑 Rscript tests/realdata_bench.R 8 D:/iCAMP-Cpp/tmp/real paper（本脚本的输入取自它的结果和距离矩阵）。
# 原版 v1.9.1 各环节耗时（真实 PSOCK 集群，4 个进程），输入取自真实数据。集群启动时间单列。
Sys.setenv(R_LIBS = "D:/iCAMP-Cpp/Rlib-orig;D:/iCAMP-Cpp/Rlib")   # worker 也要能找到原版包
source("D:/iCAMP-Cpp/tests/lib/free_port.R"); Sys.setenv(R_PARALLEL_PORT = free_port(22400))
suppressPackageStartupMessages({ library(ape); library(iCAMP, lib.loc = "D:/iCAMP-Cpp/Rlib-orig") })
z <- readRDS("D:/iCAMP-Cpp/tmp/real/result.rds")$res$detail; sb <- z$taxabin$sp.bin; comm <- z$comm; us <- rowSums(comm); pdw <- "D:/iCAMP-Cpp/tmp/real/pd"
nm <- read.csv(file.path(pdw, "pd.taxon.name.csv"), row.names = 1)[, 1]; pd <- bigmemory::attach.big.matrix(dget(file.path(pdw, "pd.desc")))
out <- list(); rec <- function(...) { out[[length(out) + 1]] <<- data.frame(...); print(out[[length(out)]], row.names = FALSE) }
timed <- function(e) { mark <- NA; t0 <- proc.time()[[3]]
  withCallingHandlers(suppressWarnings(force(e)), message = function(m) { if (grepl("by parallel|parallel computing", conditionMessage(m)) && is.na(mark)) mark <<- proc.time()[[3]]; invokeRestart("muffleMessage") })
  t1 <- proc.time()[[3]]; c(启动 = mark - t0, 计算 = t1 - mark) }
tb <- table(sb[, 3]); b <- as.integer(names(tb)[which.min(abs(tb - 109))]); s <- rownames(sb)[sb[, 3] == b]; i <- match(s, nm); d <- pd[i, i]; dimnames(d) <- list(s, s)
x <- timed(bNRIn.p(comm[, s], d, nworker = 4, rand = 1000, sig.index = "SES", unit.sum = us))
rec(环节 = "bNRIn.p 一个平均大小的 bin", 规模 = paste(length(s), "OTU, rand=1000"), 启动秒 = x[[1]], 计算秒 = x[[2]], 外推 = "×262 个 bin", 全量小时 = x[[2]] * 262 / 3600)
r <- c(8, 40); v <- numeric(0)      # 两个随机次数，按直线外推：只测一个点再乘，会把固定开销也乘上去，高估原版耗时
for (k in r) { x <- timed(RC.bin.bigc(comm, sb[, 3, drop = FALSE], rand = k, nworker = 4, big.method = "no", unit.sum = us)); v <- c(v, x[[2]])
  rec(环节 = "RC.bin.bigc 全部 bin", 规模 = paste0("28644 OTU, rand=", k), 启动秒 = x[[1]], 计算秒 = x[[2]], 外推 = "", 全量小时 = NA) }
u <- (v[2] - v[1]) / diff(r); if (u <= 0) stop("RC 两个测点的耗时没有随次数增加，外推无效"); u <- v[2] + u * (1000 - r[2]); rec(环节 = "RC.bin.bigc 外推", 规模 = "28644 OTU, rand=1000", 启动秒 = 0, 计算秒 = u, 外推 = "非实测；两点直线", 全量小时 = u / 3600)
tr <- read.tree("D:/iCAMP-Cpp/tests/fixtures/realdata/100WSc.Tree.nwk")
set.seed(1); for (n in c(400, 1600)) { t2 <- keep.tip(tr, sample(tr$tip.label, n)); t0 <- proc.time()[[3]]; invisible(suppressWarnings(pdist.p(t2, nworker = 1, silent = TRUE))); u <- proc.time()[[3]] - t0
  rec(环节 = "谱系距离（单进程）", 规模 = paste(n, "个叶"), 启动秒 = 0, 计算秒 = u, 外推 = "按叶数平方，÷4 进程", 全量小时 = u * (28644 / n)^2 / 4 / 3600) }
write.csv(do.call(rbind, out), "D:/iCAMP-Cpp/tmp/bench_original.csv", row.names = FALSE, fileEncoding = "UTF-8")
