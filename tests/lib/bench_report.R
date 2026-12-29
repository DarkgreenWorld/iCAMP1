# Rscript tests/lib/bench_report.R <报告目录>：由 tables/bench_*.csv 和真实数据日志生成 <报告目录>/benchmark.md，数字不经手抄
a <- commandArgs(TRUE); rep <- a[1]; root <- Sys.getenv("ICAMP_ROOT", "D:/iCAMP-Cpp"); f <- Sys.glob(file.path(rep, "tables/bench_*.csv")); if (!length(f)) stop("没有基准结果：", rep)
x <- do.call(rbind, lapply(f, read.csv, fileEncoding = "UTF-8", check.names = FALSE)); x$说明[is.na(x$说明)] <- ""
hm <- function(s) if (s < 60) sprintf("%.2f 秒", s) else if (s < 5400) sprintf("%.1f 分钟", s / 60) else if (s < 172800) sprintf("%.1f 小时", s / 3600) else sprintf("%.1f 天", s / 86400)
lab <- c(small = "小：24 样本 × 100 物种", medium = "中：200 样本 × 5,000 物种", large = "大：1,000 样本 × 20,000 物种"); g <- function(sd, sz) x[x$side == sd & x$size == sz, , drop = FALSE]
sec <- function(d, p) { i <- grep(p, d$环节); if (length(i)) d$计算秒[i[1]] + d$启动集群秒[i[1]] else NA }
r1 <- r2 <- character(0)
for (s in names(lab)) { n <- g("new", s); o <- g("orig", s); if (!nrow(n) && !nrow(o)) next
  if (!nrow(n) || !nrow(o)) stop("缺一边的结果，不能比较：", s); need <- if (s == "small") c("^icamp.big", "^icamp.cm") else "外推"; if (anyNA(vapply(need, function(p) sec(o, p), 1)) || any(!is.finite(x$计算秒)) || any(x$计算秒 < 0)) stop("原版的结果不全或耗时不合理：", s)
  for (fun in c("icamp.big", "icamp.cm")) { b <- sec(n, paste0("^", fun)); if (is.na(b)) next
    if (s == "small") { v <- sec(o, paste0("^", fun)); t <- hm(v); q <- sprintf("%.0f 倍", v / b) } else if (fun == "icamp.big") { e <- o[startsWith(o$说明, "外推"), , drop = FALSE]; v <- sum(e$计算秒); bad <- any(startsWith(o$说明, "没跑完")); t <- paste0(if (bad) "至少 " else "约 ", hm(v), "（外推", if (bad) "，只含 βNRI 一个环节", "）"); q <- sprintf("%s %.0f 倍", if (bad) "至少" else "约", v / b) } else { t <- "没有测"; q <- "—" }
    r1 <- c(r1, sprintf("| %s | `%s` | %s | %s | %s | %d |", lab[[s]], fun, t, hm(b), q, n$nworker[1])) }
  z <- function(d) if (nrow(d)) sprintf("%s MB（其中私有 %s MB）", format(d$峰值MB[1], big.mark = ","), format(d$私有峰值MB[1], big.mark = ",")) else "没有测"
  r2 <- c(r2, sprintf("| %s | %s%s | %s |", lab[[s]], z(o), if (s == "small") "" else "，只跑了下面列的单个环节", z(n))) }
raw <- sprintf("| %s | %s | %s | %s | %s | %s | %s%% / %s GB |", ifelse(x$side == "orig", "原版", "新版"), c(small = "小", medium = "中", large = "大")[x$size], x$环节, x$启动集群秒, x$计算秒, x$说明, x$开始前CPU占用, x$开始前空闲GB)[order(match(x$size, names(lab)), x$side != "orig")]
rd <- character(0); l <- file.path(rep, "logs/realdata_seed1.log"); if (file.exists(l)) { y <- grep("icamp.big（", readLines(l, warn = FALSE, encoding = "UTF-8"), value = TRUE)[1]; v <- as.numeric(sub(".*） *([0-9.]+) 秒.*", "\\1", y)); b0 <- read.csv(file.path(root, "docs/bench_original.csv"), check.names = FALSE, fileEncoding = "UTF-8"); i <- match(c("bNRIn.p 一个平均大小的 bin", "RC.bin.bigc 外推"), b0$环节); h <- sum(b0$全量小时[i])
  if (!is.finite(v) || !is.finite(h)) stop("真实数据的耗时没有读到")
  rd <- c("", "## 真实数据", "", sprintf("作者公开的地下水数据，28,644 OTU × 91 样本，262 个 bin，随机 1,000 次：新版 `icamp.big` %.1f 秒（8 线程）。原版的 βNRI 和 RC 两个环节合计约 %.1f 小时（4 个进程；βNRI 实测一个平均大小的 bin 的完整 1,000 次再乘 262，RC 实测 8 次和 40 次再按直线外推，原始数据 `docs/bench_original.csv`；不含启动进程、分 bin 和谱系距离），约 %.0f 倍。两边的并行数不同：假设原版用 8 个进程正好快一倍，仍约 %.0f 倍。", v, h, h * 3600 / v, h * 1800 / v)) }
writeLines(c("# 耗时与内存：原版 1.9.1 与新版", "", paste0("由 `tests/lib/bench_report.R` 从验证报告 `tests/reports/", basename(rep), "` 的原始表格生成，数字没有经过手抄。运行环境、软件版本见同目录的 `manifest.json`。"), "",
  "## 耗时（随机 1,000 次）", "", "| 规模 | 函数 | 原版 | 新版 | 快多少 | 线程 / 进程数 |", "|---|---|---|---|---|---|", r1, rd, "", "## 内存峰值（主进程加全部工作进程）", "", "| 规模 | 原版 | 新版 |", "|---|---|---|", r2, "",
  "“私有”是程序自己占住的内存；总数还包括映射进来的距离矩阵文件，系统缺内存时可以直接收回这部分。R 没有及时回收的临时数据也算在内，所以同样的计算每次会有出入。", "",
  "## 怎么测的", "", "- 数据由固定种子生成：Yule 树、对数正态丰度；中、大两档约 92% 是零。脚本 `tests/bench_sizes.R`。", "- 小档两版都完整跑。中、大两档原版跑不完，只实测单个环节：每个环节测两个随机次数，按直线外推到 1,000 次；βNRI 测 1 个 bin 再乘 bin 数（新版在同一份数据上分出来的个数）。外推没有计入原版启动进程、谱系距离、分 bin 和汇总的时间，实际会更久。",
  "- `bin.size.limit`：小档 12，中档 24，大档 48。大档没有测 `icamp.cm`。小档原版的耗时含启动工作进程的时间。",
  if (any(x$size == "large")) "- 原版的 βNRI 把每个 bin 的全部随机结果放进一个 样本×样本×随机次数 的数组：大档随机 1,000 次时一份就是约 7.5 GB，合并时至少同时有两份，所以在这台电脑（15.4 GB 内存）上实际跑不了大档，上面的耗时只是假设内存够用时的推算。",
  if (any(startsWith(x$说明, "没跑完"))) "- 大档 R 的内存上限设成 5,000 MB，原版的 RC 环节在这个上限内跑不下来，所以大档原版的耗时只含 βNRI 一个环节；内存更大的机器上 RC 也许能跑。", "",
  "## 原始数据", "", "| 版本 | 档 | 环节 | 启动进程（秒） | 计算（秒） | 说明 | 开始前整机 CPU / 空闲内存 |", "|---|---|---|---|---|---|---|", raw), file.path(rep, "benchmark.md"), useBytes = TRUE); cat("写好", file.path(rep, "benchmark.md"), "\n")
