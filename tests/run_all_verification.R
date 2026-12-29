# 一键验证。用法（R 在 tools/R 下，不需要先设环境变量）：
#   D:/iCAMP-Cpp/tools/R/bin/Rscript.exe D:/iCAMP-Cpp/tests/run_all_verification.R [选项]
# 选项：--refresh-reference  先用未修改的官方 1.9.1 重新生成参考输出（约 10 分钟），再验证
#       --no-psock           跳过真实多进程集群核对（本机每次启动集群固定约 30 秒）
#       --no-realdata        跳过真实数据终验（要约 6.5 GB 临时磁盘空间）
#       --no-bench           跳过小、中两档的耗时与内存对比（约 6 分钟，最好在电脑空闲时跑）
#       --bench-large        另加大档（1,000 样本 × 20,000 物种，约 35 分钟，要 6 GB 以上空闲内存）
#       --bench-wait=8       基准每一项开始前先等电脑空闲（CPU 占用低于 25%、空闲内存小中档 3 GB、大档 6.5 GB），最多等这么多小时；默认不等
#       --jobs=4             同时跑几个进程
# 产物：tests/reports/<run_id>/ 下的 manifest.json、results.csv、summary.md、logs/、tables/；有任何一项未过，退出码为 1。
{   # 整个脚本放在一对花括号里：R 先整体读入再执行，运行期间改动本文件不影响这次运行
opt <- commandArgs(TRUE); has <- function(o) o %in% opt
me <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
root <- normalizePath(file.path(dirname(me), ".."), "/"); setwd(root)
jobs <- max(1L, as.integer(sub("--jobs=", "", c(grep("^--jobs=", opt, value = TRUE), "4")[1])))
tmp <- file.path(root, "tmp"); dir.create(tmp, FALSE)
rt <- file.path(root, "tools/rtools45")
Sys.setenv(ICAMP_ROOT = root, TMP = tmp, TEMP = tmp, TMPDIR = tmp, R_LIBS = file.path(root, "Rlib"), R_LIBS_USER = file.path(root, "Rlib"), RTOOLS45_HOME = rt,
           PATH = paste(c(file.path(root, "tools/R/bin/x64"), file.path(rt, "x86_64-w64-mingw32.static.posix/bin"), Sys.getenv("PATH"), file.path(rt, "usr/bin")), collapse = ";"))
Sys.setenv(R_MAX_VSIZE = "2500M")      # 每个测试进程的内存上限：超了就明确报错，不把整台机器的内存耗光（真实数据一项不设）
.libPaths(file.path(root, "Rlib")); rs <- file.path(R.home("bin"), "Rscript.exe")
fx <- file.path(root, "tests/fixtures"); rf <- file.path(fx, "reference"); src <- file.path(root, "bundle/iCAMP_Cpp_Rewrite_Bundle/source_code/iCAMP_v1.9.1")
id <- format(Sys.time(), "%Y%m%d-%H%M%S"); rep <- file.path(root, "tests/reports", id); lg <- file.path(rep, "logs"); tb <- file.path(rep, "tables"); wk <- file.path(tmp, paste0("run_", id))
for (d in c(lg, tb, wk)) dir.create(d, recursive = TRUE); t_start <- Sys.time()
arg_end <- as.integer(sub("^最后编号 ", "", grep("^最后编号", iconv(system2(rs, shQuote("tests/lib/arg_count.R"), stdout = TRUE, stderr = FALSE), "UTF-8", "UTF-8"), value = TRUE))); if (length(arg_end) != 1 || is.na(arg_end)) stop("数不出参数用例的个数")
cm_end <- as.integer(sub("^最后编号 ", "", grep("^最后编号", iconv(system2(rs, shQuote("tests/lib/cm_count.R"), stdout = TRUE, stderr = FALSE), "UTF-8", "UTF-8"), value = TRUE))); if (length(cm_end) != 3 || anyNA(cm_end)) stop("数不出元群落用例的个数")      # 模糊、边角、逐个参数
res <- list(); add <- function(item, ok, detail = "", sec = NA) { res[[length(res) + 1]] <<- data.frame(item = item, status = if (is.na(ok)) "跳过" else if (ok) "通过" else "未过", detail = detail, sec = round(sec, 1)); cat(sprintf("[%s] %s %s\n", res[[length(res)]]$status, item, detail)) }

# 并行跑若干脚本，每个的输出进 logs/<名字>.log；返回退出码
run <- function(j) {
  done <- file.path(wk, paste0(names(j), ".done")); unlink(done); wait <- seq_along(j); live <- integer(0); t0 <- rep(NA_real_, length(j)); sec <- t0; code <- rep(NA_integer_, length(j))
  while (length(wait) + length(live) > 0) {
    while (length(live) < jobs && length(wait) > 0) { i <- wait[1]; wait <- wait[-1]; live <- c(live, i); t0[i] <- as.numeric(Sys.time())
      system2(rs, shQuote(c("tests/lib/job.R", file.path(lg, paste0(names(j)[i], ".log")), done[i], j[[i]])), wait = FALSE, stdout = FALSE, stderr = FALSE) }
    Sys.sleep(0.2)
    for (i in live) if (as.numeric(Sys.time()) - t0[i] > 7200) { cat("超过 2 小时没有结束，按出错处理：", names(j)[i], "\n"); code[i] <- 124L; sec[i] <- 7200; live <- setdiff(live, i) }      # 子进程死掉、卡住时不会一直等
    for (i in live) if (file.exists(done[i]) && length(z <- tryCatch(readLines(done[i], warn = FALSE), error = function(e) character(0), warning = function(w) character(0))) > 0) {      # 刚建好、还被别的程序占着时读不了，下一轮再读
      code[i] <- as.integer(z[1]); sec[i] <- as.numeric(Sys.time()) - t0[i]; live <- setdiff(live, i) }
  }
  list(code = code, sec = sec)
}
one <- function(name, item, args) { r <- run(setNames(list(args), name)); add(item, r$code == 0, paste0("logs/", name, ".log"), r$sec); r$code == 0 }
many <- function(j, item) { r <- run(j); bad <- names(j)[r$code != 0]; if (length(bad)) add(paste(item, "运行"), FALSE, paste("进程出错：", paste(bad, collapse = " ")), max(r$sec)); length(bad) == 0 }
side <- function(s, dir) { w <- function(k) if (s == "orig") file.path(rf, k) else file.path(dir, k)
  split4 <- function(a, b, n) { x <- split(a:b, cut(a:b, n, labels = FALSE)); lapply(x, range) }
  fz <- lapply(split4(1001, 2300, 4), function(r) c("tests/lib/run_side.R", s, r, w("fuzz"))); e2 <- lapply(c("1,5,9,13,15,19,23", "2,6,10,16,20,24", "3,7,11,17,21", "4,8,12,14,18,22,25"), function(g) c("tests/lib/e2e_side.R", s, g, w("e2e")))
  ex <- lapply(0:2, function(k) c("tests/lib/examples_side.R", s, k, 3, w("ex"))); bg <- lapply(0:5, function(k) c("tests/lib/big_case.R", s, k, 6, w("big"))); lp <- list(c("tests/lib/loop_case.R", s, w("loop")))
  rp <- lapply(split4(1, 40, 4), function(r) c("tests/lib/stat_repeat.R", s, r, w("rep"))); nm <- function(p, x) setNames(x, sprintf("%s_%s_%d", p, s, seq_along(x)))
  eg <- lapply(split4(3001, 4053, 4), function(r) c("tests/lib/run_side.R", s, r, w("edge"))); sp <- lapply(split4(5001, 5480, 2), function(r) c("tests/lib/run_side.R", s, r, w("stops"))); tr <- lapply(0:2, function(k) c("tests/lib/tree_case.R", s, k, 3, w("tree")))
  ag <- lapply(split4(6001, arg_end, 18), function(r) c("tests/lib/run_side.R", s, r, w("args")))
  cf <- lapply(split4(21001, cm_end[1], 3), function(r) c("tests/lib/run_side.R", s, r, w("cmfuzz"))); cg <- lapply(split4(23001, cm_end[2], 5), function(r) c("tests/lib/run_side.R", s, r, w("cmedge"))); ca <- lapply(split4(30001, cm_end[3], 20), function(r) c("tests/lib/run_side.R", s, r, w("cmargs")))
  ce <- lapply(1:4, function(k) c("tests/lib/e2e_side.R", s, paste(seq(100 + k, 136, 4), collapse = ","), w("cme2e")))
  c(nm("args", ag), nm("cmargs", ca), nm("cmfuzz", cf), nm("cmedge", cg), nm("cme2e", ce), nm("fuzz", fz), nm("edge", eg), nm("stops", sp), nm("tree", tr), nm("e2e", e2), nm("examples", ex), nm("loop", lp), nm("big", bg), nm("repeat", rp)) }

# 0 参考输出与校验和 -------------------------------------------------------------------------------
sums <- file.path(fx, "checksums.sha256")
fixfiles <- function() { f <- list.files(fx, recursive = TRUE); sort(setdiff(f, "checksums.sha256"), method = "radix") }
if (has("--refresh-reference")) {
  cat("用官方 1.9.1 重新生成参考输出……\n"); f <- c(list.files(rf, recursive = TRUE, full.names = TRUE), file.path(fx, "fuzz_inputs.rds")); Sys.chmod(f[file.exists(f)], "644")
  for (k in c("fuzz", "edge", "stops", "args", "tree", "e2e", "ex", "big", "def", "rep", "loop", "cmfuzz", "cmedge", "cmargs", "cme2e")) { unlink(file.path(rf, k), recursive = TRUE); if (dir.exists(file.path(rf, k))) stop("旧参考输出没删干净：", k); dir.create(file.path(rf, k), recursive = TRUE) }
  if (!many(c(side("orig"), list(defect_orig = c("tests/defects.R", "orig", file.path(rf, "def")), inputs = c("tests/lib/inputs.R", "write"))), "原版参考输出")) quit(status = 1)
  # 参考输出里不许有内存、磁盘不足造成的报错：那是运行环境的问题，不是原版的行为
  sick <- unlist(lapply(list.files(rf, "[.]rds$", recursive = TRUE, full.names = TRUE), function(f) { x <- unlist(rapply(list(readRDS(f)), function(v) unname(v[grepl("cannot allocate|memory limit|No space left|Cannot allocate", v)]), classes = "character", how = "unlist")); if (length(x)) paste(basename(dirname(f)), basename(f), x[1]) }))
  if (length(sick)) { cat("参考输出无效（内存或磁盘不足），请腾出内存后重跑：\n"); writeLines(sick); quit(status = 1) }
  jsonlite::write_json(list(generated = format(Sys.time(), "%Y-%m-%d %H:%M:%S %z"), package = "iCAMP", version = as.character(packageVersion("iCAMP", file.path(root, "Rlib-orig"))), R = R.version.string,
    source = "bundle/iCAMP_Cpp_Rewrite_Bundle/source_code/iCAMP_v1.9.1（与 CRAN iCAMP_1.9.1 一致，未修改）", note = "对照进程只把 parallel::makeCluster/parLapply 等换成同进程替身、把 gc() 换成空操作，iCAMP 代码未动；替身与真实 PSOCK 逐位一致由 psock_check.R 核对"),
    file.path(rf, "meta.json"), auto_unbox = TRUE, pretty = TRUE)
  f <- fixfiles(); writeLines(paste0(tools::sha256sum(file.path(fx, f)), "  ", f), sums, useBytes = TRUE); Sys.chmod(file.path(fx, f), "444"); cat("校验和已更新：", length(f), "个文件\n")
}
z <- readLines(sums, encoding = "UTF-8"); hv <- substr(z, 1, 64); hf <- substring(z, 67); now <- tools::sha256sum(file.path(fx, hf)); bad <- hf[is.na(now) | now != hv]; extra <- setdiff(fixfiles(), hf)
add("测试数据与参考输出 SHA-256", length(bad) + length(extra) == 0, if (length(c(bad, extra))) paste("不符或多余：", paste(head(c(bad, extra), 5), collapse = " ")) else paste(length(hf), "个文件")); if (length(c(bad, extra))) quit(status = 1)

# 1 被测对象 ---------------------------------------------------------------------------------------
ofiles <- list.files(file.path(src, "R"), full.names = TRUE); env <- new.env(); for (f in ofiles) sys.source(f, env, keep.source = FALSE)
ns <- loadNamespace("iCAMP", lib.loc = file.path(root, "Rlib-orig")); fn <- ls(env); same <- vapply(fn, function(n) identical(deparse(get(n, env)), deparse(get(n, ns))), TRUE)
add("对照包 = 未修改的 1.9.1 源码", all(same) && as.character(packageVersion("iCAMP", file.path(root, "Rlib-orig"))) == "1.9.1", paste(length(fn), "个函数逐个比对")); unloadNamespace("iCAMP")
sf <- list.files(file.path(root, "iCAMP"), recursive = TRUE, all.files = TRUE); sf <- sort(sf[!grepl("[.](o|dll|so)$", sf)], method = "radix"); tree <- paste(tools::sha256sum(file.path(root, "iCAMP", sf)), sf)
writeLines(tree, file.path(rep, "source_tree.sha256"), useBytes = TRUE); tree_hash <- unname(tools::sha256sum(file.path(rep, "source_tree.sha256")))
sys_ok <- { bld <- file.path(wk, "src"); dir.create(bld); file.copy(file.path(root, "iCAMP"), bld, recursive = TRUE); unlink(list.files(file.path(bld, "iCAMP/src"), "[.](o|dll)$", full.names = TRUE)); t0 <- Sys.time()
  Sys.setenv(MAKEFLAGS = "-j4"); code <- system2(file.path(R.home("bin"), "R.exe"), c("CMD", "INSTALL", "--no-multiarch", shQuote(paste0("--library=", file.path(root, "Rlib-new"))), shQuote(file.path(bld, "iCAMP"))), stdout = file.path(lg, "install.log"), stderr = file.path(lg, "install.log")); code == 0 }
il <- readLines(file.path(lg, "install.log"), warn = FALSE); cc <- grep("g\\+\\+.*-c ", il, value = TRUE)
add("从源码全新编译安装", sys_ok, paste(length(cc), "个编译单元"), as.numeric(Sys.time() - t0, units = "secs")); add("编译参数无 -ffast-math / -Ofast", length(cc) > 0 && !any(grepl("-ffast-math|-Ofast|-funsafe-math", cc)) && all(grepl("-fopenmp", cc)))
asm <- system2("objdump", c("-d", shQuote(file.path(root, "Rlib-new/iCAMP/libs/x64/iCAMP.dll"))), stdout = TRUE); fma <- sum(grepl("vfn?m(add|sub)", asm)); add("编译出的机器码没有融合乘加指令（a*b+c 与 R 一样舍入两次）", is.null(attr(asm, "status")) && length(asm) > 10000 && fma == 0, paste("反汇编", length(asm), "行，融合乘加", fma, "条")); rm(asm)
if (!sys_ok) quit(status = 1)

# 真实数据（最占内存，放在最前面跑）------------------------------------------------------------------
last <- function(n, pat) { x <- readLines(file.path(lg, paste0(n, ".log")), warn = FALSE, encoding = "UTF-8"); tail(grep(pat, x, value = TRUE), 1) }
if (has("--no-realdata")) add("真实数据终验", NA, "--no-realdata") else {
  Sys.unsetenv("R_MAX_VSIZE"); w <- file.path(wk, "real"); w2 <- file.path(wk, "real2"); Sys.setenv(BENCH_SEED = "1"); a <- run(list(realdata_seed1 = c("tests/realdata_bench.R", 8, w, "paper"))); unlink(file.path(w, "pd"), recursive = TRUE); Sys.setenv(BENCH_SEED = "2"); b <- run(list(realdata_seed2 = c("tests/realdata_bench.R", 8, w2, "paper"))); unlink(file.path(w2, "pd"), recursive = TRUE)
  r <- run(list(realdata_compare = c("tests/realdata_compare.R", file.path(w, "result.rds"), file.path(w2, "result.rds")))); x <- readLines(file.path(lg, "realdata_compare.log"), warn = FALSE, encoding = "UTF-8")
  add("真实数据终验（28,644 OTU × 91 样本，对照作者发表结果）", all(c(a$code, b$code, r$code) == 0) && any(grepl("分箱编号一致 TRUE", x)) && !any(grepl("^\\[未过\\]", x)), paste(trimws(gsub(" +", " ", last("realdata_seed1", "icamp.big（"))), "；", trimws(gsub(" +", " ", grep("^bNRI", x, value = TRUE)[1]))), a$sec)
  Sys.setenv(R_MAX_VSIZE = "2500M")
  # 同一种子（2）下 βNRI 与未修改的原版逐个比较；原版一侧分 8 份
  s <- file.path(wk, "same_seed"); q <- run(list(same_seed_prep = c("tests/realdata_same_seed.R", "prep", s))); o <- run(setNames(lapply(1:8, function(k) c("tests/realdata_same_seed.R", "orig", s, 2, k, 8)), paste0("same_seed_orig", 1:8)))
  k <- run(list(same_seed_check = c("tests/realdata_same_seed.R", "check", s, 2, 8, file.path(w2, "result.rds")))); y <- readLines(file.path(lg, "same_seed_check.log"), warn = FALSE, encoding = "UTF-8"); y <- grep("^\\[(通过|未过)\\]", y, value = TRUE)
  add("真实数据：同一种子下 βNRI 与原版逐个相同（262 个 bin）", all(c(q$code, o$code, k$code) == 0) && length(y) == 1 && startsWith(y, "[通过]"), if (length(y)) sub("^\\[..\\] *[^：]*：", "", y[1]) else "没有算完", max(o$sec))
}

# 2 确定性对拍 --------------------------------------------------------------------------------------
for (k in c("fuzz", "edge", "stops", "args", "tree", "e2e", "ex", "big", "def", "rep", "loop", "cmfuzz", "cmedge", "cmargs", "cme2e")) { dir.create(file.path(wk, k)); file.copy(list.files(file.path(rf, k), full.names = TRUE), file.path(wk, k)); Sys.chmod(list.files(file.path(wk, k), full.names = TRUE), "644") }
one("inputs", "合成测试输入可由脚本重现（与固化副本逐位相同）", c("tests/lib/inputs.R", "check"))
j <- side("new", wk); ok <- many(c(j, list(defect_legacy = c("tests/defects.R", "legacy", file.path(wk, "def")), defect_fixed = c("tests/defects.R", "fixed", file.path(wk, "def")), regress = c("tests/lib/regress.R"), sampler = c("tests/lib/sampler_dist.R", file.path(tb, "sampler.csv")), threads = c("tests/lib/threads.R", file.path(tb, "threads.csv")), cm_checks = c("tests/lib/cm_checks.R"))), "新版各项")
cmp <- function(n, item, a, tab) { r <- run(setNames(list(a), n)); if (!is.null(tab)) file.copy(tab, file.path(tb, paste0(n, ".csv")), overwrite = TRUE)
  d <- if (is.null(tab)) "" else { x <- read.csv(tab, fileEncoding = "UTF-8"); y <- table(x$status); paste(names(y), y, sep = " ", collapse = "，") }; add(item, r$code == 0, d, r$sec) }
cmp("compare_fuzz", "模糊对拍（13 类函数 1300 组，注入同一批随机数）", c("tests/lib/compare.R", file.path(wk, "fuzz"), 25, "1001:2300"), file.path(wk, "fuzz/compare.csv"))
cmp("compare_edge", "边角用例对拍（1053 组：样本数 1–2、随机 1–2 次、数据框、重排、缺失值、零权重……）", c("tests/lib/compare.R", file.path(wk, "edge"), 25, "3001:4053"), file.path(wk, "edge/compare.csv"))
cmp("compare_stops", "原版会报错的情形与退化数据对拍（480 组：报错内容也要相同）", c("tests/lib/compare.R", file.path(wk, "stops"), 5, "5001:5480"), file.path(wk, "stops/compare.csv"))
cmp("compare_args", paste0("21 个函数逐个参数塞异常值、异常数据和文件，另有两个参数同时异常（", arg_end - 6000, " 组：报错内容、警告、留下的文件也要相同）"), c("tests/lib/compare.R", file.path(wk, "args"), 5, paste0("6001:", arg_end)), file.path(wk, "args/compare.csv"))
cmp("compare_tree", "异常的树对拍（120 组）", c("tests/lib/tree_case.R", "compare", file.path(wk, "tree")), file.path(wk, "tree/tree.csv"))
cmp("compare_e2e", "icamp.big 端到端对拍（25 组配置，其中 10 组专测原版报错的边界）", c("tests/lib/compare.R", file.path(wk, "e2e"), 25, "1:25"), file.path(wk, "e2e/compare.csv"))
cmp("compare_cmfuzz", paste0("带元群落的 13 个函数：模糊对拍（", cm_end[1] - 21000, " 组）"), c("tests/lib/compare.R", file.path(wk, "cmfuzz"), 25, paste0("21001:", cm_end[1])), file.path(wk, "cmfuzz/compare.csv"))
cmp("compare_cmedge", paste0("带元群落的 13 个函数：边角用例对拍（", cm_end[2] - 23000, " 组）"), c("tests/lib/compare.R", file.path(wk, "cmedge"), 25, paste0("23001:", cm_end[2])), file.path(wk, "cmedge/compare.csv"))
cmp("compare_cmargs", paste0("带元群落的 16 个函数（含 icamp.cm、icamp.cm2、qpen.cm）：逐个参数塞异常值（", cm_end[3] - 30000, " 组）"), c("tests/lib/compare.R", file.path(wk, "cmargs"), 5, paste0("30001:", cm_end[3])), file.path(wk, "cmargs/compare.csv"))
cmp("compare_cme2e", "icamp.cm、icamp.cm2、qpen.cm 端到端对拍（36 组配置）", c("tests/lib/compare.R", file.path(wk, "cme2e"), 25, "101:136"), file.path(wk, "cme2e/compare.csv"))
cmp("compare_examples", "全部帮助示例对拍", c("tests/lib/compare_ex.R", file.path(wk, "ex")), file.path(wk, "ex/compare.csv"))
cmp("compare_big", "大群落（S=1200）对拍", c("tests/lib/compare.R", file.path(wk, "big"), 25, "1:80"), file.path(wk, "big/compare.csv"))
lp <- file.path(wk, "loop/loop.csv"); invisible(file.copy(lp, file.path(tb, "loop.csv"))); add("RC.bin.bigc、RC.bin.cm 的 loop 模式对拍", file.exists(lp) && { y <- read.csv(lp, fileEncoding = "UTF-8")$status; length(y) == 144 && all(y %in% c("逐位相同", "SES 末位差", "报错相同")) }, if (file.exists(lp)) { y <- table(substr(read.csv(lp, fileEncoding = "UTF-8")$status, 1, 30)); paste(names(y), y, collapse = "，") } else "无输出")
r <- run(list(defects = c("tests/defects.R", "report", file.path(wk, "def")))); invisible(file.copy(file.path(wk, "def/defects.csv"), tb)); add("原版缺陷清单实证", r$code == 0, last("defects", "判定"), r$sec)
add("代码审查问题回归测试", isTRUE(last("regress", "^未过") == "未过 0 项") && sum(grepl("^\\[通过\\]", readLines(file.path(lg, "regress.log"), warn = FALSE, encoding = "UTF-8"))) >= sum(lengths(regmatches(z <- readLines("tests/lib/regress.R", encoding = "UTF-8", warn = FALSE), gregexpr("chk(\"", z, fixed = TRUE)))), paste(sum(grepl("^\\[通过\\]", readLines(file.path(lg, "regress.log"), warn = FALSE, encoding = "UTF-8"))), "项")); add("抽样器分布检验", isTRUE(last("sampler", "通过") == "通过"), last("sampler", "检验个数")); x <- if (file.exists(file.path(tb, "threads.csv"))) read.csv(file.path(tb, "threads.csv"), fileEncoding = "UTF-8"); add("nworker = 1 与 8 逐比特一致", !is.null(x) && all(x[[2]]) && NROW(x) == 19, paste(NROW(x), "项"))
z <- readLines(file.path(lg, "cm_checks.log"), warn = FALSE, encoding = "UTF-8"); add("带元群落的函数：零模型数值、抽样分布、线程数、修正开关", isTRUE(tail(grep("^未过", z, value = TRUE), 1) == "未过 0 项") && sum(grepl("^\\[通过\\]", z)) == 82, paste(sum(grepl("^\\[通过\\]", z)), "项"))
r <- run(list(stat = c("tests/lib/stat_compare.R", file.path(wk, "rep"), tb))); add("40 次独立重复：TOST / KS / Cohen's Kappa", r$code == 0, last("stat", "Kappa 均值"), r$sec)

# 3 真实集群 --------------------------------------------------------------------------------
if (has("--no-psock")) add("测试替身 = 真实 PSOCK 集群", NA, "--no-psock") else { ps <- setNames(lapply(1:17, function(k) c("tests/lib/psock_check.R", k)), paste0("psock_", 1:17)); r <- run(ps); add("测试替身 = 真实 PSOCK 集群；回退路径进程池可用、报错相同", all(r$code == 0), paste(sum(r$code == 0), "/ 17"), max(r$sec)) }

# 三档规模的耗时与内存峰值，逐个单独跑 -------------------------------------------------------------
if (has("--no-bench")) add("三档规模的耗时与内存峰值", NA, "--no-bench") else {
  bd <- file.path(wk, "bench"); sz <- c("small", "medium", if (has("--bench-large")) "large"); ok <- TRUE; sec <- 0; again <- 0; hrs <- as.numeric(sub("--bench-wait=", "", c(grep("^--bench-wait=", opt, value = TRUE), "0")[1]))
  idle <- function() { v <- suppressWarnings(as.numeric(strsplit(trimws(tail(system2("powershell", c("-NoProfile", "-Command", shQuote("$c = (Get-Counter '\\Processor(_Total)\\% Processor Time' -SampleInterval 5).CounterSamples[0].CookedValue; $f = (Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory / 1MB; [string]::Format([cultureinfo]::InvariantCulture, '{0:F0} {1:F1}', $c, $f)")), stdout = TRUE), 1)), " ")[[1]])); if (length(v) == 2 && !anyNA(v)) v else c(100, 0) }
  quiet <- function(gb) { t0 <- Sys.time(); n <- 0; while (n < 4 && difftime(Sys.time(), t0, units = "hours") < hrs) { v <- idle(); n <- if (v[1] < 25 && v[2] >= gb) n + 1 else 0; if (n < 4) Sys.sleep(15) }; invisible(n >= 4) }
  for (s in sz) for (k in c("new", "orig")) { Sys.setenv(R_MAX_VSIZE = if (s == "large") "5000M" else "2500M"); low <- file.path(bd, "stopped_low_memory.txt")
    for (try in 1:4) { quiet(if (s == "large") 6.5 else 3); was <- file.exists(low); if (was) { file.append(file.path(lg, "bench_stopped_low_memory.txt"), low); unlink(low) }      # 因整机内存不足被停的重来，最多 3 次；每次的日志都留着
      r <- run(setNames(list(c("tests/bench_sizes.R", k, s, if (s == "large") 6 else 4, file.path(bd, paste(k, s, sep = "_")), if (s == "large") 48)), paste0("bench_", k, "_", s, if (try > 1) paste0("_retry", try - 1)))); sec <- sec + r$sec; if (r$code == 0 || !file.exists(low)) break; again <- again + 1 }
    ok <- ok && r$code == 0 }
  Sys.setenv(R_MAX_VSIZE = "2500M"); file.copy(Sys.glob(file.path(bd, "bench_*.csv")), tb); if (file.exists(f <- file.path(bd, "stopped_low_memory.txt"))) file.append(file.path(lg, "bench_stopped_low_memory.txt"), f)
  r <- run(list(bench_report = c("tests/lib/bench_report.R", rep))); ok <- ok && r$code == 0
  add("三档规模的耗时与内存峰值，原版与新版对比", ok, paste0(paste(c(small = "小 24×100", medium = "中 200×5,000", large = "大 1,000×20,000")[sz], collapse = "，"), "；见 benchmark.md", if (!has("--bench-large")) "（大档要加 --bench-large）", if (again > 0) paste0("；因整机内存不足重跑", again, " 次")), sec)
}

# 4 归档 -------------------------------------------------------------------------------------------
out <- do.call(rbind, res); write.csv(out, file.path(rep, "results.csv"), row.names = FALSE, fileEncoding = "UTF-8")
ps1 <- function(e) tryCatch(trimws(system2("powershell", c("-NoProfile", "-Command", shQuote(e)), stdout = TRUE)), error = function(x) NA)
g <- suppressWarnings(tryCatch(system2("git", c("-C", shQuote(root), "rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE), error = function(e) character(0))); if (!length(g) || !is.null(attr(g, "status"))) g <- NA
ip <- installed.packages(file.path(root, "Rlib")); jsonlite::write_json(list(run_id = id, started = format(t_start, "%Y-%m-%d %H:%M:%S %z"), finished = format(Sys.time(), "%Y-%m-%d %H:%M:%S %z"), command = paste("Rscript tests/run_all_verification.R", paste(opt, collapse = " ")),
  passed = !any(out$status == "未过"), complete = !any(out$status == "跳过"), skipped = as.list(out$item[out$status == "跳过"]), git_commit = g, git_note = "项目目录不是 git 仓库时以 source_tree_sha256 代替（清单见 source_tree.sha256）", source_tree_sha256 = tree_hash, tested_version = as.character(packageVersion("iCAMP", file.path(root, "Rlib-new"))), reference = jsonlite::read_json(file.path(rf, "meta.json")), fixtures_checksum_sha256 = unname(tools::sha256sum(sums)),
  compiler = system2("g++", "--version", stdout = TRUE)[1], compile_command = cc[1], fast_math = any(grepl("-ffast-math|-Ofast", cc)), session = capture.output(sessionInfo()), packages = as.list(setNames(ip[, "Version"], ip[, "Package"])),
  hardware = list(cpu = ps1("(Get-CimInstance Win32_Processor).Name"), logical_cores = parallel::detectCores(), memory_GB = as.numeric(ps1("[math]::Round((Get-CimInstance Win32_ComputerSystem).TotalPhysicalMemory/1GB,1)"))),
  seeds = list(fuzz_cases = paste0("100000 + id (1001..2300, 3001..4053, 5001..5480), id (6001..", arg_end, ")；元群落 200000 + id (21001..", cm_end[1], ", 23001..", cm_end[2], ")，id (30001..", cm_end[3], ")"), sampler = 20261226, repeats_orig = "10001..10040 / 70001..70040", repeats_new = "20001..20040", realdata = "1, 2", bench = "20261227"), nworker = list(tests = 2, threads = "1 与 8", realdata = 8, bench = "小、中 4，大 6")), file.path(rep, "manifest.json"), auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null")
writeLines(c(paste("# 验证报告", id), "", paste("源码树 SHA-256：", tree_hash), "", "| 项目 | 结果 | 说明 | 秒 |", "|---|---|---|---|", sprintf("| %s | %s | %s | %s |", out$item, out$status, gsub("|", "/", out$detail, fixed = TRUE), ifelse(is.na(out$sec), "", out$sec))), file.path(rep, "summary.md"), useBytes = TRUE)
unlink(wk, recursive = TRUE); cat("\n报告：", rep, "\n总用时", round(as.numeric(Sys.time() - t_start, units = "mins"), 1), "分钟\n"); if (any(out$status == "跳过")) cat("注意：有", sum(out$status == "跳过"), "项没有验证（跳过）：", paste(out$item[out$status == "跳过"], collapse = "；"), "\n"); if (any(out$status == "未过")) quit(status = 1)
}
