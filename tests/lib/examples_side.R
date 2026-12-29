# 跑包里每个帮助页的示例，保存示例里产生的全部对象。用法：Rscript examples_side.R orig|new <k> <n> <目录>（第 k 份，共 n 份）
a <- commandArgs(TRUE); side <- a[1]; k <- as.integer(a[2]); n <- as.integer(a[3]); dir <- a[4]; root <- Sys.getenv("ICAMP_ROOT", "D:/iCAMP-Cpp")
source(file.path(Sys.getenv("ICAMP_TESTLIB", file.path(root, "tests/lib")), "fake_cluster.R"))
suppressPackageStartupMessages(library(iCAMP, lib.loc = file.path(root, if (side == "orig") "Rlib-orig" else Sys.getenv("ICAMP_NEWLIB", "Rlib-new"))))
install_fake(); skip_gc()
rds <- list.files(file.path(root, "bundle/iCAMP_Cpp_Rewrite_Bundle/source_code/iCAMP_v1.9.1/man"), "Rd$", full.names = TRUE)
nm <- sub("\\.Rd$", "", basename(rds)); sel <- which(seq_along(rds) %% n == k %% n)
ref <- if (side == "new") unlist(lapply(list.files(dir, "^orig_", full.names = TRUE), readRDS), recursive = FALSE); if (side == "new") names(ref) <- sapply(ref, `[[`, "f")
clean <- function(x, d = 0) {     # 去掉和时间、临时目录有关的内容
  if (is.environment(x) || is.function(x) || isS4(x) || inherits(x, "externalptr")) return(class(x)[1])
  if (is.character(x)) return(gsub("[A-Za-z]:[/\\\\][^\"' ]*|/tmp[^\"' ]*", "PATH", x))
  if (is.factor(x)) return(clean(as.character(x)))
  if (is.list(x)) { at <- names(x); x[names(x) %in% c("time", "output.wd", "pd.wd")] <- NULL; y <- lapply(unclass(x), clean, d + 1); return(y) }
  x }
out <- lapply(sel, function(i) {
  f <- file.path(tempdir(), "ex.R"); unlink(f); tools::Rd2ex(rds[i], f, commentDonttest = FALSE, commentDontrun = TRUE)
  if (!file.exists(f)) return(list(id = i, f = nm[i], info = "无示例", r = NULL))
  tx <- readLines(f); wd <- file.path(root, "tmp", paste0("ex_", side, "_", nm[i])); unlink(wd, recursive = TRUE); dir.create(wd); old <- setwd(wd)
  tx <- gsub("tempdir()", paste0("\"", wd, "\""), tx, fixed = TRUE)
  tx <- gsub("rand[.]time *= *[0-9]+", "rand.time=20", gsub("rand *= *(1000|100|999)", "rand=20", tx))
  tx <- gsub("stepw *= *10\\^6", "stepw=10^3", tx)      # big.mantel.correlog：分块大小。只有 435 对，两种都是一次算完，结果相同；原值要预占约 5 GB 内存
  e <- new.env(parent = globalenv()); spy_reset(3000 + i); if (side == "new") { if (nm[i] %in% c("RC.bin.bigc", "RC.bin.cm")) options(iCAMP.debug.community = NULL, iCAMP.debug.perm = NULL, iCAMP.debug.pool = NULL) else use_spied(ref[[nm[i]]]$spy) }      # RC.bin.bigc、RC.bin.cm 示例是 loop 模式，原版没有可注入的群落，用新版自己的随机数
  set.seed(4000 + i); sink(nullfile()); t0 <- proc.time()[[3]]
  err <- tryCatch({ suppressWarnings(suppressMessages(eval(parse(text = tx), e))); NULL }, error = conditionMessage, finally = { sink(); setwd(old) })
  gc(); r <- lapply(mget(sort(ls(e)), e), clean)
  z <- list(id = i, f = nm[i], info = paste("对象", length(r)), r = list(err = err, obj = r), sec = proc.time()[[3]] - t0); if (side == "orig") z$spy <- list(com = spy$com, perm = spy$perm, pool = spy$pool)
  unlink(wd, recursive = TRUE); z
})
saveRDS(out, file.path(dir, sprintf("%s_%02d.rds", side, k)))
