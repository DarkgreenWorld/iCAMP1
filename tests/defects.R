# 原版缺陷逐条实跑。Rscript defects.R orig|legacy|fixed <目录>；三种都跑完后 Rscript defects.R report <目录>
# orig = 未修改的 1.9.1；legacy = 新版默认（保持原版行为）；fixed = 新版 options(iCAMP.legacy = FALSE)
a <- commandArgs(TRUE); side <- a[1]; dir <- a[2]; root <- Sys.getenv("ICAMP_ROOT", "D:/iCAMP-Cpp"); f <- function(s) file.path(dir, paste0("defect_", s, ".rds")); q <- function(e) suppressWarnings(suppressMessages(e))
if (side != "report") {
  source(file.path(root, "tests/lib/fake_cluster.R")); source(file.path(root, "tests/lib/cases.R"))
  suppressPackageStartupMessages(library(iCAMP, lib.loc = file.path(root, if (side == "orig") "Rlib-orig" else "Rlib-new"))); install_fake(); skip_gc()
  if (side == "fixed") { options(iCAMP.legacy = FALSE); spy$loose <- TRUE }
  ref <- if (side != "orig") readRDS(f("orig")); out <- list(); sp <- list()
  go <- function(id, e, inject = TRUE, from = id) { spy_reset(11); if (side != "orig") { if (inject) use_spied(ref$spy[[from]]) else { options(iCAMP.debug.community = NULL, iCAMP.debug.perm = NULL) } }
    set.seed(77); v <- tryCatch(q(e), error = function(x) paste("报错:", conditionMessage(x))); out[[id]] <<- v; sp[[id]] <<- list(com = spy$com, perm = spy$perm) }
  nmd <- function(m) { dimnames(m) <- list(paste0("s", seq_len(nrow(m))), paste0("sp", seq_len(ncol(m)))); m }
  bigpd <- function(d, wd) { unlink(wd, recursive = TRUE); dir.create(wd, recursive = TRUE); p <- bigmemory::big.matrix(nrow(d), ncol(d), type = "double", backingfile = "pd.bin", backingpath = wd, descriptorfile = "pd.desc"); p[, ] <- d; bigmemory::flush(p) }
  # 1 单物种样本随机后个体数 +1：s1 只有 sp1×3，s2 只有 sp2×5。用默认的 unit.sum = rowSums(comm)，抽到同一物种时 BC 应为 0、不同物种应为 1
  m1 <- nmd(rbind(c(3, 0), c(0, 5), c(4, 6)))
  go("1", { r <- RC.pc(m1, rand = 200, nworker = 2, unit.sum = rowSums(m1), detail.null = TRUE)$rand; sort(unique(round(as.numeric(r[1, -(1:2)]), 6))) }, FALSE)
  # 2 / 3 sig.index = "bNRI" / "bNTI" 与 "SES" 本应等价
  set.seed(5); t2 <- rand_tree(12, "random"); m2 <- rand_comm(8, 12, "plain"); for (i in 1:3) { m2[i, ] <- 0L; m2[i, 4] <- i + 1L }; colnames(m2) <- t2$tip.label; d2 <- cophenetic(t2)[colnames(m2), colnames(m2)]
  go("2", { x <- function(s) { set.seed(1); bNRIn.p(m2, d2, nworker = 2, rand = 30, sig.index = s, correct.special = TRUE, special.method = "MPD")$index[2, 1] }; c(SES = x("SES"), bNRI = x("bNRI")) }, FALSE)
  go("3", { x <- function(s) { set.seed(1); bNTIn.p(m2, d2, nworker = 2, rand = 30, sig.index = s, correct.special = TRUE, special.method = "MNTD")$index[2, 1] }; c(SES = x("SES"), bNTI = x("bNTI")) }, FALSE)
  # 4 / 10 detail.null 时 special.conf 混入 RC 显著的样本；bNTIn.p 漏判 detail 的特殊值：在一批随机群落上找
  few <- function(s) { set.seed(s); S <- 16; t <- rand_tree(S, "random"); d <- cophenetic(t); m <- rand_comm(7, S, "plain"); colnames(m) <- t$tip.label; m[1, ] <- 0L
    for (i in 2:5) { k <- order(d[sample(S, 1), ])[1:4]; m[i, ] <- 0L; m[i, k] <- 2L + i }; list(m = m, d = cophenetic(t)[colnames(m), colnames(m)]) }
  for (s in 1:12) { z <- few(s)
    go(paste0("4.", s), bNRIn.p(z$m, z$d, nworker = 2, rand = 40, sig.index = "SES", detail.null = TRUE, correct.special = TRUE, special.method = "MNTD", rc.cut = 0.8, conf.cut = 0.95)$special.crct$special.conf)
    # 预期（另一条路径算出来的）：detail.null 给出的三张特殊值表，应分别等于直接用 SES、RC、Confidence 当指标时被特殊赋值的那些格子
    if (side == "fixed") for (j in c("SES", "RC", "Confidence")) { one <- function(f, ...) { x <- f(z$m, z$d, nworker = 2, rand = 40, sig.index = j, detail.null = FALSE, correct.special = TRUE, special.method = "MNTD", ...)$index; x[!(abs(x) %in% c(99, 1.1))] <- 0; x }
      if (j == "Confidence") go(paste0("预期4.", s), one(bNRIn.p, rc.cut = 0.8, conf.cut = 0.95), from = paste0("4.", s)); go(paste0("预期10.", s, ".", j), one(bNTIn.p, rc.cut = 0.7), from = paste0("10.", s)) }
    go(paste0("10.", s), bNTIn.p(z$m, z$d, nworker = 2, rand = 40, sig.index = "SES", detail.null = TRUE, correct.special = TRUE, special.method = "MNTD", rc.cut = 0.7)$special.crct) }
  # 5 unit.sum = NULL：bin 内没有先换算成相对丰度
  m5 <- nmd(rbind(c(10, 30, 5, 5), c(1, 3, 50, 50))); b5 <- data.frame(b = c(1, 1, 2, 2), row.names = colnames(m5))
  go("5", { x <- RC.bin.bigc(m5, b5, rand = 10, nworker = 2, unit.sum = NULL, big.method = "no", sig.index = "RC", output.bray = TRUE)$BC.obs; c(bin1 = x[[1]][2, 1], bin2 = x[[2]][2, 1]) })
  # 6 bin 编号不是 1..n；另核对字符型编号 "1".."12"（顺序）
  set.seed(6); t6 <- rand_tree(36, "random"); m6 <- rand_comm(6, 36, "plain"); m6[m6 == 0] <- rbinom(sum(m6 == 0), 1, .4); colnames(m6) <- t6$tip.label; d6 <- cophenetic(t6)[colnames(m6), colnames(m6)]; wd <- file.path(root, "tmp", paste0("def", side)); bigpd(d6, wd)
  id6 <- rep(1:12, 3); for (fn in c("bNRI.bin.big", "bNTI.bin.big")) for (lab in c("jump", "char")) go(paste0("6.", fn, ".", lab), { l <- if (lab == "jump") id6 * 2 else as.character(id6)
    get(fn)(m6, "pd.desc", colnames(m6), wd, pdid.bin = lapply(1:12, function(i) which(id6 == i)), sp.bin = data.frame(b = l, row.names = colnames(m6), stringsAsFactors = FALSE), nworker = 2, rand = 8, sig.index = "SES")$index })
  # 7 小 bin 并入邻近 bin 时，距离从第一个叶（而不是 bin 的节点）算起。只有多分叉的树才可能受影响：
  #   节点 v 下有小 bin A、B（各 3 个种，离 v 0.1）和好 bin G（8 个种，离 v 0.2），下限 5。按节点距离 A、B 应合成新 bin，按叶距离则并进 G
  tp <- function(x, n, l) paste0(x, 1:n, ":", l, collapse = ","); t7 <- read.tree(text = paste0("(((", tp("a", 3, 1), "):0.1,(", tp("b", 3, 1), "):0.1,(", tp("g", 8, 1), "):0.2):1,(", tp("h", 8, 1.1), "):1.1);"))
  tb <- function(t, w, ...) { sink(nullfile()); on.exit(sink()); p <- pdist.big(t, wd = file.path(wd, w), nworker = 1); z <- taxa.binphy.big(t, p$pd.file, p$tip.label, p$pd.wd, nworker = 1, ...); sink(); on.exit(); z }
  go("7", { z <- tb(t7, "t7", d.cut = 1.05, bin.size.limit = 5)$sp.bin; c(严格bin数 = length(unique(z[, 1])), 合并后bin数 = length(unique(z[, 3])), A与G同bin = as.integer(z["a1", 3] == z["g1", 3])) })
  for (s in 1:10) go(paste0("7b.", s), { set.seed(700 + s); tb(rand_tree(40, "random"), paste0("tb", s), ds = 1.2, bin.size.limit = 6)$sp.bin[, 3] })      # 二叉树：不受影响
  # 8 NRI.p 可用排列只有 6 种、rand = 100：RC 应除以 6
  t8 <- rtree(3); t8$edge.length <- c(.1, .5, .3, .9)[seq_along(t8$edge.length)]; m8 <- rbind(a = c(5, 1, 0), b = c(1, 0, 7), c = c(2, 2, 9)); colnames(m8) <- t8$tip.label; d8 <- cophenetic(t8)[colnames(m8), colnames(m8)]
  go("8", { u <- function(x) round(as.numeric(unlist(x)), 4); list(NRI = u(NRI.p(m8, d8, nworker = 2, rand = 100, sig.index = "RC")), NTI = u(NTI.p(m8, d8, nworker = 2, rand = 100, sig.index = "RC"))) })
  if (side == "fixed") go("预期8", { p <- rbind(c(1, 2, 3), c(1, 3, 2), c(2, 1, 3), c(2, 3, 1), c(3, 1, 2), c(3, 2, 1)); w <- m8 / rowSums(m8); mpd <- function(i) apply(w, 1, function(x) sum(outer(x, x) * d8[i, i]) / sum(outer(x, x)[row(d8) != col(d8)])); o <- mpd(1:3)
    round(2 * rowMeans(apply(p, 1, function(i) { v <- mpd(i); (o > v + 1e-12) + .5 * (abs(o - v) <= 1e-12) })) - 1, 4) }, FALSE)      # 6 种排列逐一枚举
  # 9 给 meta.ab、comm 有全零列：概率错位
  m9 <- nmd(rbind(c(0, 500, 500), c(0, 500, 500), c(0, 300, 700))); go("9", (function(x) c(mean = mean(x), se = sd(x) / sqrt(length(x))))(as.numeric(RC.pc(m9, rand = 200, nworker = 2, meta.ab = c(sp1 = .98, sp2 = .01, sp3 = .01), detail.null = TRUE)$rand[1, -(1:2)])), FALSE)
  # 12 omit 且没有小 bin
  set.seed(12); t12 <- read.tree(text = paste0("((", tp("a", 6, "0.2"), "):1,(", tp("b", 6, "0.2"), "):1);")); t12$edge.length <- t12$edge.length * runif(length(t12$edge.length), .9, 1); m12 <- rand_comm(6, 12, "plain") + 1L; colnames(m12) <- t12$tip.label
  go("12", { sink(nullfile()); on.exit(sink()); r <- icamp.big(m12, t12, pd.wd = file.path(wd, "om"), output.wd = wd, rand = 6, nworker = 2, bin.size.limit = 5, omit.option = "omit", pd.cut = .85); sink(); on.exit(); r[[1]] }, FALSE)
  # 16 omit.option = "no" 且没有小 bin
  go("16", { sink(nullfile()); on.exit(sink()); r <- icamp.big(m12, t12, pd.wd = file.path(wd, "om2"), output.wd = wd, rand = 6, nworker = 2, bin.size.limit = 5, omit.option = "no", pd.cut = .85); sink(); on.exit(); r[[1]] }, FALSE)      # 没有小 bin 时，omit 与 no 应完全相同
  # 13 NRI.p 的 RC 没有样本名
  go("13", list(NRI = rownames(NRI.p(m2, d2, nworker = 2, rand = 20, sig.index = "RC")), NTI = rownames(NTI.p(m2, d2, nworker = 2, rand = 20, sig.index = "RC"))))
  # 15 bNRIn.p special.method = "Simple" + detail.null
  go("15", bNRIn.p(m2, d2, nworker = 2, rand = 20, sig.index = "SES", correct.special = TRUE, special.method = "Simple", detail.null = TRUE)$index)
  if (side == "fixed") go("预期15", bNRIn.p(m2, d2, nworker = 2, rand = 20, sig.index = "SES", correct.special = TRUE, special.method = "Simple", detail.null = FALSE)$index)
  gc(); unlink(wd, recursive = TRUE); saveRDS(list(out = out, spy = sp), f(side))
} else {
  o <- readRDS(f("orig"))$out; l <- readRDS(f("legacy"))$out; n <- readRDS(f("fixed"))$out; source(file.path(root, "tests/lib/strict.R"))
  if (!identical(sort(names(o)), sort(names(l))) || !all(names(o) %in% names(n))) stop("三种情况的用例不一致")
  s <- function(x) if (is.character(x) && length(x) == 1) substr(x, 1, 70) else if (is.null(x)) "NULL" else if (is.list(x) && length(unlist(x)) < 20) paste(names(x), sapply(x, function(y) paste(if (is.numeric(y)) signif(y, 5) else if (is.null(y)) "NULL" else y, collapse = ",")), collapse = " | ") else if (length(unlist(x)) < 12) paste(names(x), if (is.numeric(x)) signif(x, 6) else x, collapse = " ") else "(大对象)"
  same <- function(x, y) strict(x, y)$status == "逐位相同"
  t <- do.call(rbind, lapply(names(o), function(i) data.frame(id = i, 原版 = s(o[[i]]), 新版默认 = s(l[[i]]), 新版修正 = s(n[[i]]), 默认等于原版 = same(o[[i]], l[[i]]), 修正后有变化 = !same(o[[i]], n[[i]]))))
  write.csv(t, file.path(dir, "defects.csv"), row.names = FALSE, fileEncoding = "UTF-8")
  g <- grepl("^(4|7b|10)\\.", t$id); for (i in which(!g)) cat(sprintf("%-20s 原版: %s\n%20s 默认: %s\n%20s 修正: %s\n%20s 默认等于原版 %s，修正后有变化 %s\n", t$id[i], t[i, 2], "", t[i, 3], "", t[i, 4], "", t[i, 5], t[i, 6])); for (k in c("4", "7b", "10")) { z <- t[startsWith(t$id, paste0(k, ".")), ]; cat(k, ": 随机样例", nrow(z), "个，默认等于原版", sum(z[[5]]), "个，开修正后结果变化", sum(z[[6]]), "个\n") }
  # 修正后的预期值（不是只看“变了没有”）
  nz <- function(x) unname(x != 0); near <- function(x, y) length(x) == length(y) && all(abs(as.numeric(x) - y) < 1e-9); num <- function(x) unname(unlist(x))
  want <- c("1" = near(n[["1"]], c(0, 1)), "2" = n[["2"]][["bNRI"]] == n[["2"]][["SES"]] && abs(n[["2"]][["SES"]]) == 99, "3" = n[["3"]][["bNTI"]] == n[["3"]][["SES"]] && abs(n[["3"]][["SES"]]) == 99,
    "4" = all(sapply(1:12, function(k) identical(num(n[[paste0("4.", k)]]), num(n[[paste0("预期4.", k)]])))) && any(t[startsWith(t$id, "4."), 6]),
    "5" = near(n[["5"]], c(0, 0)), "6" = all(sapply(c("bNRI", "bNTI"), function(k) identical(num(n[[paste0("6.", k, ".bin.big.jump")]]), num(n[[paste0("6.", k, ".bin.big.char")]])))),
    "7" = near(n[["7"]], c(4, 3, 0)), "8" = { near(n[["8"]]$NRI, n[["预期8"]]) && identical(n[["8"]]$NTI, o[["8"]]$NTI) },
    "9" = abs(n[["9"]][[1]] - sqrt(2 * 998 * .25) * sqrt(2 / pi) / 1000) < 0.002 && abs(l[["9"]][[1]] - o[["9"]][[1]]) < 4 * sqrt(l[["9"]][[2]]^2 + o[["9"]][[2]]^2) && abs(n[["9"]][[1]] - o[["9"]][[1]]) > 0.01,
    "10" = any(t[startsWith(t$id, "10."), 6]) && all(sapply(1:12, function(k) all(sapply(1:3, function(j) identical(num(n[[paste0("10.", k)]][[j]]), num(n[[paste0("预期10.", k, ".", c("SES", "RC", "Confidence")[j])]])))))),
    "12" = is.data.frame(n[["12"]]) && nrow(n[["12"]]) == 15 && identical(n[["12"]], n[["16"]]), "13" = identical(n[["13"]]$NRI, paste0("s", 1:8)), "15" = identical(dim(n[["15"]]), c(8L, 8L)) && identical(n[["15"]], n[["预期15"]]), "16" = is.data.frame(n[["16"]]) && identical(n[["16"]], n[["12"]]))
  cat("修正后等于预期值：", paste(names(want), ifelse(want, "是", "否"), collapse = "，"), "\n")
  err <- grepl("^报错", t[, 2]); ok <- all(t[t$id != "9", 5]) && identical(which(err), match(c("3", "6.bNRI.bin.big.jump", "6.bNTI.bin.big.jump", "12", "16", "15"), t$id)) && !any(grepl("^报错", t[, 4])) && !any(t[startsWith(t$id, "7b.") | grepl("char$", t$id), 6]) && all(t[!g & !grepl("char$", t$id), 6]) && all(want)
  cat("判定（默认与原版一致，包括报错内容；打开修正后不报错，且等于预期值）：", if (ok) "通过" else "未过", "\n"); if (!ok) quit(status = 1)
}
