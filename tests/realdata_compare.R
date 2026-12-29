# 新版真实数据结果 vs 作者随论文发表的结果（原版较早版本跑出）
# 判据（2026-12-26 加入，写定时已见过一次结果，作用是防止以后改坏）：分箱完全一致；βNRI、RC 相关 ≥ 0.998，平均差绝对值 ≤ 0.02 / 0.005；
# 特殊值位置完全一致；新版两个种子之间过程比例平均差 ≤ 0.002；与发表结果的主导过程 Kappa 不低于新版两个种子之间的 Kappa 减 0.03
# 2026-12-27 经用户同意：“与发表结果的过程比例平均差 ≤ 0.002”不再作判据，差值照样打印（原版自己换种子也常常超过，见 decisions.md D11）；
# 换成同一种子下 βNRI 与原版逐个比较，见 realdata_same_seed.R
ok <- TRUE; chk <- function(t, v) { cat(if (isTRUE(v)) "[通过] " else "[未过] ", t, "\n"); ok <<- ok && isTRUE(v) }
library(stats); z <- readRDS(commandArgs(TRUE)[1])$res; e <- new.env()
load(file.path(file.path(Sys.getenv("ICAMP_ROOT", "D:/iCAMP-Cpp"), "tests/fixtures/realdata"), "Q100W.iCAMP.detail.rda"), e); p <- e$detail; d <- z$detail
chk("分箱编号与发表结果完全一致", setequal(rownames(d$taxabin$sp.bin), rownames(p$taxabin$sp.bin)) && all(d$taxabin$sp.bin[rownames(p$taxabin$sp.bin), 3] == p$taxabin$sp.bin[, 3]))
cat("分箱：物种顺序一致", identical(rownames(d$taxabin$sp.bin), rownames(p$taxabin$sp.bin)), " 分箱编号一致",
    all(d$taxabin$sp.bin[rownames(p$taxabin$sp.bin), 3] == p$taxabin$sp.bin[, 3]), " bin 数", max(d$taxabin$sp.bin[, 3]), "\n")
key <- function(x) { a <- as.character(x[, 1]); b <- as.character(x[, 2]); paste(pmin(a, b), pmax(a, b)) }
sm <- intersect(unique(c(d$SigbMPDi[, 1], d$SigbMPDi[, 2])), levels(p$bNRIi$name1)); cat("共同样本", length(sm), "\n")
k <- intersect(key(p$bNRIi), key(d$SigbMPDi)); cat("共同样本对", length(k), "\n")
g <- function(x) as.matrix(x[match(k, key(x)), -(1:2)])
cmp <- function(n, a, b, f = 99, lim = 0.02) { sp <- abs(a) >= f | abs(b) >= f; cat(sprintf("%-6s 相关 %.5f  平均差 %+.5f  差的标准差 %.4f  特殊值个数 发表 %d / 新版 %d，位置一致 %.4f\n", n, cor(a[!sp], b[!sp]), mean(b[!sp] - a[!sp]), sd(b[!sp] - a[!sp]), sum(abs(a) >= f), sum(abs(b) >= f), mean((abs(a) >= f) == (abs(b) >= f)))); chk(paste(n, "相关、平均差、特殊值位置"), cor(a[!sp], b[!sp]) >= 0.998 && abs(mean(b[!sp] - a[!sp])) <= lim && all((abs(a) >= f) == (abs(b) >= f)) && all(sign(a[sp]) == sign(b[sp]))) }
cmp("bNRI", g(p$bNRIi), g(d$SigbMPDi)); cmp("RC", g(p$RCa), g(d$SigBCa), 1.05, 0.005)
# 发表那次运行的 βNRI 阈值是 2（用 2 重判发表矩阵，4095 行全部吻合；用 1.96 只吻合 33%），因此两边都按 2 判定
suppressPackageStartupMessages(library(iCAMP, lib.loc = file.path(Sys.getenv("ICAMP_ROOT", "D:/iCAMP-Cpp"), "Rlib-new")))
judge <- function(d) g(qp.bin.js(d$SigbMPDi, NULL, d$SigBCa, d$bin.weight, 2, 2, 0.95))
pub <- list(SigbMPDi = p$bNRIi, SigBCa = p$RCa, bin.weight = p$bin.weight)
P <- judge(pub); cat("发表矩阵按阈值 2 重判，与发表的过程比例最大差", max(abs(P - g(p$processes[[1]]))), "\n")
# icamp.big 自己给出的过程表 = 用它的明细按默认阈值重算；样本对、列名、每行合计都对
own <- function(z, n) { d <- z$detail; s <- d$setting; x <- z[[1]]; y <- qp.bin.js(d$SigbMPDi, NULL, d$SigBCa, d$bin.weight, s$ses.cut, s$ses.cut, s$rc.cut)
  chk(paste(n, "过程表 = 由明细重算"), identical(names(x), names(y)) && identical(key(x), key(y)) && max(abs(as.matrix(x[, -(1:2)]) - as.matrix(y[, -(1:2)]))) == 0 && nrow(x) == 4095 && all(abs(rowSums(x[, -(1:2)]) - 1) < 1e-9)) }
own(z, "种子 1")
one <- function(name, a, b, lim = NULL) { cat("== ", name, "\n"); print(round(rbind(均值1 = colMeans(a), 均值2 = colMeans(b), 相关 = diag(cor(a, b)), 差的标准差 = apply(a - b, 2, sd), 最大差 = apply(abs(a - b), 2, max)), 4))
  cl <- function(m) max.col(m, "first"); t <- table(factor(cl(a), 1:5), factor(cl(b), 1:5)); n <- sum(t); po <- sum(diag(t)) / n; pe <- sum(rowSums(t) * colSums(t)) / n^2
  cat("主导过程一致率", round(po, 4), " Cohen's Kappa", round((po - pe) / (1 - pe), 4), "\n"); m <- max(abs(colMeans(a) - colMeans(b))); if (is.null(lim)) cat("过程比例平均差最大", round(m, 5), "（只列出，不作判据）\n") else chk(paste(name, "过程比例平均差 ≤", lim), m <= lim); (po - pe) / (1 - pe) }
A <- judge(d); k1 <- one("发表 vs 新版", P, A); chk("共同样本对", length(k) == 4095)
if (length(commandArgs(TRUE)) > 1) { z2 <- readRDS(commandArgs(TRUE)[2])$res; d2 <- z2$detail; own(z2, "种子 2"); chk("种子 2 分箱与种子 1 完全相同", identical(d2$taxabin, d$taxabin)); chk("两个种子的随机结果确实不同", !identical(d2$SigbMPDi, d$SigbMPDi) && !identical(d2$SigBCa, d$SigBCa))
  cmp("bNRI", g(p$bNRIi), g(d2$SigbMPDi)); cmp("RC", g(p$RCa), g(d2$SigBCa), 1.05, 0.005); B <- judge(d2); k2 <- one("发表 vs 新版（另一个种子）", P, B); k3 <- one("新版两个种子之间（纯随机噪声）", A, B, 0.002); chk("Kappa 不低于新版自身重复 - 0.03", min(k1, k2) >= k3 - 0.03) }
if (!ok) quit(status = 1)
