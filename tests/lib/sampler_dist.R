# 抽样器与 R 原写法（sample / rdirichlet）的分布检验。判据事先写死：每个检验 p > 0.001/检验个数（Bonferroni）。
library(iCAMP, lib.loc = file.path(Sys.getenv("ICAMP_ROOT", "D:/iCAMP-Cpp"), Sys.getenv("ICAMP_NEWLIB", "Rlib-new"))); st <- iCAMP:::.sampler_test_cpp
set.seed(20261226); K <- 40000; P <- list()
chi2 <- function(a, b, min = 10) { lv <- union(a, b); t <- rbind(table(factor(a, lv)), table(factor(b, lv))); s <- colSums(t) < min
  if (any(s)) t <- cbind(t[, !s, drop = FALSE], rowSums(t[, s, drop = FALSE])); t <- t[, colSums(t) > 0, drop = FALSE]
  if (ncol(t) < 2) return(1); suppressWarnings(chisq.test(t)$p.value) }
sk <- function() runif(2, 0, 2^32) |> floor()
wts <- list(均匀 = rep(1, 6), 偏斜 = c(1, 2, 4, 8, 16, 32), 极端 = c(1e-3, 1, 1, 50, 1e3, 1e4), 含零 = c(0, 1, 3, 0, 9, 27))
for (w in names(wts)) for (k in c(1, 2, 3, 4)) {                   # 不放回：有序结果逐一比较频数
  p <- wts[[w]]; if (k > sum(p > 0)) next
  x <- st(1, K, p, p, k, 100, FALSE, sk()); y <- t(replicate(K, sample.int(6, k, prob = p))); if (k == 1) y <- t(y)
  P[[paste("无放回", w, k)]] <- chi2(apply(x, 1, paste, collapse = "-"), apply(y, 1, paste, collapse = "-"))
}
rcom <- function(ps, pa, S, N) { id <- sample.int(length(ps), S, prob = ps); x <- numeric(length(ps)); ct <- sample(id, N - S, TRUE, prob = pa[id])
  t <- table(ct); x[as.numeric(names(t))] <- t; x[id] <- x[id] + 1; x }
for (N in c(8, 60, 3000)) for (w in c("均匀", "偏斜", "极端")) {     # 整个群落：各物种边际 + 最大丰度 + 某对物种之和
  ps <- c(9, 7, 5, 3, 1, 8); pa <- wts[[w]]; n <- 12000
  x <- st(2, n, ps, pa, 4, N, FALSE, sk()); y <- t(replicate(n, rcom(ps, pa, 4, N))); stopifnot(all(rowSums(x) == N), all(rowSums(x > 0) == 4))
  g <- function(v) if (N > 100) cut(v, unique(quantile(c(v0, v), 0:20 / 20)), include.lowest = TRUE) else v
  for (q in list(c("物种1", 1), c("物种4", 4), c("最大", 0), c("和", 9))) {
    f <- function(m) switch(q[1], 最大 = apply(m, 1, max), 和 = m[, 2] + m[, 5], m[, as.integer(q[2])])
    a <- f(x); b <- f(y); if (N > 100) { br <- unique(quantile(c(a, b), 0:20 / 20)); if (length(br) > 2) { a <- cut(a, br, include.lowest = TRUE); b <- cut(b, br, include.lowest = TRUE) } }
    P[[paste("群落", N, w, q[1])]] <- chi2(as.character(a), as.character(b)) }
}
for (z in list(c(5, .3), c(40, .05), c(50, .5), c(1000, .4), c(1000, .97), c(200000, .011), c(1e6, .5))) {  # 二项：对精确分布
  x <- st(3, 60000, z[2], 1, 1, z[1], FALSE, sk())[, 1]; br <- unique(qbinom(1:19 / 20, z[1], z[2])); pr <- diff(c(0, pbinom(br, z[1], z[2]), 1))
  P[[paste("二项", z[1], z[2])]] <- suppressWarnings(chisq.test(tabulate(findInterval(x, br, left.open = TRUE) + 1, length(pr)), p = pr)$p.value) }
for (al in c(.001, .02, .3, .9, 1)) P[[paste("Gamma", al)]] <- suppressWarnings(ks.test(log(pmax(st(4, 30000, al, 1, 1, 1, FALSE, sk())[, 1], 1e-300)), log(pmax(rgamma(30000, al), 1e-300)))$p.value)
for (w in c("均匀", "偏斜", "极端")) { ps <- c(9, 7, 5, 3, 1, 8); pa <- wts[[w]]; n <- 15000
  x <- st(2, n, ps, pa, 4, 1, TRUE, sk()); y <- t(replicate(n, { id <- sample.int(6, 4, prob = ps); v <- numeric(6); v[id] <- DirichletReg::rdirichlet(1, pa[id] / sum(pa[id])); v }))
  for (j in c(1, 4, 6)) P[[paste("Dirichlet", w, j)]] <- suppressWarnings(ks.test(x[, j], y[, j])$p.value) }
p <- unlist(P); cat("检验个数", length(p), " 最小 p", signif(min(p), 3), names(which.min(p)), " 阈值", 0.001 / length(p), "\n")
cat("p 值整体均匀性 KS p =", signif(suppressWarnings(ks.test(p[p < 1], "punif"))$p.value, 3), "\n"); print(round(sort(p)[1:8], 4))
write.csv(data.frame(test = names(p), p = p), commandArgs(TRUE)[1], row.names = FALSE, fileEncoding = "UTF-8")
if (min(p) < 0.001 / length(p)) { cat("未通过\n"); quit(status = 1) } else cat("通过\n")
