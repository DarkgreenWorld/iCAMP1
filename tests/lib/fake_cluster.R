# 在同一进程里代替 parallel 的 PSOCK 集群，用来跑未修改的原版 iCAMP。
# “工作进程”有自己单独的随机数流（固定种子），主进程的随机数流不受影响。
# 同时旁听原版抽到的随机群落（RC）和物种置换（bNTIn.p），供新版注入比较。
spy <- new.env(); spy$com <- list(); spy$perm <- list(); spy$pool <- list(); spy$wseed <- NULL
spy_reset <- function(seed) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv()) else NULL
  set.seed(seed); spy$wseed <- get(".Random.seed", globalenv())
  if (!is.null(old)) assign(".Random.seed", old, globalenv())
  spy$com <- list(); spy$perm <- list(); spy$pool <- list()
}
in_worker <- function(expr) {
  if (!exists(".Random.seed", globalenv())) set.seed(NULL)
  main <- get(".Random.seed", globalenv()); assign(".Random.seed", spy$wseed, globalenv())
  on.exit({ spy$wseed <- get(".Random.seed", globalenv()); assign(".Random.seed", main, globalenv()) })
  force(expr)
}
fake_parLapply <- function(cl = NULL, X, fun, ..., chunk.size = NULL) in_worker({
  a <- list(...); by <- names(formals(fun)); ref <- spy$ref
  if ("meta.group" %in% by) a <- as.list(match.call(fun, as.call(c(list(quote(f), quote(x)), a))))[-(1:2)]      # *.cm 有的按位置传参：补上参数名
  for (n in intersect(c("BCnew", "bin.BC"), names(a))) {
    f0 <- a[[n]]; spy$cur <- list()
    a[[n]] <- function(comi, ...) { spy$cur[[length(spy$cur) + 1]] <- comi; f0(comi, ...) }
  }
  key <- if (any(c("BCnew", "bin.BC") %in% names(a))) if (is.list(a$Si)) num(a$meta.frequency, a$Si, a$Ni, a$meta.ab) else unname(c(a$prob.sp, a$Si, a$Ni, a$prob.ab))
  seed0 <- get(".Random.seed", globalenv())
  # 新版回退到原版 RC 代码时，把“工作进程”的随机状态对齐到原版那一次的起点
  for (i in seq_along(spy$ref$com)) if (!is.null(key) && isTRUE(all.equal(spy$ref$com[[i]]$key, key, tolerance = 1e-14))) {
    assign(".Random.seed", spy$ref$com[[i]]$seed, globalenv()); spy$ref$com[[i]] <- list(key = NULL); break }   # 用过即销
  if (!is.null(key)) spy$com[[length(spy$com) + 1]] <- list(key = key, seed = seed0)      # 先记起点：中途报错的也要能对齐
  # *.cm 从各元群落的物种池里抽物种：记下起点；新版回退时对齐
  pkey <- if ("meta.spool" %in% by) list(unname(lapply(a$meta.spool, as.character)), unname(vapply(a$comms, ncol, 1L)), length(X))
  if (!is.null(pkey)) { for (i in seq_along(ref$pool)) if (identical(ref$pool[[i]]$key, pkey)) { assign(".Random.seed", ref$pool[[i]]$seed, globalenv()); ref$pool[[i]] <- list(key = NULL); break }
    seed0 <- get(".Random.seed", globalenv()); spy$pool[[length(spy$pool) + 1]] <- list(key = pkey, seed = seed0) }
  is_ntin <- all(c("diss", "exclude.consp") %in% names(a)); perm <- NULL
  if (is_ntin && length(spy$ref$perm)) {      # bNTIn.p 同样对齐，并划掉这一次，后面的才不会错位
    s <- attr(spy$ref$perm[[1]], "seed"); if (!is.null(s)) assign(".Random.seed", s, globalenv()); spy$ref$perm <- spy$ref$perm[-1] }
  out <- lapply(X, function(x) {
    if (is_ntin) { s <- get(".Random.seed", globalenv()); perm <<- rbind(perm, sample.int(ncol(a$diss))); assign(".Random.seed", s, globalenv()) }
    suppressWarnings(do.call(fun, c(list(x), a)))      # 真的工作进程里的警告传不回主进程
  })
  if (any(c("BCnew", "bin.BC") %in% names(a))) {
    spy$com[[length(spy$com)]]$com <- spy$cur; spy$cur <- list()
  }
  if (is_ntin) spy$perm[[length(spy$perm) + 1]] <- structure(perm, seed = seed0)
  out
})
num <- function(...) suppressWarnings(as.numeric(unlist(lapply(list(...), function(x) if (is.data.frame(x)) unlist(x, use.names = FALSE) else if (is.list(x)) unlist(x, use.names = FALSE) else as.vector(x)), use.names = FALSE)))
install_fake <- function() {
  ns <- asNamespace("parallel")
  put <- function(n, f) { unlockBinding(n, ns); assign(n, f, ns); lockBinding(n, ns)
    p <- as.environment("package:parallel"); unlockBinding(n, p); assign(n, f, p); lockBinding(n, p) }
  library(parallel)
  # 参数不对时和真的一样报错；主机名只认 localhost（真的会去连别的机器）
  put("makeCluster", function(spec, ...) {
    if (is.numeric(spec)) { spec <- as.integer(spec[1L]); if (is.na(spec) || spec < 1L) stop("numeric 'names' must be >= 1") }
    else if (!is.character(spec) || !length(spec) || !all(spec %in% "localhost")) stop("替身集群：不认识的 nworker")
    structure(list(1), class = "fakecluster") })
  put("stopCluster", function(...) invisible())
  put("clusterCall", function(cl = NULL, fun, ...) list(TRUE))
  put("parLapply", fake_parLapply)
  put("parSapply", function(cl = NULL, X, FUN, ..., simplify = TRUE, USE.NAMES = TRUE, chunk.size = NULL) sapply(X, function(...) suppressWarnings(FUN(...)), ..., simplify = simplify, USE.NAMES = USE.NAMES))
}
# 新版一侧：按物种概率、丰富度、总数认出是哪一次 RC，返回原版当时抽到的群落
use_spied <- function(sp) {
  st <- new.env(); st$com <- sp$com; st$perm <- sp$perm; st$pool <- sp$pool; spy$ref <- st
  options(iCAMP.debug.community = function(com, rand, prob.sp, prob.ab, Si, Ni, dirichlet) {
    k <- num(prob.sp, Si, Ni, prob.ab)
    for (i in seq_along(st$com)) if (isTRUE(all.equal(st$com[[i]]$key, k, tolerance = 1e-14))) {
      x <- st$com[[i]]$com; st$com[[i]] <- list(key = NULL); return(x)
    }
    if (isTRUE(spy$loose)) return(NULL)      # 只给缺陷修正版（会比原版多算一次 RC）和原版中途报错的用例用：没有原版记录可注入
    stop("测试钩子：找不到对应的随机群落")
  }, iCAMP.debug.perm = function(n, rand) { x <- st$perm[[1]]; st$perm <- st$perm[-1]; attr(x, "seed") <- NULL; x },
  # 从原版那一次的起点照样抽一遍，返回每个元群落抽到的是池里第几个
  iCAMP.debug.pool = function(spool, k, rand) {
    key <- list(unname(lapply(spool, as.character)), unname(as.integer(k)), as.integer(rand)); hit <- NULL
    for (i in seq_along(st$pool)) if (identical(st$pool[[i]]$key, key)) { hit <- st$pool[[i]]$seed; st$pool[[i]] <- list(key = NULL); break }
    if (is.null(hit)) { if (!isTRUE(spy$loose)) stop("测试钩子：找不到对应的物种抽样"); hit <- spy$wseed }
    main <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv()); on.exit(if (!is.null(main)) assign(".Random.seed", main, globalenv())); assign(".Random.seed", hit, globalenv())
    out <- lapply(k, function(n) matrix(0L, n, rand)); for (t in seq_len(rand)) for (g in seq_along(k)) if (k[g] > 0) out[[g]][, t] <- sample.int(length(spool[[g]]), k[g]); out })
}
# 原版在每次随机化里强制 gc()（每次约 0.15 秒），与数值无关；对照进程里换成空操作，只为省时间。性能基准不用这个。
gc0 <- base::gc
skip_gc <- function() { b <- baseenv(); unlockBinding("gc", b); assign("gc", function(...) invisible(NULL), b); lockBinding("gc", b) }
