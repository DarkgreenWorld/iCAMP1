# 严格比较：类型、属性、名称、NA / NaN / 无穷值的位置必须完全一致，数值必须逐位相同（+0 与 -0 视为相同，R 里的 == 也分不出来）。
# 唯一的例外是标准化效应量（SES）字段本身：均值和标准差是流式累加的，允许末位舍入差 |a-b| <= 1e-14 * max(1, |a|)（原来是 1e-12，2026-12-26 收紧；实测都在 1e-15 以内），且两边都得是有限值；特殊赋值 ±99 不放宽。
# ses：允许这个例外的字段路径（正则表达式），由 ses_path() 给出；FALSE = 全部逐位相同。随机距离、观测值、RC、权重、随机流等一律不放宽。
# 返回 list(status = "逐位相同" / "SES 末位差" / "不同", where = 第一处差异)
ses_path <- function(f, info = "") {
  if (f %in% c("icamp.big", "icamp.cm", "icamp.cm2")) paste0("^\\$res\\$detail\\$Sigb(MPD|MNTD)[ia]\\$bN[RT]I[ia][^$@]*$", if (grepl("sig.index SES( |$)", info)) "|^\\$res\\$detail\\$SigBC[ia]\\$[^$@]+$")
  else if (f == "qpen.cm") "^\\$res\\$result\\$bNTI$"
  else if (f %in% c("bNTI.big", "bNTI.big.cm")) "^\\$res(\\$bNTI)?$"
  else "^\\$res\\$index(\\$[^$@]+)?$|^\\$res(\\$index|\\$SES)?\\$N[RT]I$"
}
strict <- function(a, b, ses = FALSE) {
  worst <- 0L; where <- ""
  hit <- function(lv, p, why) { if (lv > worst) { worst <<- lv; where <<- paste0(p, ": ", why) } }
  at <- function(x) { z <- attributes(x); if (length(z)) z[order(names(z))] }
  go <- function(x, y, p) {
    if (worst == 2L || identical(x, y)) return(invisible())
    if (typeof(x) != typeof(y)) return(hit(2L, p, paste("类型", typeof(x), "/", typeof(y))))
    if (length(x) != length(y)) return(hit(2L, p, paste("长度", length(x), "/", length(y))))
    if (is.environment(x) || is.function(x)) return(hit(2L, p, "对象不同"))
    if (!identical(names(at(x)), names(at(y)))) return(hit(2L, p, "属性名不同"))
    for (k in names(at(x))) go(at(x)[[k]], at(y)[[k]], paste0(p, "@", k))
    if (is.list(x)) { for (i in seq_along(x)) go(x[[i]], y[[i]], paste0(p, "$", if (is.null(names(x)) || !nzchar(names(x)[i])) i else names(x)[i])); return(invisible()) }
    if (!is.double(x)) { if (!identical(as.vector(x), as.vector(y))) hit(2L, p, "值不同"); return(invisible()) }
    x <- as.vector(unclass(x)); y <- as.vector(unclass(y))
    if (identical(x, y)) return(invisible())
    if (!identical(is.na(x), is.na(y)) || !identical(is.nan(x), is.nan(y))) return(hit(2L, p, "NA/NaN 位置不同"))
    k <- which(!is.na(x) & x != y); if (!length(k)) return(invisible())
    good <- !isFALSE(ses) && grepl(ses, p) & is.finite(x[k]) & is.finite(y[k]) & abs(x[k] - y[k]) <= 1e-14 * pmax(1, abs(x[k])) & abs(x[k]) != 99      # 99 是特殊赋值，不是算出来的
    good[is.na(good)] <- FALSE; good <- rep_len(good, length(k))
    if (!all(good)) { b <- k[!good][1]; hit(2L, p, sprintf("第 %d 个值 %.17g / %.17g（共 %d 个不同）", b, x[b], y[b], sum(!good))) }
    else hit(1L, p, sprintf("%d 个值，最大相对差 %.1e", length(k), max(abs(x[k] - y[k]) / pmax(1, abs(x[k])))))
  }
  go(a, b, "")
  list(status = c("逐位相同", "SES 末位差", "不同")[worst + 1L], where = where)
}
# 比较器自检：这些差异必须判为“不同”，否则直接停
local({ P <- ses_path("bNTIn.p"); st <- function(a, b, s = P) strict(list(res = a), list(res = b), s)$status
  stopifnot(st(list(index = 1), list(index = 1 + 2^-52)) == "SES 末位差", st(list(index = 1), list(index = 1 + 5e-14)) == "不同", st(list(index = 1e-10), list(index = 1.005e-10)) == "不同", st(list(index = 99), list(index = 99 + 1e-13)) == "不同", st(list(rand = 3), list(rand = 3 + 1e-14)) == "不同",
    st(list(index = Inf), list(index = -8)) == "不同", st(list(index = Inf), list(index = -Inf)) == "不同", st(list(index = NaN), list(index = NA_real_)) == "不同", st(list(index = 1L), list(index = 1)) == "不同",
    st(list(index = 1), list(index = 1 + 2^-52), FALSE) == "不同", st(c(a = 1), c(b = 1)) == "不同", st(list(index = structure(1, k = 1)), list(index = structure(1, k = 1 + 1e-15))) == "不同") })
