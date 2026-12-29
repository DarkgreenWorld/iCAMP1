# 证实“原版停不下来”：在未修改的原版源码的 4 处 while 循环里各插一句检查，发现走到了已经走过的节点就停。
# 每一步的下一个节点只由当前节点决定，所以走到重复的节点就证明循环没有尽头。只用来取证，不产生参考输出。
CYCLE <- new.env()
cycle_env <- function() {
  if (!is.null(CYCLE$env)) return(CYCLE$env)
  src <- file.path(Sys.getenv("ICAMP_ROOT", "D:/iCAMP-Cpp"), "bundle/iCAMP_Cpp_Rewrite_Bundle/source_code/iCAMP_v1.9.1/R"); e <- new.env(parent = asNamespace("iCAMP")); assign("CYCLE", CYCLE, e); n <- 0
  for (f in list.files(src, full.names = TRUE)) { x <- readLines(f, warn = FALSE); x <- gsub("iCAMP::", "", x, fixed = TRUE); i <- grep("^\\s*while\\(length\\(edge\\[", x); n <- n + length(i)
    v <- sub(".*(path[a-z]+)\\[\\[1\\]\\]\\[j\\].*", "\\1", x[i]); x[i] <- paste0(x[i], " if(match(", v, "[[1]][j],", v, "[[1]][seq_len(j-1)],0L)>0){CYCLE$hit<-TRUE;stop('<重复的节点>')};")
    eval(parse(text = x, keep.source = FALSE), e) }
  stopifnot(n == 4); CYCLE$hit <- FALSE; CYCLE$env <- e; e
}
# 只认插进去的检查自己立的标志，不看报错文字
proves_cycle <- function(f, a) { on.exit(setTimeLimit()); g <- get(f, cycle_env()); CYCLE$hit <- FALSE
  try({ setTimeLimit(cpu = 20, elapsed = 120, transient = TRUE); suppressWarnings(suppressMessages(do.call(g, a))) }, silent = TRUE); isTRUE(CYCLE$hit) }
