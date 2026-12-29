# 让未修改的原版 iCAMP 的 PSOCK worker 使用固定随机种子（仅测试用，配合 nworker=1）
local({s <- Sys.getenv("ICAMP_WORKER_SEED"); if (nzchar(s)) set.seed(as.integer(s))})
