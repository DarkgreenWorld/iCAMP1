# 从 base 起依次试 n 个端口，返回第一个打得开的；都打不开就报错。只给测试用：真实进程池要有一个端口，而端口随时可能被别的程序占着
# base 取 20000 以上：Windows 会把“动态端口”随手分给任何联网的程序，本机这个范围是 1024–15000（netsh int ipv4 show dynamicport tcp）
free_port <- function(base, n = 20L) {
  for (p in as.integer(base) + seq_len(n) - 1L) { s <- tryCatch(suppressWarnings(serverSocket(p)), error = function(e) NULL); if (!is.null(s)) { close(s); return(p) } }
  stop("端口 ", base, "–", base + n - 1, " 全都被占着") }
