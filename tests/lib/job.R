# 子任务外壳：Rscript job.R <日志> <完成标记> <脚本> <参数...>
a <- commandArgs(TRUE); code <- system2(file.path(R.home("bin"), "Rscript.exe"), shQuote(a[-(1:2)]), stdout = a[1], stderr = a[1]); writeLines(as.character(code), paste0(a[2], ".tmp")); invisible(file.rename(paste0(a[2], ".tmp"), a[2]))
