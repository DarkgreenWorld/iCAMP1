# 项目实施进度与验证里程碑

[English](../progress.md) | **简体中文**

本文档汇总 **iCAMP C++ 核心重写项目**（`iCAMP 1.9.1.9002`）的各阶段开发任务、代码审查闭环情况及最终自动化验收结果。

---

## 1. 阶段实施清单

### 阶段一：基线审计与核心引擎重写
- [x] 完成原版 `iCAMP v1.9.1` 源码基线核验、性能瓶颈定位与论文公式对照（见 [audit_report.md](audit_report.md)）。
- [x] 完成 C++17 + Rcpp + OpenMP 核心内核（`common.h`, `null.h`, `kernels.cpp`, `exports.cpp`, `tree.cpp`）与 R 分发/回退层（`core.R`, `legacy_v191.R`）开发。
- [x] 实跑证实原版 `v1.9.1` 已知缺陷并实现 `options(iCAMP.legacy = FALSE)` 可选修正开关（默认保持与原版完全兼容）。
- [x] 构建只读测试数据集、原版参考输出及自动化验证入口（`tests/run_all_verification.R`）。

### 阶段二：等价性收紧与前七轮独立审计
- [x] 将等价验收标准收紧为除 SES 末位舍入（`≤ 1e-14`）外全字段逐位一致，补充 1,053 组边角用例与 10,207 组异常参数扫描（涵盖报错文本、警告次序与输出文件一致性）。
- [x] 完成第 1–7 轮独立只读代码审查并全部闭环修复（详见 [decisions.md](decisions.md)）。
- [x] 完成 28,644 OTU × 91 样本真实地下水数据集终验及同种子下全部 262 个 bin（1,072,890 个 βNRI 值）与未修改原版逐项比对（最大差 `7.3e-15`，阈值判定 0 差异）。

### 阶段三：元群落系列扩展与大样本内存优化
- [x] 完成 13 个元群落核心函数（`bNRI*.cm`, `bNTI*.cm`, `NRI*.cm`, `NTI*.cm`, `RC.cm`, `RC.bin.cm`, `taxa.binphy.big.cm`）的 C++ 重写及 `icamp.cm` / `icamp.cm2` / `qpen.cm` 提速适配，并补充完整模糊、边角、参数与端到端对拍用例。
- [x] 完成第 8–16 轮独立只读代码审查并全部闭环修复。
- [x] 针对超大样本场景重构 `qp.bin.js`、`bin.weight`、`dist.bin.3col`、`RC.bin.*`（分块/分批聚合）及 `maxbigm`（等高树按需收集最大位置），完成 **1,000 样本 × 20,000 物种（201 bins，`rand = 1,000`）** 压力测试：6 线程耗时 **21.8 分钟**，私有内存峰值 **4,719 MB**。

### 阶段四：质量加固、CRAN 规范检查与最终验收
- [x] **内存越界与未定义行为检测**：采用 `-fsanitize=undefined -fsanitize-trap` + `-D_GLIBCXX_ASSERTIONS` + 自定义堆哨兵（经 4 类人工错误验证有效）运行 5,757 组核心与回归用例，零异常触发（日志见 `docs/logs/sanitizer/`）。
- [x] **反汇编指令检查**：将禁用融合乘加由不可移植编译参数迁移至 `common.h` 源码 pragma，反汇编已安装动态库全部 331,873 行指令，确认融合乘加指令为 **0 条**。
- [x] **CRAN 规范检查**：重构回退进程池生命周期以消除退出残留连接；运行 `R CMD check --as-cran --no-manual`（含全部 `--run-donttest` 示例），结果 **0 ERROR、0 WARNING、2 NOTE**（版本号分段较长；本机未安装 pandoc 跳过 README/NEWS 检查），日志见 `docs/logs/R_CMD_check.log`。
- [x] **基准测试自动化**：将小/中/大三档基准纳入统一验证流程并由 `tests/lib/bench_report.R` 自动生成 [benchmark.md](benchmark.md)；在系统空闲状态下以两点线性外推测定真实数据原版基线（记录于 `docs/bench_original.csv`）。
- [x] 完成第 17 轮终审，审计可疑项为 0。

### 阶段五：可选扩展分类学距离与边角场景 C++ 加速
- [x] 新增 `src/taxo.cpp`，完整实现 `vegan 2.6.10` 的全部 22 种 `vegdist()` 距离（含线程安全 `long double` 超几何分布 `raup` 与 EISPACK `tred2`+`tql2` Gram/协方差特征分解 `mahalanobis`）、14 种保持样本数的 `decostand()` 变换及自定义 R 函数主线程安全批处理 C++ 驱动（传入自定义 R 函数时输出 OpenMP 线程无法安全回调 R 的警告），置于 `options(iCAMP.cpp.taxo = TRUE)`（默认 `FALSE`）开关之后。
- [x] 扩展 `src/null.h`、`src/kernels.cpp`、`src/exports.cpp`、`R/core.R`、`R/cm.R` 及 `bmntd`/`bNTI*`/`RC*` 入口，置于 `options(iCAMP.cpp.edge = TRUE)`（默认 `FALSE`）开关之后，支持 `table()`/`xtabs()` 及带名 `dimnames` 矩阵、单物种样本 + `exclude.conspecifics = TRUE`（精确对齐 `Inf`/`NaN`/`NA` 分析结果）及 `sp.bin` 多 bin 重复物种（CSR 映射）。
- [x] 在 R 4.3.3 + Rtools43 (GCC 12.3.0) 下包源码编译零警告、反汇编确认 0 条 FMA 指令；既有核心回归套件全部通过（`regress.R` 84/84、`cm_checks.R` 82/82、`threads.R` 19/19、`sampler_dist.R` 73/73），扩展验证脚本 `tests/test_extended_cpp.R` 569/569 全过，并通过公开地下水数据集（`100WSc`）实测核验。

---

## 2. 最终整体验收结果

- **最终验收报告**：`tests/reports/20261228-035300`（源码树 SHA-256：`332e499d80785063dd178ca4e9a20988522bf3a4d39329bfed4a8e116f82cd2a`）
- **通过率**：**29 / 29 项全部通过，无跳过项**（总耗时 56.2 分钟，涵盖全量编译、反汇编检查、真实数据终验、同种子逐项比对、常规与 `.cm` 全套模糊/边角/异常参数对拍、84 项回归、82 项 `.cm` 专项、40 次独立重复统计检验、17 项真实 PSOCK 集群核验及三档规模性能基准）。

---

## 3. 未完成项与平台限制

- [ ] **Linux / macOS 平台实机编译与验证**：目前仅在 Windows (x64) 平台完成编译与验证，尚未在 Linux 或 macOS 上实机测试；源码已按标准 C++17 与跨平台 R 包规范编写，相关平台用户请按 [INSTALL.md](INSTALL.md) 从 `.tar.gz` 源码包编译安装并执行冒烟测试。
- **ASan 运行库限制**：Windows Rtools GCC 未提供 AddressSanitizer 运行库，已通过 UBSan 陷阱模式、标准库边界断言及自定义堆哨兵进行替代覆盖（其对未经过 `std::vector` 的小幅只读越界与线程数据竞争检测能力弱于完整 ASan/TSan）。
