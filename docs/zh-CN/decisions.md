# 架构设计决策与审计记录

[English](../decisions.md) | **简体中文**

本文档记录 **iCAMP C++ 核心重写项目**（`iCAMP 1.9.1.9002`，基于官方 `iCAMP v1.9.1`）的关键架构决策、数值等价策略、并行与内存设计、验证准则及多轮独立代码审查的处理结论。

**项目核心约束**：
1. 保持对外 R 接口、函数名、参数签名与返回结构完全兼容；
2. 默认模式（`options(iCAMP.legacy = TRUE)`）严格复现原版 `v1.9.1` 的数值、警告与报错行为（已知缺陷仅在 `options(iCAMP.legacy = FALSE)` 下修正）；
3. 严禁篡改只读测试基准数据或放宽验收阈值，验证与基准报告均由脚本自动绑定原始日志和表格生成。

---

## 第一部分：核心架构决策

### ADR-01：包命名、依赖与版本隔离

- **决策**：沿用原包名 `iCAMP`（版本号 `1.9.1.9002`，与 CRAN `1.9.1` 区分），采用 **C++17 + Rcpp + OpenMP** 构建，依赖 `LinkingTo: Rcpp, BH, bigmemory`（`bigmemory` 原已依赖 `Rcpp` 与 `BH`，不引入额外重型依赖）。
- **版本隔离**：开发与验证阶段将原版 `1.9.1` 与新版 `1.9.1.9002` 安装至相互独立的 R 库目录，避免加载混用。

### ADR-02：数值等价性策略

为确保与原版 `v1.9.1`（Windows 参考 BLAS 环境）在浮点层面对齐，采取以下设计：

1. **矩阵乘法与距离累加**：
   - 参考 BLAS 的 `dgemm`/`dgemv` 与 `vegan::vegdist`（`manhattan`/`bray`）均按下标升序累加且不使用融合乘加（FMA）。
   - C++ 稀疏算法按严格升序仅累加非零项（跳过零项在无 `NaN`/`Inf` 时不改变浮点结果），并在 `src/common.h` 中通过编译器 pragma 禁用 FMA（经反汇编验证，编译产物含 0 条 FMA 指令，且不依赖 CRAN 判定为不可移植的 `-ffp-contract=off` 编译选项）。
   - `vegan::vegdist` 将小于 `1e-15` 的距离置零（ZAP），C++ 内核保持一致，从而保证 `RC` / `Confidence` 中的精确相等 `==` 平局计数与原版逐位一致。
2. **高精度累加与流式方差**：
   - `mean`、`sd`、`rowSums`、`sum`、`cumsum` 及进化树路径长度均采用 80 位 `long double` 累加。
   - 流式统计采用以首次随机值为参考的 Youngs–Cramer (1971) 递推算法计算方差，避免单遍平方和在首个样本离群时发生大数相消；`sd == 0` 精确对应全部随机值逐位相等或方差下溢至 0。
3. **自动回退边界与可选扩展开关**：
   - 默认模式（`iCAMP.cpp.taxo = FALSE`、`iCAMP.cpp.edge = FALSE`）下，当输入包含 `NaN`/`Inf`/负值、`na.zero = FALSE`、非 `"bray"` 距离、`transform.method`、单物种样本 + `exclude.conspecifics = TRUE`、距离或相对丰度位于 `(0, 1e-40)`（下溢风险区）、非双精度/非对称 `big.matrix`、`table()`/`xtabs()` 或带维度名 `dimnames` 矩阵、`sp.bin` 多 bin 重复物种、`options(matprod)` 非 `"default"`/`"blas"` 等情形时，自动交回保留的 `v1.9.1` R 代码执行。
   - 启用 `options(iCAMP.cpp.taxo = TRUE)` 后激活 `src/taxo.cpp`（逐行对齐 `vegan 2.6.10` 的全部 22 种 `vegdist()` 距离——含线程安全 `long double` 超几何分布 `raup` 与 Gram/协方差 EISPACK `tred2`+`tql2` 特征分解 `mahalanobis`——以及 14 种保持样本数的 `decostand()` 变换和自定义 R 函数主线程安全批处理 C++ 驱动；传入自定义 R 函数时会输出警告，说明 OpenMP C++ 线程无法安全回调 R 函数、故在 C++ 批次间于 R 主线程顺序执行）。
   - 启用 `options(iCAMP.cpp.edge = TRUE)` 后激活 `table()`/`xtabs()` 与带名 `dimnames` 规范化、`pair_dist()` + `Accum`（`NaN`/`±Inf` 标志位）对单物种样本 `exclude.conspecifics = TRUE` 的 IEEE 精确复现，以及 `rc_null_cpp()` / `rc_taxo_null_cpp()` 的 CSR 多 bin 映射以支持 `sp.bin` 重复物种。

### ADR-03：随机数流与可复现性设计

| 函数类别 | 涉及函数 | 随机流设计 | 复现与等价属性 |
|---|---|---|---|
| 主进程置换 | `bNRIn.p`, `NRI.p`, `NTI.p`, `bNRI.bin.big`, `bNTI.bin.big`, `bNTI.big`（及 `nworker = 1` 时的 `NRI.cm`, `NRI.cm.big`, `NTI.cm.big`, `bNRI.big.cm`, `bNTI.big.cm`） | 直接调用 R 的 `R_unif_index`（小规模交由 `permute::shuffleSet` 枚举） | 与 `v1.9.1` 共享同一条 R 主随机流，**同 `set.seed()` 下结果逐位一致**（SES 末位差 `< 1e-14`） |
| 工作进程抽样 | `RC.pc`, `RC.bin.bigc`, `bNTIn.p` 及多线程 `*.cm` | C++ 计数器式 PRNG（`xoshiro256++` + `splitmix64`），按 `(seed, iteration, sample)` 独立派生流 | **支持 `set.seed()` 复现且与线程数无关**，与原版在统计分布上严格等价 |

- **主随机流隔离机制**：在 `icamp.big` 与特殊情况修正内部派生 C++ 种子时，先读取 R `.Random.seed` 生成种子后再恢复原状态，并结合步骤编号与 bin 编号加盐（两个 32 位整数组合保证双射无碰撞），确保不干扰后续 `bNRI` 的 R 主随机流且断点续算不重复随机数。直接单独调用 `RC.*` / `bNTIn.p` 时会消耗 R 主随机流 2 个数，以避免连续调用产出完全相同的结果。
- **抽样算法等价性**：
  - 加权无放回抽样（物种选择）：采用 Alias Table 抽样并跳过已抽物种（数学上严格同分布）；当已抽权重超过当前表总重的一半时在剩余物种上重建表，兼顾精度与 $O(1)$ 均摊复杂度。权重总和在 C++ 中以 `long double` 累加防止溢出；默认模式下若原版 `sample()` 的累计减法舍入误差估计超过 `1e-6`（极端悬殊的 `meta.frequency`），则交回原版执行。
  - 剩余个体多项分布：小个体数采用 Alias 逐个抽取，大个体数采用 `long double` 后缀和条件二项分解（`rbinom_core` 实现 Hormann BTRS 与小均值顺序反演）。
  - 比例数据（Dirichlet）：采用 Ahrens–Dieter (1974) GS 算法生成 $\mathrm{Gamma}(\alpha_j, 1)$，与 R 的 `rgamma()` 同源。

### ADR-04：并行架构、树算法与大规模内存优化

1. **线程无关并行模型**：
   - 随机群落生成按批次并行，距离计算按 bin 与样本块并行，批内按迭代顺序归约至共享累加器，因此结果与 `nworker` 线程数严格无关，无需为每个线程维护独立累加器副本。
   - OpenMP 并行区通过 `Guard` 捕获异常（如 `std::bad_alloc`），退出并行区后再安全抛出至 R，避免跨并行边界未捕获异常导致 R 进程崩溃；循环按固定步长检查 `checkUserInterrupt()` 响应用户中断。
2. **核心算法加速**：
   - **bMNTD**：大物种池且满足代价判据时构建每物种最近邻有序表（`Knn`）配在场位图检索，返回严格相同的最小距离；小 bin 直接向量化扫描。
   - **RC 曼哈顿距离**：在中等及以上规模下改为「按物种逐列累加，一次计算单个样本与其余全部样本的距离」，保持每对样本按物种升序累加（逐位一致），该环节提速约 2.7 倍。
   - **谱系距离（`TipDist`）**：以 DFS 序区间预存叶至各祖先节点的 `long double` 累加长度，按列并行写入 `big.matrix`；当节点表超过 `2.5e8` 单元时自动切换为低内存 LCA 回溯模式。
3. **超大样本内存控制（1,000 样本 × 20,000 物种压测驱动）**：
   - `qp.bin.js` 在标量阈值下按行分块计算；`bin.weight` 逐列生成；`.bins_3col` 将各 bin 矩阵转入结果表后立即释放原矩阵；`RC.bin.bigc` / `RC.bin.cm` 按约 0.8 GB 累加器预算分批处理 bin（依赖计数器式 PRNG 重现相同随机群落）。
   - 针对等高树（ultrametric tree）上并列最大距离对数可达上亿的问题，`taxa.binphy.big`、`taxa.binphy.big.cm` 与 `midpoint.root.big` 内部调用 `maxbigm()` 时仅请求所需位置数（0 个或第 1 个），使 20,000 物种分箱私有内存峰值降至约 0.47 GB；用户直接调用 `maxbigm()` 保持返回全部位置并优化为先计数后一次分配。
   - 超过 65,536 个样本（样本对数超过 32 位整型上限 `2^31 - 1`）直接报错；个体数超整型上限回退原版。

### ADR-05：回退机制、进程池生命周期与安全存盘

1. **入口守门策略（`.gate` + `.std_*`）**：
   - 默认模式（`iCAMP.legacy = TRUE`）下仅放行规整参数与数据进入 C++；若参数求值或规范性检查失败（非内存耗尽/超时类系统错误），直接以原始未改参数交由 `legacy_v191.R` 处理，确保报错文本、警告次序及留存文件与原版完全一致。
   - 唯一默认例外：对包含环路、断链或非 `cladewise` 边序而导致原版陷入无限循环并持续泄漏内存的异常进化树，默认直接报错终止（并在 `legacy_v191.R` 的 4 处 `while` 回溯循环中通过 `tools/make_legacy.R` 注入步数上限兜底）。
2. **回退路径进程池管理**：
   - 未重写函数（`dniche`、`big.mantel.correlog` 及回退调用）共用一个进程池，由本次调用最外层的 iCAMP 函数通过 `on.exit(..., add = TRUE)` 托管，返回、报错或中断时统一关闭，杜绝 `R CMD check` 的 `connections left open` 残留；工作进程强制优先加载当前会话所在库路径的 `iCAMP`；进程池在任务执行期间标记占用，若前次异常中断未正常归还则重建新池。
3. **原子临时存盘与清理**：
   - `icamp.big` / `icamp.cm` / `icamp.cm2` 的 `TSX` 改为限频写盘（间隔 ≥ 10 分钟、阶段结束或异常退出时补存），自第二次起先写 `ts*.part` 临时文件再原子替换目标文件，防止中断损坏上一完整检查点。
   - `pdist.big` 计算完成并刷盘后再将临时 `.part` 描述文件重命名为正式文件名；若中途中断则仅清理本次新建文件，避免半成品被后续运行误用。

### ADR-06：元群落系列函数加速策略

- 覆盖 13 个核心函数：`bNRI.cm`, `bNTI.cm`, `bNRI.big.cm`, `bNTI.big.cm`, `bNRI.bin.cm`, `bNTI.bin.cm`, `NRI.cm`, `NTI.cm`, `NRI.cm.big`, `NTI.cm.big`, `RC.cm`, `RC.bin.cm`, `taxa.binphy.big.cm`（共享调度层位于 `iCAMP/R/cm.R`，C++ 内核为 `pool_draw_cpp`、`pool_null_cpp`、`rc_null_cpp` 与 `merge_bins_cpp`）。
- 原版每次随机化均按元群落执行 `sample()` 并整列搬运构造稠密矩阵；新版仅抽取物种编号并以稀疏结构直接送入距离内核，在保持与原版完全等价的同时实现百倍级提速。`icamp.cm`、`icamp.cm2`、`qpen.cm` 的外层流程编排保留 R 实现，底层耗时环节全部命中 C++。

---

## 第二部分：验证准则与测试方法决策

### 1. 严格逐位比较准则

由 `tests/lib/strict.R` 执行：

- **逐位一致字段**：所有观测值、随机化原始表、RC、Confidence、分箱编号、计数、行列名、对象类型、警告内容与条数/次序、生成文件结构，以及特殊修正赋值（±99、±1.1）均要求逐位一致（`NA`/`NaN`/`±Inf` 位置与符号一致，`+0`/`-0` 视为相同）。
- **SES 末位容差**：仅对流式累加计算的 SES 字段本身（按精确字段路径匹配）允许末位浮点舍入误差 `|a - b| <= 1e-14 * max(1, |a|)`（实测最大相对差约 `3.3e-16` 至 `7.3e-15`）。
- **报错对齐**：默认模式下原版报错的用例，新版必须报相同错误，不设白名单放行（除上述原版陷入无限循环的异常树外）。
- **警告比较例外（明示记录）**：仅两处 R 运行时内部提示不逐条计数——（1）参数求值失败时 R 自带的 `restarting interrupted promise evaluation`；（2）超大 `nworker` 引发的 `NAs introduced by coercion to integer range`（仅比对有无）。`loop` 模式下对 `vegdist` 逐次重复的空样本警告仅比对种类。

### 2. 对照运行与真实数据验收准则

- **同进程对照与真实 PSOCK 核验**：开发机上本机回环监听存在固定 30 秒延迟（安全软件行为），批量模糊测试在对照进程中以同进程替身替换 `parallel::makeCluster/parLapply`（不改动任何 iCAMP、vegan 或 BLAS 代码），并另以 17 项真实 PSOCK 集群用例核对两者输出完全一致；基准测试将集群启动耗时单列。
- **真实数据终验准则**：在 262 个 bin 的公开地下水数据集上，40 个独立种子的生态过程比例蒙特卡洛标准差即达 `0.0021`，单纯比对单一种子与文献汇总比例无法分辨实现差异与抽样波动。因此真实数据等价性采用 `tests/realdata_same_seed.R` 验证：同种子下将 262 个 bin 全部 1,072,890 个 βNRI 值与未修改原版 `v1.9.1` 逐项比对（要求误差 ≤ `1e-14` 且阈值判定 0 差异；实测最大差 `7.3e-15`，同质选择比例同为 `0.10595`）。
- **基准外推测量口径**：中/大档及真实数据原版耗时均在系统空闲状态下采用两点线性外推（随机次数取进程数倍数），避免固定开销与整除取整放大原版耗时，详见 `docs/zh-CN/benchmark.md` 与 `docs/zh-CN/audit_report.md`。
- **内存越界与未定义行为检测**：Windows Rtools GCC 未附带 ASan/UBSan 运行库，采用 `-fsanitize=undefined -fsanitize-trap` + `-D_GLIBCXX_ASSERTIONS` + 自定义堆前后哨兵替代（先通过 4 类人工注入错误验证检出有效性，再运行 5,757 组全量用例零触发；已知局限为无法检出未越过 `std::vector` 边界检查的小幅只读越界与线程数据竞争）。

---

## 第三部分：多轮独立代码审查汇总

项目开发过程中对 C++ 内核、R 分发层、元群落扩展、内存优化及测试脚本累计实施了 17 轮独立只读代码审查，所有有效问题均已闭环修复并补充回归测试（共 84 项常规回归 + 82 项 `.cm` 专项检查）：

| 审查阶段 | 审查范围 | 主要发现与修复要点 |
|---|---|---|
| 第 1–3 轮 | C++ 核心初版与测试套件 | 修复 `bNTI.big` 置换后行和重算顺序影响平局计数、含缺失值 `big.matrix` 检查不全、Youngs–Cramer 流式方差精度与下溢边界回退、跨 bin 特殊修正种子碰撞、`data.frame` 自动行名与回退工作进程库路径加载顺序；收紧 SES 容差至仅匹配 SES 字段本身并取消特殊值 ±99 容差。 |
| 第 4–7 轮 | 默认模式报错/警告严格对齐与参数边界 | 确立 `.gate()` 白名单守门与 `.v191()` 回退架构，解决上万组异常参数组合（10,207 组）的报错优先次序、警告条数与次序、临时文件原子写入与 Windows 259 字符路径边界、大小写不敏感覆盖防护、`options(matprod)` 拦截与 `options(iCAMP.legacy = FALSE)` 回归问题。 |
| 第 8–13 轮 | 元群落 `*.cm` 系列（13 个函数）与抽样器 | 修复单物种好 bin / `unit.sum = 0` 边界报错对齐、`bNTI.big.cm` 默认物种池分组、`bNRI/bNTI.bin.cm` 距离与物种对齐、C++ 权重 `long double` 求和避免极端权重下溢、`sample()` 累计舍入误差阈值估算、存盘失败警告去重；撤销第 11–12 轮尝试的求和次序改动以保持与原版逐位一致。 |
| 第 14–16 轮 | 大样本省内存分块与等高树 `maxbigm` 优化 | 修复 `qp.bin.js` 向量阈值分块循环、多 bin 重复物种回退、`detail.null` 惰性求值与属性次序、`maxbigm` 并发读写文件时的实际行数截断保护；修正测试脚本硬编码库路径导致内存检查遗漏 `big`/`tree` 用例的问题并补跑通过。 |
| 第 17 轮 | 进程池托管、无 FMA pragma 与基准脚本 | 修复 `on.exit(..., add = TRUE)` 防止嵌套调用覆盖进程池清理钩子、完善基准脚本异常判定与原版并行核数说明，并经反汇编验证默认及 `-mfma`/`-march=native` 编译下全部 4 个编译单元均含 0 条融合乘加指令。 |

---

## 第四部分：已知边界与未改动项说明

1. **入口参数提前求值**：`.gate()` 会在函数入口对参数进行检查，可能早于原版触发带副作用或耗尽内存的延迟求值参数表达式（已写入 `NEWS.md`）。
2. **断点续算随机流**：从 `temp.saved.file` 续算时，若涉及主 R 随机流（如 `bMPD` 或 `correct.special = TRUE`），因检查点文件不保存 `.Random.seed`（原版亦然），续算结果统计有效但不与未中断运行逐位相同。
3. **跨平台编译**：目前在 Windows (x64) 下的 R 4.3.3 UCRT (GCC 12.3.0) 与 R 4.6.2 (GCC 14.3.0) 环境完成编译和验证；Linux 与 macOS（含 Clang `#pragma STDC FP_CONTRACT OFF` 分支）尚未实机验证。
4. **未实测极限场景**：真实物理内存耗尽（仅在并行区以 `std::bad_alloc` 模拟测试）及 C++ 计算中途人工键盘中断尚未进行端到端实机压测。
