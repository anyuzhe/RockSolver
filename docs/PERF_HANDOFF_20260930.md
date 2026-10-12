# RockSolver 性能优化交接说明(2026-09-30)

面向在本机(Mac)直接开的 Claude Code 会话。请先读完本文再动手。回答请用中文。

## 1. 任务与规则
- 用户 2026-09-30 15:24 明确要求:**双向水—力耦合必须优化速度**(优先于原交接文档"Stage 5 门槛后再做性能重构")。
- 规则不变:**不改物理参数、不加经验系数、不放松质量/力比门槛**;优化必须保结果——常数级优化要求输出**逐字节一致**,改变运算顺序或算法的优化要与基线在容差内一致,并逐项在带节理的 SMRM 用例上核对(SMRM 状态路径相关)。
- Stage 5 仍未完成:原五项验收(复杂网格接受态+FLAC 配对、20 m Terzaghi 时空共同极限、Mandel 曲线/全场、跨程序质量/能量账、混合网格与工程规模)都没闭合。本次性能工作不代表 Stage 5 通过。
- 这个仓库此前没有 git;`main` 是 2026-09-30 优化前的基线快照(不含 build/)。

## 2. 位置
- 仓库:`/Users/anyuzhe/PycharmProjects/GeoSlopeTunnelStudio/rocksolver`,远端 `git@github.com:anyuzhe/RockSolver.git`。分支:`main`=基线;`perf/mechanical-loop-20260930`=本次优化(见 §5)。
- 构建目录(不入库):`build/native-release`,`cmake --build . -j6` 生成 `librocksolver_core.a`、`rocksolver_tests`、`rocksolver_stage5_smrm_biot_tests` 等。
- 验证资料/报告(不入库):`/Users/anyuzhe/Downloads/RockSolver_SMRM_FLAC3D_Validation/`。重点:`STAGE5_HANDOFF_20260929.md`、`STAGE5_TERZAGHI_BOUNDARY_LAYER_20260929.md`(§6–§9 是今天的工作)、`STAGE5_BIOT_COUPLING_PROGRESS.md`、`SMRM_WATER_CANONICAL_STAGE_ROUTE.md`。优化前源码备份:`rocksolver_src_backup_pre_perf_20260930.tgz`。
- 601(DESKTOP-0LGKVC5)上有真实 FLAC3D 7.00 R126;本会话只用到 Mac。

## 3. 实测事实(1 m 柱,C3D8,dt=0.0125,20 步;计时副本 `tools/perf`)
- 每步耗时 = 耦合迭代数 × 一次力学平衡求解;**力学重解占 99.9%**,渗流合计约 1 ms/步。
- 一次力学求解(显式松弛到力比 1e-12):10/20/40/80 层 = 0.145/0.85/5.4/29.9 s;循环数 2627/7463/21732/62458(≈N^1.5),每循环耗时 ∝ 单元数。
- 现行耦合公式每步 2 次耦合迭代;去偏置变体(环境变量 `ROCK_EXPERIMENT_NO_BIOT_OFFSET=1`)每步 40–92 次,慢 15–40 倍,推断原因是固定松弛因子 `1/(1+α²M/Mc)≈0.16` 是按带偏置公式定的(仅推断,未逐次迭代验证)。
- SMRM(无节理)每循环约为弹性的 1.7 倍;混合离散(NMD)约多 30% 每循环;截面宽度、dt 对每步耗时无影响;力比 1e-8 会在第 1 步被拒(不是更慢),1e-10 仅快约 17%(只作耗时对照,禁止拿来放宽门槛)。
- 双向耦合当前只支持弹性/SMRM;Mohr-Coulomb 直接抛错。
- 分级 46 层柱(20 m)现行公式 dt=0.0025 约 70 s/步,800 步十几小时。

## 4. 剖析(macOS `sample`,`tools/perf/prof.sh`)
优化前:每循环重复求逆 6×6 刚度矩阵占约 28%;malloc/free 约 14%;几何重算(3×3 求逆、`total_zone_strain`)约 7%;远场力每循环重建 map 并排序约 3–4%。
第一批优化后:`equilibrate` 自身 42%,malloc/free 仍约 20–27%,`update_elastic_increment` 8%,几何约 9%,`std::map`(远场)约 3%,`thread_local` 访问(`_tlv_get_addr`)约 5%。

## 5. 已做的优化(分支 `perf/mechanical-loop-20260930`,未验证完整回归,提交信息标了 WIP)
1. `src/smrm_material.cpp`:`update_elastic_increment`/`update_smrm_increment` 的 `compliance_matrix→invert6→to_rocksolver_order` 加 8 项 `thread_local` 记忆表,键为 E、ν 和有效节理的 (density, average_radius, h, k, nx, ny, nz);键完全相同才复用,结果与重算逐位相同。
2. `src/rocksolver.cpp`:`tetra_geometry` 在一次 `equilibrate()` 内惰性缓存(节点位置和连通性在一次调用内不变;只用 `position`,不用位移);`nodal_mixed_strains` 改为 `nodal_mixed_strains_into` 复用缓冲;`add_far_field_forces` 拆成 `far_field_entries`(调用前算一次,顺序不变)+ `add_far_field_entries`(每循环重放,累加顺序不变)。
- 结果:1 m/20 层、dt=0.0125 的输出 CSV 与优化前**逐字节一致**(SHA-256 前缀 `580440003fabd06a`,同一文件也是 SMRM 无节理的基线);每步 1.69→0.40 s(约 4.2 倍)。`rocksolver_stage5_smrm_biot_tests` 通过(约 1 s)。
- **`rocksolver_tests` 的基线时间没有弄清:** 我曾误以为优化前只要 3.5 s;后来发现那是旧预编译二进制,**用当前 `main` 重新编出的 `rocksolver_tests` 同样超过 120 s**,所以 120 s 超时不是优化引起的。真实耗时和 pass/fail 需等两个完整运行结束:
  - 基线:`build/native-release/perf_20260930/base_full.summary` / `base_full.log`
  - 优化版:`perf2_full.summary` / `perf2_full.log`
  两个都跑完后,比较退出码、输出和耗时;不一致就二分定位(§6 第 1 项)。

## 6. 下一步(按优先级)
1. 等/看两个完整测试结果;优化版必须与基线同 pass、输出一致。对不上就二分(先只留 smrm 记忆表,再加几何缓存、远场、缓冲复用)。
2. 通过后提交并合并;再增加针对**带节理 SMRM**、多材料区(多组 E,ν)、`large_strain`、锚索/界面的对拍用例(逐位或容差)。
3. 再剖析(`tools/perf/prof.sh`),继续常数级:`equilibrate` 里逐循环的分配(用调用图找 malloc 来源)、`zone.tangent_pa` 拷贝、`thread_local` 访问改为传参、`std::function` 进度回调频率等。
4. 多线程(Mac 8 核):力/应力更新按单元并行,节点力累加要保证确定性(着色或分块规约),否则浮点顺序变化;先做能保持逐位一致的部分。
5. 算法层(需容差与路径相关性核对):耦合迭代内力学求解热启动(每次迭代现在都从 `step_start` 重解)、Aitken/按单元松弛、隐式(CG/直接法)预测初值后再显式收敛到同一力比。
6. 规模阶梯:3D 多单元截面、混合网格,测耗时和内存;之后才能回答上万单元是否可行。

## 7. 坑与约定
- 交接原文件要求:每次实质结果写进主进度和对应专题报告顶部,记录输入/版本哈希、质量/力比、限制;不得把被拒/放宽的试探态说成通过。
- 现行公式 dt=0.0015625 在 t=1.4390625 s 被拒(相对质量误差在应变增量约 1e-14 时不可达),已记录,不要放松门槛去"修"。
- macOS 没有 `timeout`;zsh 不对未加引号变量分词(脚本用 bash);`tools/perf/build_probe.sh` 需要 `build/native-release/seepage_timing_20260930.o`,由 `tools/perf/seepage_timing_and_nooffset.patch` 应用到 `src/seepage.cpp` 副本后编译得到。
- 探针参数:`./probe dt duration layers maxCycles convTol couplingTol seepageTol biot out.csv initialStress initialHead undrainedPreload progress.log [height]`,环境变量 `TERZ_Z/TERZ_NMD/TERZ_W/TERZ_MAT/ROCK_TIMING_LOG/ROCK_EXPERIMENT_NO_BIOT_OFFSET`。1 m 柱回归:`./probe 0.0125 0.25 20 120000 1e-12 1e-7 1e-14 1 out.csv -100000 83916 1 progress 1.0`,基线 CSV 哈希前缀:20 层 `580440003fabd06a`、10 层 `67c8dc751e93220b`、dt=0.05 `551d3337869c7d18`。

## 8. 仍在后台运行的长算例(Mac 上,PID 可能已变)
- 1 m 柱去偏置 dt=0.0015625:`build/native-release/stage5_terzaghi_H1_var_nooff_mesh20_dt00015625_20260930.progress`(共 1280 步)。
- 分级 46 层柱现行公式 dt=0.0025:`stage5_terzaghi_ctl_graded46_w1_dt00025_20260930.progress`(共 800 步)。跑完后用 `stage5_terzaghi_graded_compare_20260929.py`(参数见脚本头)与 FLAC `stage5_flac_TG46_dt0025_t{0,2}_nodes.csv` 配对,写入报告 §8/§6,算 SHA-256。
- 已终止:分级柱去偏置 dt=0.0125(10/160 步,无结果,不用于结论)。

## 9. 隐式预测器(2026-09-30 晚,未提交,默认关闭)
- 代码:`src/rocksolver.cpp` 的 `equilibrate` 把算节点力部分原样抽成 `eval_forces` lambda(默认路径逐字节一致,1 m/20 层输出哈希仍为 `580440003fabd06a`);新增 `SolverSettings::implicit_predictor`(`include/rocksolver/rocksolver.hpp`)。开启后,对线弹性模型(弹性,或无节理 SMRM;无界面/锚索/刚性顶板/大应变)用有限差分求雅可比 + 稠密 LU(≤1500 自由度,按几何/约束/切线刚度的 64 位签名缓存分解),做至多 4 步牛顿,再从该状态起显式循环。收敛仍由显式循环判定;残差不降就整体回滚。
- 启用位置:`src/seepage.cpp` 的 `mechanical_solver_settings()`,目前由环境变量 `ROCK_IMPLICIT_PREDICTOR=1` 打开,用于耦合/单向瞬态的初始平衡和每个力学步。`ROCK_IMPLICIT_PREDICTOR_LOG=1` 打印每次预测的 r0/r1/缓存命中/耗时。
- 实测(同机,开/关):1 m/20 层 20 步 7.4 s→0.07 s;40 层 4 步 8.7 s→0.03 s;80 层 4 步(估约 240 s)→0.09 s;分级 46 层柱 dt=0.0025 共 800 步 6.5 s(旧长算例 11 h 才到 495 步,逐步对拍近顶孔压最大相对差 2.4e-9);`rocksolver_tests` 的 Terzaghi 用例 35 min 以上→几秒。
- 精度:1 m 柱 p/σ 相对差 ≤4e-11,位移 ≤3e-10;40 层 p 2.7e-12、位移 4.7e-10(与基线 CSV 对拍)。stage5 测试开/关都通过。
- 结论修正:**基线和 WIP 优化版在 `rocksolver_tests` 的 Terzaghi 用例(t=169 s)都失败**,失败信息逐位相同(`strain difference=1.0817032582e-13`,`cycles=19368`);预测器版通过全部断言。`rocksolver_tests` 在 Release 下带 `-DNDEBUG`,断言全是空的;`assert` 改成只记录后 A/B(Terzaghi 缩到 5 s),基线与新库失败清单相同:仅 Terzaghi 精度(因缩短时长)与降雨不饱和渗流 `rainfall` 饱和度断言(基线原本就失败,与本改动无关)。
- 未做/未验证:带节理 SMRM、界面、锚索、Mohr-Coulomb 不走预测器(资格检查会跳过),未做对拍;更大模型需要稀疏求解器;是否默认开启、`cycle>25` 的最少循环规则未改;耗时对比里“关”的 80 层是按交接文档 29.9 s/次推算,不是实测。

## 10. 2026-09-30 夜 – 10-01:稀疏预测器、豁免规则、去偏置选项、601 使用(全部未提交)
- **稀疏路径**(`src/rocksolver.cpp`,同一预测器块内):自由度 >800 或设 `ROCK_IMPLICIT_SPARSE=1` 时,用节点邻接(区带/物理单元共享 + NMD 再扩一环)做**图着色的有限差分**装配稀疏雅可比,并做一次随机方向自检(`pattern_error`/`raw_error`,>1e-5 则不启用)。对称时用对称化后的 IC(0)+PCG;**混合单元(C3D8+C3D6+C3D4)的 NMD 切线不对称**(自检显示对称化误差 2e-2、原始矩阵 2e-15),此时改用原矩阵 + ILU(0)+BiCGStab。PCG 容差第 1 个牛顿步 1e-9,之后 1e-5;每次牛顿后按平衡循环同一口径算力比,≤0.01×convergenceTolerance 即停。稠密路径(≤800 自由度)保留原样。含刚性顶板时用一个集合自由度(顶板节点共用竖向位移,残差取顶板总力)—稀疏路径暂不支持顶板。
- **豁免规则**:预测器产生并核验过残差的状态,平衡循环不再要求 `cycle > 25`(力比判据不变),每次平衡通常 0 个循环、力比 1e-15–1e-17;环境变量 `ROCK_PREDICTOR_KEEP_MIN_CYCLES=1` 可恢复。对拍:豁免与不豁免相对差 1.8e-13。
- **去偏置生产选项**:`SteadySeepageConfig::biot_offset_free`(默认 false;WASM 键 `seepageBiotOffsetFree`;前端 JS/界面未接)。见 `STAGE5_TERZAGHI_TIME_SPACE_LIMIT_20260930.md` §7 与 `STAGE5_MANDEL_TIME_SPACE_20260930.md`。
- **日志开关** `ROCK_IMPLICIT_PREDICTOR_LOG=1`:每次预测打印 n、r0、r1、缓存命中、solve_ms、PCG 迭代、模式误差;每次平衡结束打印循环数与力比。调试用环境变量 `ROCK_SPARSE_EXTRA_RINGS`(加宽邻接环)仍在源码里,可删。
- **规模与混合网格**:见 `STAGE5_SCALE_LADDER_20260930.md`。混合网格的耦合固定点每步需约 50 次迭代(纯六面体 2 次),是耦合算法收敛速度问题,不是求解器慢。
- **601 使用(用户 2026-10-01 授权)**:用 Desktop Commander(`list_devices` 里 `DESKTOP-0LGKVC5`,ID `ef496a2d-543e-4ec3-9e3e-b5fcead4e56f`);其它两台(`DESKTOP-CD0F596`、MacBook)离线,未触碰。远程调用每次最多等 3 秒,长任务用后台进程+日志/标志文件。控制台是 PowerShell 且输出为 GBK:**命令里不要写 `$_`(会被吃掉)**,用 `python -c`/脚本。启动 FLAC 的可用方式:`flac3d700_console.exe 包装文件.dat`,包装文件 4 行(`model deterministic on`/`model precision 6`/`model random 10000`/`program call '真实.dat'`);用 stdin 重定向 `<` 会在读入前 3 行后空转。16 核,`program threads 1` 的作业可并行。大表不要手抄:601 侧算逐块 SHA 校验。
- 本会话 601 新增文件全部是新文件名(`TG92_*`、`TG184_*`、`stage5_mandel_rigid_*_20260930*`、若干 `.py`/`.cmd` 辅助脚本),未改任何已有文件;哈希见 `FLAC_NEW_FILES_SHA256_20260930.txt`。
- FLAC 已知限制:Mandel 40×2 用 dt=0.00625 数值发散(孔压 1e20+ Pa),已排除。

## 11. 2026-10-01 凌晨:64 单元首步被接受(松弛重试)与本轮结论
- **新增默认关闭的配置项** `SteadySeepageConfig::coupling_relaxation_retries`(键 `seepageCouplingRelaxationRetries`,WASM 已解析,前端未接):一步固定点失败时,从同一步起点用松弛因子 ×0.1^attempt 重试。**默认 0 = 逐字节不变**。原 64 单元带节理 SMRM(动态 K/n/M、力比 1e-12)首步在 `retries=2`、`couplingMaxIterations=200` 下 89 s 被接受,并与真实 FLAC 64 单元 t1 全场吻合:p 68.7 Pa(0.55%)、uz 0.11 μm(0.011%)、σ 1.7–2.9 Pa。详见 `STAGE5_SMRM64_ACCEPTED_STEP_20260930.md`。
- **`biot_offset_free`(去偏置)的两面性**:时间历程(Terzaghi/Mandel)上去偏置与 dt 无关、向解析解收敛、优于 FLAC;但在 32/64 单元**首步**上现行(FLAC 式)公式与 FLAC 吻合到 1e-3,去偏置反而偏离 5–10%。所以两个开关回答不同的问题,默认值由用户定。
- 预测器规模/混合网格见 `STAGE5_SCALE_LADDER_20260930.md`;Terzaghi 三档与 Mandel 见各自报告。
- **未提交**:本会话所有 RockSolver 改动(`src/rocksolver.cpp`、`src/seepage.cpp`、`include/rocksolver/rocksolver.hpp`、`wasm/rocksolver_wasm.cpp`、`docs/`)都在工作区,分支 `perf/mechanical-loop-20260930`。WASM 没有重编。

## 12. 2026-10-01:默认值与发布状态(提交 15246f0 起)
- 用户确认按建议推进后:`coupling_relaxation_retries` 默认 **2**;隐式预测器改为配置项 `SteadySeepageConfig::implicit_predictor`,默认 **true**(WASM 键 `seepageImplicitPredictor`,环境变量 `ROCK_DISABLE_IMPLICIT_PREDICTOR` 可强制关,`ROCK_IMPLICIT_PREDICTOR` 可强制开);`biot_offset_free` 仍默认 false(现行 FLAC 式公式对 32/64 单元首步与 FLAC 吻合,去偏置对时间历程更准,二者各有用途)。
- 回归:`rocksolver_stage5_smrm_biot_tests`(断言有效)通过;全库断言记录版失败清单与基线相同(Terzaghi 缩短时长精度断言、降雨饱和度断言);不设环境变量时 64 单元首步约 93 s 被接受。
- 前端(smrm-vue,**未提交**):`src/utils/rocksolver/seepageConfig.js` 增加 `couplingRelaxationRetries`/`biotOffsetFree`/`implicitPredictor`(默认、校验、配置行),`waterActionLevel.js` 切级别时重置去偏置,数值计算页高级耦合区加 3 个控件,`test/seepageConfig.test.mjs` 增加用例(8/8 通过)。
- **WASM 已重编**(`build/wasm-release/`,emsdk 在 `~/tools/emsdk`:`source ~/tools/emsdk/emsdk_env.sh && cmake --build build/wasm-release --target rocksolver_wasm`),对该构建跑了既有 30 个 WASM 测试和 Stage 5 快速验收,全部通过。**但没有安装到 `smrm-vue/public/rocksolver/`:安装被权限检查拦截(发布资源),需要用户自己授权或手动拷贝 `rocksolver_wasm.js/.wasm`,并更新 `BUILD_INFO.json` 的 sha256/features/status 与 `src/workers/rocksolver.worker.js` 里 WASM 链接的 `?v=` 缓存标记;`kVersion` 故意不改(检查点头部含版本号,改了会让旧水位阶段记录无法恢复)。**
- WASM 内存上限在 CMake 里是 2 GB;10 240 单元耦合算例原生峰值 1.25 GB,浏览器内是否放得下未测。


## 13. 已发布 WASM 安装与规模实测(2026-10-01)
- 用户授权后,新 WASM(sha 前缀 69e7ad9b86b05012)已装入 `smrm-vue/public/rocksolver/`,`BUILD_INFO.json` 与 worker 的 `?v=…-pred1` 已更新(smrm-vue 改动仍未提交)。上文"未安装"的描述已过时。
- 已发布 WASM 实测默认预测器:432–16000 个 C3D8 全部收敛(mass ≤1e-12),16000 单元 Node 约 125 s、**峰值内存 1.54 GB**;**27648 单元撞 2 GB 上限,`std::bad_alloc`(Node 与浏览器 Web Worker 一致)**,上限约 1.7–2 万单元(~100 KB/单元,发生在首次预测的稀疏装配)。浏览器 Worker 16000 单元 142 s、结果与 Node 逐位一致。明细见 `STAGE5_SCALE_LADDER_20260930.md` §6。带节理 SMRM/MC/界面/锚索不走预测器;降低预测器装配内存没有做。

## 14. 64 单元第二步与 FLAC 两步配对(2026-10-01)
- Rock 默认设置下 64 单元 SMRM 双向耦合 0.5 s(两步 0.25 s)被接受,146 s,第二步质量误差 8.97e-7(门槛 1e-6,余量小)。FLAC 在 601 上追加第二个流体步(输入 `stage5_smrm64_biot_joint_twostep_20261001.dat`,t1 与旧单步逐字节相同)。t2 逐场最大差:p 65.0 Pa(0.52%)、ux/uz 0.50/0.20 μm、σ 1.6–3.2 Pa、孔隙率 2.4e-7,与 t1 同量级、不随时间累积。详见 `STAGE5_SMRM64_TWOSTEP_20261001.md`。
- 仍未做:第三步及以后、逐子步质量/能量账、joint1 子区带逐一配对、复杂/混合网格与 FLAC 同网格配对。探针 `build/native-release/perf_20260930/s64_probe_2step.cpp`(环境变量 `ROCK_DT`;其退出码 2 只因硬编码历史态数为 2)。

## 15. Mandel 区带应力/流速对照(2026-10-01)
- `STAGE5_MANDEL_ZONE_FIELDS_20261001.md`:t=10 s,FLAC 与 Rock(现行/去偏置)的区带 σyy/σzz/qx 逐 dt、逐网格对照,并对自推导的解析区带应力(σxx=0、εzz 均匀、εyy=0,自检通过压板力平衡)。结论:去偏置 Rock 对解析 0.1–0.4 kPa 且随网格收敛;FLAC 与现行 Rock 为 1e5 Pa 量级、不收敛。Rock−FLAC 区带应力差 2–11%(首步配对 1e-4 的口径不同)。**默认公式取舍(FLAC 单步一致 vs 解析时间历程正确)仍是产品决定。**

## 16. 64 单元四步、FLAC 逐趟账(2026-10-01)
- 四步(t=1.0 s)Rock 被接受(261 s,质量误差 8.97e-7 稳定、未越 1e-6),与 FLAC t=1.0 全场差:p 58.6 Pa、uz 0.42 μm、σ ≤4.3 Pa;**差随时间缓慢线性累积**(uz 0.11→0.20→0.42 μm),不是“不累积”。详见 `STAGE5_SMRM64_TWOSTEP_20261001.md` §6。
- FLAC 首步逐趟账(`STAGE5_GLOBAL_LEDGER_20260930.md` §6):平衡趟不改变 ΔS+ΔM,唯一变化是 c1 系数更新 +6.8e-8 m³(固定孔压节点的 M 更新),2 趟收敛;Rock 侧没有逐迭代账、FLAC 边界进水量仍是反推。

## 17. 降低耦合步峰值内存(提交 120c8f1,2026-10-01)
- 根因是每步同时存活 5 份完整 `RockModel` 拷贝(每个 C3D8 约 10 个 Zone ×1.1 KB),不是稀疏预测器。改:`step_start` 用引用、流动模型拷贝限定在流体求解内、预测器列索引 32 位并释放临时。数值不变(64 单元两步 JSON 逐字节相同、scale 探针 CSV 逐字节相同、Stage 5 断言测试通过)。
- 新 WASM 构建(仅 `build/wasm-release/`,**未安装到 smrm-vue/public/rocksolver**):16000 单元峰值 1.11 GB(原 1.54),27648 单元 Node/浏览器均通过(258/252 s),35152 单元 `bad_alloc`。上限约 3 万 C3D8。明细 `STAGE5_SCALE_LADDER_20260930.md` §7。
- 仍可再降:预测器 `zones0` 全拷贝、`SMRMDiagnostics`(496 B/zone)。

## 18. 混合网格复验(2026-10-01)
- `STAGE5_MIXED_REVERIFY_20261001.md`:MIX9T(16 节点 C3D8+C3D6+C3D4,弹性固定储水)当前构建与 FLAC 前两步:孔压差 0.20%、位移差 0.08 μm,与此前报告一致;强制稀疏 ILU+BiCGStab 路径结果逐位相同;去偏置偏离 FLAC 5%。仍只有 16 节点,SMRM/动态/大混合网格开放项不变。

## 19. Mandel 区带场 t=2 / 6.478 s(2026-10-02)
- `STAGE5_MANDEL_ZONE_FIELDS_20261001.md` §7:20×2、dt=0.003125,去偏置对解析区带应力误差 0.5–2 kPa,FLAC 与现行 Rock 约 1e5 Pa,与 t=10 s 同向。smrm-vue 前端已拆分提交(7ebddab 前端功能、4f7b8cd 发布 WASM、c71f3e1 架构文档),新 WASM 已安装(cache 标记 pred2),前端 143 个测试全通过;用户自己的 WIP(.gitignore、RockResultViewer.vue、flac3dPackageImporter 相关)未动。

## 20. 默认耦合公式决策材料(2026-10-02)
- `STAGE5_BIOT_FORMULA_DECISION_20261002.md`:整合 FLAC 单步一致(32/64 单元、混合网格)、Terzaghi/Mandel 对解析(孔压、位移、区带应力)、迭代代价、dt/网格限制。建议(已采纳,未改代码):默认保持现行 FLAC 式;去偏置作为带适用条件的“高精度/解析一致”选项(前端提示文字已更新,smrm-vue 提交已含);现行公式必须做 dt 减半检查。重新评估条件见该文 §4。

## 21. 带节理 SMRM 隐式预测器(2026-10-02)
- 放开门控并修复稀疏着色有限差分未恢复本构历史的 bug;带节理 64 单元两步 146 s→1.5 s、四步 261 s→2.8 s,字段与显式一致 ~1e-6,与 FLAC 配对不变;8192 单元带节理一步 84 s/674 MB。详见 `STAGE5_JOINTED_PREDICTOR_20261002.md`。节理 h 历史与显式不同(宏观场一致),强滑移工况和 MC/界面/锚索未覆盖。`ROCK_DISABLE_IMPLICIT_JOINTED` 可退回显式。

## 22. 带节理预测器的路径依赖保护(2026-10-06)
- 强滑移(倾角 45°、φ=10°)下无保护预测器位移 2.05 mm vs 显式 4.13 mm(都满足力比)。加保护:预测后若任一子区带节理 h 增长或屈服状态改变则回滚到显式;强滑移现与显式逐位相同(120 s),非滑移 64 单元四步仍 2.8 s、结果不变。发布 WASM 带节理 16000 单元一步 227 s/1.32 GB。详见 `STAGE5_JOINTED_PREDICTOR_20261002.md` §5。保护是全有或全无,部分滑移得不到加速。

## 23. 64 单元带节理 20 步(t=5 s)与 FLAC(2026-10-06)
- Rock(节理预测器+保护)20 步 338 s,与 FLAC t=5 s 全场差:p 26.8 Pa(0.25%)、ux/uz 1.20/1.59 μm、σ ≤18 Pa;孔压差下降、位移/应力差缓慢线性增长。约 1/4 力学平衡在屈服状态翻转的步里被保护回滚到显式。FLAC 20 步仅约 10 s。详见 `STAGE5_SMRM64_TWOSTEP_20261001.md` §7。

## 24. 混合网格 Terzaghi 柱 FLAC 同网格配对(2026-10-06)
- `STAGE5_MIXED_TERZAGHI_20261006.md`:3×3×40(120 C3D8+240 C3D6+720 C3D4)与 FLAC:体域位移 0.1–0.2%,但 FLAC 底层不排水孔压随单元类型 ±1.6% 变化(Rock 解析不排水初态均匀),近排水面孔压差大(未分辨边界层)。**没有证明混合网格一致**;需要同初态+分辨边界层的网格才能判断。逐节点数含转写不确定性,已标注。

## 25. 混合网格压力脉冲同初态对照(2026-10-06)
- `STAGE5_MIXED_PULSE_20261006.md`:零状态起算、顶面突加 +100 kPa、分辨边界层(dz=0.25)。纯六面体 Rock 与 FLAC 同 dt:孔压差 2–12%、顶面位移差 ~4%、形态一致。混合网格 FLAC 给出 −0.8 MPa 孔压与 5 倍位移(对 dt 已收敛;纯四面体发散),Rock 混合解与其六面体解同类。结论:混合网格不能用 FLAC 同网格对照关闭第 5 项,需改用对解析/六面体加密解的收敛或由用户决定验收口径。

## 26. 混合网格对六面体加密解的收敛(2026-10-06)
- `STAGE5_MIXED_CONVERGENCE_20261006.md`:同 pulse 问题、同 dt=0.005、t=1 s;混合(C3D8/C3D6/C3D4)L=40/80/160 对纯六面体 L=320 参照:孔压最大误差 14.3k→6.4k→1.6k Pa(六面体 14.4k→6.7k→1.7k),列间散布 7.4k→2.0k→0.19 kPa,顶面位移误差 22%→6.9%→0.97%。混合网格与六面体收敛到同一解、速率相同。仅 Rock 自洽性,不含 FLAC/解析。

## 27. 混合网格区带应力收敛(2026-10-07)
- `STAGE5_MIXED_CONVERGENCE_20261006.md` §6:同层不同单元类型的应力差,排除排水面 1 m 后 8.4k→1.8k→0.4 kPa(二阶量级),排除 2 m 后 400→99→3 Pa;但紧邻定压面的 1–2 层单元应力随单元类型差 ±10–20 kPa(10–20% 脉冲)不随加密下降 → 该处不要逐单元使用应力。σzz 层平均恒为 0(力平衡),非收敛证据。

## 28. 定压面单元应力伪影诊断(2026-10-07)
- `STAGE5_MIXED_CONVERGENCE_20261006.md` §7:扣除采样高度后,混合网格最顶 2 层楔/四面体单元应力仍有 7–48 kPa 误差(四面体 σxx 24.9k→43.2k→47.7k Pa,不收敛),内部单调收敛;关闭节点混合离散可明显降低顶层误差但内部四面体体积锁定(10–13 kPa 不收敛),是取舍。建议:含楔/四面体网格不要逐单元读定压面最顶 1–2 层应力。未改代码;可能的局部降权/有界应力恢复需另行设计验证。

## 29. 弹性能量账原型与验收状态汇总(2026-10-08)
- 用户确认口径:混合网格以自洽收敛为准;第 4 项降级为水量账+机械功账;MC/界面/锚索划出 Stage 5;默认公式维持 FLAC 式。
- `STAGE5_ENERGY_LEDGER_ELASTIC_20261008.md`:弹性柱离散能量账原型,Φ 占通量 −5%～+4%、符号不稳,不作判据。
- `STAGE5_ACCEPTANCE_STATUS_20261008.md`:五项状态表(1/2/3/5 基本达成带缺口,4 仅水量账);是否宣布 Stage 5 通过由用户决定。

## 30. Stage 5 通过(按用户确认口径)(2026-10-08)
- 用户确认:接受第 4 项降级(水量账达成、机械功账仅原型)、第 2/3 项按 FLAC 式默认+dt 减半检查+去偏置选项口径、开着项作为已知限制。Stage 5 按该口径通过。发布说明 `STAGE5_RELEASE_NOTES_20261008.md`;状态表 `STAGE5_ACCEPTANCE_STATUS_20261008.md`。缺口仍在(能量账、带节理大网格对显式、定压面单元应力伪影、带节理浏览器实测),不因通过声明消失。

## 31. M0 收尾与 M1(Mohr-Coulomb 双向 Biot)(2026-10-11)
- 详见 `STAGE_M0_M1_STATUS_20261011.md`。书式连通率自动计算已发布;0.1 一致性:≤128 单元与显式一致(滑移工况逐位相同),≥192 单元显式耦合不收敛故无参照;0.2/0.5/0.6 未做。
- MC 双向 Biot 已放开(RockSolver 8b7d6da、89422f6,前端 b8efc17、b3bea2f)。**噪声底根因**:(1)轴对称(σx=σy)应力在屈服面棱上,单面回映只修一个且随舍入翻转 → 改 Koiter 棱回映;(2)逐循环增量塑性更新使显式平衡路径相关 → 双向 Biot 中 MC 每次力评估从步初做整步回映(`mc_step_from_start`),可用隐式预测器(弹性弦线法+回溯阻尼)与 Aitken 松弛。接受准则恢复名义容差。一维柱 458 s→0.9 s;与 FLAC 塑性增量 dt→0 一致 ~1%。限制:强屈服大三维仍慢;稀疏路径仅冒烟;只有一维柱对 FLAC。
- M2 定义建议:`M2_WETTING_SOFTENING_DEFINITIONS_20261011.md`。

## 32. M2 湿润/饱和软化(2026-10-11)
- 用户同意 M2 四个默认定义(`M2_WETTING_SOFTENING_DEFINITIONS_20261011.md`)。已实现(RockSolver 82c5acf、2ed01af;前端 acf3d7e):`WettingSoftening` 配置(线性/指数 f(S),默认不可逆=历史最大 S,可选可逆;E/c/φ/σt/UCS 干→湿,泊松比与结构面不变);每个单元持有软化后材料的 `material_override`(共享指针);单向逐步力学、仅终时力学、稳态渗流三条路径在平衡前更新;双向 Biot 与分区材料暂拒绝。保持应力、重新平衡。
- 验证:原生断言(f(S) 公式、峰值不可逆/可逆、饱和时等于湿态模量的纯弹性算例逐位一致、材料覆盖生效);WASM:S=1 时与湿态模量普通算例位移相等(1e-8)、非饱和降雨湿润前缘沿程软化后沉降 >1.2× 干态。**没有对 FLAC 的对照**(路线图已说明:FLAC 无内置功能,只能 FISH 复刻规则证明实现一致;未做)。
- 未做:区域材料的软化、与双向 Biot 联合、结构面参数软化、对降雨边坡稳定性(强度折减)的联合算例。

## 33. M3 锚索与 Interface 参与水耦合(2026-10-11)
- 用户授权"按建议来"。采用的水力规则:Interface 水力透明(与 FLAC 默认一致):主/从节点罚函数绑定同一水头,位于分割面上的面不计外边界;孔压在两侧连续,有效法向应力用主面孔压(既有)。锚索注浆体有效围压用宿主孔压(既有)。稳态、单向瞬态、双向 Biot 均放行(RockSolver a25cf1e,前端见 smrm-vue 提交)。
- 验证:断言测试——稳态水头场与无 Interface 模型一致(<1e-5)、主从水头相等、质量平衡 <1e-6;去掉绑定则测试失败;单向/双向瞬态收敛;带锚索的单向瞬态注浆体围压随孔压变化(>1 kPa)、双向收敛且质量误差 <1e-6。**没有 FLAC 同网格对照,不含 Interface 导水/隔水或开度相关水力**(需要你给水力需求才能做)。

## 34. M1.3 二维 MC 双向对 FLAC、手册合并、内存优化(2026-10-11)
- 二维固结(顶面+侧面排水,MC)对 FLAC:弹性范围与小塑性(2%)Rock−FLAC 差随 dt 减半约减半;塑性增量约为 FLAC 的 75–80%(弱检验)。**塑性区 ≳3% 时耦合固定点停滞**(c=7 kPa 第 18 步、c=6 kPa 第 17 步失败),未解决;MC 初始重力平衡仍走显式路径,强屈服土体极慢。详见 `STAGE_M0_M1_STATUS_20261011.md` 2.4b。
- 新增:MC 预测器 Anderson 加速 + 弹性弦线算子复用(d450862)。
- 内存优化(57e78d2):SMRM 诊断量惰性分配,Zone 1080→592 字节,弹性双向 Biot 在 Node WASM 实测 4 万单元收敛(rss 1.77 GB)、5 万 bad_alloc。
- 用户手册并入第十一章(用户手册文件仍为未跟踪文件,v2.2)。
- 环境提示:macOS 更新后 CMake 缓存里的 SDK 路径(MacOSX15.5.sdk)失效,已用 -DCMAKE_OSX_SYSROOT 重配置 build 与 build/native-release;手工 c++ 编译探针需加 -isysroot。

## 35. M2/M3 对 FLAC 同网格对照与 Interface 导水模式(2026-10-12)
- 用户说“都做吧”。(1) M2:FISH 复刻同一软化规则,一维重力柱 MC,位移相差 0.21%(线性)/0.03%(指数),参数 4e-8——证明实现一致,不证明物理。(2) M3 锚索:一维 Terzaghi,注浆体围压与 FLAC 一致 0.2%,轴力绝对差约 1 N;限制:带锚索走慢速显式路径。(2026-10-12 更正:探针里“锚索节点 ≥10 初始平衡失败”是收敛力比设成 1e-12 低于浮点噪声底所致,≥1e-11 时 9/20/40 节点均收敛,不是求解缺陷;失败信息现在会给出循环数/力比并提示这一点。)(3) M3 Interface:FLAC interface 对渗流透明(已验证),Rock 默认透明与之一致;瞬态 Terzaghi(interface 在孔压前沿 z=18)有/无 interface 孔压差 Rock 1e-3 Pa、FLAC 0.016 Pa,Rock−FLAC 163 Pa(0.56%)与无 interface 基线相同。FLAC 的 interface 初始压缩 σ/kn 造成 5e-5 m 位移跳变,Rock 无(初始化约定,比较 Δuz)。
- 新增 Interface 水力模式(RockSolver a036825):透明(默认,罚函数绑定)、隔水(Sealed,不绑定)、导水(Leaky,传导 C·面积/节点数)。原生解析测试(稳态/瞬态)通过;WASM interface 记录可带 14 字段(模式 0/1/2 + 渗漏系数),前端 interface 卡片有水力模式选项。Sealed/Leaky 无 FLAC 对照;水力字段未入检查点;带 interface 的双向 Biot 慢约 400 倍(显式路径)。
- 详见 `STAGE_M0_M1_STATUS_20261011.md` §2.6。

## 36. 剩余项排查(2026-10-12)
- 锚索 ≥10 节点失败=探针收敛力比 1e-12 低于噪声底,非缺陷(见 §35 更正);失败信息加了循环数/力比/提示。
- 完全塑性 dt=5:耦合迭代数 200→1500 仍在 t=80 s 停滞(质量误差 2.1e-3),全塑性极限态不动点不收缩,dt 减半检验无法做;部分塑性的 dt 减半证据见状态文档 §2.4b。
- 定压面应力伪影:节点混合平均对顶部 1/2/3 层节点局部豁免实验,最顶 2 层四面体 σxx 误差 25.3k/16.7k/16.0k Pa(基线 24.9k,全局 NOMIX 15.8k),最多降 35%,不收敛,已撤销;需事后应力恢复才有意义,未做。详见状态文档 §2.7。

