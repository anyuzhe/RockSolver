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
