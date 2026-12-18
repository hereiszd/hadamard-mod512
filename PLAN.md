# 模 512 Hadamard 矩阵研究计划

首轮按四周安排。主目标是在每个正整数阶数 $4\mid n$ 上构造符号矩阵 $H$，使 $HH^\mathsf T\equiv nI\pmod{512}$。加强目标同时要求 $H^\mathsf T H\equiv nI\pmod{512}$。每份证书分别登记这两个条件。采用 Yum 的双侧模 256 结果时，张量乘二阶 Hadamard 矩阵覆盖 $8\mid n$。其余阶数分属 $a=4,12,\ldots,508$ 的 64 个模 512 余类。 [Yum 的论文和证书](https://github.com/syumdev/hadamard-mod256/tree/76f228771f04fbf4e9e55e0a1e58b6225d49d74f)

| 周次 | 工作 | 验收 |
| --- | --- | --- |
| 第 1 周 | 复核拼接、规范化和转置定理。给 64 个余类登记直接构造或经核算的 coupling，保留每类最多五个递推候选。特化 Kline v0.2.0 的附录，计算模 512 的分余类阈值。 | 归约总账含递推步长、基例范围和依赖。大阶阈值有整数参数与出处。 |
| 第 2 周 | 导入 Yum 的 1,003 个基例，并与普通 Hadamard 目录和本地证书求交。按候选须补的基例和核验成本择优。用独立整数核验重建 2676 阶拼接。 | 基例表可检索至阶数、证据来源和行列状态。2676 阶复算记录能独立重放。 |
| 第 3 周 | 先查 5308、9004 的商群提升，跟踪 3452 的新构造。以 Hanson 的 3884、3004 阶整数矩阵为对照。 | 保存新证书或可复算的排除结果。每项结果附群、种子、秩、轨道、检查式和枚举范围。 |
| 第 4 周 | 核验递推候选、已经纳入证明的基例及搜索记录。固化用于重建和独立核验的数据格式，整理最小未决阶数。 | 提交首轮报告、可重放记录和有明确证据状态的缺口表。 |

全阶结论要求核实所用递推和全部有限基例，或为每一余类提供其他完整的覆盖证明。Kline 的大阶阈值与 Yum 的有限归约并行核算，只有阈值以内外的证据可以衔接时才计入覆盖。 [Kline v0.2.0](https://doi.org/10.5281/zenodo.24787793)

## 用量与检查点

每批推进前读取 Codex 用量。5 小时或周窗口任一余量小于 5% 时暂停，保存最后完成的批次、待处理项和适用重置时间。在当前聊天等候额度恢复。重新查询确认两个窗口均至少剩余 5% 后，从同一检查点继续。该规则也用于后续接续本项目。

凌晨批次在北京时间 08:00 保存检查点，早间续跑从该检查点接续。 [凌晨续跑](#12-月-8-日-0142-至-0800-续跑)



## 当前检查点

### 12 月 18 日全覆盖

[全覆盖证明](updates/2026-12-18-all64.md)和[简报](updates/2026-12-18.md)汇总已复算的双侧模 512 证书。64/64 个余类，1422/1422 个基例。此前的缺口及搜索安排仅作历史记录。下一步可复查证明依赖与复现材料。

### 12 月 17 日公开研究记录

[本期简报](updates/2026-12-17.md) · [双侧证书](updates/2026-12-17-5036.md) · [复算](results/audit_20261217_5036.json)。Matveev 的 5036 阶整数见证使覆盖达到 **1640/1688**，完整余类 **44/64**，缺 48 阶，最小 3452。5308 阶指定的 [181 符号族](updates/2026-12-17-5308.md)及[两阶指定投影](updates/2026-12-17-axes.md)的有限排除已复算。按原计划接续 9004 和 11548 阶未完成的提升与审计。

### 12 月 15 日晚间检索与归约

[本期简报](updates/2026-12-15.md) · [有限排除与复算](updates/2026-12-15-5308.md) · [审计](results/audit_20261215_brief.json)。仍覆盖 1639/1688 个基例、44/64 个余类，缺 49 阶，最小 3452。5308 阶宽 4、指数 2、乘子 (2,2,3) 的指定 157 符号族已由 34 点商和交换距离排除，行列各自成立。停止这一族的整数提升，5308 阶的一般模 512 问题未决。

1. 先查 9004 阶四组绝对和的 10 点商。按共同父投影分别计数向 90、250 点商的可行提升，先处理分支较少的一侧。若取得可递推的双侧种子，再重算 21292 和余类 300 的阈值。
2. 5308 阶优先比较乘子 (2,4,3) 的 181 符号族和混合对称。先查兼容性，按实际轨道重算。第二坐标的乘法阶降为 6，不能直接套用本期原根假设下的 26 点商计数。另跟踪 3452 及其他单缺口余类。
3. 开始前按用量规则检查两窗。下方均为历史检查点，已排除的分支不重跑。

### 12 月 14 日提前检索与归约

以本节为接续入口，以下旧队列按日期存档。先查两个官方用量窗口，均至少剩余 5% 再开始新批次。[本期简报](updates/2026-12-14.md) · [双侧回执](results/hanson_exact_20261214.json) · [有限筛查与参数表](updates/2026-12-14-projections.md) · [逐阶表](results/gap_report.csv)

Hanson 的 3884 阶整数见证使覆盖达到 **1639/1688**，完整余类 **44/64**，缺 49 阶，最小 3452。3004 保留 Verma 作为归约种子。停止已解决阶数的存在性搜索。新证据优先按能否补齐一个余类、降低最小缺口或缩短已核验阈值评估，参数规模只用于安排试算。

1. 首查余类 188 的唯一缺口 **5308**。宽 4、指数 2，取 $B=C_3\times C_{13}\times C_{17}$ 的乘子 (2,2,3)，157 个符号、23 个位移轨道。将 34 组绝对和条件落实到共同赋值，再按 6、26、34 点商的相容性筛选。原指定种子的双侧秩五修复是另一条线，单侧仍未判，勿重跑已排除的低秩分支。
2. **9004** 与 21292 在余类 300 中同属周期 12288 的一个相位。若取得可用于[角块递推](results/corner_progressions.json)的 9004 双侧种子，24 个相位即全从首项覆盖，21292 随之解决。仅取得 21292 时阈值可降到 9516，仍缺 9004。先看 9004 的四组绝对和，比较 10 点商向 90 和 250 点商的提升数。21292 不启动大规模枚举。
3. 单缺口余类的后备顺序为 7916、11548、4348、5276。前两项优先查 276 与 349 个符号的作用，再查 4348 的 6 点商。**3452** 仍是新公开构造的首查阶数，余类 380 还缺 9596。3452 和 5276 的素数纤维压缩弱，等待不同对称或新的直接扩张。旧 129 点四字替换、旧陪集分割和本次空集参数均不原样重跑。
4. 每个参数先记录商、作用、投影数与预计提升量。必要条件为空即结束该参数。只有投影可复算且预计能在单批预算内处理时再提升，先做整数谱界和折半配对。达到时限或用量暂停线则保存分支和偏移，标未判。新整阵按行、列分别核验并重建总账，完整余类或最小缺口变化后重新排序。

### 12 月 13 日晚间归约

[简报](updates/2026-12-13.md) · [Verma 九阶双侧复算](results/verma_nine_exact_20261213.json)。3004、5892、7132 阶已解决，停止对应的存在性搜索。余类 444、260 已完整覆盖。现为 1638/1688，44/64，缺 50 阶，最小 3452。优先查 4348、5276、5308、7916、11548 的单缺口余类。

### 12 月 11 日晚间归约检查点

Math74 第 71 版给出 Robert Hanson 的 2876、2956 阶普通 Hadamard 矩阵。分别用组环数据和图像重建后，两种来源的符号阵打包 SHA-256 一致。两阶各自通过行、列 Gram 的整数核验。2876 阶补上余类 316 的一个基例，2956 阶增列普通矩阵证据。重算后 1,694 个有限基例尚缺 53 个，完整覆盖 42/64 个余类。最小缺口为 3004 阶。 [2876 阶双侧回执](results/math74_2876_exact_20261211.json) · [2956 阶双侧回执](results/math74_2956_exact_20261211.json) · [归约审计](results/audit_20261211_brief.json)

优先核验 3004 阶的短步长构造及有可复用约束的四锚点配置，同时检查 5308 阶指定种子的秩 3 修复条件。2876 和 2956 阶的公开组环边框可作为后续构造的整数正交对照。 [缺口表](results/gap_report.csv) · [5308 阶秩 2 回执](results/rank_two_repair_5308_20261211.json) · [本期简报](updates/2026-12-11.md)

### 12 月 10 日归约检查点

4412 阶普通 Hadamard 矩阵的行侧和列侧各通过 9,730,666 对的精确核验。重算 64 个余类的归约后，完整覆盖 42 个余类，1,694 个有限基例尚缺 54 个。最小缺口为 2876 和 3004 阶。3004 阶恰有三对同号反演点的循环规范核已排除全部 832,632 个轨道。 [精确证书](results/math74_4412_exact_20261210.json) · [轨道复算](results/cyclic_three_pair_projections_3004_hour_20261210.json) · [本期简报](updates/2026-12-10.md)

### 12 月 8 日检查点

2026-12-08 19:12（北京时间）停止搜索，并暂停本聊天的整点简报。64 个余类中已有 42 个完整覆盖，1,694 个有限基例中尚缺 55 个，最小缺口为 2876、3004。 [12 月 8 日记录](DAY_2026-12-08.md) · [归约总账](results/mod512_research_ledger.json) · [基例缺口表](results/gap_report.csv)

只缺一阶的七个余类及其缺口为 156（5276）、188（5308）、236（7916）、252（4348）、260（5892）、284（11548）和 444（3004）。11548 阶细分点 $1,2$ 的 T 矩阵批次用完剩余 235 秒，仍未判定。后续证明将该参数归约到未细分陪集。收到继续指令后，先复查额度并按下表恢复两个在途批次。调度清单和原始日志位于系统临时目录 `moldet01-evening-20261206` 下的 `continue-35-20261208/followups.json` 与 `new-conference-20261208/progress.jsonl`。 [11548 阶双点回执](results/modular_t_core_11548_2887i26w1_split1x2_dec07_attempt4.json) · [T 字两点比值](results/t_pair_ratios_20261208.json)

| 阶数 | 在途参数 | 剩余求解秒数 |
| ---: | --- | ---: |
| 2876 | 宽 28 边框，$\mathbb F_{89}$ 指数 22，细分点 $1,-1$ | 481 |
| 11548 | 2887 点 T 字指数 26，细分点 $1,-1,2,-2$ | 36 |

2876、3004 阶的局部替换块及陪集搜索保留各参数范围的回执。2956 阶由 $\mathbb F_{739}$ 的指数 18 陪集构造解决，补齐余类 396。14660 阶用 $\mathbb Z_5\times\mathbb F_{733}$ 的二次特征，补齐余类 324。 [2956 阶证书](results/prime_coset_witness_2956_18.json) · [14660 阶证书](results/split_fibre_14660_quadratic_q1.json) · [基例缺口表](results/gap_report.csv)

### 晚间搜索队列

本轮从北京时间 22:00 恢复。运行器与检查点在系统临时目录的 `moldet01-evening-20261206` 下，读取两条队列各自的 `progress.jsonl`。Gram 队列沿用指数 18、每条序列至多 6 个少数陪集、每批 520 秒的设定，已完成预算的批次跳过。若中途暂停，恢复时重跑该批次。混合拼接队列恢复时按最近检查点的剩余秒数分配求解时间。

两条晚间队列均已跑完计划预算。79852 阶已排除指数 18、每条序列至多 6 个少数陪集的范围，另外五阶达到时限。混合拼接的四组恢复批次均仍未判定。 [Gram 回执](results/prime_coset_gram.json) · [混合拼接记录](DAY_2026-12-06.md#22-点恢复搜索)

夜间续跑以 12 月 7 日 08:00 北京时间为截止。两条晚间队列结束后，由临时目录下的 `overnight-to-0800` 接续。优先处理 3004 阶指数 30、50 的固定支持大小，2876 阶的局部替换，以及 3004 阶在 $\mathbb F_5\times\mathbb F_7\times\mathbb F_{11}$ 上的部分 Paley II 陪集参数。具体参数和预算在该目录的 `manifest.json`，实际开跑与暂停记录在 `progress.jsonl`。

两阶混合角块拼接中，正自由块阶数共有 207 组算术相容参数。现有界排除 55 组，其中 12 组来自同号标记行的重数上界，另有 16 组来自 Krawtchouk 不等式。 [自由块初筛参数表](results/splice_remainder_bounds_all_feasible.json) · [夜间核验](OVERNIGHT_2026-12-07.md)

3004 阶指数 30 的 22 组支持大小中，5 组已完成精确排除。其中四组为本轮新增，四字非零移位的合并自相关均由整数 Gram 条件固定为 1536。 [双字精确回执](results/prime_coset_pair_3004_30_12_13_30_30.json) · [另三组精确回执](results/prime_coset_anchored_pair_3004_index30.json)

### 08 点检查点

2026-12-07 08:00（北京时间）停止夜间搜索。主队列完成 50 批，其中 1 批不可行、49 批达到时限。系统临时目录 `moldet01-evening-20261206/overnight-to-0800` 中的 `morning-pause.json` 汇总了已完成、已排除及待续批次，`progress.jsonl` 保留每次开跑的参数和用量记录。 [夜间核验](OVERNIGHT_2026-12-07.md#0800-截止)

| 阶数 | 截止时的参数 | 剩余预算（秒） | 已保存回执 |
| ---: | --- | ---: | --- |
| 2876 | 秩 4，四条序列允许单点细分，自由外层，零移位范数 316 | 2209 | [局部替换](results/split_fibre_2876_free_w4_sector0_dec07_attempt1.json) |
| 3004 | 乘积群 $\mathbb F_5\times\mathbb F_7\times\mathbb F_{11}$ 的 Paley II 配对，陪集指数 $(1,3,5)$ | 1509 | [Paley II](results/paley_two_coset_3004_385_1_3_5_dec07_attempt1.json) |
| 21396 | $\mathbb Z_3\times\mathbb F_{1783}$，内层陪集指数 9 | 510 | [乘积群](results/split_fibre_21396_inner9_dec07_attempt1.json) |
| 22452 | $\mathbb Z_3\times\mathbb F_{1871}$，内层陪集指数 5 | 500 | [乘积群](results/split_fibre_22452_inner5_dec07_attempt1.json) |

双侧见证缺口仍为 407 个。 [归约总账](results/mod512_research_ledger.json)

### 10:48 恢复

12 月 7 日 10:48（北京时间），四条队列从 08:00 的检查点按剩余预算恢复。21396、22452、3004、2876 阶分别用完 510、500、1509、2209 秒。四组参数均仍未判定。两条乘积群队列随后跑完 23844、25044 阶各一组参数，也仍未判定。 [21396 阶](results/split_fibre_21396_inner9_dec07_attempt2.json) · [22452 阶](results/split_fibre_22452_inner5_dec07_attempt2.json) · [3004 阶](results/paley_two_coset_3004_385_1_3_5_dec07_attempt2.json) · [2876 阶](results/split_fibre_2876_free_w4_sector0_dec07_attempt2.json) · [23844 阶](results/split_fibre_23844_inner6_dec07_attempt1.json) · [25044 阶](results/split_fibre_25044_inner7_dec07_attempt1.json)

### 11:26 续跑

四个求解进程共用 `manifest.json` 的剩余任务。先按下表继续在途批次。随后空出的进程优先领取阶数较小的批次。队列跳过 6 组有精确排除回执的 3004 阶 Paley II 配对参数，余 54 批。检查点 `morning-dispatch-checkpoint.json` 和各批日志仍在 `moldet01-evening-20261206/overnight-to-0800`。 [Paley II 精确回执](results/paley_two_rank4_search.json)

| 阶数 | 在途参数 | 剩余预算（秒） | 分段回执 |
| ---: | --- | ---: | --- |
| 2876 | 秩 4，两处单点细分的支撑 | 3533 | [秩 4](results/split_fibre_2876_rank4_two_points_dec07_attempt1.json) |
| 3004 | Paley II 配对，陪集指数 $(1,6,2)$ | 1036 | [Paley II](results/paley_two_coset_3004_385_1_6_2_dec07_attempt1.json) |
| 25532 | 乘积群，内层陪集指数 7 | 1243 | [指数 7](results/split_fibre_25532_inner7_dec07_attempt1.json) |
| 25532 | 乘积群，内层陪集指数 10 | 1235 | [指数 10](results/split_fibre_25532_inner10_dec07_attempt1.json) |

### 11:47 续跑

投影到 $\mathbb F_{11}$ 排除了 3004 阶第三项陪集指数为 1 的全部 12 组 Paley II 参数，其中 6 组为本轮新增。队列据此已经跳过另外 3 批。2876 阶秩 2 单点和双点细分均由内群投影排除。正在运行的秩 2 双点批据此提前结束，分段回执仍保留。2876 阶秩 4 双点细分继续运行。 [Paley II 排除](results/paley_two_rank4_search.json) · [内群投影](results/fibre_projection.json) · [秩 2 中断回执](results/split_fibre_2876_rank2_two_points_dec07_attempt1.json)

25532 阶内层陪集指数 7、10 及 3004 阶 Paley II 指数 $(1,6,2)$ 用完剩余预算，均仍未判定。三个空出的进程已转入 3004 阶 Paley II 指数 $(4,1,5)$、$(1,6,5)$、$(1,2,10)$。 [指数 7](results/split_fibre_25532_inner7_dec07_attempt2.json) · [指数 10](results/split_fibre_25532_inner10_dec07_attempt2.json) · [Paley II 回执](results/paley_two_coset_3004_385_1_6_2_dec07_attempt2.json)

### 12:25 检查点

3004 阶第二项陪集指数为 1 的全部 12 组 Paley II 参数均已由切片差排除，其中 7 组为本轮新增。$(4,1,5)$ 因精确排除提前结束。3004 阶秩 2 单点、双点模型剩余的常值配对也已排除。 [Paley II 排除](results/paley_two_rank4_search.json) · [提前结束回执](results/paley_two_coset_3004_385_4_1_5_dec07_attempt1.json) · [秩 2 投影](results/fibre_projection.json)

2876 阶秩 4 双点细分与 3004 阶三组 Paley II 指数 $(1,6,5)$、$(1,2,10)$、$(1,3,10)$ 均达到时限，仍未判定。四个进程随后运行 3004 阶指数 $(1,6,10)$ 和 12756、16172、20780 阶的乘积群参数。同一清单剩余 38 批，其中 4 批在运行。 [2876 阶回执](results/split_fibre_2876_rank4_two_points_dec07_attempt2.json) · [3004 阶回执 $(1,6,5)$](results/paley_two_coset_3004_385_1_6_5_dec07_attempt1.json) · [$(1,2,10)$](results/paley_two_coset_3004_385_1_2_10_dec07_attempt1.json) · [$(1,3,10)$](results/paley_two_coset_3004_385_1_3_10_dec07_attempt1.json)

### 14:06 检查点

12:25 后的 16 批均达到时限。清单还剩 22 批，其中 4 批已开跑。当前批次为 29692 阶内层陪集指数 6、10、15，以及 30372 阶内层指数 5。最近的回执覆盖 28452 阶指数 15、5，28596 阶指数 6 和 29692 阶指数 5。双侧见证缺口仍为 407 个。 [归约总账](results/mod512_research_ledger.json)

### 16:08 全覆盖检查点

从 764 阶普通矩阵中找到 $W(10,9)$ 标记，用阶数 19、27 的两个反对称核构成 513 点替换。扩阶步长为 5120，得到 5884 阶双侧模 512 矩阵。行、列分别核验 17,307,786 对，非对角内积的最大公因数均为 512。全部基例的缺口减为 406 个，余类 252 只缺 4348 阶。 [扩阶回执](results/marked_progressions.json) · [基例缺口表](results/gap_report.csv)

全覆盖以总账审计确认 64 个余类为准。优先补余类 252 的 4348 阶，同时查余类 204 的 8396、20684 阶，余类 260 的 5892、32516 阶和余类 388 的 11652、17796 阶。以既有构造及可复算的归约优先，有限搜索按实际参数和时限报告。论文初稿与 Zenodo 草稿在全覆盖后更新。

### 16:14 额度暂停

运行器已暂停搜索并继续读取账户额度。原清单只剩这两批。 [指数 7 检查点](results/split_fibre_59316_inner7_dec07_attempt1.json) · [指数 14 检查点](results/split_fibre_59316_inner14_dec07_attempt1.json)

续跑后继续按全覆盖检查点补缺。4348 阶在 257 点群上的秩 2 替换已由交集计数和 Hamming 距离排除。下一步查不同秩和群的构造，以及其余缺口可用的已核验扩阶种子。 [秩 2 排除](OVERNIGHT_2026-12-07.md#4348-阶的-257-点秩-2-替换)

### 17:39 恢复与新增覆盖



用 513 点替换核和五个已核验的普通 Hadamard 种子作标记扩阶。对每个扩阶分别复算行 Gram 和列 Gram，以下阶数均满足模 512 条件。 [标记与双侧核验回执](results/marked_progressions.json) · [复算程序](tools/replay_marked_progressions.py)

| 余类 | 种子阶数 | 标记权重 | 步长 | 覆盖的原缺口 |
| ---: | ---: | ---: | ---: | --- |
| 220 | 732 | 11 | 6144 | 6876 |
| 220 | 1244 | 11 | 6144 | 7388、19676 |
| 260 | 3844 | 13 | 7168 | 32516 |
| 364 | 4972 | 13 | 7168 | 26476、33644 |
| 364 | 8556 | 13 | 7168 | 15724 |

余类 220、364 完整覆盖。余类 260 的标记进程衔接给出 31492 阶的尾部起点，只缺 5892 阶。余类 252 仍只缺 4348 阶。 [归约总账](results/mod512_research_ledger.json)

在已核验的普通种子中逐行保留可匹配的标记列，新增 9 个扩阶进程，补齐 13 个缺口。其中余类 340 的 14676、42836、62292、64852 阶均已得到双侧证据，余类完整覆盖。其余新增阶数为 8380、22492、24028、28636、30588、31708、33244、37852、51068。使用标记及替换核的整数 Gram 分别复算行与列。 [标记回执](results/marked_progressions.json) · [归约总账](results/mod512_research_ledger.json)

### 18:10 续跑

59316 阶内层陪集指数 7、14 的续跑分别用完 880、1154 秒。两组均仍未判定，原清单已结束。 [指数 7 回执](results/split_fibre_59316_inner7_dec07_attempt2.json) · [指数 14 回执](results/split_fibre_59316_inner14_dec07_attempt2.json)

标记扩阶另补齐 21884、25052、38876 阶。行、列 Gram 分别核验。全覆盖进度为 32 类，尚缺 383 个基例。 [标记回执](results/marked_progressions.json)

4348、5892 阶的秩 2 或秩 4 乘法陪集型共 71 组经完整相关向量匹配或单移位投影排除。秩 2 单点、双点细分的内群投影也排除这两阶。秩 4 自由外层与 Paley II 参数的有时限批次由临时目录 `moldet01-evening-20261206/coverage-20261207` 继续，参数、剩余预算、额度和状态均见 `progress.jsonl`。修正了开跑参数名，未开始求解的批次保留原预算并进入重试。 [陪集回执](results/targeted_inflations_4348_5892.json) · [内群投影](results/fibre_projection.json)

### 18:42 检查点

余类 460 的 130508、142796、168908、170444 阶由权重 19 和 5633 点替换的标记扩阶覆盖。分别复算种子和扩阶的行、列 Gram。清单中还差 379 个基例。 [扩阶回执](results/marked_progressions.json) · [归约总账](results/mod512_research_ledger.json)

4348 阶会议矩阵的 129 点五字模型已由整数 Gram 不等式排除，对应批次提前结束。同尺寸的八字对称序列模型仍在跑，日志在 `overnight-to-0800/conference-4348-progress.jsonl`。4348 阶秩 4 自由外层范数扇区 0 和 5892 阶秩 4 反演对称模型达到时限。在途两批分别为 4348 阶扇区 1 和 5892 阶 Paley II 指数 $(2,3,2)$。 [五字排除](results/conference_five_word_4348.json) · [4348 阶时限回执](results/split_fibre_4348_free_w4_sector0_coverage_dec07_attempt1.json) · [5892 阶时限回执](results/split_fibre_5892_reflection_w4_coverage_dec07_attempt2.json)

### 18:53 检查点

在 513 点和 1025 点群上找到 Paley 会议矩阵的四字替换，补上 14 个基例。独立复算替换块的行 Gram 和列 Gram，结合种子的整数特征和，得到全阶双侧证据。总账尚缺 365 个基例，32 个余类已完整覆盖。 [构造说明](OVERNIGHT_2026-12-07.md#paley-会议矩阵的四字替换) · [双侧回执](results/conference_patches.json)

扩展到群阶 $p\equiv1\pmod{128}$ 后，129 点四字替换补上 6332 阶。系统临时目录的 `overnight-to-0800/conference-wide-catalog.json` 保存已查群、陪集指数和可达重叠常数，重新运行 `survey_conference_wide.py` 继续剩余范围。新见证经双侧复算后由 `promote_conference_wide.py` 汇入回执。 [双侧回执](results/conference_patches.json)

### 19:14 检查点

把多个会议矩阵替换放在同一 Paley 种子的互不相交角上，共登记 111 个新基例，其中 55 个用多处替换。余类 148、164、228、276 已完整覆盖。42724 阶使用素数 881 的种子和五处 513 点替换。可重复角的递推缩短九个余类的有限前缀，基例总数减到 3,715，仍缺 268 个。 [双侧回执](results/conference_patches.json) · [九个递推证书](results/conference_progressions.json) · [归约总账](results/mod512_research_ledger.json)

5892 阶的 Paley II 指数 $(2,3,2)$ 用完预算，仍未判定，随后转入秩 4 双点细分。4348 阶的 129 点对称八字指数 21 用完预算，正在跑指数 42。 [5892 阶时限回执](results/paley_two_coset_5892_897_2_3_2_coverage_dec07_attempt1.json)

### 19:21 检查点

用两个素域的二次陪集计数复算更大的替换块，补上 32348、36956、46972、57292、128948、133556、135092、195532 阶。行、列 Gram 各自通过。新复算与此前展开替换块得到的 44 份记录逐项一致。基例尚缺 260 个。 [双侧回执](results/conference_patches.json) · [乘积群复算](tools/replay_conference_factors.py)

4348 阶秩 4 自由外层范数扇区 1 用完 2100 秒，仍未判定。4348 阶的会议矩阵追加 257 点四字、指数 32、1800 秒的批次，与 129 点八字批次并行。两者的日志分别是 `overnight-to-0800/conference-4348-p257-progress.jsonl` 和 `overnight-to-0800/conference-4348-progress.jsonl`。额度恢复监视器在 `overnight-to-0800/conference-resume/resume.jsonl` 记录接续并回用剩余秒数。 [4348 阶时限回执](results/split_fibre_4348_free_w4_sector1_coverage_dec07_attempt1.json)

### 19:28 检查点

更大的双素域二次陪集替换及其组合另补上 29 个基例，会议矩阵记录现有 148 个新见证。所有记录均复算行、列 Gram。总账审核确认 36 个余类完整覆盖，3,715 个有限基例中尚缺 231 个。 [双侧回执](results/conference_patches.json) · [归约总账](results/mod512_research_ledger.json)

余类 92、212、436、460 的候选递推阈值分别为 29276、65748、115636、89548。恢复后用 `overnight-to-0800/build_conference_progressions.py` 继续，为各相位补齐可重复角和分别核验的 Gram，完成证书后再更新总账。

### 19:31 额度暂停

三个求解批次均已退出并保存剩余预算。

| 阶数 | 在途参数 | 剩余预算（秒） | 检查点 |
| ---: | --- | ---: | --- |
| 4348 | 129 点八字反演对称，指数 42 | 214 | `overnight-to-0800/conference-4348-p129.json` |
| 4348 | 257 点四字反演对称，指数 32 | 1071 | `overnight-to-0800/conference-4348-p257-index32.json` |
| 5892 | 秩 4 双点细分 | 655 | [暂停回执](results/split_fibre_5892_rank4_two_points_coverage_dec07_attempt1.json) |

运行参数修正后仍待完整预算的三批是 4348 阶秩 4 反演对称（1200 秒）、4348 阶秩 4 双点细分（2400 秒）和 5892 阶 Paley II 的 1153 点指数 16（900 秒）。另有四个候选递推阈值待双侧复算。完整覆盖为 36/64 个余类，仍缺 231 个有限基例。 [归约总账](results/mod512_research_ledger.json)

### 19:36 恢复与 19:56 检查点

4348 阶两个会议矩阵批次分别续了 214 秒和 1071 秒，5892 阶秩 4 双点细分续了 655 秒。三批用完预算，仍未判定。5892 阶 Paley II 的 1153 点指数 16 已精确排除。4348 阶的秩 4 反演对称和双点细分仍按原队列记录。 [4348 阶会议矩阵回执](results/conference_4348_timed.json) · [5892 阶双点细分](results/split_fibre_5892_rank4_two_points_coverage_dec07_attempt2.json) · [5892 阶指数 16](results/paley_two_coset_5892_1153_16_coverage_dec07_attempt3.json)

原候选的四个会议矩阵递推阈值均已核实。八字对称阵列、扩域种子和乘积群替换补上 23 个基例。余类 300 和 316 的有限归约上端分别降为 47404 和 34108，余类 164、228、356 也得到更短的有限前缀。审计确认 36 个余类完整覆盖，3,100 个有限基例中尚缺 183 个。 [双侧回执](results/conference_patches.json) · [递推证书](results/conference_progressions.json) · [归约总账](results/mod512_research_ledger.json)

### 20:08 检查点

直接 Goethals–Seidel 扩阶得到 66 份双侧见证。复用扩阶角后再核实 7 个递推证书，其中余类 92 从本余类的最小正阶 92 开始完备，余类 404 的两个递推缺口 21396、24468 与直接构造的 12692 一并闭合。总账审计确认 38 个余类完整覆盖，2,813 个有限基例中尚缺 104 个。 [直接扩阶回执](results/direct_inflation_witnesses.json) · [重复扩阶证书](results/direct_inflation_progressions.json) · [归约总账](results/mod512_research_ledger.json)

余类 188、212、252、260、444 分别只缺 5308、44756、4348、5892、3004 阶。4348 阶秩 4 反演对称批次用完 1200 秒，仍未判定。秩 4 双点细分从 19:57 起使用 2400 秒。配对 Paley II 的乘积群筛选记录在系统临时目录 `overnight-to-0800/product-cosets-paired-paley-catalog.json`。 [4348 阶回执](results/split_fibre_4348_reflection_w4_coverage_dec07_attempt3.json)

### 20:44 检查点

余类 76、212、372 已完整覆盖。5708、11852 阶用 $\mathbb F_{19}\times\mathbb F_{27}$ 的 513 点扩阶，44756 阶从 $\mathbb F_{361}$ 的 Paley II 种子扩阶；28532 阶用 16244 阶普通种子，33652 阶从 9076 阶连续扩阶两次。再用八字阵列核验 24 个直接扩阶。余类 156、236、332、428、460 的归约阈值分别降到 7836、8428、7500、32172、24012。总账含 2,530 个有限基例，尚缺 61 个，41 个余类已完整覆盖。 [直接扩阶回执](results/direct_inflation_witnesses.json) · [重复扩阶证书](results/direct_inflation_progressions.json) · [归约总账](results/mod512_research_ledger.json)

4348 阶原队列已结清预算，秩 4 双点细分仍未判定。补跑 257 点会议矩阵模型，指数 2、4 已排除，指数 8、16 用完预算，仍未判定。5308 阶反演对称批次用完 1100 秒，继续跑双点细分。在首尾分别登记 5708 阶求解及独立构造，随后提前结束该批次并跳过 11852 阶。后续小阶批次在系统临时目录 `nearest-targets-20261207/progress.jsonl`。乘积群批次在 `product-directed-20261207/progress.jsonl`，三个超出原程序指数范围的批次改用专用运行器，见 `product-refined-20261207/progress.jsonl`。 [4348 阶双点细分](results/split_fibre_4348_rank4_two_points_coverage_dec07_attempt3.json) · [4348 阶会议矩阵各指数](results/conference_4348_timed.json) · [5308 阶反演对称](results/split_fibre_5308_reflected_w4_nearest_dec07_attempt1.json) · [小阶原群陪集回执](results/small_native_prime_cosets_20261207.json)

### 21 点前的核验

完整审计重放 171 份会议矩阵见证、107 份直接扩阶见证，并核对 666 份研究输入的散列值。把倍增条件在共轭类上求和，排除 5308 阶备选路线中任意 1629 阶群上的对称群展开会议核。此前忠实半直积 $C_{181}\rtimes C_9$ 的六个陪集范围也均已判为不可行。5308 阶的 513 点双点细分继续在原队列运行。 [倍增核验](results/conference_core_doubling_20261207.json) · [证明](OVERNIGHT_2026-12-07.md#对称群展开会议核的倍增条件)

### 21:07 的运行批次

2876、3004 阶的秩 4 替换允许分开 $\mathbb F_{27}$ 内的两对反向元素。先允许其中一至两条字使用第二对细分，再扩展到四条字，首批 2400 秒。运行日志在系统临时目录 `lowest-refined-20261207/progress.jsonl`。通过 `python -B tools/collect_local_searches.py` 汇入五个队列目录内已完成的回执。确认收录后重建总账并审计。 [四点细分程序](tools/search_refined_inflation.py) · [收录程序](tools/collect_local_searches.py)

### 21:36 检查点

对普通 Hadamard 种子使用会议矩阵替换块，分别复算行、列两侧，补齐 13604、32244 阶。25044 阶用四字阵列和 $\pm(2I-J)$ 子块补齐。余类 292 已完整覆盖，尚缺 58 个有限基例。11548 阶的已知 257 点会议替换块未满足普通种子的子块和条件。 [构造与证明](OVERNIGHT_2026-12-07.md#在普通-hadamard-种子上复用会议矩阵替换块) · [双侧证书](results/realified_inflation_witnesses.json)

5308 阶双点模型、5892 阶乘积群内层指数 35、13604 阶乘积群指数 2 均用完整批次的预算，求解状态为未判定。13604 阶另由上述构造闭合。5308 阶自由外层扇区 0 和 5892 阶内层指数 49 已按检查点接续。 [5308 阶回执](results/split_fibre_5308_two_points_nearest_dec07_attempt1.json) · [5892 阶指数 35](results/split_fibre_5892_inner35_refined_dec07_attempt1.json) · [13604 阶指数 2](results/split_fibre_13604_supports_inner2_directed_dec07_attempt1.json)

### 22 点前续跑

2876 阶四点细分第一批用完 2400 秒，仍未判定。3004 阶同模型已接续。5308 阶自由外层扇区 0、5892 阶内层指数 49 均达到时限。随后开跑 5276、7916 阶双点细分和 13236 阶乘积群指数 19。新的双点批首次调用的 Python 环境缺少 OR-Tools，修正后按原预算接续。 [2876 阶回执](results/split_fibre_2876_four_points_dec07_attempt1.json) · [5308 阶扇区 0](results/split_fibre_5308_free_w4_sector0_nearest_dec07_attempt1.json) · [5892 阶指数 49](results/split_fibre_5892_inner49_refined_dec07_attempt1.json)

3452、4076、5276 阶在 129 点四字替换中，第二坐标在 3 阶乘法子群下不变的序列族已由投影排除。5276 阶指数 14 批据此提前结束，未使用的时限无需补跑。新会议矩阵批次保存在系统临时目录 `conference-low-gaps-20261207/progress.jsonl`。 [投影证明](OVERNIGHT_2026-12-07.md#129-点四字替换的三点乘法轨道) · [两侧必要条件复算](results/conference_four_word_orbits_20261207.json)

5276 阶 129 点模型改跑第二坐标陪集指数 21，后续参数已登记在同一日志。公开的 2876 阶模 256 见证中，前 513 行和前 513 列分别有 131,328 对不满足模 512 条件。若只做矩形换号，至少需要十次。 [换号下界](results/rectangular_switching_2876.json)

### 22:06 额度暂停

四个批次已保存剩余预算，后台运行器继续查额度。汇总检查点为系统临时目录 `moldet01-evening-20261206/quota-pause-20261207-2206.json`。

| 阶数 | 在途参数 | 剩余预算（秒） | 回执 |
| ---: | --- | ---: | --- |
| 3004 | 513 点秩 4 四点细分，允许至多两条字细分第二对 | 1119 | [回执](results/split_fibre_3004_four_points_dec07_attempt1.json) |
| 5276 | 513 点秩 4 双点细分 | 448 | [回执](results/split_fibre_5276_two_points_single_gap_dec07_attempt3.json) |
| 5276 | 129 点四字会议矩阵，第二坐标指数 21 | 1338 | [回执](results/conference_four_words_5276_129_index21_dec07_attempt1.json) |
| 7916 | 513 点秩 4 双点细分 | 350 | [回执](results/split_fibre_7916_two_points_single_gap_dec07_attempt3.json) |

13236 阶乘积群内层指数 19 用完 1400 秒预算，仍未判定。审计确认 42 个余类完整覆盖，2,530 个有限基例尚缺 58 个。 [13236 阶回执](results/split_fibre_13236_inner19_refined_dec07_attempt1.json) · [归约总账](results/mod512_research_ledger.json)

### 22:41 恢复与后续批次

22:40 至 22:41（北京时间），四个批次按上表的剩余预算恢复。各行对应一条运行队列，按列出的顺序取下一批。括号内为尚未开跑的批次预算，单位为秒。

| 已恢复批次 | 同队列后续批次 |
| --- | --- |
| 3004 阶四点细分，至多两条序列细分第二对 | 2876 阶四点细分，至多四条序列（2400）→ 3004 阶同设置（2400） |
| 5276 阶双点细分 | 5308 阶自由外层扇区 1（1400）→ 5276 阶反演对称替换（1200） |
| 7916 阶双点细分 | 11548 阶双点细分（1400）→ 7916 阶反演对称替换（1200） |
| 5276 阶 129 点四字替换，第二坐标指数 21 | 3452 阶指数 21（1500）→ 4076 阶指数 21（1500）→ 4412 阶指数 14（1350） |

22:47，7916 阶双点细分用完剩余 350 秒，仍未判定。同队列已开跑 11548 阶双点细分。 [7916 阶续跑回执](results/split_fibre_7916_two_points_single_gap_dec07_attempt4.json)

距离完整覆盖还差 22 个余类。7 个余类各只缺一阶，依余类顺序为 156 的 5276 阶、188 的 5308 阶、236 的 7916 阶、252 的 4348 阶、260 的 5892 阶、284 的 11548 阶、444 的 3004 阶。4348、5892 阶既定队列已用完预算，待选定下一组参数。其余 15 个余类共缺 51 个基例，最小缺口为余类 316 的 2876 阶。 [基例缺口表](results/gap_report.csv)

### 已取消的 12 月 8 日 02:00 安排

原一次性 Codex 任务已删除，对应 Windows 任务 `Moldet01-Resume-20261208-0200` 已禁用。4348、5892 阶的批次改为 01:42 启动，沿用原队列目录保存日志。

### 12 月 8 日 01:20 检查点

12 月 7 日 23:00 左右触发额度暂停。12 月 8 日 01:08 起按记录续跑 11548 阶双点细分的 607 秒、5308 阶自由外层扇区 1 的 701 秒，以及 5276 阶 129 点替换指数 21 的 173 秒。 [11548 阶暂停回执](results/split_fibre_11548_two_points_single_gap_dec07_attempt3.json) · [5308 阶暂停回执](results/split_fibre_5308_free_w4_sector1_single_gap_dec07_attempt3.json) · [5276 阶暂停回执](results/conference_four_words_5276_129_index21_dec07_attempt2.json)

3004 阶四点细分和 5276 阶 129 点指数 21 均用完相应批次预算，仍未判定。两条队列分别转入 2876 阶允许四条序列的四点细分和 3452 阶 129 点指数 21。01:18 至 01:20，11548 阶双点细分和 5308 阶自由外层扇区 1 也用完剩余预算，仍未判定，分别转入 7916、5276 阶反演对称替换。审计确认完整覆盖仍为 42 个余类，尚缺 58 个有限基例。 [3004 阶回执](results/split_fibre_3004_four_points_dec07_attempt2.json) · [5276 阶回执](results/conference_four_words_5276_129_index21_dec07_attempt3.json) · [11548 阶回执](results/split_fibre_11548_two_points_single_gap_dec07_attempt4.json) · [5308 阶回执](results/split_fibre_5308_free_w4_sector1_single_gap_dec07_attempt4.json) · [归约总账](results/mod512_research_ledger.json)

### 12 月 8 日 01:42 至 08:00 续跑

本轮到北京时间 08:00 保存剩余秒数并停止。到 08:00 后保留暂停标记，等用户明确续跑。监视器和停止时的 `cutoff-checkpoint.json` 位于系统临时目录 `moldet01-evening-20261206/until-0800-20261208`。

2876 阶四点细分按剩余 398 秒恢复，4076 阶 129 点指数 21 按剩余 1112 秒恢复。原 02:00 的 4348 阶扇区 2、3 和 5892 阶扇区 0、1 改为此时开跑，每批 2100 秒。

01:47 启动三个补充队列，采用第二细分点 9 的 2876、3004 阶四点模型，5276、3452、4076、4412 阶 129 点四字替换的指数 42，以及 12756、13236 等阶的十组新乘积群陪集参数。具体预算和实际运行区间在 `extra-until-0800-20261208/progress.jsonl`。 [回执收录程序](tools/collect_local_searches.py)

01:49，2876 阶原四点批用完续跑预算，仍未判定，随后转入 3004 阶原四点批。2876 阶第二细分点 9 的补充批继续运行。 [2876 阶续跑回执](results/split_fibre_2876_four_points_all_dec07_attempt2.json)

### 12 月 8 日 02:18 检查点

4076 阶 129 点四字替换的指数 21 用完剩余 1112 秒，仍未判定，随后转入 4412 阶指数 14。4348 阶自由外层扇区 2 和 5892 阶扇区 0 均用完 2100 秒，仍未判定，分别转入扇区 3 和扇区 1。完整覆盖仍为 42 个余类，尚缺 58 个有限基例。 [4076 阶回执](results/conference_four_words_4076_129_index21_dec07_attempt2.json) · [4348 阶回执](results/split_fibre_4348_free_w4_sector2_0200_dec07_attempt1.json) · [5892 阶回执](results/split_fibre_5892_free_w4_sector0_0200_dec07_attempt1.json)

### 12 月 8 日 03:19 检查点

下列九个批次用完预算，均仍未判定。审计过的基例清单仍有 58 个缺口，42 个余类完整覆盖。 [归约总账](results/mod512_research_ledger.json)

| 模型 | 本小时用完预算的参数 |
| --- | --- |
| 513 点四点细分 | [2876 阶，第二细分点 9](results/split_fibre_2876_four_points_p9_night08_dec07_attempt1.json) · [3004 阶，第二细分点 3](results/split_fibre_3004_four_points_all_dec07_attempt1.json) · [3004 阶，第二细分点 9](results/split_fibre_3004_four_points_p9_night08_dec07_attempt1.json) |
| 自由外层 | [4348 阶扇区 3](results/split_fibre_4348_free_w4_sector3_0200_dec07_attempt1.json) · [5892 阶扇区 1](results/split_fibre_5892_free_w4_sector1_0200_dec07_attempt1.json) |
| 129 点四字替换 | [4412 阶指数 14](results/conference_four_words_4412_129_index14_dec07_attempt1.json) · [5276 阶指数 42](results/conference_four_words_5276_129_index42_dec07_attempt1.json) |
| 乘积群 | [12756 阶内层指数 18](results/split_fibre_12756_inner18_night08_dec07_attempt1.json) · [13236 阶内层指数 29](results/split_fibre_13236_inner29_night08_dec07_attempt1.json) |

截至 03:19，补充队列在跑 3452 阶 129 点四字替换指数 42 和 13236 阶乘积群内层指数 38。

### 12 月 8 日 04:13 检查点

3452 阶 129 点四字替换指数 42 和 13236 阶乘积群内层指数 38 分别用完 3000 秒和 2300 秒，仍未判定。两条队列分别转入 4076 阶 129 点四字替换指数 42 和 17796 阶乘积群内层指数 13。完整覆盖仍为 42 个余类，尚缺 58 个有限基例。 [3452 阶回执](results/conference_four_words_3452_129_index42_dec07_attempt1.json) · [13236 阶回执](results/split_fibre_13236_inner38_night08_dec07_attempt1.json) · [归约总账](results/mod512_research_ledger.json)

### 12 月 8 日 05:17 检查点

4076、4412 阶的 129 点四字替换指数 42 各用完 3000 秒，17796 阶的乘积群内层指数 13、19 各用完 2300 秒，四批均仍未判定。129 点四字替换队列已跑完本轮清单。乘积群队列继续运行 15164 阶内层指数 6。完整覆盖仍为 42 个余类，尚缺 58 个有限基例，08:00 截止守护器仍在运行。 [4076 阶回执](results/conference_four_words_4076_129_index42_dec07_attempt1.json) · [4412 阶回执](results/conference_four_words_4412_129_index42_dec07_attempt1.json) · [17796 阶指数 13](results/split_fibre_17796_inner13_night08_dec07_attempt1.json) · [指数 19](results/split_fibre_17796_inner19_night08_dec07_attempt1.json)

### 12 月 8 日 06:20 检查点

15164 阶乘积群内层指数 6 和 17796 阶内层指数 26 均用完 2300 秒，仍未判定。06:17 转入 17796 阶内层指数 38。完整覆盖仍为 42 个余类，尚缺 58 个有限基例，本轮 08:00 截止。 [15164 阶回执](results/split_fibre_15164_inner6_night08_dec07_attempt1.json) · [17796 阶回执](results/split_fibre_17796_inner26_night08_dec07_attempt1.json) · [归约总账](results/mod512_research_ledger.json)

### 12 月 8 日 07:16 检查点

17796 阶乘积群内层指数 38 于 06:56 用完 2300 秒，仍未判定。同队列已转入内层指数 39，后面是 23036 阶内层指数 13。本轮按北京时间 08:00 保存停跑检查点。完整覆盖仍为 42 个余类，尚缺 58 个有限基例。 [17796 阶回执](results/split_fibre_17796_inner38_night08_dec07_attempt1.json) · [归约总账](results/mod512_research_ledger.json)

### 12 月 8 日 08:00 停跑

守护器在北京时间 08:00 发出停止信号，08:00:04 确认没有在途批次。保留暂停标记，等用户明确恢复。凌晨 01:42 至 08:00 共 23 个批次用完预算，均仍未判定。双侧完整覆盖为 42 个余类，尚缺 58 个有限基例，最小缺口仍是 2876、3004 阶。 [归约总账](results/mod512_research_ledger.json)

17796 阶内层指数 39 用完 2300 秒。23036 阶的 $\mathbb Z_{13}\times\mathbb F_{443}$ 乘积群模型在内层指数 13 处停下，原预算为 2300 秒，复开时还可用 809 秒。 [17796 阶回执](results/split_fibre_17796_inner39_night08_dec07_attempt1.json) · [23036 阶分段回执](results/split_fibre_23036_inner13_night08_dec07_attempt1.json)

### 12 月 8 日 09:48 检查点

23036 阶在 09:34 按剩余 809 秒恢复。内层指数 13 用完本轮预算，状态仍为未判定。凌晨补充队列的计划批次已结清。双侧完整覆盖为 42 类，尚缺 58 个有限基例。 [23036 阶续跑回执](results/split_fibre_23036_inner13_night08_dec07_attempt2.json) · [归约总账](results/mod512_research_ledger.json)

### 12 月 8 日 10:20 检查点

本轮精确排除 2876 阶四行四列边框的两组轨道、3004 阶同一边框的一组乘积域轨道，以及 7916 阶八字指数 16 的四条平衡字范围。原阶对称会议核排除 67 组阿贝尔群，还有 9 组超过本次枚举上限。基例覆盖数不变。 [模型与复算回执](DAY_2026-12-08.md)

临时目录下继续使用 `morning-refinements-20261208` 和 `new-product-20261208` 两条队列的 `progress.jsonl`，分别保存 257 点八字和四行四列边框的进度。复用 `resume-morning-20261208` 的配额守护。 [归约总账](results/mod512_research_ledger.json)

### 12 月 8 日 10:44 检查点

257 点八字的指数 32 剩余参数均由整数半正定必要条件排除。2876 阶公开见证的行、列 Gram 给出内部替换块至少要改动 612 列及 612 行的下界。乘积域四字和两字 Legendre 两条匹配队列已跑完本轮清单，新增核验范围尚无见证。指数 64 的半正定检查和四行四列边框的后续批次在途。 [早间证明与回执](DAY_2026-12-08.md) · [归约总账](results/mod512_research_ledger.json)

### 12 月 8 日 10:56 检查点

指数 64 半正定初筛排除 9 组，9 组达到时限。反向分纤队列已开跑，2876、3004 阶各查 27 点外群的两种结构，内层取 $\mathbb F_{19}$ 的平方陪集。调度见系统临时目录 `moldet01-evening-20261206/new-conference-20261208/progress.jsonl`。完整覆盖仍为 42 类，尚缺 58 个有限基例。 [反向分纤核验](DAY_2026-12-08.md#27-点外层与-19-点内层) · [归约总账](results/mod512_research_ledger.json)

### 12 月 8 日 11:07 额度暂停

守护器已保留五个在途批次及其剩余预算。四个反向分纤批次余 66、74、71、74 秒，11548 阶边框批次余 238 秒。四组指数 64 的六平衡字追加投影均到时未判定。 [追加投影回执](results/octonion_257_psd_index64_refined_20261208.json)

### 12 月 8 日 12:13 检查点

五个批次在 11:20 按检查点中的秒数自动续跑。两个边框批次到 11:34 完成，反向分纤队列的十二组参数到 11:51 全部用完预算，状态均为未判定。两条队列均已结清。 [2876 阶续跑回执](results/split_fibre_2876_outer27_field19i2_dec07_attempt2.json) · [3004 阶续跑回执](results/split_fibre_3004_outer3x3x3_field19i2_dec07_attempt2.json) · [11548 阶续跑回执](results/bordered_cosets_11548_c6_f13i2_f37i2_dec07_attempt2.json)
