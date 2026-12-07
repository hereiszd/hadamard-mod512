# 模 512 Hadamard 矩阵研究计划

首轮按四周安排。主目标是在每个正整数阶数 $4\mid n$ 上构造符号矩阵 $H$，使 $HH^\mathsf T\equiv nI\pmod{512}$。加强目标同时要求 $H^\mathsf T H\equiv nI\pmod{512}$。每份证书分别登记这两个条件。采用 Yum 的双侧模 256 结果时，张量乘二阶 Hadamard 矩阵覆盖 $8\mid n$。其余阶数分属 $a=4,12,\ldots,508$ 的 64 个模 512 余类。 [Yum 的论文和证书](https://github.com/syumdev/hadamard-mod256/tree/76f228771f04fbf4e9e55e0a1e58b6225d49d74f)

| 周次 | 工作 | 验收 |
| --- | --- | --- |
| 第 1 周 | 复核拼接、规范化和转置定理。给 64 个余类登记直接构造或经核算的 coupling，保留每类最多五个递推候选。特化 Kline v0.2.0 的附录，计算模 512 的分余类阈值。 | 归约总账含递推步长、基例范围和依赖。大阶阈值有整数参数与出处。 |
| 第 2 周 | 导入 Yum 的 1,003 个基例，并与普通 Hadamard 目录和本地证书求交。按候选须补的基例和核验成本择优。用独立整数核验重建 2676 阶拼接。 | 基例表可检索至阶数、证据来源和行列状态。2676 阶复算记录能独立重放。 |
| 第 3 周 | 在有限域加法群上重建 2876 阶公开模 256 证书，穷举原掩码族。按批试验新乘法子群轨道，以及其他种子与秩。遇到给定族的障碍后，按归约表转查其余小阶缺口。 | 保存新证书或可复算的排除结果。每项结果附群、种子、秩、轨道、检查式和枚举范围。 |
| 第 4 周 | 核验递推候选、已经纳入证明的基例及搜索记录。固化用于重建和独立核验的数据格式，整理最小未决阶数。 | 提交首轮报告、可重放记录和有明确证据状态的缺口表。 |

全阶结论要求核实所用递推和全部有限基例，或为每一余类提供其他完整的覆盖证明。Kline 的大阶阈值与 Yum 的有限归约并行核算，只有阈值以内外的证据可以衔接时才计入覆盖。 [Kline v0.2.0](https://doi.org/10.5281/zenodo.24787793)

## 用量与检查点

每批推进前读取 Codex 用量。5 小时或周窗口任一余量小于 5% 时暂停，保存最后完成的批次、待处理项和适用重置时间。在当前聊天等候额度恢复。重新查询确认两个窗口均至少剩余 5% 后，从同一检查点继续。该规则也用于后续接续本项目。

## 当前检查点

2026-12-07（北京时间）。64 个余类中已有 42 个完整覆盖。当前有限归约含 2,530 个基例，其中 58 个缺少模 512 见证。最小的两个未决阶数为 2876、3004。 [日间检查点](DAY_2026-12-06.md) · [归约总账](results/mod512_research_ledger.json) · [基例缺口表](results/gap_report.csv)

2876、3004 阶的局部替换块及陪集搜索保留各参数范围的回执。2956 阶由 $\mathbb F_{739}$ 的指数 18 陪集构造解决，补齐余类 396。14660 阶用 $\mathbb Z_5\times\mathbb F_{733}$ 的二次特征，补齐余类 324。 [2956 阶证书](results/prime_coset_witness_2956_18.json) · [14660 阶证书](results/split_fibre_14660_quadratic_q1.json) · [基例缺口表](results/gap_report.csv)

### 晚间搜索队列

本轮从北京时间 22:00 恢复。运行器与检查点在系统临时目录的 `moldet01-evening-20261206` 下，读取两条队列各自的 `progress.jsonl`。Gram 队列沿用指数 18、每条序列至多 6 个少数陪集、每批 520 秒的设定，已完成预算的批次跳过。若中途暂停，恢复时重跑该批次。混合拼接队列恢复时按最近检查点的剩余秒数分配求解时间。

两条晚间队列均已跑完计划预算。79852 阶已排除指数 18、每条序列至多 6 个少数陪集的范围，另外五阶达到时限。混合拼接的四组恢复批次均仍未判定。 [Gram 回执](results/prime_coset_gram.json) · [混合拼接记录](DAY_2026-12-06.md#22-点恢复搜索)

夜间续跑以 12 月 7 日 08:00 北京时间为截止。两条晚间队列结束后，由临时目录下的 `overnight-to-0800` 接续。优先处理 3004 阶指数 30、50 的固定支持大小，2876 阶的局部替换，以及 3004 阶在 $\mathbb F_5\times\mathbb F_7\times\mathbb F_{11}$ 上的部分 Paley II 陪集参数。具体参数和预算在该目录的 `manifest.json`，实际开跑与暂停记录在 `progress.jsonl`。

两阶混合角块拼接中，正自由块阶数共有 207 组算术相容参数。现有界排除 55 组，其中 12 组来自同号标记行的重数上界，另有 16 组来自 Krawtchouk 不等式。 [自由块初筛参数表](results/splice_remainder_bounds_all_feasible.json) · [夜间核验](OVERNIGHT_2026-12-07.md)

3004 阶指数 30 的 22 组支持大小中，5 组已完成精确排除。其中四组为本轮新增，四字非零移位的合并自相关均由整数 Gram 条件固定为 1536。 [双字精确回执](results/prime_coset_pair_3004_30_12_13_30_30.json) · [另三组精确回执](results/prime_coset_anchored_pair_3004_index30.json)

### 08 点检查点

2026-12-07 08:00（北京时间）停止夜间搜索。主队列完成 50 批，其中 1 批不可行、49 批达到时限。系统临时目录 `moldet01-evening-20261206/overnight-to-0800` 中的 `morning-pause.json` 汇总了已完成、已排除及待续批次，`progress.jsonl` 保留每次开跑的参数和用量记录。下一次接续时，先确认两窗口均至少剩余 5%，再按以下剩余预算恢复。 [夜间核验](OVERNIGHT_2026-12-07.md#0800-截止)

| 阶数 | 截止时的参数 | 剩余预算（秒） | 已保存回执 |
| ---: | --- | ---: | --- |
| 2876 | 秩 4，四条序列允许单点细分，自由外层，零移位范数 316 | 2209 | [局部替换](results/split_fibre_2876_free_w4_sector0_dec07_attempt1.json) |
| 3004 | 乘积群 $\mathbb F_5\times\mathbb F_7\times\mathbb F_{11}$ 的 Paley II 配对，陪集指数 $(1,3,5)$ | 1509 | [Paley II](results/paley_two_coset_3004_385_1_3_5_dec07_attempt1.json) |
| 21396 | $\mathbb Z_3\times\mathbb F_{1783}$，内层陪集指数 9 | 510 | [乘积群](results/split_fibre_21396_inner9_dec07_attempt1.json) |
| 22452 | $\mathbb Z_3\times\mathbb F_{1871}$，内层陪集指数 5 | 500 | [乘积群](results/split_fibre_22452_inner5_dec07_attempt1.json) |

08:00 时，双侧见证缺口仍为 407 个。 [归约总账](results/mod512_research_ledger.json)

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

暂停时，59316 阶内层指数 7、14 分别从剩余 880、1154 秒续跑。原清单只剩这两批。 [指数 7 检查点](results/split_fibre_59316_inner7_dec07_attempt1.json) · [指数 14 检查点](results/split_fibre_59316_inner14_dec07_attempt1.json)

续跑后继续按全覆盖检查点补缺。4348 阶在 257 点群上的秩 2 替换已由交集计数和 Hamming 距离排除。下一步查不同秩和群的构造，以及其余缺口可用的已核验扩阶种子。 [秩 2 排除](OVERNIGHT_2026-12-07.md#4348-阶的-257-点秩-2-替换)

### 17:39 恢复与新增覆盖

59316 阶内层陪集指数 7、14 分别按剩余 880、1154 秒恢复求解。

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

12 月 7 日 19:28（北京时间）暂停。19:31 核对时，三个求解批次均已退出并保存剩余预算。

| 阶数 | 在途参数 | 剩余预算（秒） | 检查点 |
| ---: | --- | ---: | --- |
| 4348 | 129 点八字反演对称，指数 42 | 214 | `overnight-to-0800/conference-4348-p129.json` |
| 4348 | 257 点四字反演对称，指数 32 | 1071 | `overnight-to-0800/conference-4348-p257-index32.json` |
| 5892 | 秩 4 双点细分 | 655 | [暂停回执](results/split_fibre_5892_rank4_two_points_coverage_dec07_attempt1.json) |

运行参数修正后仍待完整预算的三批是 4348 阶秩 4 反演对称（1200 秒）、4348 阶秩 4 双点细分（2400 秒）和 5892 阶 Paley II 的 1153 点指数 16（900 秒）。另有四个候选递推阈值待双侧复算。完整覆盖为 36/64 个余类，仍缺 231 个有限基例。 [归约总账](results/mod512_research_ledger.json)

### 19:36 恢复与 19:56 检查点

应本次续跑请求，临时取消本地运行器的 5% 暂停条件。4348 阶两个会议矩阵批次分别续了 214 秒和 1071 秒，5892 阶秩 4 双点细分续了 655 秒。三批用完预算，仍未判定。5892 阶 Paley II 的 1153 点指数 16 已精确排除。4348 阶的秩 4 反演对称和双点细分仍按原队列记录。 [4348 阶会议矩阵回执](results/conference_4348_timed.json) · [5892 阶双点细分](results/split_fibre_5892_rank4_two_points_coverage_dec07_attempt2.json) · [5892 阶指数 16](results/paley_two_coset_5892_1153_16_coverage_dec07_attempt3.json)

原候选的四个会议矩阵递推阈值均已核实。八字对称阵列、扩域种子和乘积群替换补上 23 个基例。余类 300 和 316 的有限归约上端分别降为 47404 和 34108，余类 164、228、356 也得到更短的有限前缀。审计确认 36 个余类完整覆盖，3,100 个有限基例中尚缺 183 个。 [双侧回执](results/conference_patches.json) · [递推证书](results/conference_progressions.json) · [归约总账](results/mod512_research_ledger.json)

### 20:08 检查点

直接 Goethals–Seidel 扩阶得到 66 份双侧见证。复用扩阶角后再核实 7 个递推证书，其中余类 92 从本余类的最小正阶 92 开始完备，余类 404 的两个递推缺口 21396、24468 与直接构造的 12692 一并闭合。总账审计确认 38 个余类完整覆盖，2,813 个有限基例中尚缺 104 个。 [直接扩阶回执](results/direct_inflation_witnesses.json) · [重复扩阶证书](results/direct_inflation_progressions.json) · [归约总账](results/mod512_research_ledger.json)

余类 188、212、252、260、444 分别只缺 5308、44756、4348、5892、3004 阶。4348 阶秩 4 反演对称批次用完 1200 秒，仍未判定。秩 4 双点细分从 19:57 起使用 2400 秒。配对 Paley II 的乘积群筛选记录在系统临时目录 `overnight-to-0800/product-cosets-paired-paley-catalog.json`。 [4348 阶回执](results/split_fibre_4348_reflection_w4_coverage_dec07_attempt3.json)

### 20:44 检查点

余类 76、212、372 已完整覆盖。5708、11852 阶用 $\mathbb F_{19}\times\mathbb F_{27}$ 的 513 点扩阶，44756 阶从 $\mathbb F_{361}$ 的 Paley II 种子扩阶；28532 阶用 16244 阶普通种子，33652 阶从 9076 阶连续扩阶两次。再用八字阵列核验 24 个直接扩阶。余类 156、236、332、428、460 的归约阈值分别降到 7836、8428、7500、32172、24012。总账含 2,530 个有限基例，尚缺 61 个，41 个余类已完整覆盖。 [直接扩阶回执](results/direct_inflation_witnesses.json) · [重复扩阶证书](results/direct_inflation_progressions.json) · [归约总账](results/mod512_research_ledger.json)

4348 阶原队列已结清预算，秩 4 双点细分仍未判定。补跑 257 点会议矩阵模型，指数 2、4 已排除，指数 8、16 用完预算，仍未判定。5308 阶反演对称批次用完 1100 秒，继续跑双点细分。在首尾分别登记 5708 阶求解及独立构造，随后提前结束该批次并跳过 11852 阶。后续小阶批次在系统临时目录 `nearest-targets-20261207/progress.jsonl`。乘积群批次在 `product-directed-20261207/progress.jsonl`，三个超出原程序指数范围的批次改用专用运行器，见 `product-refined-20261207/progress.jsonl`。两个额度窗口均恢复到至少 5%，新队列按常规门槛运行。 [4348 阶双点细分](results/split_fibre_4348_rank4_two_points_coverage_dec07_attempt3.json) · [4348 阶会议矩阵各指数](results/conference_4348_timed.json) · [5308 阶反演对称](results/split_fibre_5308_reflected_w4_nearest_dec07_attempt1.json) · [小阶原群陪集回执](results/small_native_prime_cosets_20261207.json)

### 21 点前的核验

完整审计重放 171 份会议矩阵见证、107 份直接扩阶见证，并核对 666 份研究输入的散列值。把倍增条件在共轭类上求和，排除 5308 阶备选路线中任意 1629 阶群上的对称群展开会议核。此前忠实半直积 $C_{181}\rtimes C_9$ 的六个陪集范围也均已判为不可行。5308 阶的 513 点双点细分继续在原队列运行。 [倍增核验](results/conference_core_doubling_20261207.json) · [证明](OVERNIGHT_2026-12-07.md#对称群展开会议核的倍增条件)

### 21:07 的运行批次

2876、3004 阶的秩 4 替换允许分开 $\mathbb F_{27}$ 内的两对反向元素。先允许其中一至两条字使用第二对细分，再扩展到四条字，首批 2400 秒。运行日志在系统临时目录 `lowest-refined-20261207/progress.jsonl`。通过 `python -B tools/collect_local_searches.py` 汇入五个队列目录内已完成的回执。确认收录后重建总账并审计。 [四点细分程序](tools/search_refined_inflation.py) · [收录程序](tools/collect_local_searches.py)

### 21:36 检查点

对普通 Hadamard 种子使用会议矩阵替换块，分别复算行、列两侧，补齐 13604、32244 阶。25044 阶用四字阵列和 $\pm(2I-J)$ 子块补齐。余类 292 已完整覆盖，尚缺 58 个有限基例。11548 阶的已知 257 点会议替换块未满足普通种子的子块和条件。 [构造与证明](OVERNIGHT_2026-12-07.md#在普通-hadamard-种子上复用会议矩阵替换块) · [双侧证书](results/realified_inflation_witnesses.json)

5308 阶双点模型、5892 阶乘积群内层指数 35、13604 阶乘积群指数 2 均用完整批次的预算，求解状态为未判定。13604 阶另由上述构造闭合。5308 阶自由外层扇区 0 和 5892 阶内层指数 49 已按检查点接续。 [5308 阶回执](results/split_fibre_5308_two_points_nearest_dec07_attempt1.json) · [5892 阶指数 35](results/split_fibre_5892_inner35_refined_dec07_attempt1.json) · [13604 阶指数 2](results/split_fibre_13604_supports_inner2_directed_dec07_attempt1.json)
