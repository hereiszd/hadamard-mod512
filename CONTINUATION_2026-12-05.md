# 模 512 Hadamard 矩阵续研记录

2026-12-05，北京时间。64 个模 512 余类中，已有 16 个完整覆盖。本轮把有限基例由 8,148 个减至 **4,829** 个，最大基例由 929,228 降至 **221,644**。其中 2,340 个仍缺模 512 见证。新增完成的余类为 12、132、420、484。所有低于 2876 的正四倍数阶均有覆盖，最小的三个缺口仍为 2876、2956、3004。 [归约总账](results/mod512_research_ledger.json) · [按阶数排序的基例表](results/gap_report.csv)

## 缩短有限归约

对 $N\equiv a\pmod{512}$，有 $b$ 个输入、宽度为 $d$ 的拼接从 $T=b(a-d)$ 开始递推。待核验基例是等差数列 $a,a+512,\ldots,T-512$。本轮对新输入逐项检查符号、零对角块、带符号置换块、斜对称性和整数 Gram 恒等式。 [拼接证明](RESEARCH_REPORT.md#拼接证明) · [Yum 的拼接与转置定理](https://github.com/syumdev/hadamard-mod256/blob/76f228771f04fbf4e9e55e0a1e58b6225d49d74f/paper/main.tex)

| 核验输入 | 效果 |
| --- | --- |
| 12 个宽度 1 输入，$b=204,220,268,276,292,300,372,388,412,452,484,996$ | 基例减至 5,572 个。对 $a=460$ 采用 $b=484$，其基例数由 1,815 降至 433，门槛为 222,156。 [整数核验](results/skew_couplings.json) |
| 66、86、118 阶对称会议矩阵 | 分别缩短 $a=388,508,444$ 的宽度 2 拼接，进一步减少 617 个基例。 [整数核验](results/conference_couplings.json) |
| 324、836 阶普通 Goethals–Seidel 序列的平移配对 | 两组分别给出 $b=162,418$ 的宽度 2 拼接，均适用于 $a=196$。取 $b=162$ 后门槛为 31,428，基例由 187 个降至 61 个。 [配对核验](results/paired_gs_couplings.json) |

对长 $m=b/2$ 的四条 GS 符号序列分别平移，再把原点规范为 $+1$。配对时找两条序列，使两条序列在 $x,-x$ 处的四个符号对每个 $x\ne0$ 相加为零。组装后按 $(i,-i)$ 对四个块内位置作配对，并用整数二阶变换取出 $P$。该过程重放了 14 组序列，接受上表列出的两组。 [配对脚本](tools/replay_paired_gs.py) · [Yum 的阵列变换](https://github.com/syumdev/hadamard-mod256/blob/76f228771f04fbf4e9e55e0a1e58b6225d49d74f/kit256/initial/mod128_weighted_core.py)

四次单位根矩阵可由 $z\mapsto\begin{pmatrix}\Re z&-\Im z\\\Im z&\Re z\end{pmatrix}$ 转成 $2\times2$ 带符号置换块。主对角线规范为 1 后，直接用普通四相位 Hadamard 矩阵所得 $P$ 满足 $PP^\mathsf T+P+P^\mathsf T=(b-1)I$。在当前模 512 拼接式中，剩余项为 $-a(P+P^\mathsf T)$。由于 $a\equiv4\pmod8$ 且 $P+P^\mathsf T$ 的元素绝对值至多 2，该项为零要求 $P+P^\mathsf T=0$。因此直接筛选四相位斜 Hermitian 会议矩阵。在 21 个可缩短门槛的 $b$ 上共完成 28 个循环核心轨道范围的枚举，均无匹配。14 阶 Paley 对照通过完整整数验证。涉及三个素因子的部分范围增加了单位群不变性，实际子群逐项列在回执。 [筛选脚本](tools/search_quaternary_conference.py) · [枚举回执](results/quaternary_conference_search.json)

普通证书方面，本轮重放了 148 份紧凑 GS 证书。Math74 图像逐行按位计算汉明距离，四个新增覆盖余类原先所缺的 13 个普通矩阵均已通过。普通 Hadamard 为方阵，整数行 Gram 等式推出整数列 Gram 等式。 [紧凑序列复算](results/classical_gs_replay.json) · [图像矩阵复算](results/small_exact_replay.json)

本轮新增 200 个 PNG 矩阵的复算，累计核验 336 个。一小时检查点仍有以下 10,001 以下的已知普通矩阵待复算，按阶数接续即可。9668、9708、9892、9956、9964、9972、9996。

## 2876 阶及相邻缺口

设群为外因子 $A$ 与内因子 $\mathbb F_q$ 的直积。固定内层零元、平方与非平方三类，允许每条字在各外层位置独立选择三类符号。内纤维可写为 $U_x+V_x\chi(y)+D_x\mathbf1_{y=0}$。两类非零内移位的相关分别为 $X(u)\pm Y(u)$。在 $|Y(u)|\le 2|A|t<256$ 时，两类相关的模 512 约束推出 $Y(u)=0$。零内移位与 $X(u)$ 的差为 $K(u)=\sum_i((D_i\star D_i)(u)+q(V_i\star V_i)(u))$，其中 $\star$ 表示周期相关。对 $u\ne0$ 有 $K(u)\equiv0\pmod{512}$。外群为奇数阶，且 $K(u)=K(-u)$，故 $\sum_u K(u)-K(0)\equiv0\pmod{1024}$。枚举单字的 $X(0)$、外层范数差和序列和的奇偶约束，共有 5 个范围被排除。其中 $(|A|,q,t)=(19,27,2)$ 有 637 种单字的矩组合，三个目标阶均无互补的两字组合。 [整数投影筛选](results/fibre_projection.json)

若每条字的 19 条内纤维共享同一周期自相关，内轴总相关就是 19 乘这 $t$ 条自相关的和。由于 $19^{-1}\equiv27\pmod{512}$，三个目标阶的秩 2 所需余数取最小绝对值代表为 $226,114,-158$，均超出 $[-54,54]$。秩 4 时分别为 $-232,168,-104$。前两项超出 $[-108,108]$。最后一项会迫使每个非零内移位的合并相关取 $-104$，跨 26 个非零移位求和再加零移位的 108 后得到负数，与总和等于纤维序列和的平方和矛盾。

| 范围 | 状态 |
| --- | --- |
| 2876 阶的 11 个替代群与符号范围，含 $\mathbb Z_{19}\times\mathbb Z_{27}$ 和 $\mathbb Z_{19}\times\mathbb Z_9\times\mathbb Z_3$ | 无匹配。含固定轨道范围和允许若干外层位置独立变化的范围。 [回执](results/alternative_groups_2876.json) |
| 群阶 129 和 257 的秩 8 对称序列组 | 12 个有限范围均无匹配。 [回执](results/octonion_correlation_search.json) |
| 2876 阶秩 4，固定一条常值字 | 外层反演对称的 360 秒搜索和无外层对称、固定最小外层范数的 420 秒搜索均返回 `UNKNOWN`。2620 阶对照在更新后的模型中可行，组装后的行、列非对角内积最大公因数均为 512。 [对称搜索](results/fibre_2876_reflection_uniform.json) · [自由外层搜索](results/fibre_2876_free_uniform_sector0.json) · [正对照](results/fibre_2620_positive_control.json) |

后续从 2876 阶秩 4 方程接续，分别释放常值字和平方类轨道内的符号约束。新证书需重建整阶矩阵并独立复算两侧 Gram。继续按原规则在每批开工前检查 5 小时和周额度，任一窗口余量低于 5% 时保存进度，恢复后续跑。 [计划与检查点](PLAN.md)
