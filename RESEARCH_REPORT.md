# 模 512 Hadamard 矩阵阶段报告

2026-12-05，北京时间

以下为初版归约。当前总账和本轮核验见 [一小时续研记录](CONTINUATION_2026-12-05.md)。

## 归约与基例

当前归约包含 64 个模 512 余类和 8,148 个有限基例，最大基例为 929,228。每类保留至多五个候选，来源为 Yum 的 32 个显式 coupling，以及每种拼接宽度的前五个可用 Paley 素数幂。32 个上游 coupling 均已复算整数恒等式。同一余类的候选基例是同一等差数列的前缀，较短的前缀需要补齐的基例数至多与较长的相同。 [归约总账](results/mod512_research_ledger.json) · [Yum 的论文](https://github.com/syumdev/hadamard-mod256/blob/76f228771f04fbf4e9e55e0a1e58b6225d49d74f/paper/main.tex)

| 基例状态 | 数量 |
| --- | ---: |
| 由 Paley 定理和素数幂核算证明普通 Hadamard 存在 | 2,952 |
| 本地复算的普通 Hadamard 矩阵 | 139 |
| 本地复算的双侧模 512 证书 | 24 |
| 已有普通构造记录，待本地复算 | 428 |
| 当前总账缺少模 512 见证 | 4,605 |

12 个余类的全部基例已证明或复算。它们是 \(4,20,28,44,52,60,84,108,116,124,172,412\)。低于 2876 的 327 个基例已全部核实，其中 188 个由 Paley 定理给出，139 个通过矩阵复算。归纳覆盖所有 \(n<2876\) 且 \(n\equiv4\pmod 8\) 的阶。若再使用 Yum 的双侧模 256 全阶结果，Sylvester 倍增覆盖其余 \(8\mid n\) 的阶。总账中最小的三个缺口依次是 2876、2956、3004。 [按阶数排序的基例表](results/gap_report.csv) · [普通矩阵复算](results/small_exact_replay.json)

| 阶数 | 核算结果 | 证据 |
| --- | --- | --- |
| 2396 | 行、列非对角内积均为零 | [Hanson 发布记录](https://doi.org/10.5281/zenodo.24761030) · [本地复算](results/controls.json) |
| 2676 | 一个 1652 阶和九个 116 阶输入拼接，两侧内积最大公因数均为 512 | [拼接记录](results/controls.json) · [完整整数 Gram](results/gram_2676.json) |
| 2876 | Yum 构造的两侧内积最大公因数均为 256，每侧有 525,312 个行对或列对未通过模 512 | [原构造复算](results/search_2876.json) · [完整整数 Gram](results/gram_2876.json) |
| 3004 | 重建的 Yum 秩 8 构造两侧内积最大公因数均为 256 | [重建记录](results/search_3004.json) |

Yum 的 1,003 个原始基例已登记。其中公开结果报告双侧模 512 的 24 个证书均已本地复算。17 个按循环或多群 Goethals–Seidel 的移位与群间条件核验。其余七个逐项复算秩 2/4、带边框或秩 8 膨胀条件。 [序列复算](results/yum_gs_replay.json) · [膨胀与边框复算](results/yum_inflation_replay.json)

## 拼接证明

记 \(M=512\)。对 \(d\in\{1,2\}\)，将输入 \(H_i\) 的左上角规范化为阶 \(d\) 的 Sylvester 矩阵 \(A_d\)。在所用余类中，\(M\nmid n_i\)。第一行和第一列规范化后，模正交性保证其余部分存在负号，可用包含该负号的行和列选出 \(2\times2\) 角块。写 \(H_i=\left(\begin{smallmatrix}A_d&B_i\\ C_i&D_i\end{smallmatrix}\right)\)，令 \(E_i=C_iA_d/d\)。\(E_i\) 的每行是带符号的标准基向量。

设 \(P\) 的对角块为零，非对角块为带符号置换矩阵，并且 \(P^\mathsf T=-P\)、\(PP^\mathsf T=(b-1)I\)。组装矩阵的对角块为 \(D_i\)，非对角第 \((i,j)\) 块为 \(E_iP_{ij}B_j\)。其阶数 \(N=\sum_i(n_i-d)\)。由输入的行 Gram 条件，输出的对角 Gram 块同余于 \(n_i I+(N-n_i)E_iE_i^\mathsf T\)。当每个 \(n_i\equiv N\) 时，非对角块中相邻项由 \(P^\mathsf T=-P\) 抵消，余项由 \(PP^\mathsf T\) 的非对角块为零消去。对转置输入，用 \(U=I_b\otimes A_d\) 和 \(UP^\mathsf T U/d\) 得到输出的转置。\(d=2\) 时共轭 \(A_d X A_d/d\) 保持带符号置换矩阵，因此双侧性可以沿同一递推传递。 [核心拼接与转置定理](https://github.com/syumdev/hadamard-mod256/blob/76f228771f04fbf4e9e55e0a1e58b6225d49d74f/paper/main.tex)

对余类 \(a\)，取 \(T=b(a-d)\equiv a\pmod M\)，且 \(T>a\)。阶数 \(n\ge T\) 可由一个阶数 \(n-(T-a)\) 的输入与 \(b-1\) 个阶数 \(a\) 的输入构造。它们同余于输出阶数。强归纳只需要 \(a,a+512,\ldots,T-512\) 的有限前缀。对 \(a=4\)，直接取 \(J-2I\)，其 Gram 为 \(4I+(n-4)J\)。 [64 类参数](results/mod512_research_ledger.json)

## 大阶阈值

将 \(M=512\) 代入 Kline v0.2.0 附录 A，取权重 1 和 \(q=3\)，按模 2048 的 256 个奇四分之一阶余类复算整数参数。最大充分阈值为 \(455\,185\,071\,878\,921\,268\)。这一核算使用附录的标记构造，并保留了每类的种子及递推增量。 [Kline v0.2.0](https://doi.org/10.5281/zenodo.24787793) · [逐类整数核算](results/kline_mod512_thresholds.json)

单点膨胀给出更小的显式阈值。设 \(p,q\) 是 \(3\bmod4\) 的素数。记 \(C_r\) 为二次特征矩阵，满足 \(C_r^\mathsf T=-C_r\)、\(C_rJ_r=J_rC_r=0\)、\(C_rC_r^\mathsf T=rI_r-J_r\)。置

$$
W=I_{pq}+C_q\otimes J_p+I_q\otimes C_p .
$$

\(W\) 的条目为符号，行列和均为 1。交叉积为零，两侧 Gram 均为

$$
(p+1)I_{pq}+(pq-1)I_q\otimes J_p-pJ_{pq}.
$$

若 \(pq\equiv1\pmod{512}\)，用 \(W\) 替换阶数 \(s\equiv p+1\pmod{512}\) 的双侧矩阵中的一个规范化单点，并复制相邻的行列，得到阶数 \(s+pq-1\) 的双侧矩阵。新矩阵仍可选一个单点继续膨胀。

对每个余类 \(a\equiv4\pmod8\)，用 \(p\equiv a-1\pmod{512}\) 的 Paley 种子 \(p+1\)。程序从前五个可用 \(p\) 中选阈值最低者，并选取两个满足 \(q_i\equiv p^{-1}\pmod{512}\) 的素数，使 \(u_i=(pq_i-1)/512\) 互素。两个增量的 Frobenius 界给出阈值 \(p+1+512(u_1-1)(u_2-1)\)。\(a=4\) 使用直接构造。64 类的最大阈值为 \(398\,669\,966\,164\)，高于本表的基例范围。 [单点膨胀参数](results/kline_mod512_thresholds.json) · [2052 阶对照](results/one_cell_2052.json)

## 最小缺口的搜索

对秩 2/4 膨胀，设群阶 \(p\equiv1\pmod{256}\)，种子阶为 \(s\)，秩为 \(t\)。若每条序列的和 \(S_i\equiv1\pmod{256}\)，且 \(S_i\equiv257\pmod{512}\) 的条数为偶数，则 Goethals–Seidel 的常值作用与角块之差是 \(256\Delta\)，其中 \(\Delta\) 的行和与列和为偶数。边框的条目为奇数，故乘积中这一项消失。\(p-1\) 为 256 的倍数，偶数长度的边框内积保证剩余的复制条件。在此条件下，逐移位检查合并自相关 \(\sum_i\operatorname{PAF}(w_i,u)\equiv t-s\pmod{512}\)。

| \(p\) | 搜索的群及轨道 |
| ---: | --- |
| 257 | \(\mathbb F_{257}\) 的乘法子群指数 2、4、8、16 |
| 513 | \(\mathbb F_{19}\times\mathbb F_{27}\)。第一因子指数 2、3、6，第二因子为平方类 |
| 769 | \(\mathbb F_{769}\) 的乘法子群指数 2、4、8、12、16 |
| 1025 | \(\mathbb F_{25}\times\mathbb F_{41}\)。第一因子为平方类，第二因子指数 2、4 |
| 1281 | \(\mathbb F_3\times\mathbb F_7\times\mathbb F_{61}\)。前两因子为平方类，第三因子只区分零和非零 |

对 \(p=257,513\) 检查秩 2 和秩 4。在 \(s\ge4\)、\(p\equiv1\pmod{256}\)、\(p>1\) 的限制下，其余三个群阶只允许秩 2。2876 的 23 个参数范围和 2956 的 22 个参数范围均无匹配。Yum 的 2876 原掩码族在原行和条件下有 \(26^4=456\,976\) 个有序四元组。公开构造在非零移位上取 968 或 1992，两者的模 512 余数均为 456，目标余数为 200。 [2876 搜索](results/search_2876.json) · [2956 搜索](results/search_2956.json)

3004 的公开秩 8 公式使用 \(s=1980\) 和群 \(\mathbb F_3\times\mathbb F_{43}\)，合并相关为 \(4\operatorname{PAF}_W+3\operatorname{PAF}_V+\operatorname{PAF}_Z\)。原九类掩码中，\(W\) 有 512 种，要求 \(V,Z\) 沿群反演对称后各有 32 种。524,288 个有序三元组中通过模 512 自相关的数量为零。群阶 257、乘法子群指数 2、4、8 的秩 8 构造也已检查，三个目标阶数均无匹配。 [秩 8 重建和搜索](results/search_3004.json)

## 重放

使用 Python 3.14、NumPy 2.3.4 和 Pillow 12.0.0，从项目根目录运行。输入来源见 [来源清单](data/sources/README.md) 和 [SHA-256 清单](data/sources/SHA256SUMS.txt)。

~~~powershell
py -B tools/build_controls.py
py -B tools/verify_gram.py results/H2676.packed 2676 --output results/gram_2676.json
py -B tools/verify_gram.py data/sources/yum/M256_2876.packed 2876 --output results/gram_2876.json
py -B tools/replay_gs.py
py -B tools/replay_patches.py
py -B tools/reduction.py
py -B tools/replay_small_exact.py --below 2876
py -B tools/kline_threshold.py
py -B tools/search_2876.py
py -B tools/search_2876.py --order 2956
py -B tools/search_3004.py
py -B tools/reduction.py
~~~
