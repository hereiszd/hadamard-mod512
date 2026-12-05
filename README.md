# 模 512 Hadamard 矩阵

对每个正的四倍数 $n$，研究目标是构造元素为 $\pm1$ 的 $n$ 阶方阵 $H$，满足双侧同余条件。

$$
HH^\mathsf T \equiv H^\mathsf T H \equiv nI \pmod{512}.
$$

目前已经覆盖 2876 以下的正四倍数阶。现有有限归约涉及 64 个余类及 4,629 个基例，16 个余类的有限基例已全部核实。最小的三个未决阶是 2876、2956、3004。各阶的状态可直接查总账，达到时限的搜索单独登记。 [归约总账](results/mod512_research_ledger.json) · [按阶数排序的基例表](results/gap_report.csv)

| 内容 | 记录 |
| --- | --- |
| 研究目标与下一批检查点 | [研究计划](PLAN.md) |
| 拼接归约、2676 阶双侧证书、2876 阶公开模 256 对照 | [初版阶段报告](RESEARCH_REPORT.md) |
| 新的斜输入、会议矩阵、序列配对及扩大搜索范围 | [12 月 5 日续研记录](CONTINUATION_2026-12-05.md) |
| 权重 3 扩张与 513 阶单点扩张的余类分类 | [12 月 6 日检查点](OVERNIGHT_2026-12-06.md) |

## 独立复算

在仓库根目录使用 Python 3.11 或更新版本。基本回执需 NumPy，图像证书另需 Pillow，约束搜索另需 OR-Tools。本项目使用 Python 3.14、NumPy 2.3、Pillow 12 和 OR-Tools 9.15 核验。以下命令重放紧凑证书、重新生成总账，并检查夜间结果。

~~~text
python -m pip install -r requirements.txt
python -B tools/replay_classical_gs.py
python -B tools/reduction.py
python -B tools/replay_weight_three.py
python -B tools/check_rank_one_513.py
python -B tools/verify_gram.py results/H2676.packed 2676 --output results/gram_2676.json
~~~

Math74 图像的来源和散列逐阶登记。可运行 `python -B tools/replay_small_exact.py --orders 9668 --output results/replayed_9668.json` 下载并复算指定图像，同时保留历史回执。 [图像矩阵复算](results/small_exact_replay.json) · [输入来源与许可](data/sources/README.md)

研究以 Kevin Yum 的模 256 公开构造为基线，并使用 Kline 的稀疏称重扩张。上游材料保留原有许可和署名。 [Yum 的固定版本](https://github.com/syumdev/hadamard-mod256/tree/76f228771f04fbf4e9e55e0a1e58b6225d49d74f) · [Kline v0.2.0](https://doi.org/10.5281/zenodo.24787793)
