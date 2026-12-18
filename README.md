# 模 512 Hadamard 矩阵

对每个正的四倍数 $n$，研究目标是构造元素为 $\pm1$ 的 $n$ 阶方阵 $H$，满足双侧同余条件。

$$
HH^\mathsf T \equiv H^\mathsf T H \equiv nI \pmod{512}.
$$

**64/64 个余类全部覆盖，有限基例 1422/1422，未决阶数为零。** 2026 年 12 月 18 日的全账审计与逐相位检查均通过。按此前清单复核为 1476/1476，其中 54 项已转入递推起点。结合 Yum 的双侧模 256 定理和二阶张量构造，覆盖每个正四倍数阶的双侧模 512 条件。普通 Hadamard 猜想不在这个结论内。

[证明和复算说明](updates/2026-12-18-all64.md) · [最终审计](results/audit_20261218_all64.json) · [1517 个相位](results/finite_coverage_20261218.json) · [原表对照](results/checkpoint_1476_20261218.csv) · [最后七阶独立核验包](results/last_seven_mod512_20261218.zip)

[12 月 18 日简报](updates/2026-12-18.md) · [5308 阶双证书](updates/2026-12-18-5308.md) · [多组构造](updates/2026-12-18-multigroup.md)

完整复算前用 Python 3.14 和 NumPy、Pillow、OR-Tools，运行 `python -B tools/restore_math74.py --download` 按[公开清单](results/math74_external_20261218.json)恢复 349 个外部输入。已有离线副本时可改用 `--from-dir` 加目录。按[复算说明](updates/2026-12-18-all64.md)核对双侧证书和递推。

[角块递推](results/corner_progressions.json) · [标记扩阶](results/marked_progressions.json) · [会议矩阵证书](results/conference_patches.json) · [直接扩阶](results/direct_inflation_witnesses.json) · [13604 阶证书](results/realified_inflation_witnesses.json) · [归约总账](results/mod512_research_ledger.json) · [基例表](results/gap_report.csv)

研究记录计划每天北京时间 22:00 更新。

| 内容 | 记录 |
| --- | --- |
| 每日研究简报 | [12 月 18 日](updates/2026-12-18.md) · [12 月 17 日](updates/2026-12-17.md) · [12 月 16 日补发](updates/2026-12-16.md) · [2026 年 12 月 15 日](updates/2026-12-15.md) · [2026 年 12 月 14 日](updates/2026-12-14.md) · [2026 年 12 月 13 日](updates/2026-12-13.md) · [12 月 11 日](updates/2026-12-11.md) · [12 月 10 日](updates/2026-12-10.md) · [12 月 8 日](updates/2026-12-08.md) · [12 月 7 日](updates/2026-12-07.md) · [12 月 6 日](updates/2026-12-06.md) |
| 研究目标与下一批检查点 | [研究计划](PLAN.md) |
| 拼接归约、2676 阶双侧证书、2876 阶公开模 256 对照 | [初版阶段报告](RESEARCH_REPORT.md) |
| 新的斜输入、会议矩阵、序列配对及扩大搜索范围 | [12 月 5 日续研记录](CONTINUATION_2026-12-05.md) |
| 称重扩张、单点扩张分类和普通构造复算 | [12 月 6 日检查点](OVERNIGHT_2026-12-06.md) |
| 十一位置模板与 T 矩阵构造 | [12 月 6 日日间记录](DAY_2026-12-06.md) |
| 陪集细分、字和条件与新递推阈值 | [12 月 8 日记录](DAY_2026-12-08.md) |
| 论文初稿 | [PDF](paper/hadamard-mod512.pdf) · [LaTeX 源稿](paper/hadamard-mod512.tex) |

## 独立复算

在仓库根目录使用 Python 3.11 或更新版本。基本回执需 NumPy，图像证书另需 Pillow，约束搜索与分纤复算脚本使用 OR-Tools。本项目使用 Python 3.14、NumPy 2.3、Pillow 12 和 OR-Tools 9.15 核验。以下命令中 Hanson 和 Verma 两项需联网读取作者的固定版本。仅复核本期可用[简报中的六步流程](updates/2026-12-14.md)。

~~~text
python -m pip install -r requirements.txt
python -B tools/replay_classical_gs.py
python -B tools/replay_additional_exact.py
python -B tools/replay_math74_ingredients.py
python -B tools/replay_weight_three.py
python -B tools/replay_marked_progressions.py --replay
python -B tools/check_rank_one_513.py
python -B tools/verify_gram.py results/H2676.packed 2676 --output results/gram_2676.json
python -B tools/search_product_fibres.py --replay results/split_fibre_4676_unsplit.json
python -B tools/search_product_fibres.py --replay results/split_fibre_4460_template.json
python -B tools/search_product_fibres.py --replay results/split_fibre_7924_match_n8_l5.json
python -B tools/search_product_fibres.py --replay results/split_fibre_102348_match_n7_l2.json --correlations-only
python -B tools/search_product_fibres.py --replay results/split_fibre_14660_quadratic_q1.json --correlations-only
python -B tools/search_prime_cosets.py --verify-matrices --orders 2956 --output results/prime_coset_sparse.json
python -B tools/search_product_templates.py --replay
python -B tools/replay_modular_cw.py --output results/modular_cw_1548_control.json
python -B tools/replay_hanson_exact.py
python -B tools/replay_verma_nine.py
python -B tools/reduction.py
python -B tools/screen_hanson_projections.py
python -B tools/screen_gap_splices_512.py --replay results/gap_splices_20261214.json
python -B tools/audit_research.py
~~~

Math74 图像的来源和散列逐阶登记。可运行 `python -B tools/replay_small_exact.py --orders 9668 --output results/replayed_9668.json` 下载并复算指定图像，同时保留历史回执。 [图像矩阵复算](results/small_exact_replay.json) · [输入来源与许可](data/sources/README.md)

研究以 Kevin Yum 的模 256 公开构造为基线，并使用 Kline 的稀疏称重扩张。上游材料保留原有许可和署名。 [Yum 的固定版本](https://github.com/syumdev/hadamard-mod256/tree/76f228771f04fbf4e9e55e0a1e58b6225d49d74f) · [Kline v0.2.0](https://doi.org/10.5281/zenodo.24787793)
