# Two-sided Hadamard matrices modulo 512

[12 月 19 日公式勘误与复算](updates/2026-12-19.md) · [6852 阶双侧整数证书](results/schumer_real_20261219.json)

**Every positive order divisible by four admits a sign matrix satisfying both Gram congruences modulo 512.** This repository accompanies Yuyi Gu’s computer-assisted proof. The ordinary Hadamard conjecture remains open.

[Paper (PDF)](paper/zenodo/mod512.pdf) · [LaTeX](paper/zenodo/mod512.tex) · [Zenodo preprint](https://doi.org/10.5281/zenodo.24886262) · [Reproduction guide](REPRODUCING.md) · [Release files](https://github.com/hereiszd/hadamard-mod512/releases/tag/v0.1-draft)

## 结论与证据

对每个正四倍数阶 $n$，存在 $H\in\{1,-1\}^{n\times n}$，同时满足

$$
HH^{\mathsf T}\equiv nI\pmod{512},\qquad H^{\mathsf T}H\equiv nI\pmod{512}.
$$

当 $8\mid n$ 时，对 [Yum 的双侧模 256 结果](https://github.com/syumdev/hadamard-mod256/tree/76f228771f04fbf4e9e55e0a1e58b6225d49d74f)取二阶 Hadamard 张量积。其余阶数按 $n\equiv4\pmod8$ 分成 64 个模 512 余类。每类分别核查阈值以下的基例和阈值以上的覆盖。[完整证明与计算边界](updates/2026-12-18-all64.md)

| 2026 年 12 月 18 日核验结果 | 证据 |
| --- | --- |
| 64/64 个余类覆盖 | [归约总账](results/mod512_research_ledger.json) · [总审计](results/audit_20261218_all64.json) |
| 1422/1422 个有限基例 | [逐阶表](results/gap_report.csv) · [普通构造的定理依赖](results/ordinary_theorem_proofs.json) |
| 1517 个递推相位 | [周期与种子](results/finite_coverage_20261218.json) · [角块递推](results/corner_progressions.json) |
| 48 阶显式模构造 | [按阶数查看行列核验、构造推导和证书](CERTIFICATES.md) |

此前的 [1476 项清单](results/checkpoint_1476_20261218.csv)已全部覆盖，其中 54 项转作递推起点。现有 1422 项中，1310 项有普通 Hadamard 证据，112 项使用双侧模 512 证据。基例、相位和构造之间有重叠。

## 快速核验

从仓库根目录运行以下命令。只用 Python 标准库，无需联网。请保持断言开启。

~~~sh
python -B -S tools/verify_last_seven.py
~~~

程序重建 5276、6476、7148、8108、10748、13228、26612 阶的两种方向位串，核对 SHA-256 和内积分布。每侧对应 592,614,378 对不同向量，违反同余的对数应为零。也可单独下载[七阶核验包](results/last_seven_mod512_20261218.zip)。

复核全阶证明还需其余证书、递推和引用定理。[完整复算指南](REPRODUCING.md)说明依赖安装、349 个外部输入的恢复方式和预期结果。

## 研究资料

- [48 阶证书索引](CERTIFICATES.md)涵盖[循环四序列](updates/2026-12-17-cyclotomic.md)、[多组 Goethals–Seidel 构造](updates/2026-12-18-multigroup.md)及其他构造。5308 阶有[普通和模 512 两份证书](updates/2026-12-18-5308.md)。
- [研究记录目录](updates/README.md)收录按日简报、构造说明和有限搜索。[研究计划](PLAN.md)保留历史检查点，早期缺口数按当时的归约理解。
- [来源与许可](data/sources/README.md)列出上游资料与署名。[输入散列](data/sources/SHA256SUMS.txt)用于核对本地文件。第三方材料沿用各自的许可条件。

## Citation

Yuyi Gu. *Two-sided Hadamard matrices modulo 512 at every order divisible by four*. Research preprint, 18 December 2026. [doi:10.5281/zenodo.24886262](https://doi.org/10.5281/zenodo.24886262).

[12 月 6 日初稿](paper/hadamard-mod512.pdf)和[初稿源码](paper/hadamard-mod512.tex)仅供追溯。全阶结论及配套数据以 12 月 18 日版为准。
