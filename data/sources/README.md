# 研究输入

- yum/ 中的研究数据来自 Kevin Yum 的模 256 项目，固定提交 76f228771f04fbf4e9e55e0a1e58b6225d49d74f。results.jsonl 为公开核验报告，words/ 来自 lean/data/words/，patch_candidates.json 和 dyadic_verified.json 来自 kit256/r6/，cp_11516.json 来自 m256/infl_export/。论文和数据的许可见上游说明。 [固定提交](https://github.com/syumdev/hadamard-mod256/tree/76f228771f04fbf4e9e55e0a1e58b6225d49d74f)
- math74/ 保存本轮实际复算的原始矩阵 PNG。来源 URL、原始文件散列和矩阵散列登记在 [普通矩阵复算](../../results/small_exact_replay.json) 和 [对照结果](../../results/controls.json) 中。2876、2956 阶的组环文本按原字节压缩，解压后的散列记录在两阶双侧回执中。 [Math74 矩阵目录](https://www.math74.com/Hadamard/) · [2876 阶回执](../../results/math74_2876_exact_20261211.json) · [2956 阶回执](../../results/math74_2956_exact_20261211.json)
- yum/classical_gs/ 保存上述固定提交的普通 Goethals–Seidel 紧凑序列。用整数周期自相关重放，部分输入经平移后额外用于宽度 2 拼接。 [普通序列核验](../../results/classical_gs_replay.json) · [配对核验](../../results/paired_gs_couplings.json)
- skew/ 保存斜 Hadamard 的符号序列和构造参数。每份输入记录出处，`LICENSE` 来自 996 阶公开证书所在仓库。 [斜拼接输入核验](../../results/skew_couplings.json)
- conference/ 保存会议矩阵的边轨道代表、符号掩码或上三角压缩矩阵。数据分别取自 Gritsenko 图的 Sage 实现、Verma 的 86 阶构造，以及 940 阶 propus 证书。 [会议矩阵输入核验](../../results/conference_couplings.json)
- hanson/H_2396.txt.gz 为 Robert John Hanson 发布的数据，由相邻项目的公开归档取得。同步保留数据许可。 [Zenodo 发布记录](https://doi.org/10.5281/zenodo.24761030)
- hanson/VERIFIED_2396_SOLUTION.json 为 Robert John Hanson 发布的 2396 阶主证书原件，按 CC BY 4.0 许可保留。 [证书与许可](https://github.com/roberthansonco/hadamard-2396#files)
- matveev5036/ 保存 Yuriy Matveev 发布的 [Hadamard Matrix of Order 5036](https://doi.org/10.5281/zenodo.25303706) 中的原始 NPZ 和 README，未改动。许可为 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。[双侧复算](../../results/matveev_5036_exact_20261217.json)
- matveev5308/ 保存 Yuriy Matveev 发布的 [Verified Normalized Hadamard Matrix of Order 5308, v1](https://doi.org/10.6084/m9.figshare.35366776.v1) 中的原始 NPZ 和 README，未改动。[DataCite 登记](https://api.datacite.org/dois/10.6084/m9.figshare.35366776.v1)列出 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 许可和 SHA-256。[独立核验](../../results/matveev_5308_exact_20261218.json)
- wide_borders.json 抄录表 A2 的 1388、1436、1916 阶构造参数。来源按 CC0 1.0 发布，原始 TeX 散列随数据保存。 [公开构造与许可](https://hexagonmath.org/2611.00637v1)
- gsi/ 保存 Kishan Kumar 的 GSI 档案中的紧凑证书、周期 T 矩阵和斜种子。数据固定在同一提交，原许可与 `skew/LICENSE` 相同。 [固定提交](https://github.com/vatskishan03/Hadamard/tree/d885022144ba6bf4efa8315e14871a3736947527) · [矩阵复算](../../results/gsi_exact_replay.json) · [结构化输入复算](../../results/gsi_ingredients_replay.json)

研究输入文件的散列见 [SHA256SUMS.txt](SHA256SUMS.txt)。Math74 图像可按复算回执内的 URL 取得。Hanson 的压缩矩阵按发布版原样保存，适用 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。
