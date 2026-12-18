# 48 阶双侧模 512 证书

[项目首页](README.md) · [复算指南](REPRODUCING.md) · [全阶证明](updates/2026-12-18-all64.md)

点击阶数查看原始回执。每份回执在 full_matrix 下分别记录行、列的位串散列和内积分布。表中每侧的对数均为 $n(n-1)/2$，最大公因数取自该侧全部非对角内积。两列均为 512 的倍数，且对角内积均为 $n$。

这些是 2026 年 12 月 17 至 18 日的显式模构造。有的用作递推起点，有的提供备用证书，不能把 48 加到有限基例总数上。5308 阶的普通矩阵与这里的模证书请见[双证书对照](updates/2026-12-18-5308.md)。

| 阶数与回执 | 模 512 余类 | 每侧向量对数 | 行内积 gcd | 列内积 gcd | 构造 |
| ---: | ---: | ---: | ---: | ---: | --- |
| [3452](results/border_3452_verified_20261217.json) | 380 | 5,956,426 | 512 | 512 | [推导](updates/2026-12-17-380.md) |
| [4076](results/multigroup_4076_verified_20261218.json) | 492 | 8,304,850 | 512 | 512 | [推导](updates/2026-12-18-multigroup.md) |
| [4348](results/walsh_4348_verified_20261218.json) | 252 | 9,450,378 | 512 | 512 | [推导](updates/2026-12-18-252.md) |
| [5276](results/multigroup_5276_verified_20261218.json) | 156 | 13,915,450 | 512 | 512 | [推导](updates/2026-12-18-all64.md) |
| [5308](results/cyclo_5308_verified_20261217.json) | 188 | 14,084,778 | 512 | 512 | [推导](updates/2026-12-17-cyclotomic.md) |
| [5948](results/border_5948_verified_20261218.json) | 316 | 17,686,378 | 1536 | 1536 | [推导](updates/2026-12-18-5948.md) |
| [6476](results/multigroup_6476_verified_20261218.json) | 332 | 20,966,050 | 512 | 512 | [推导](updates/2026-12-18-all64.md) |
| [6652](results/border_6652_verified_20261218.json) | 508 | 22,121,226 | 1024 | 1024 | [推导](updates/2026-12-18-six.md) |
| [6988](results/multigroup_6988_verified_20261218.json) | 332 | 24,412,578 | 512 | 512 | [推导](updates/2026-12-18-multigroup.md) |
| [7148](results/cyclo_7148_verified_20261218.json) | 492 | 25,543,378 | 1536 | 1536 | [推导](updates/2026-12-18-all64.md) |
| [7484](results/cyclo_7484_verified_20261218.json) | 316 | 28,001,386 | 1024 | 1024 | [推导](updates/2026-12-18-7484.md) |
| [7628](results/multigroup_7628_verified_20261218.json) | 460 | 29,089,378 | 512 | 512 | [推导](updates/2026-12-18-multigroup.md) |
| [7916](results/multigroup_7916_verified_20261218.json) | 236 | 31,327,570 | 512 | 512 | [推导](updates/2026-12-18-multigroup.md) |
| [7948](results/multigroup_7948_verified_20261218.json) | 268 | 31,581,378 | 512 | 512 | [推导](updates/2026-12-18-multigroup.md) |
| [8108](results/multigroup_8108_verified_20261218.json) | 428 | 32,865,778 | 512 | 512 | [推导](updates/2026-12-18-all64.md) |
| [8156](results/multigroup_8156_verified_20261218.json) | 476 | 33,256,090 | 512 | 512 | [推导](updates/2026-12-18-multigroup.md) |
| [8396](results/wide_six_8396_verified_20261218.json) | 204 | 35,242,210 | 512 | 512 | [推导](updates/2026-12-18-204.md) |
| [8684](results/short_legendre_8684_verified_20261218.json) | 492 | 37,701,586 | 8192 | 8192 | [推导](updates/2026-12-18-legendre.md) |
| [9004](results/cyclo_9004_verified_20261217.json) | 300 | 40,531,506 | 1024 | 1024 | [推导](updates/2026-12-17-cyclotomic.md) |
| [9532](results/multigroup_9532_verified_20261218.json) | 316 | 45,424,746 | 512 | 512 | [推导](updates/2026-12-18-multigroup.md) |
| [9596](results/cyclo_9596_verified_20261217.json) | 380 | 46,036,810 | 512 | 512 | [推导](updates/2026-12-17-380.md) |
| [9692](results/multigroup_9692_verified_20261218.json) | 476 | 46,962,586 | 512 | 512 | [推导](updates/2026-12-18-multigroup.md) |
| [10708](results/border_10708_verified_20261218.json) | 468 | 57,325,278 | 1536 | 1536 | [推导](updates/2026-12-18-468.md) |
| [10748](results/cyclo_10748_verified_20261218.json) | 508 | 57,754,378 | 1536 | 1536 | [推导](updates/2026-12-18-all64.md) |
| [11068](results/border_11068_verified_20261218.json) | 316 | 61,244,778 | 1024 | 1024 | [推导](updates/2026-12-18-six.md) |
| [11212](results/multigroup_11212_verified_20261218.json) | 460 | 62,848,866 | 512 | 512 | [推导](updates/2026-12-18-multigroup.md) |
| [11548](results/cyclo_11548_verified_20261217.json) | 284 | 66,672,378 | 2560 | 2560 | [推导](updates/2026-12-17-cyclotomic.md) |
| [11652](results/three_core_11652_verified_20261218.json) | 388 | 67,878,726 | 8192 | 8192 | [推导](updates/2026-12-18-388.md) |
| [11756](results/cyclo_11756_verified_20261217.json) | 492 | 69,095,890 | 2048 | 2048 | [推导](updates/2026-12-17-380.md) |
| [12756](results/three_core_12756_verified_20261218.json) | 468 | 81,351,390 | 1536 | 1536 | [推导](updates/2026-12-18-468.md) |
| [13228](results/multigroup_13228_verified_20261218.json) | 428 | 87,483,378 | 512 | 512 | [推导](updates/2026-12-18-all64.md) |
| [13236](results/three_core_13236_verified_20261218.json) | 436 | 87,589,230 | 9216 | 9216 | [推导](updates/2026-12-18-436.md) |
| [15164](results/extend_2876_15164_20261218.json) | 316 | 114,965,866 | 512 | 512 | [推导](updates/2026-12-18-316.md) |
| [15796](results/sparse_fibres_15796_verified_20261218.json) | 436 | 124,748,910 | 1024 | 1024 | [推导](updates/2026-12-18-legendre.md) |
| [17396](results/border_17396_verified_20261218.json) | 500 | 151,301,710 | 2048 | 2048 | [推导](updates/2026-12-18-17396-29692.md) |
| [17796](results/three_core_17796_verified_20261218.json) | 388 | 158,339,910 | 4608 | 4608 | [推导](updates/2026-12-18-388.md) |
| [18188](results/multigroup_18188_verified_20261218.json) | 268 | 165,392,578 | 512 | 512 | [推导](updates/2026-12-18-multigroup.md) |
| [19956](results/three_core_19956_verified_20261218.json) | 500 | 199,110,990 | 4608 | 4608 | [推导](updates/2026-12-18-388.md) |
| [20476](results/multigroup_20476_verified_20261218.json) | 508 | 209,623,050 | 512 | 512 | [推导](updates/2026-12-18-multigroup.md) |
| [20684](results/cyclo_20684_verified_20261217.json) | 204 | 213,903,586 | 2560 | 2560 | [推导](updates/2026-12-17-380.md) |
| [21292](results/extend_9004_21292_20261217.json) | 300 | 226,663,986 | 512 | 512 | [推导](updates/2026-12-17-cyclotomic.md) |
| [23036](results/short_legendre_23036_verified_20261218.json) | 508 | 265,317,130 | 22016 | 22016 | [推导](updates/2026-12-18-legendre.md) |
| [23516](results/multigroup_23516_verified_20261218.json) | 476 | 276,489,370 | 512 | 512 | [推导](updates/2026-12-18-multigroup.md) |
| [25076](results/multigroup_25076_verified_20261218.json) | 500 | 314,390,350 | 512 | 512 | [推导](updates/2026-12-18-multigroup.md) |
| [26612](results/multigroup_26612_verified_20261218.json) | 500 | 354,085,966 | 512 | 512 | [推导](updates/2026-12-18-all64.md) |
| [27644](results/multigroup_27644_verified_20261218.json) | 508 | 382,081,546 | 512 | 512 | [推导](updates/2026-12-18-multigroup.md) |
| [28156](results/multigroup_28156_verified_20261218.json) | 508 | 396,366,090 | 512 | 512 | [推导](updates/2026-12-18-multigroup.md) |
| [29692](results/symmetric_fibres_29692_verified_20261218.json) | 508 | 440,792,586 | 10240 | 10240 | [推导](updates/2026-12-18-17396-29692.md) |
