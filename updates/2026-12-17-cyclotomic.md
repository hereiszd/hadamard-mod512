# 三个完整余类与循环四序列证书

本轮在项目内搜索得到 5308、9004、11548 阶的双侧模 512 矩阵。采用已有的 Goethals–Seidel 阵列和项目中已经核验的递推。新证书是下表给出的掩码和对应矩阵。本记录不主张这些阶数的普通整数正交，也不主张全球首创。

完整覆盖由 **44/64** 增至 **47/64**。[余类 300 单独入账时的审计](../results/audit_20261217_residue300.json) · [三个余类入账时的审计](../results/audit_20261217_three_classes.json)。前一次是 1646 个有限基例中缺 46 阶，后一次是 1623 个中缺 44 阶。分母降低是因为两类的有限前缀可以整体移去。后续增加的基例另计。

## 可独立重建的证书

| 阶数 | 素数 $p$ | 生成元 $g$ | 指数 $d$ | 四个十进制掩码，按阵列次序 | 非零位移自相关和 $c$ |
| ---: | ---: | ---: | ---: | --- | ---: |
| [5308](../results/cyclo_5308_verified_20261217.json) | 1327 | 3 | 26 | 91050884, 67010172, 53143758, 7841782 | 512 |
| [9004](../results/cyclo_9004_verified_20261217.json) | 2251 | 7 | 18 | 100612, 507594, 254472, 76270 | 1024 |
| [11548](../results/cyclo_11548_verified_20261217.json) | 2887 | 5 | 26 | 131408, 57304414, 42477568, 3371462 | 2560 |

置 $w_M(0)=1$。若 $x=g^k$，取掩码 $M$ 从最低位起、从 0 编号的第 $1+(k\bmod d)$ 位。该位为 1 时 $w_M(x)=-1$，否则为 1。下列 Python 代码只用标准库即可核对表中三组全部位移。

~~~python
for p,g,d,masks,c in [
    (1327,3,26,[91050884,67010172,53143758,7841782],512),
    (2251,7,18,[100612,507594,254472,76270],1024),
    (2887,5,26,[131408,57304414,42477568,3371462],2560),
]:
    assert (p-1)%d == 0 and c%512 == 0
    exps = {pow(g,k,p):1+k%d for k in range(p-1)}
    assert set(exps) == set(range(1,p))
    bits = [sum(1<<x for x,j in exps.items() if m>>j&1) for m in masks]
    for t in range(1,p):
        distance = 0
        for x in bits:
            y = ((x<<t) & ((1<<p)-1)) | (x>>(p-t))
            distance += (x^y).bit_count()
        assert 4*p-2*distance == c
~~~

写 $A,B,C,D$ 为四个循环矩阵，约定 $A_{ij}=w_1(j-i)$，其余类似。置 $R_{ij}=[i+j\equiv0\bmod p]$。使用

$$
H=\begin{pmatrix}
 A&-BR&-CR&-DR\\
 BR&A&-D^\mathsf TR&C^\mathsf TR\\
 CR&D^\mathsf TR&A&-B^\mathsf TR\\
 DR&-C^\mathsf TR&B^\mathsf TR&A
\end{pmatrix}.
$$

循环矩阵及其转置两两交换，且 $RU=U^\mathsf TR$。所以在 $HH^\mathsf T$ 和 $H^\mathsf TH$ 中，非对角块各自两两抵消，四个对角块各为四个循环自相关矩阵之和。通过上面的等式得到整数恒等式

$$
HH^\mathsf T=H^\mathsf TH=I_4\otimes\bigl((4p-c)I_p+cJ_p\bigr).
$$

[整阵核验程序](../tools/replay_cyclotomic_mod512.py)独立按幂表生成符号，构造矩阵，对行和列分别打包后计算全部内积。[总账中的另一种核对](../tools/certified_cyclotomic.py)用原有 GS 程序重建行列散列，并比较位移决定的内积分布。

| 阶数 | 行对数 | 列对数 | 行非零内积对数 | 列非零内积对数 | 两侧模 512 失败数 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 5308 | 14,084,778 | 14,084,778 | 3,519,204 | 3,519,204 | 0, 0 |
| 9004 | 40,531,506 | 40,531,506 | 10,129,500 | 10,129,500 | 0, 0 |
| 11548 | 66,672,378 | 66,672,378 | 16,663,764 | 16,663,764 | 0, 0 |

## 如何覆盖所有正阶数

**余类 300 和 284。** 用[四阶角引理](../DAY_2026-12-08.md#四阶角的直接扩阶)和[逐相位证书](../results/corner_progressions.json)。任取四行，规范第一行，另外三行的八种列型按三符号乘积分两组。由内积全为 512 的倍数，同组的列型计数模 128 相等。若每组都有一种缺失，则阶数是 128 的倍数，与所取余类矛盾。故可取四列并调号得到四阶 Hadamard 角。

对角块 $K$ 和外块 $B,C,D$，取 $P=I_4\otimes\mathbf1_f$，用 $X$ 替换角，外块换成 $PB,CP^\mathsf T,D$。下表替换块用乘积群的三个二次特征类别（零、平方、非平方，编号 0、1、2），取第一坐标类别的三倍加第二坐标类别作为掩码位号。将四条符号序列组装成同型 GS 阵列。

| 余类 | 纤维大小 $f$ | 替换掩码 | 步长 $4(f-1)$ | 相位数 | 原阈值 | 新阈值 |
| ---: | --- | --- | ---: | ---: | ---: | ---: |
| 300 | $7\cdot439=3073$ | 58, 58, 58, 510 | 12288 | 24 | 21804 | 300 |
| 284 | $67\cdot107=7169$ | 0, 58, 58, 154 | 28672 | 56 | 12060 | 284 |

[替换块核算](../tools/replay_conference_factors.py)分别查行、列。对角纤维非零位移余 $4-n$，异纤维余 0，常值作用相对角的改变量是 256 的倍数且除以 256 后各行列和为偶数。因此行侧 $PBB^\mathsf TP^\mathsf T$ 和列侧 $PC^\mathsf TCP^\mathsf T$ 分别消去对应非零位移，混合项仍为零，外块 Gram 的复制增量被 512 整除。扩张后仍可用四阶角引理。对余类 $a$，新的每个相位种子恰为 $a+512j$，其中 $0\le j<4(f-1)/512$，于是覆盖所有 $a+512k$，$k\ge0$。种子所需的普通存在定理参数保存在[普通定理依赖](../results/ordinary_theorem_proofs.json)。

**21292 阶。** 取 9004 阶矩阵的四个原点行列，零起编号为 0、2251、4502、6753。角已是指定形式。沿第一行替换方案一次即得 $9004+12288=21292$。替换序列和为 $(1,1,1,-3071)$，非零位移和为 1752 或 10968，均余 216。额外重建整阵，行列各 226,663,986 对，内积公因数各为 512。[程序](../tools/extend_9004_21292.py) · [整阵记录](../results/extend_9004_21292_20261217.json)

**余类 188。** [会议矩阵递推](../results/conference_progressions.json)周期 2048。四个相位起点为 2236、700、7356、5820，阈值 $7356-2048+512=5820$。阈值以下为 $188+512j$，$0\le j\le10$。前十阶都有整数证据，末项 5308 用本轮证书。参见[基例表](../results/gap_report.csv)及[会议递推复核](../tools/replay_conference_progressions.py)。

## 检索及重放

[检索程序](../tools/cyclotomic_four.py) · [分桶配对](../tools/CosetFour.cs)。令 $d=2L$，$h=(p-1)/d$ 为奇数。负号集合 $D_i$ 占 $m_i$ 个非零乘法陪集。令 $v_i(t)=|D_i\cap(D_i+t)|-m_ih$。目标是 $p+\sum_i v_i(t)\equiv0\bmod128$。取反位移不改变自相关，故有 $L$ 个代表位移。对这些代表求和得到
$$
S=Lp-\tfrac12\sum_i m_i(p-m_i h).
$$
先要求 $128\mid S$，优先检查 $128L\mid S$ 的组合，以便所有位移可以有同一整数值。按共同乘法旋转固定一条序列，只配对前 $L-1$ 个位移，最后一个由 $S$ 决定。以两个线性组合分桶，桶内比对所有保留的位移坐标，命中后直接复核所有原位移。排序使用的方差估计只影响检索先后。

正例只需复核显式掩码。5308 对部分重量抽取了 50,000 个旋转代表，三次检索都在找到解时停止。记录中 FOUND 行的 start、end 表示该次调用的范围，未断言遍历后续分桶。检索记录见 [5308](../results/cyclo_5308_i26_20261217.jsonl)、[9004](../results/cyclo_9004_i18_20261217.jsonl)、[11548](../results/cyclo_11548_i26_20261217.jsonl)。早期分层提升抽样不参与三份新证明。

在仓库根目录、装有 requirements.txt 所列依赖的环境里复核。逐对复核耗时较长。加 --packed 文件名可另存紧凑的矩阵。

~~~powershell
python -B tools/replay_cyclotomic_mod512.py results/cyclo_5308_i26_20261217.jsonl results/cyclo_5308_verified_20261217.json
python -B tools/replay_cyclotomic_mod512.py results/cyclo_9004_i18_20261217.jsonl results/cyclo_9004_verified_20261217.json
python -B tools/replay_cyclotomic_mod512.py results/cyclo_11548_i26_20261217.jsonl results/cyclo_11548_verified_20261217.json
python -B tools/extend_9004_21292.py
python -B tools/audit_research.py
~~~
