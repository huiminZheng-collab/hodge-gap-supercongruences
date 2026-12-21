# 五处单轨道的消去与一般奇素数的整投影

**Anonymous research notes · 21 December 2026**

[单轨道主证明](single/README.md) · [删除数二](single/TWO.md) · [配对格和高阶转移](lattice/README.md) · [复审与修正](REVIEW.md) · [计算](replay.py) · [授时证据](timestamp/VERIFICATION.md) · [揭盲协议](AUTHORSHIP-PROTOCOL.md) · [权利说明](RIGHTS.md)

For complete primitive upper orbits at argument one and all lower parameters one, assume order at least five and the indicated geometric comparisons for an actual stable polarized extreme summand. If all upper denominators are prime to five and some upper entry differs from one half, the first positive Hodge grade of that summand is one. This combines two earlier packets with the single-orbit elimination proved here. For a single higher denominator and at least three deletions, the comparison at five suffices. A separate result on the paired lattice gives integrality for a family at all odd primes, with unbounded nullity of the first digit square. Neither statement disposes of arbitrary lists at arbitrary primes.

## 单轨道与合并推论

假设[局部几何框架](../hodge-gap-deletions-at-five-2026-12-21/framework.md)，特别是稳定极化端点因子和相反次数旗。若用多个素数，要求实际比较给出相同的霍奇次数。令 $O_m$ 表示 $(0,1)$ 内全部分母恰为 $m$ 的既约分数各一次。取 $+1$，下参数全一，完整上参数列表总阶 $d\ge5$，所有分母与五互素，**至少一个上参数不同于 $1/2$**。记 $a$ 为五处剩余零的上参数数。各轨道重数为任意非负整数。

| 大于五的不同分母个数 | 覆盖范围与依据 |
|---|---|
| 零 | [定理 A](../hodge-gap-deletions-at-five-2026-12-21/README.md) 的 $a=0$ |
| 一 | $a=1$ 同上，$a=2$ 用[完整周期](single/TWO.md)，$a\ge3$ 用[单轨道消去](single/README.md)，其中上界来自旧稿定理 B |
| 至少二 | [混合核定理](../hodge-gap-mixed-cores-at-five-2026-12-21/README.md) |

因此，若在 $\{5,7,11,13,23\}$ 中所需的良素数处有上述比较，则首个正霍奇次数 $r=1$。只有一个大于五的分母且 $a\ge3$ 时，只需五处。至少两个且 $a\ge6$ 时，前稿亦只用五处。此推论不涵盖纯半参数或含五倍分母的列表。它不从数字计算推出几何分解存在性。

## 整投影与非线性高阶项

以下各项按其各自的局部比较作出，**允许纯半参数**。

* [补空间定理](lattice/COMPLEMENT.md)对任意奇素数 $p$，在 $(p-1)p^e-1$ 个中心剩余、一对互补剩余和任意附加 $0,1$ 对上证明全格整投影，$e\ge1$。低方阵的精确亏秩可随素数无界。
* [分母公式](lattice/BRIDGE.md)把高阶交换和配对修正同时写在同一组实际标签上。[矩形秩判据](lattice/PIVOTS.md)及[任意阶支撑](lattice/BAND.md)适用于指定方阵奇异的情形。后者在 $p\ge5$ 时排除最小清分母后首秩一。
* [高阶差分与换基](lattice/CELLS.md)、[真实转移与正规形](lattice/TWIST.md)及[奇异首块](lattice/UNIFORM.md)处理重数变化和精确检验比例。通过必要条件的同余类不一定给出几何因子。

计算只依赖 Python 3.10 以上标准库。在本目录运行 `python -B replay.py`，或者在末尾加 `--list` 查看 18 个驱动。清单校验和数学重算是两个步骤。运行 `python -B verify_release.py` 独立检查匿名签名和作者承诺，所需的 cryptography 依赖及 OpenSSL 授时验证见[协议](AUTHORSHIP-PROTOCOL.md)。下载 ZIP 即可复算本包。指向旧稿的相对链接按同一仓库的 releases 目录解析。

有 AI 辅助的研究稿。经内部敌对审读与独立算法复算，未经外部同行评议或形式化核验。没有提交期刊。一般奇素数的整投影及一般霍奇间隙猜想仍未解决。
