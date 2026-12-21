# 五处真混合核的无界重数排除

**Anonymous research notes · 21 December 2026**

[选基与精度恢复](exchange/README.md) · [复审及修订](REVIEW.md) · [复算](replay.py) · [外部授时](timestamp/VERIFICATION.md) · [揭盲协议](AUTHORSHIP-PROTOCOL.md) · [使用说明](RIGHTS.md)

For complete primitive upper orbits at one with all lower parameters one and order at least five, assume the indicated good-prime comparisons and an actual stable polarized extreme summand. If at least two distinct upper denominators exceed five and all are prime to five, the first positive Hodge degree of that summand is one. All multiplicities are unbounded. Five alone suffices from six deletions onwards. The smaller cases can also require 11, 13 or 23. The second result, independent of these comparisons, recovers the feasible labels and exact common linear precision of a system of affine congruences over any $\mathbf Z_p$.

第 71 节（下文的分段证明）与第 72 节（选基与精度恢复）的逻辑相互独立。文中的第 69 节指[已归档的前次结果](../hodge-gap-deletions-at-five-2026-12-21/README.md)。本次使用 AI 辅助研究并经过内部交叉复审，尚无外部同行评审或形式化验证。不主张优先权。

## 主张和量词

令 $O_m$ 是 $(0,1)$ 内分母为 $m$ 的全部既约分数各取一次。自变量为 $+1$，下参数全部为一，上参数是
$$
 \mathcal A=xO_2+yO_3+zO_4+C,\qquad
 C=\sum_{m>5,\,5\nmid m} k_mO_m,\qquad
 a=a_5=\sum_m k_m\#\{1\le j<m/5:(j,m)=1\}.
$$
所有重数是非负整数，可以任意大，阶数 $d\ge5$。**真混合**指 $C$ 中至少有两个不同分母的重数为正。三个低分母不计入这个判定。例如 $xO_2+2O_7+O_{12}$ 是真混合，而 $xO_2+yO_3+zO_4+3O_7$ 不在本主张内。

假设有[基准几何比较](../hodge-gap-deletions-at-five-2026-12-21/framework.md)所指的真实稳定、极化、含两端点的因子，纯部含规定初始旗，投影保持度数旗并与线性转移交换。跨好素数时使用同一因子的相同 Hodge 次数。记 $r$ 为这个因子首个正 Hodge 次数。

**定理（在上述假设下，含计算证明）。** 对每个真混合核，在下表实际使用的好素数均有上述比较时，$r=1$。特别地，$a\ge6$ 时只用五处就足够。在需跨素数的各支，假设 5、11、13、23 中所有不除任何分母的相应素数都给出所需比较，足以统一覆盖。无须在坏素数处作比较。

由此，在上述相容性假设下，把本包与第 69 节的[零次、一次删除和先验界](../hodge-gap-deletions-at-five-2026-12-21/README.md)合并，仍可能有 $r\ge2$ 的高分母核只剩 $kO_m$，$2\le a\le15$。这里只使用前次归档的单轨道上界，不处理剩余单轨道。这个结论用于筛选可能有间隙的因子。它没有证明一般超同余猜想，没有从不相关的局部子空间构造相容动机，也不把筛选幸存者视为几何反例。

## 逐段证明

每种高分母至少贡献一个删除，故真混合从 2 开始。若 $r\ge2$，第 69 节先给 $a\le35$ 与 $m<3600$。因此只须处理下列有限个删除数。每段都证明了对无界重数的覆盖。

| 删除数 | 比较素数 | 证明与关键证据 |
|---|---|---|
| 2 | 5、11，最后一核还用 23 | [全部 28 个双轨道核](small/README.md)，两种矩阵实现。 |
| 3 | 5、11 或 13 | [56 个不同三轨道](small/THREE.md)和[其余 96 核](small/MIXED.md)，包括重复分母和单次贡献二的轨道。 |
| 4 | 5、11 或 13 | [592 核](four/FOUR.md)，低计数边界另查 5,520 个代表。 |
| 5 | 5、11 或 13 | [1,978 核](joint/FIVE.md)。四个余类由五处的三次项互斥排除，23 只作复核。 |
| 6 | 5 | $W>0$ 时 [271 个长支撑核](joint/README.md)初筛后余 5 个，另有[五个空支撑核](six/FIVE.md)。后者用到第三位，11 只作备证。 |
| 7 至 11 | 5 | [二次约束与两个奇异族](joint/README.md)，处理无限幂而不截断幂指数。 |
| 12 至 15 | 5 | [非齐次模方程](joint/README.md)与[独立的齐次子式检查](bound/CONTINUATION.md)。对全部剩余低位代表作首块检验。 |
| 6 至 15 的 $W=0$ | 5 | [两平移分支](analytic/WZERO.md)。只能有 $O_6,O_{12}$ 同时出现。 |
| 16 至 35 | 5 | [长支撑两行证明](bound/TWO-ROWS.md)和[短支撑及缺剩余计算](analytic/EXCEPTIONS.md)，另有[独立正整数复查](analytic/long.py)。 |

上表 $W$ 是全表中模五剩余 4 的项数，$X$ 是剩余 3 的项数，和小重数 $w=y+z$ 区分。$W=0$ 时，分母清单中不含剩余 4 的高分母只有 6 与 12，且 $y=z=0$。小核文件中有些把这些计数记作有效重数。

## 为什么能一起使用这些检验

1. [首次非零平移](analytic/FIRST.md)在 $5^a$ 的位置给出多项式 $Q(T)=\prod_{\alpha\equiv0}(T+\alpha/5)$。其内部非零系数迫使同一个投影的 Hodge 标签具有规定前缀。不能给不同的行另选标签、相位或低分母重数。
2. [下一位](joint/README.md)同时控制商的修正项和投影的严格上三角项，给出 $Q_2+5(X-a)Q_1\equiv0\bmod25$，并把首位余数带进每条过边的对数方程。另有[空支撑的复核](analytic/SECOND.md)。例如 $a=8$ 的最后一核被第 5 行的两种可能起点同时排除。
3. [全平移恒等式](bound/ALL-SHIFTS.md)把含 $a$ 对删除的放大首块行列式化为无删除的小块行列式。在该判据的适用范围（$W>0$，$q\ge5$，$f_a=f_{a-1}=0$）内剥去共同五幂后，只有 $(X,W)=(0,2q),(q,q)$ 两个族不能用放大首块排除。把它们代回同一组非齐次方程解决低段。这里 $q=5^{\min(v_5(X),v_5(W))}$，$f$ 是零位移的归一化权。另有[直接压缩](bound/MIXED-LOW.md)处理能保证两个活跃平移的情形。
4. 高段在可控的分母和删除数区间使用正整数上界、双向枚举和增广格约束。$a=20$ 最后一个短支撑核的三低分母重数被固定至 $5^{16}$ 的精度，四个相位用尺寸 21 或 270 排除。长支撑的最后一个 $a=16$ 核在步长 $u=11$失败。

## 怎样核对

复算已包含所需的前次算术脚本。阅读跨版本数学引用时，请保留各版本在 releases 下的相邻目录结构。使用 Python 3.10 或以上，低删除数的辅助素数矩阵计算需 NumPy，验签需 cryptography。启用断言。从本目录执行

~~~text
python -B verify_release.py
python -B replay.py --list
python -B replay.py joint/lower joint/upper analytic/exceptions
python -B replay.py
~~~

第一条核对签名和清单。第二条核验内容并列出驱动。第三条选择几项。第四条执行所有驱动，逐行比较记录，忽略空行、行尾空白、UTF-8 BOM 与换行风格。外部授时另按[回执](timestamp/VERIFICATION.md)核验。
