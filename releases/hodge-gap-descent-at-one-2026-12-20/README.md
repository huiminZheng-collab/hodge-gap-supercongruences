# Geometric descent for hypergeometric truncations at one

**Anonymous research notes for review · 20 December 2026**

For rational full-orbit upper data and lower parameters all equal to one, we work directly on the special fiber at $+1$ in [Roberts–Rodriguez Villegas, Conjecture 1](https://arxiv.org/pdf/1803.10834v1#page=3). In the open Kummer realization we identify the finite quotient of digit transfer with scaled inverse Frobenius and locate the initial vector on the top Hodge line. Every stable subspace containing this line gives exact cancellation of the characteristic polynomial of the quotient, including multiplicities. This applies to the whole complementary pure part. With the polarized filtered factor and ordinary hypotheses below, we obtain the predicted precision for $p\ge d$ and at $2$, and a finite test at the other primes. The notes include proofs and reproducible certificates for the ranges in the table. The general conjecture remains open here.

## 要解决的下降问题

取 $d\ge3$ 个介于 0 与 1 之间的有理上参数 $a_i$，允许重复，要求多重集在公分母 $m$ 的所有单位作用下稳定。下参数全为 1。令

$$
F(N)=\sum_{k=0}^{N-1}\prod_{i=1}^d\frac{(a_i)_k}{k!},\qquad p\nmid m.
$$

在 $\prod_i x_i=1$ 且 $x_i\ne1$ 的开环面上取 $y_i^m=1-x_i$，用指定特征与置换符号取普通上同调 $H$，并记 $V$ 为从紧支撑上同调得到的权 $d-1$ 纯部。各坐标先独立分解数位，再限制到乘积为 1。不同数位给出的项是恰当微分。剩下的同数位项恰给截断和算子 $U$。它的有限维商是 $B=p^{d-1}\Phi^{-1}$，其中 $\Phi$ 为 Frobenius 拉回。常数类生成最高霍奇线。

设 $A\subseteq V$ 是包含该线的真实 Frobenius 稳定子空间。以 $P_Z(T)=\det(1-TB\mid Z)$ 记局部多项式。对各 $N\ge1$ 有 $p$ 进整函数整除

$$
 P_{H/A}(T)\ \bigg|\ \det(1-TU)\sum_{s\ge0}F(Np^s)T^s .
$$

特别地，纯部商 $V/A$ 的多项式按全部重数消去。这里无需普通性，也无需整投影。偶数阶的附加线在普通上同调和紧支撑上同调中互为对偶扭转，两套记号的权分别为 $d$ 和 $d-2$。

## 能推出的精度

另要求 $F(p)$ 为单位，$V,A$ 满足[主定理第 1 节](descent.md)的弱可容许性和配对条件，$A$ 具有对称的诱导滤过、两条端点线和首个正霍奇次数 $r$。以 $\gamma$ 记唯一单位倒根。目标是

$$
 F(Np^s)-\gamma F(Np^{s-1})\in p^{rs}\mathbf Z_p
       \qquad(N,s\ge1).
$$

* 对 $p\ge d$ 和允许的 $p=2$，以上同余成立。
* 对其余素数，给定这样的几何间隙后，检验前 $2r-2$ 层即充分。每层可以有限次加权求值同时处理所有 $N$。另有部分免检条件和 $p=d-1$ 处的加强。
* 对任意偶数 $d\ge6$ 的全半参数，反演给出秩 $2\lfloor(d-2)/4\rfloor$ 的非极端纯因子。它被完整消去。普通奇素数处至少有 $2s$ 精度，非普通处也给出高阶递推。

在[相容的有理极化实现和换底约定](challenge/README.md)内，我们对以下数据得到相应几何间隙及所有允许的普通素数、所有正层数和乘子的同余。$3\le d\le12$ 共 1414 组，表中最后一行还列出若干更高阶。

| 上参数 | 间隙 $r$ | 组数或范围 |
| --- | ---: | --- |
| 三阶全部 | 2 | 4 |
| 四阶全部 | 3 | 14 |
| 五至十二阶，去掉偶数阶全半参数 | 1 | 1392 |
| 六阶全半参数 | 5 | 1 |
| 八阶起的偶数阶全半参数 | 2 | $d=8,10,\ldots,24$ |

这里允许有限扩张底数域，系数仍取有理数。简单性判别用极化、各实现的相容性及显式局部证书。局部多项式可分解本身不足以构造一个动机投影。尚未给出一般高阶分裂分类，某些较小的奇素数也仍需逐例检验。未发现符合原假设的反例。

## 阅读与复核

1. [几何比较](geometry.md)与[霍奇滤过](filtration.md)给出特殊纤维的几何输入。主要背景包括 [Asakura 的超几何簇](https://arxiv.org/pdf/2102.07946v3)、[Cisinski–Déglise 的比较定理](https://arxiv.org/pdf/0712.3291#page=59)和[超几何动机综述第 9 节](https://arxiv.org/pdf/2109.00027#page=9)。
2. [下降定理](descent.md)证明整函数整除、整格估计与有限层判据。无穷远留数的选择借鉴 [Blanco Gómez 的四阶方法](https://doi.org/10.5281/zenodo.25032501)。另见[二进证明](dyadic.md)与[小素数补充](challenge/small-extension.md)。
3. [反演分解及递推](parity/parity.md)和[扭曲迹核对](parity/twisted.md)给出全半参数族的具体几何因子。
4. [换底和简单性证书](challenge/README.md)以及[范围汇总与小素数证明](ranges.md)说明如何从有限计算得到全层结论。

用 Python 3.10 或更高版本在本目录运行以下命令。[复算程序](replay.py)只用标准库，逐行比对十项算术输出，并交叉检查两条算法算出的十个单位根。不要开启 Python 的优化模式。发布清单核验另需安装 cryptography。

~~~sh
python -B replay.py --jobs 4
python -B verify_release.py
~~~

本稿经 AI 辅助研究和内部交叉审阅，尚未经独立同行评审或 Lean 形式化核验。程序比对仅覆盖所列计算。本文不作首创声明。参见[署名与揭盲协议](AUTHORSHIP-PROTOCOL.md)、[权利说明](RIGHTS.md)和[外部时间戳核验](timestamp/VERIFICATION.md)。
