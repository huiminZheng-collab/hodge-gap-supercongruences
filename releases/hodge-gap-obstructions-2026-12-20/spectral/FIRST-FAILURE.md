# 超几何全层商的首个失败层与任意迟的反例族

本地推导，供交叉审读。目标为 [Roberts–Rodriguez Villegas 论文](https://arxiv.org/pdf/1803.10834#page=3) 的解析一侧。这里从头给出所需的行列式判据。以下先指定希望达到的精度 $rs$，并不假定它等于相应动机的霍奇间隙。第 5 节构造的反例否定统一的有限层外推，尚不能否定 RRV 猜想。

## 1. 输入

取奇素数 $p$ 及 $\tau=\pm1$。有理数多重集 $\alpha\subset(0,1)$ 的各分母不被 $p$ 整除，且 $u\mapsto (u+[-u]_p)/p$ 置换该多重集，方括号取最小非负剩余。记

$$
 a_n=\prod_{u\in\alpha}\frac{(u)_n}{n!},\qquad
 F_s=\sum_{0\le n<p^s}\tau^n a_n,\quad F_0=1.
$$

假设 $F_1$ 是 $p$ 进单位。设 $\mathcal V=\mathbf Z_p\langle z\rangle$ 是系数趋零的整幂级数环，$e(f)=f(0)$。用数位转移算子

$$
 Uf(z)=\sum_{t=0}^{p-1}\tau^t\phi_t(pz) f(pz+t),
 \qquad
 \phi_t(pn)=a_{pn+t}/a_n,\quad
 \phi_t(X)\in\mathbf Z_p[[X]].
$$

简述构造。对每个 $u$ 沿子列逐系数取
$\prod_{1\le j\le [u-1]_{p^\ell},\ p\nmid j}(1+X/j)$ 的极限 $f_u$。在 $X=pn$ 代入后，分子平移 $pn$，各下标乘积只剩两端的比。令 $\ell$ 趋于无穷，该比给出 $(u)_{pn}/(pn)!$ 中略去分子分母各自的 $p$ 倍数后的部分。各 $u$ 略去的部分为 $((u+[-u]_p)/p)_n/n!$，全部相乘得 $a_n$。故
$\phi_t(X)=\prod_u f_u(X)(X+u)_t/(1+X)_t$，每个分母在形式级数环内可逆。代入后函数由所有非负整点的值唯一确定，亦可直接固定每个 $u$ 的极限而不需要唯一性。逐位分块即 $F_s=eU^s1$。在单项式基底上 $U_{ij}=[z^i]U(z^j)\in p^i\mathbf Z_p$。

写

$$
 U=\begin{pmatrix}F_1&b\\v&D\end{pmatrix},\qquad
 A(T)=\det(1-TU),\quad B(T)=\det(1-TD),\qquad h_i=\frac{i(i+1)}2.
$$

所有行列式均取左上有限块的逐系数极限。主子式估计给 $v_p(A_i)\ge h_{i-1}$（$i\ge1$），$v_p(B_i)\ge h_i$，下标表示系数。模 $p^L$ 任何经过行号 $\ge L$ 的乘积路径均消失。有限矩阵余子式公式在极限给

$$
 G(T)=\sum_{s\ge0}F_sT^s=\frac{B(T)}{A(T)}.
$$

由于 $A\equiv1-F_1T,\ B\equiv1\pmod p$，所有 $F_s$ 为单位，$A$ 有唯一单位倒根 $\mu$，满足 $\mu\equiv F_1\bmod p$。可用斜率零的 Hensel 迭代 $\mu\leftarrow-\sum_{i\ge1}A_i\mu^{1-i}$ 求出，每次至少增加一位。置

$$
 C(T)=\frac{A(T)}{1-\mu T},\qquad
 C_i=-\sum_{j\ge i+1}A_j\mu^{i-j},\qquad v_p(C_i)\ge h_i.
$$

最后两式由 $A(1/\mu)=0$ 得到。定义 $R_s=F_s-\mu F_{s-1}$（$s\ge1$），于是
$1+\sum_{s\ge1}R_s T^s=B(T)/C(T)$。

## 2. 任意目标 $r$ 的有限代数及首败位置

取任意正整数 $r$，记

$$
 b_*=\min_{i\ge0}\{v_p(B_i)-ri\},\quad
 m=\min\{i:v_p(B_i)-ri=b_*\},\quad l=-b_*\ge0.
$$

有 $l\le r(r-1)/2$，$m\le 2r-2$，因为 $h_i-ri\ge0$ 自 $i=2r-1$ 起成立，且 $i=0$ 已有值 0。归一化

$$
 B^\circ(t)=p^l B(t/p^r),\qquad C^\circ(t)=p^l C(t/p^r).
$$

则 $B^\circ$ 整，模 $p$ 的最低非零次项为 $m$。在 $\mathbf Z_p[[t]]$ 中有唯一分解

$$
 B^\circ(t)=W(t)U_0(t),\qquad W(t)\equiv t^m\bmod p,\quad
 W\ \text{首一、次数 }m,\quad U_0(0)\in\mathbf Z_p^\times.
$$

**这里用最低次，不能用最高次。** `U_0` 只需在形式级数环内可逆，它可以在单位圆边界上有零点。作法是模 $p$ 从 $W=t^m$ 开始。已做到模 $p^k$ 时，将误差除以 $p^k$ 再模 $p$ 得 $E$，令 $\Delta W=E/U_0\bmod (p,t^m)$，$\deg\Delta W<m$，$\Delta U_0=(E-U_0\Delta W)/t^m\bmod p$。分别加 $p^k$ 倍修正即得唯一下一步，逐系数取极限。相同的逐位除法把任何整形式级数唯一写成 $WQ+X$，其中 $Q$ 整，$X$ 为次数小于 $m$ 的整多项式，故取余在形式级数上有效。

若 $C^\circ$ 不整，记 $j$ 为首个系数不整的下标，并置 $C^+$ 为保留 $<j$ 次项的截断。必有 $1\le j\le2r-2$。若 $C^\circ$ 整，置 $j=\infty,\ C^+=C^\circ$。令

$$
 \mathcal R=\mathbf Z_p[t]/(W),\qquad
 \eta=[C^+]\in\mathcal R,\qquad
 q=\operatorname{ord}_t\eta=\sup\{a\ge0:\eta\in t^a\mathcal R\}.
$$

若 $m=0$，约定 $\mathcal R=0,\eta=0,q=\infty$。一般地，$t^m\mathcal R\subseteq p\mathcal R$，故 $q=\infty$ 当且仅当 $\eta=0$。$W(0)\ne0$，因而在 $\mathcal R$ 中乘 $t$ 单射。

**定理 1.** 偏离 $v_p(F_s/F_{s-1}-\mu)\ge rs$ 的第一层恰为

$$
 \boxed{s_0=\min(j,q).}
$$

若 $s_0=\infty$，全层成立。若 $j\le q$ 且 $j<\infty$，则第 $j$ 层实际赋值为 $v_p(C_j)$。若 $q<j$，写 $\eta=t^q\xi$，$\xi\bmod t\in\mathcal R/t\mathcal R=\mathbf Z_p/(p^l)$ 非零，设其赋值为 $a<l$，则

$$
 \boxed{v_p(F_q/F_{q-1}-\mu)=rq-l+a.}
$$

**证明。** 商的赋值等于 $R_s$ 的赋值。目标第 1 到 $n$ 层全部成立等价于 $B^\circ/C^\circ$ 的前 $n+1$ 项整，亦等价于 $C^\circ/B^\circ$ 的前 $n+1$ 项整。两个形式级数常数项均为 1，若首次有负赋值系数，倒数同次系数是其负数加上整量，故负赋值也相同。

对于 $n<j$，前 $n+1$ 项整又等价于
$C^+\in(W,t^{n+1})\subset\mathbf Z_p[[t]]$，即 $\eta\in t^{n+1}\mathcal R$。这是因为可以把 $C^\circ/B^\circ$ 的整初段乘回 $B^\circ$，反过来 $U_0^{-1}$ 是整形式级数。若 $j\le q$ 有限，先前诸项都整，$C^\circ$ 的第 $j$ 个系数非整，减去前面整项的贡献后赋值不变，再除以 $B^\circ(0)=p^l$，得 $v_p(C_j)-rj$。若 $q<j$，取 $\xi$ 的次数 $<m$ 代表元 $X$，可写 $C^+=WQ+t^qX$。除以 $B^\circ$ 后第 $q$ 个系数为整量加 $X(0)/p^l$，赋值恰 $a-l$。乘回 $p^{rq}$ 完成证明。

与只对低斜率因子作比较相比，这个判据使失败位置和首个精度亏损可精确计算。$m$ 个余式系数是 $p$ 进量，它们全为零通常仍需精确等式。若只问是否通过给定的前 $n$ 层，$t^{n+1}\mathcal R$ 包含 $p^{l(n+1)}\mathcal R$，因为 $W(0)$ 是 $p^l$ 乘单位且 $W(t)=0$。所以有限精度足以判定。

## 3. 一个真正的标量

**推论 2.** 若 $l=1$，则 $W$ 为 Eisenstein 多项式，$\mathcal R$ 是全分歧次数 $m$ 的整数环。定义

$$
 \delta=\det\left(\eta\cdot:\mathcal R\longrightarrow\mathcal R\right)
 =N_{\mathbf Q_p[t]/(W)\,/\,\mathbf Q_p}(\eta).
$$

此时 $q=v_p(\delta)$，因此首败层为 $\min(j,v_p(\delta))$。若 $C^\circ$ 整，则全层达标当且仅当 $\delta=0$。在 $C^\circ$ 整且 $\delta\ne0$ 的情况下，首败层 $s_0=v_p(\delta)$ 的实际赋值为 $rs_0-1$。

**证明。** $W\bmod p=t^m$ 且 $v_p(W(0))=l=1$。在 $\mathcal R$ 中不被 $t$ 整除的元素模 $p$ 在 $\mathbf F_p[t]/t^m$ 内可逆，因完备性亦在 $\mathcal R$ 内可逆。乘 $t$ 的行列式为 $(-1)^m W(0)$，赋值 1。将 $\eta$ 分解为 $t^q$ 乘单位，行列式赋值就是 $q$。由此也可直接推出离散赋值环的断言。对 $l>1$，本判据仍使用整个余式；任意有限代数中单用范数不能检测零因子与零的区别。

特别地，$r=2$ 时 $l\le1$。若 $l=0$，只有 $C_1,C_2$ 两个有限精度条件。若 $l=1$，$C^\circ$ 由 $h_i-2i\ge-1$ 自动为整，全部非平凡情形均化成上述一个标量。写 $M_{ij}=p^{-i}U_{ij}\bmod p$。若 $M_{11}\ne0$ 则 $m=1$，否则若右下两行两列的小行列式 $\det(M_{ij})_{1\le i,j\le2}\ne0$ 则 $m=2$。这是因为 $B_1/p\equiv-M_{11}$，$B_2/p^3\equiv\det(M_{ij})_{1\le i,j\le2}$。

## 4. 最简单的低斜率分量，可显式追踪每层

仍取 $r=2$，$M_{11}\ne0$。在 $z\mathcal V$ 上令 $Y=D/p$，$y=v/p$，记 $e_1=z$。$Y\bmod p$ 的像是 $\mathbf F_p e_1$，在此线上作用为 $M_{11}$。定义

$$
 P=\lim_{a\to\infty}Y^{(p-1)p^a},\qquad
 x=bPy\in\mathbf Z_p,\quad d=v_p(x).
$$

$E=Y^{p-1}$ 模 $p$ 幂等。若 $E^2-E\in p^i\operatorname{End}$，则 $(E^p)^2-E^p\in p^{i+1}\operatorname{End}$，由 $(E+(E^2-E))^p-E^p$ 的展开即可见。又 $E^p-E$ 被 $E^2-E$ 整除，故极限在算子范数下存在并为投影。$P$ 与 $Y$ 交换，$P\bmod p$ 像为 $\mathbf F_pe_1$，从而 $P$ 的像为秩一自由模。确实，对 $Pf$ 先模 $p$ 减去 $Pe_1$ 的倍数，除以 $p$ 后仍在像内，反复即可。于是 $YP=\lambda P$，$\lambda\equiv M_{11}\pmod p$，$Y(1-P)\equiv0\bmod p$。

**定理 3.** 对 $d\ge1$，若 $d=\infty$ 则全层成立。若 $d<\infty$，首败恰在 $s=d+1$，且

$$
 v_p(R_s)\ge 2s\quad(s\le d),\qquad
 R_s\equiv -p^s\lambda^{s-1}x/\mu\bmod p^{s+d+1}\quad(s>d).
$$

故对所有 $s>d$，$v_p(R_s)=v_p(F_{s+1}F_{s-1}-F_s^2)=s+d$。若 $d=0$，第一层即失败。

**证明。** $y\bmod p\in\mathbf F_pe_1$，故 $(1-P)y\in p z\mathcal V$。写 $h'_i=bD^iv$。慢、快两部分给出

$$
 h'_i=p^{i+1}\lambda^ix+O(p^{2i+2}).
$$

由分块消元，
$G^{-1}=1-F_1T-\sum_{i\ge0}h'_iT^{i+2}$。记 $C/B=1+\sum_{s\ge1}\theta_sT^s$，则 $G^{-1}=(1-\mu T)C/B$。由于 $v_p(C_i),v_p(B_i)\ge i$，有 $v_p(\theta_s)\ge s$，从 $\mu\theta_s-\theta_{s+1}=h'_{s-1}$ 向后求和得

$$
 \theta_s=\sum_{i\ge s-1}h'_i\mu^{s-2-i}.
$$

因此 $v_p(\theta_s)\ge s+\min(s,d)$。当 $s>d$，和式中首项给出模 $p^{s+d+1}$ 的精确值。若 $d\ge1$，在 $C/B$ 取倒数时，$s>d$ 的每个至少含两因子的次数 $s$ 乘积均在 $p^{s+d+1}$ 内，因 $\sum i_k=s$ 时 $\sum \min(i_k,d)\ge d+1$。这给出 $R_s$ 的公式。交叉积等于 $F_{s-1}R_{s+1}-F_sR_s$，结论随之成立。$d=0$ 只取 $s=1$ 即得。

## 5. 首次失败可以任意迟

**定理 4.** 对下面两种符号各自独立地，对每个整数 $S\ge2$，有无穷多个正整数 $k$，使得

$$
 p=5,\quad
 \alpha_k=(1/3,2/3,\underbrace{1/2,\ldots,1/2}_{k})
 ,\quad
 (\tau,k\bmod20)=(1,4)\ \text{或}\ (-1,5)
$$

的解析单位根同余在 $s<S$ 全部达到 $2s$，从 $s=S$ 起每层精度恰为 $s+S-1$。这族的参数满足完整分母轨道条件，维数随 $S$ 改变。

**证明。** 写
$Q(Y)=\binom{Y+2}2$，$T(Y)=(Y+1)\binom{Y+3}3$，$P_k(Y)=Q(Y)^kT(Y)$。单参数的 $n_{u,\ell}=[u-1]_{5^\ell}$，完整的长度 5 区块在模 5 下贡献 $1-X^4$，末区块贡献 $\binom{X+n_{u,1}}{n_{u,1}}$。结合
$\binom{X+t+n}{n}/\binom{X+n}{n}=(X+n+1)_t/(1+X)_t$
可知 $\phi_t(X)\equiv P_k(t+X)\bmod(5,X^2)$。对于 $t=0,1,2,3,4$，模 5 写出

$$
 \begin{array}{c|cc|cccc}
 \tau&(\tau^tP_k(t))_t&(\tau^tP'_k(t))_t&F_1&be_1&y_1&M_{11}\\ \hline
 1&(1,3,0,0,0)&(3,1,1,0,0)&4&3&0&2\\
 -1&(1,1,0,0,0)&(2,2,1,0,0)&2&1&0&1
 \end{array}
$$

这里 $y_1$ 为 $y$ 的第一项，$M_{11}\equiv\sum_t\tau^t(P_k(t)+tP'_k(t))$。两种符号都有 $y\equiv0\bmod5$。由第 4 节得到 $x(k)\equiv0\bmod5$。记 $c_\tau=3$（正号）或 $1$（负号）。

下面证明对每个 $L\ge1$，若 $k'=k+4h5^L$ 且 $k,k'\ge L+2$，则

$$
 \boxed{x(k')-x(k)\equiv c_\tau h5^L\bmod5^{L+1}.}
$$

交换 $k,k'$ 后可设 $h\ge0$。按第 1 节把数位权重写为 $\psi_t(5z)^k\Phi_t(5z)$，其中 $\psi_t$ 为半参数的权重，$\Phi_t$ 为三分参数对的权重。若 $t=3,4$，$\psi_t(5z)\in5\mathcal V$，两边的贡献均在 $5^{L+2}$ 内。若 $t=0,1,2$，$\psi_t(5z)$ 为单位，
$\psi_t(5z)^4=1+5 w_t(z)$，其中

$$
 w_t(z)\equiv w_t(0)+4Q'(t)Q(t)^{-1}z\pmod5.
$$

用二项式展开得
$\psi_t(5z)^{4h5^L}\equiv1+h5^{L+1}w_t(z)\bmod5^{L+2}$。所以 $U(k')-U(k)$ 在算子范数下被 $5^{L+1}$ 整除。将此差作用在常数函数 1 后，除以 $5^{L+1}$ 再模 5，结果为一次以下多项式，一次项系数为

$$
 h\sum_{t=0}^2\tau^tP_k(t)\cdot4Q'(t)Q(t)^{-1}=h\pmod5.
$$

因而 $y(k')-y(k)\equiv h5^Le_1\bmod5^{L+1}$。又 $Y(k')\equiv Y(k)\bmod5^L$，逐次取幂并取极限给 $P(k')\equiv P(k)\bmod5^L$。$y(k)\equiv0\bmod5$，所以投影变化对 $x$ 的贡献被 $5^{L+1}$ 整除。$b(k')\equiv b(k)\bmod5^{L+1}$，$b(k)P(k)e_1\equiv c_\tau\bmod5$，得到方框内的公式。

固定 $S$。从给定的模 $20$ 同余类出发，可始终先选足够大的正代表 $k\ge S+2$。依次在 $L=1,\ldots,S-2$ 选择唯一 $h\bmod5$ 使 $x(k+4h5^L)$ 的第 $L$ 位为零。到 $L=S-1$ 选择使该位非零的任一 $h$。此后增加任何 $4\cdot5^S$ 的正整数倍不改变前 $S$ 位，故有无穷多解。应用定理 3 完成证明。

**密度。** 固定符号及该符号对应的模 20 同余类。除去有限多个小 $k$，通过前 $n\ge1$ 层的条件 $x(k)\equiv0\bmod5^n$ 恰好选出一个模 $4\cdot5^n$ 的同余类，因上述逐位提升每步五选一。因此通过前 $n$ 层的相对自然密度为 $5^{1-n}$，首败于 $S\ge2$ 的相对自然密度为 $4/5^{S-1}$，全层均成立的参数在这个同余类中至多占零密度。

## 6. 计算

[delayed.py](delayed.py) 用 Python 标准库独立实现。运行 `python -B delayed.py`。设目标为 $x\bmod5^L$。算 $U\bmod5^{L+1}$ 时截到行列 $0,\ldots,L$。在 $z=0,\ldots,L$ 上用
$a_n=(\binom{2n}n/4^n)^k (3n)!/(27^n n!^3)$
求 $U(z^j)$ 的值，预留 $v_5(L!)$ 位供 Newton 插值除以阶乘。高于 $L$ 次的项被 $5^{L+1}$ 整除，对首一节点多项式取余不丢精度。$Y=D/5$ 模 $5^L$ 的所有更高行均为零，$Y^{4\cdot5^{L-1}}$ 足以给投影 $P\bmod5^L$。同一程序以独立的升阶乘递推直接求和到 $5^6$ 项，和矩阵的前 6 层结果逐一比较。

| $\tau$ | $k$ | $v_5(x)$ | 首败 $S$ | 直接求和 $\Delta_S\bmod 5^{2S}$ |
|---:|---:|---:|---:|---:|
|1|4|1|2|375|
|1|64|2|3|3125|
|1|264|3|4|234375|
|1|3764|4|5|5859375|
|$-1$|5|1|2|375|
|$-1$|25|2|3|12500|
|$-1$|425|3|4|78125|
|$-1$|1925|4|5|5859375|

$\Delta_S=F_{S+1}F_{S-1}-F_S^2$。程序亦检验首败从第 6 至第 9 层的更高例子，深于第 6 层由算子计算，赋值上限 14。原始输出见 [delayed.txt](delayed.txt)。

另见 [spectral_check.py](spectral_check.py) 和 [spectral_check.txt](spectral_check.txt)。该程序从有理数升阶乘插值得到有限截块，用逐块余子式恒等式求特征行列式，按第 2 节取 $W$ 与 $\eta$，在归一化后的模 $p^8$ 下检查首败位置。归一化前计算至 $p^{rK+8}$，$K\ge r$ 取到 $h_{K+1}-r(K+1)\ge8$，所以被省略的项都在精度以外。每次除 $t$ 最多损失 $l$ 位，若精度已用尽则只报下界。除三组 $p=5$ 的延迟样例，还检查 $p=19$、负号、两对三分参数与一对四分参数的 $m=2$ 情形，范数的赋值为 2，首败层为 2，实际精度 3。

最后一项是用于检验重根与边界的合成矩阵，并非超几何参数。取 $p=5,r=3$，

$$
 U=\begin{pmatrix}
 1&1&0&0\\ p^2&p^2&0&0\\ 0&0&p^2&0\\0&0&0&p^3
 \end{pmatrix}.
$$

此时 $B^\circ=(t-p)^2(1-t)$，$W=(t-p)^2$，$C^\circ=(p^2-pt)(1-t)$。$\eta$ 是非零零因子，范数精确为零但 $q=1$，首败赋值 2。这一项还检验了模 $p$ 取最低次而不把闭盘边界根纳入 $W$ 的必要性。

**边界。** 这给出了相同素数、相同非半参数对、相同目标斜率下的任意迟反例。未固定参数数目，未识别含极端霍奇线的不可约分量，不推出 RRV 原猜想为假。若已独立知道某组动机间隙，定理 1 可精确定位对应解析同余的首败，此时方可进一步对照原猜想。
