# 任意次幂的反射符号与半截断降阶

2026-12-20 · 对[任意阶递推草稿](filtered-differences.md)第 6 节的独立注记

令 $p$ 为奇素数，$n=(p-1)/2$，$d\ge1$，$a_k=(-1)^k(4^{-k}\binom{2k}k)^d$。对乘子 $m\ge1$，
$S(m)=\sum_{k<m}a_k$，$F(m)=\sum_{k\le(m-1)/2}a_k$，后者只取奇数 $m$。两种求和从 $k=0$ 开始，$XW(m)=W(pm)$。令

$$
\sigma=(-1)^{(d+1)n},\qquad \tau=(-1)^{(d+1)(n+1)}.
$$

**结论。** 对同一特征多项式及相同归一化，完整 $d$ 维构造的两套端点级数满足
$Z_{P,F}=(-1)^{d+1}Z_{P,S}$，故 $r_{j,F}=(-1)^{d+1}r_{j,S}$。在下面允许的反射分块降阶中，最终的两端比值也相同。偶次幂的两个端点级数互为相反数。单步、两步过滤时仍需分别保留各自的频率符号。

## 1　两处独立的符号

记 $Jg(z)=g(-1/2-z)$，$Kh(z)=h(1/2-z)$。用 $J$ 表示反射，草稿中归一化的无穷乘积在本注记中记为 $\mathcal J$。令

$$
\begin{aligned}
\mathcal T h(z)&=z^d h(z)+(z+1/2)^d h(z+1),\\
\mathcal U g(z)&=\sum_{i=0}^{p-1}(-1)^iU_i(z)^d g(i+pz),\\
M_g(z)&=\sum_{i>n}(-1)^iU_i(z)^d g(i+pz)=(z+1/2)^d Q_g(z).
\end{aligned}
$$

长除写作 $\mathcal U g=Lg+\mathcal T h_g$，$\deg Lg<d$。此处长除始终按次数 $d$ 进行，即使之后改用更小的不变子空间。因 $\mathcal T z^j$ 首项为 $2z^{d+j}$，长除在整系数限制幂级数上连续且唯一。由[五次幂主稿第 4 节的数位公式](../d5-unweighted-2026-12-15/paper/d5_unweighted.tex#L328-L358)，令 $v=i+pz$，则

$$
U_i(z)=D_0(v)\big(p(z+1/2)\big)^{[i>n]},\qquad
D_0(v)=\frac{\Gamma_p(1)\Gamma_p(1/2+v)}{\Gamma_p(1/2)\Gamma_p(1+v)}.
$$

取 $a(w)\in\{1,\ldots,p\}$ 为 $w$ 模 $p$ 的代表。由 Morita 反射式，

$$
\frac{D_0(-1/2-v)}{D_0(v)}
=(-1)^{a(-v)-a(1/2-v)}
=(-1)^{n-p[i>n]} .
$$

设 $Jg=\xi g$，$\xi=\pm1$。分两段操作。

* 对 $i\le n$ 取 $(i,z)\mapsto(n-i,-1/2-z)$。数位外的交错号给 $(-1)^n$，数位函数的 $d$ 次幂给 $(-1)^{nd}$，故 $J(\mathcal U g-M_g)=\sigma\xi(\mathcal U g-M_g)$。
* 对 $i>n$，**先除去** $(z+1/2)^d$，再取 $(i,z)\mapsto(p+n-i,-3/2-z)$。交错号为 $(-1)^{p+n}$，数位函数的 $d$ 次幂给 $(-1)^{(n-p)d}$，故 $Q_g(-3/2-z)=\tau\xi Q_g(z)$。

由于 $\sigma\tau=(-1)^{d+1}$，所以
$$
\begin{aligned}
\mathcal U g-\sigma\xi J\mathcal U g
&=(z+1/2)^d Q_g(z)-\sigma\tau(-1)^d z^d Q_g(z-1)\\
&=\mathcal T\big(Q_g(z-1)\big).
\end{aligned}
$$
又 $J\mathcal T=(-1)^d\mathcal T K$。比较唯一长除的余式和商，得
$$
JL=\sigma LJ,\qquad h_g-\sigma\xi(-1)^dKh_g=Q_g(z-1).
$$
半长端点取 $u=(m-1)/2$，$x=-m/2$。望远镜和贡献
$+a_u(m/2)^d h_g(u+1)$，应扣的尾和是 $a_u(m/2)^d Q_g(u)$。因此
$$
H_{g,F}(z)=Q_g(-z-1/2)-h_g(1/2-z)=\tau\xi h_g(z).
$$
以 $2$ 可逆分解任意输入，便有
$$
\boxed{H_{g,F}=\tau h_{Jg}},\qquad H_{g,S}=h_g .
$$
另由第一段反射，$U_n(u)=(-1)^nU_0(-m/2)$。半长端点 $b_F(m)=a_u(m/2)^d$ 的逐层比值为 $\sigma p^dU_0(x)^d$，全长端点 $b_S(m)=a_m m^d$ 的比值为 $p^d U_0(m)^d$。写 $V_S b(z)=p^dU_0(z)^d b(pz)$，则 $V_F=\sigma V_S$。

## 2　伴随矩阵与可用的子空间

取同时 $L,J$ 稳定且包含 $e=1$ 的自由子空间，秩为 $D$，有 $Je=e$。记限制矩阵仍为 $L,J$。令
$$
P(T)=\det(TI-L),\qquad B(T)=\operatorname{adj}(TI-L)e=\sum_{i=0}^{D-1}g_i T^i .
$$
由共轭和伴随矩阵的齐次性，
$$
JB(T)=\operatorname{adj}(TI-\sigma L)e
=\sigma^{D-1}B(\sigma T),\qquad Jg_i=\sigma^{D-1-i}g_i .
$$
故各 $i$ 的端点乘数一致，
$$
\boxed{
Z_{P,F}=\sum_i V_F^i H_{g_i,F}
=\tau\sigma^{D-1}\sum_i V_S^i h_{g_i}
=\tau\sigma^{D-1} Z_{P,S}.}
$$
这一步中 $\tau$ 只来自单个输入的反射，$\sigma^{D-1}$ 是作用于整套伴随系数后的额外因子。归一化
$\mathcal J(z)=\prod_{j\ge0}U_0(p^jz)^d$ 不依赖截断，故 $Z_{P,W}/(p^\kappa\mathcal J)=\sum_j p^j r_{j,W}z^j$ 的系数也满足相同符号。各行中只在相同的 $P$ 和 $\kappa$ 下比较。

| 条件 | $\sigma$ | $\tau$ | 所用单步秩 $D$ | $Z_{P,F}/Z_{P,S}$ 的常数因子 |
|---|---:|---:|---|---:|
| $d$ 奇 | $1$ | $1$ | $d$ 或 $(d+1)/2$ | $1$ |
| $d$ 偶且 $p\equiv1\bmod4$ | $1$ | $-1$ | $d$ 或 $d/2$ | $-1$ |
| $d$ 偶且 $p\equiv3\bmod4$ | $-1$ | $1$ | $d$ | $-1$ |

完整秩时 $\tau\sigma^{d-1}=(-1)^{d+1}$。若 $\sigma=1$，反射偶子空间 $E_+$ 稳定。用基 $(z+1/4)^{2j}$，$0\le j<D=\lceil d/2\rceil$，显然 $e$ 是首向量。输出的第 $j$ 行是高次系数的整线性组合，至少含 $p^{2j}$。删首行的余子式估计给
$$
\kappa=\min_{0\le i<D}\left(d+di+2\binom{D-i}{2}\right)
=d+D(D-1).
$$
全秩时仍为 $d(d+1)/2$。降阶改换了特征多项式与估值基准，不能把全秩与低秩的绝对系数直接等同。

## 3　交换分块时对两步算子降阶

若 $d$ 偶、$p\equiv3\bmod4$，则 $\sigma=-1$，所以 $L$ 交换 $J$ 的两个特征空间。令 $d=2D'$，写
$$
L=\begin{pmatrix}0&A\\B&0\end{pmatrix},\qquad
P(T)=\det(T^2I_{D'}-AB).
$$
于是 $P(X)$ 在 $X^2$ 中只有 $D'$ 阶。这里不能套用 $\tau\sigma^{D'-1}$，因为 $E_+$ 不受单步 $L$ 保持。若 $g\in E_+$，两步端点为
$$
H^{[2]}_{g,W}=V_WH_{g,W}+H_{Lg,W},\qquad
H^{[2]}_{g,F}=\tau\sigma H^{[2]}_{g,S}=-H^{[2]}_{g,S}.
$$
由于 $V_F^2=V_S^2$，两步伴随矩阵不会引入任何新符号，最终仍是 $-1$。

还可在固定奇偶层上做任意阶过滤。取 $P$ 为上述全秩偶多项式，$\kappa=d(d+1)/2$，设
$$
P_h^{[2]}(X)=P(X)\prod_{i=0}^{h-1}(X^2-p^{2(d+i)}).
$$
按[草稿式 (3)](filtered-differences.md) 的展开，对下标 $h+j$ 乘上各平方频率之差，得
$$
\begin{aligned}
(P_h^{[2]}(X)W)(mp^a)
={}&(-1)^{h+1}\sigma_W^a b_W(m)\mathcal J(x)
\,p^{\kappa+(d+h)a+2dh+h^2}x^h\\
&\cdot\sum_{j\ge0}p^j r_{h+j,W}
 \prod_{k=j+1}^{j+h}(1-p^{2k})(p^a x)^j .
\end{aligned}
$$
这里 $\sigma_S=1,\sigma_F=\sigma$，$x=m$ 或 $-m/2$。单步过滤另有 $\sigma_W^{a+h}$，两步则仅有 $\sigma_W^a$。在交换情形下，两步算子的层数只使用 $a,a+2,\ldots,a+2(D'+h)$。

## 4　两个小素数的独立有限检验

取 $d=2$，基为 $1,z+1/4$。模 $p^{12}$ 独立计算得到

$$
\begin{array}{c|c|c}
p& L &P(T)\\\hline
3&\begin{pmatrix}0&348782\\491043&0\end{pmatrix}&T^2+3\\
5&\begin{pmatrix}2513488&0\\0&241627135\end{pmatrix}&T^2+2T+5
\end{array}
$$

计算只用有理数。对每个基向量 $g$，在 $k=0,\ldots,11$ 计算
$\sum_{i=0}^{p-1}(-1)^i(\alpha_{pk+i}/\alpha_k)^2g(pk+i)$，精确插值到次数 $<12$ 后按 $\mathcal T$ 长除。若最终余式为 $c_0+c_1z$，该列即 $(c_0-c_1/4,c_1)^\top$。插值节点之差可能被 $p$ 整除，故必须先用精确有理值。正确性来自单项式 $z^j$ 的插值就是除以首一多项式 $\prod_{k=0}^{11}(z-k)$ 的余式，系数整。对 $j\ge12$，原级数的该项已有 $p^{12}$ 因子，所以不会影响本精度。

再取 $m_S=1,m_F=p^3-2$，从而 $x_S=1,\ x_F=1-p^3/2$ 且两个 $b$ 都是单位。表中数值为 $-(R_W(X)W)(m_W)/b_W(m_W)$ 在模 $p^M$ 的最小非负代表，直接从截断单项相邻比求得。记单步为 $R_W=P(X)(X-\sigma_Wp^2)$，两步为 $R_W=P(X)(X^2-p^4)$，未过滤时 $R_W=P(X)$。$p=5$ 的单步降阶使用 $P_+(T)=T-2513488\bmod5^{12}$。

| $p$ | 所取 $P$ | 过滤 | $M$ | 全长 | 半长 | 半长相对全长符号 |
|---:|---|---|---:|---:|---:|---:|
| 3 | 全秩 | 无 | 7 | 1161 | 1026 | $-1$ |
| 3 | 全秩 | 单步 | 9 | 10935 | 10935 | $+1$ |
| 3 | 全秩 | 两步 | 11 | 157464 | 19683 | $-1$ |
| 5 | 全秩 | 无 | 7 | 1750 | 76375 | $-1$ |
| 5 | 全秩 | 单步 | 9 | 828125 | 1125000 | $-1$ |
| 5 | $P_+$ | 无 | 6 | 2200 | 13425 | $-1$ |
| 5 | $P_+$ | 单步 | 8 | 268750 | 121875 | $-1$ |

未过滤时 $Z\in p^\kappa\mathbb Z_p[[pz]]$，故两参数同余到 $p^3$ 足以比较至 $M=\kappa+4$。单步与两步各一次时，先提出 $p^{\kappa+3}x$ 或 $p^{\kappa+5}x$，其余为整系数限制级数，比较至 $M=\kappa+6$ 或 $\kappa+8$。$p=3$ 的第二行专门区分端点常数 $-1$ 与单步频率附加的 $-1$。第三行则检验两步算子的常数并未改成 $+1$。
