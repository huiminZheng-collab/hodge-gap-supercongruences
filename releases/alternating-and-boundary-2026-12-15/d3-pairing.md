# 三次幂交错和的配对、单位根与两种截断

2026-12-15　独立审阅用研究笔记。以下给出证明及可复算检验，不主张首创。全篇固定奇素数 $p$，包括 $p=3$。这里的超几何参数是 $-1$，对应二项式的权重 $X=-1/64$。

## 1. 结论

写

$$
 n=(p-1)/2,\quad \epsilon=(-1)^n,\quad
 \alpha_k=4^{-k}\binom{2k}k,\quad a_k=(-1)^k\alpha_k^3,\quad
 o(z)=4z+1,\quad w(z)=z+2z^2,\quad e(z)=w(z)+3/16.
$$

记 $S_m(g)=\sum_{0\le k<m}a_kg(k)$，对奇数 $m$ 另记 $F_m(g)=\sum_{0\le k\le(m-1)/2}a_kg(k)$。不写 $g$ 时取 $1$。允许任意正整数乘子，半长要求乘子为奇数。

当 $p\equiv1,3\bmod 8$ 时称为分裂型，写 $p=A^2+2B^2$，令 $x$ 为

$$
 X^2-\epsilon(4A^2-2p)X+p^2=0
$$

的唯一 $p$ 进单位根。当 $p\equiv5,7\bmod8$ 时称为惰性型。以下表中的 $\xi$ 是 $g$ 在 $z\mapsto-1/2-z$ 下的符号。

| $g$ | 素数 | $d$ | $\lambda$ | $E$ | $\xi$ |
|---|---|---|---|---|---|
| $1$ | 分裂 | $p$ | $x$ | $3$ | $1$ |
| $1$ | 惰性 | $p^2$ | $p^2$ | $5$ | $1$ |
| $o$ | 全部 | $p$ | $\epsilon p$ | $3$ | $-1$ |
| $e$ | 分裂 | $p$ | $p^2/x$ | $3$ | $1$ |

**定理。** 对表中每一行，存在同一个级数 $H(z)=\sum_{j\ge0}H_jz^j$，$H_j\in p^{E+j}\mathbb Z_p$，使得

$$
 \begin{aligned}
 S_{dm}(g)-\lambda S_m(g)&=-a_m m^3 H(m),\\
 F_{dm}(g)-\lambda F_m(g)&=-\xi\,a_{(m-1)/2}(m/2)^3 H(-m/2).
 \end{aligned} \tag{1}
$$

第二式中 $m$ 为奇数。因子 $a_k$ 一律含交错号。尤其两个左端分别除以 $-a_m m^3$ 和 $-\xi\,a_{(m-1)/2}(m/2)^3$ 后，所得差属于 $p^{E+1+v_p(3m)}\mathbb Z_p$。这是因为 $H(u)-H(v)\in p^{E+1}(u-v)\mathbb Z_p$。

对 $U=S,F$ 分别置 $c_S(m)=3v_p(m\alpha_m)$，$c_F(m)=3v_p(m\alpha_{(m-1)/2})$。写 $d=p^l$，则每个 $r\ge l$ 满足

$$
 U_{mp^r}(g)-\lambda U_{mp^{r-l}}(g)\ \in\
 p^{E+3(r-l)+c_U(m)}\mathbb Z_p. \tag{2}
$$

所以分裂型非加权和与全部奇素数的 $o$ 加权和均有 $3r$ 的精度。惰性型非加权和的两步精度为 $3r-1$。当 $p^{-E}H(1)$ 为单位时，两种截断、每个可用乘子、每一层在 (2) 都精确取到该估值。否则两种截断同时至少再高一阶。

分裂型 $S_{p^r},F_{p^r}$ 都是单位，相邻两层之比模 $p^{3r}$ 等于 $x$。惰性型对 $U=S,F$ 有

$$
 v_p(U_{p^{2j}})=2j,\qquad v_p(U_{p^{2j+1}})=2j+2\qquad(j\ge0). \tag{3}
$$

对任一奇素数还有 $v_p(U_{p^r}(o))=r$。这些结果将由 (1) 及下文的首层计算导出。

## 2. 数位权与除法

记 $\Gamma$ 为 Morita 函数，在正整数 $m$ 取 $(-1)^m\prod_{1\le j<m,\,p\nmid j}j$。因模 $p^h$ 全部单位之积为 $-1$，它一致连续并延至 $\mathbb Z_p$。若 $a(u)$ 为 $u\bmod p$ 在 $1,\ldots,p$ 中的代表元，有

$$
 \frac{\Gamma(u+1)}{\Gamma(u)}=
 \begin{cases}-u,&u\in\mathbb Z_p^\times,\\-1,&u\in p\mathbb Z_p,\end{cases}
 \qquad\Gamma(u)\Gamma(1-u)=(-1)^{a(u)}.
$$

后式从 $u=0$ 逐步递推，再用连续性即可。

存在 $f(X)\in1+X\mathbb Z_p[[X]]$ 在 $X\in p\mathbb Z_p$ 上表示

$$
 f(X)=\frac{\Gamma(1)\Gamma(1/2+X)}{\Gamma(1/2)\Gamma(1+X)},\qquad f(X)f(-X)=1.
$$

事实上令 $m_h=(p^h-1)/2$，多项式 $\prod_{1\le j\le m_h,\,p\nmid j}(1+X/j)$ 有逐系数收敛子列，且在 $p\mathbb Z_p$ 上一致收敛。把积写为 $\Gamma(1)\Gamma(1+m_h+X)/(\Gamma(1+m_h)\Gamma(1+X))$ 后取极限，最后应用反射式。这里以及下文，在 $p$ 进圆盘上恒等的收敛级数有相同系数，因为非零级数的首项在充分接近原点处占优。

对 $0\le i<p$ 置 $d_i=[i>n]$，

$$
 U_i(z)=f(pz)\frac{(1/2+pz)_i}{(1+pz)_i}
 =\frac{\Gamma(1)}{\Gamma(1/2)}
  \frac{\Gamma(1/2+i+pz)}{\Gamma(1+i+pz)}
  \big(p(z+1/2)\big)^{d_i}. \tag{4}
$$

分母常数项是单位，故 $[z^j]U_i\in p^j\mathbb Z_p$。去掉 $\alpha_{pk+i}$ 分子、分母内的 $p$ 倍数得 $U_i(k)=\alpha_{pk+i}/\alpha_k$。特别地 $U_0$、$U_n$ 在 $\mathbb Z_p$ 上取单位值。若 $i>n$，去掉线性因子 $p(z+1/2)$ 后仍是整限制级数。

取 $R$ 为 $\mathbb Z_p[t,(1-t)^{-1}]$ 的 $p$ 进完备化，$\mathcal A=R\langle z\rangle$ 是系数趋零的限制级数环。自然映射 $R\hookrightarrow\mathbb Z_p[[t]]$ 单射，因为每一个模 $p^b$ 的局部化都单射到形式幂级数环中。$1-t^p$ 模 $p$ 等于 $(1-t)^p$，所以在 $R$ 可逆。$t\mapsto t^p$、$t\mapsto-1$ 和 $\theta=t\partial_t$ 均连续。定义

$$
 \begin{aligned}
 T_tg&=z^3g(z)-t(z+1/2)^3 g(z+1),\\
 U(t)g&=\sum_{i=0}^{p-1}t^i U_i(z)^3 g(i+pz),\\
 Vg&=p^3 U_0(z)^3 g(pz).
 \end{aligned}
$$

这些算子只作用于 $z$，保留输入的 $t$ 系数。由数位端点的相邻项关系有

$$
 U(t)T_t=T_{t^p}V. \tag{5}
$$

具体地，$U_i(z)(pz+i)=U_{i-1}(z)(pz+i-1/2)$ 对 $1\le i<p$ 成立，且 $U_{p-1}(z)(pz+p-1/2)=p(z+1/2)U_0(z+1)$。相邻项抵消只剩首尾，给出 (5)。

$T_tz^k$ 首项为 $(1-t)z^{k+3}$。多项式长除不损失精度，故唯一分解

$$
 f=\Pi_t f+T_t\Delta_t f,\qquad \deg\Pi_t f\le2
$$

及 $\Pi_tT_t=0$、$\Delta_tT_t=1$ 由多项式稠密性连续延到 $\mathcal A$。同理适用于 $t^p$。令 $P=R[z]_{\le2}$，

$$
 \Phi(t)=\Pi_{t^p}U(t)|_P.
$$

若 $f\in\mathcal A$，则 $[z^j]U(t)f\in p^jR$，这是代入 $i+pz$ 并用 (4) 的直接结果。由于 $\deg\Delta_{t^p}z^k\le k-3$，有

$$
 [z^j]\Delta_{t^p}U(t)f\in p^{j+3}R,\qquad
 [z^j]\Pi_{t^p}U(t)f\in p^jR\quad(0\le j\le2). \tag{6}
$$

## 3. 随参数变化的配对

在列基 $(1,z,z^2)$ 中，商空间上的 $\theta+z$ 写作 $\theta+A(t)$，其中

$$
 L=\frac{t}{1-t},\qquad
 A(t)=\begin{pmatrix}0&0&L/8\\1&0&3L/4\\0&1&3L/2\end{pmatrix}.
$$

这是 $T_t1=0$ 在商中给出的三次项关系。直接计算可见 $(\theta+z)T_t=T_t(\theta+z)$，且 $(\theta+pz)U(t)=U(t)(\theta+z)$。目标商上用 $(\theta+pz)T_{t^p}=T_{t^p}(\theta+pz)$。因此由 (5) 得到矩阵方程

$$
 \theta\Phi(t)=\Phi(t)A(t)-pA(t^p)\Phi(t). \tag{7}
$$

定义

$$
 G(t)=\frac1{1-t}
 \begin{pmatrix}0&0&1\\0&-1&-L/2\\1&-L/2&(L-L^2)/4\end{pmatrix}.
$$

由 $\theta L=L(1+L)$ 逐项相乘得 $\theta G=A^\top G+GA$。由 (7)，$C(t)=\Phi(t)^\top G(t^p)\Phi(t)$ 满足同一线性方程 $\theta C=A^\top C+CA$。当 $t=0$ 时，

$$
 \Phi(0)g=U_0(z)^3g(pz)\bmod z^3,\qquad
 G(0)(g,h)=[z^2]g(z)h(-z).
$$

因为 $U_0(z)U_0(-z)=1$，所以 $C(0)=p^2G(0)$。在 $\mathbb Q_p[[t]]$ 中初值唯一确定解。事实上，求 $t^k$ 项时需反演的算子是 $kI-(X\mapsto A(0)^\top X+XA(0))$，括号中的两项是可交换的幂零算子，故对 $k\ge1$ 可逆。用 $R$ 的单射性把等式带回 $R$，即得

$$
 \Phi(t)^\top G(t^p)\Phi(t)=p^2G(t). \tag{8}
$$

这一步保证可以在 $t=-1$ 代入，不要求原点的形式展开在 $-1$ 收敛。

由 $\det G(t)=(1-t)^{-3}$，令 $Q=(1-t^p)/(1-t)$，则 $(\det\Phi(t))^2=p^6Q^3$。因 $Q/(1-t)^{p-1}\in1+pR$，取收敛的二项式展开可得

$$
 \det\Phi(t)=p^3(1-t)^{3n}\left(\frac{Q}{(1-t)^{p-1}}\right)^{3/2}.
$$

两边平方相等，在 $t=0$ 都等于 $p^3$，故在整环 $R$ 中符号确定。令 $\phi$ 表示模 $p$ 二次特征，$\delta=\phi(2)$。在 $-1$ 处，除以 $p^3$ 的行列式平方为 $1$，模 $p$ 等于 $2^{3n}\equiv\delta$。因此

$$
 \det\Phi(-1)=\delta p^3. \tag{9}
$$

## 4. 反射与两条各向同性直线

以下把 $t$ 固定在 $-1$，简记 $T,U,\Pi,\Delta,\Phi,G$。置

$$
 Jg(z)=g(-1/2-z),\qquad Kg(z)=g(1/2-z).
$$

有 $JT=-TK$。对 $g\in\mathbb Z_p[z]_{\le2}$ 且 $Jg=\xi g$，设

$$
 h_g=\Delta Ug,\qquad
 M_g(z)=\sum_{i>n}(-1)^iU_i(z)^3g(i+pz)=(z+1/2)^3 Q_g(z).
$$

其中 $Q_g$ 为整限制级数。无进位块 $Ug-M_g$ 在 $J$ 下符号为 $\xi$，且

$$
 Q_g(-3/2-z)=\xi Q_g(z). \tag{10}
$$

验证时记 $u=i+pz$，$D(u)=\Gamma(1)\Gamma(1/2+u)/(\Gamma(1/2)\Gamma(1+u))$。反射式给

$$
 \frac{D(-1/2-u)}{D(u)}
 =(-1)^{a(-u)-a(1/2-u)}=(-1)^{n-pd_i}.
$$

对 $i\le n$ 用 $(i,z)\mapsto(n-i,-1/2-z)$。对 $i>n$，去掉 $p(z+1/2)$ 后用 $(i,z)\mapsto(p+n-i,-3/2-z)$。两种变换都送 $u$ 到 $-1/2-u$，三次幂带来的符号正好被 $(-1)^i$ 之变号抵消。

由 (10)，$M_g-\xi JM_g=T(Q_g(z-1))$，从而

$$
 Ug-\xi JUg=T(Q_g(z-1)),\qquad
 J\Phi g=\xi\Phi g,\qquad h_g+\xi Kh_g=Q_g(z-1). \tag{11}
$$

后两式由唯一分解得到。这说明 $\Phi$ 同时保持偶平面 $\langle1,e\rangle$ 和奇线 $\langle o\rangle$。

代入 $G(-1)$ 可得 $G(1,1)=G(e,e)=0$、$G(1,e)=1$。因此 $G(u+ve,u+ve)=2uv$，在 $\mathbb Q_p$ 上恰有两条各向同性直线。由 (8)，可逆的偶平面作用保持或交换这两条直线。结合 (6)，对整输入，输出的 $e$ 坐标总属于 $p^2\mathbb Z_p$，因为 $[z^2]e=2$。于是仅有

$$
 \begin{array}{lll}
 \text{I}&\Phi1=x\,1,\quad\Phi e=(p^2/x)e,& v_p(x)=0,\\
 \text{II}&\Phi1=y e,\quad\Phi e=(p^2/y)1,& v_p(y)=2.
 \end{array} \tag{12}
$$

这里暂以 $x$ 表示第一种情况下的单位。由 (9)，奇线上的作用在 I 为 $\delta p$，在 II 为 $-\delta p$。因此模 $p$ 有

$$
 \operatorname{tr}\Phi\equiv(\Phi1)(0)\equiv S_p\pmod p. \tag{13}
$$

第二个同余来自 $U1(0)=S_p$ 及 (6)。I 对应非零迹模 $p$，II 对应零迹模 $p$。

## 5. 用一次迹识别素数类型和单位根

现在使用 Gross–Koblitz 公式以及 Ono 的有限域特殊值定理。先在 $\mathbb Q_p\langle z\rangle$ 的单项式基中取对角线之和。$U,V,\Delta U$ 的行范数趋于零，由 (6) 即见。对行范数趋零的算子 $B$ 和有界算子 $D$，$\operatorname{tr}(DB)=\operatorname{tr}(BD)$。事实上 $D_{ij}B_{ji}$ 在有限对集合外趋零，先用 $B$ 的第 $j$ 行估计，再对有限个 $j$ 用 $D$ 的第 $j$ 列趋零。故由 $U=\Pi U+T\Delta U$ 和 $\Delta UT=V$ 得

$$
 \operatorname{tr}\Phi=\operatorname{tr}U-\operatorname{tr}V.
$$

算子 $g\mapsto W(z)g(i+pz)$ 的迹为 $W(-i/(p-1))/(1-p)$，因为对角线第 $j$ 项是 $\sum_{a=0}^j W_a\binom{j}{a}i^ap^{j-a}$，按 $a$ 先后求和即得。

令 $\omega$ 为 Teichmüller 特征，所有乘法特征包括平凡特征均在零点取值零，写 $\mathcal J(\chi,\phi)=\sum_{u\in\mathbb F_p}\chi(u)\phi(1-u)$。我们用到

$$
 U_i\left(\frac{-i}{p-1}\right)=-\mathcal J(\omega^{-i},\phi)\quad(0\le i\le p-2),
 \qquad U_{p-1}(-1)=p. \tag{14}
$$

为核准符号，取 $0<i<p-1$ 且 $i\ne n$，置 $u=i/(p-1)$、$B_u=\Gamma(u)\Gamma(1/2)/\Gamma(1/2+u)$。由 (4) 及反射式，$a(u)=p-i$、$a(1/2-u)=n+1+i-pd_i$ 给出左端 $B_u[p(u-1/2)]^{d_i}$。按 [Gross–Koblitz 公式的负幂约定](https://arxiv.org/html/2308.01522v1)，$g(\omega^{-j})=-\pi^j\Gamma(j/(p-1))$，$0\le j<p-1$，$\pi^{p-1}=-p$，按 $\pi\equiv\zeta_p-1\bmod(\zeta_p-1)^2$ 选取。对非平凡积使用高斯和商得

$$
 \mathcal J(\omega^{-i},\phi)
 =-(-p)^{d_i}
 \frac{\Gamma(u)\Gamma(1/2)}{\Gamma(u+1/2-d_i)}
 =-B_u[p(u-1/2)]^{d_i}.
$$

若 $d_i=1$，最后一步用了 $u-1/2$ 是单位。$i=0$ 时左端权重为 $1$，Jacobi 和为 $-1$。$i=n$ 时权重为 $-1/\Gamma(1/2)^2=\epsilon$，Jacobi 和为 $-\epsilon$。$i=p-1$ 时由 (4) 及 $-1/2$ 处的递推得权重 $p$。这证明了 (14)。

由于 $(-1)^{p-1}=1$，末项 $p^3/(1-p)$ 正好与 $\operatorname{tr}V$ 消去。于是

$$
 \operatorname{tr}\Phi
 =\frac1{p-1}\sum_\chi \chi(-1)\mathcal J(\chi,\phi)^3
 =p^2\,{}_3F_2\!\left(\begin{matrix}\phi,\phi,\phi\\
 {\bf1},{\bf1}\end{matrix}\,;\,-1\right)_p. \tag{15}
$$

末式采用 Greene 归一化。具体地，${}_3F_2(-1)_p=\frac p{p-1}\sum_\chi\binom{\phi\chi}{\chi}^3\chi(-1)$，而

$$
 p\binom{\phi\chi}{\chi}=\chi(-1)\mathcal J(\phi\chi,\bar\chi)
 =\phi(-1)\mathcal J(\phi\chi,\phi),
$$

其中用 $u\mapsto u/(u-1)$ 换元。再把 $\phi\chi$ 改名为 $\chi$ 即得 (15)。

由 [Ken Ono, *Values of Gaussian Hypergeometric Series*, Theorem 6(iii), pp. 12–13](https://uva.theopenscholar.com/files/ken-ono/files/027.pdf#page=13)，取其参数 $8$，好约化条件 $p\nmid8(8-4)$ 涵盖每个奇素数，得到

$$
 \operatorname{tr}\Phi=
 \begin{cases}
  \delta(4A^2-p),&p\equiv1,3\bmod8,\quad p=A^2+2B^2,\\
  -\delta p,&p\equiv5,7\bmod8.
 \end{cases}
$$

因此由 (13)，分裂时必为 I，惰性时必为 II。分裂时 $\delta=\epsilon$，减去奇线迹可得 $x+p^2/x=\epsilon(4A^2-2p)$。惰性时 $-\delta=\epsilon$。两种情况下都有 $\Phi o=\epsilon p\,o$，这就完成 (12) 中所有所需常数的识别。

## 6. 全长及半长的同一边界级数

对 (11) 中的 $g$，任意 $m$ 有

$$
 S_{pm}(g)-S_m(\Phi g)=S_m(Th_g)=-a_m m^3 h_g(m). \tag{16}
$$

第一步按数位分组，第二步用 $a_{k+1}(k+1)^3=-a_k(k+1/2)^3$ 逐项抵消。若 $m=2z+1$，半长末块恰好少去尾段 $M_g(z)$，所以

$$
 \begin{aligned}
 F_{pm}(g)-F_m(\Phi g)
 &=-a_{z+1}(z+1)^3 h_g(z+1)-a_z M_g(z)\\
 &=a_z(m/2)^3[h_g(z+1)-Q_g(z)]\\
 &=-\xi\,a_z(m/2)^3 h_g(-m/2).
 \end{aligned} \tag{17}
$$

末步使用 (11) 在 $z+1$ 的值。这样，当 $\Phi g=\lambda g$ 时，取 $H=h_g$ 已证 (1)，系数估计来自 (6)。

若是惰性型且 $g=1$，则 $\Phi1=y e$、$\Phi^2 1=p^2$。全长两次应用 (16) 给出

$$
 H(z)=y h_e(z)+p^3U_0(z)^3 h_1(pz).
$$

半长也给同一 $H$，因为

$$
 \frac{a_{pm}}{a_m}=U_0(m)^3,\qquad
 \frac{a_{(pm-1)/2}}{a_{(m-1)/2}}=(-1)^n U_n((m-1)/2)^3=U_0(-m/2)^3.
$$

最后一个等式来自第 4 节无进位配对 $i=0$ 的变换。由 $v_p(y)=2$、(4)、(6)，$[z^j]H\in p^{5+j}\mathbb Z_p$。至此 (1) 全部成立。

上述两个比值都是单位，故在 (1) 中以 $mp^{r-l}$ 代 $m$ 即得 (2)。分裂型的单位及层比由 $S_1=F_1=1$ 和 (2) 递推。惰性型由 (16) 和 (17) 得 $S_p,F_p\equiv3y/16\bmod p^3$，而 $p\ge5$，故二者估值皆为 $2$。再用 (2) 及 $3r-1>r+(r\bmod2)$ 对 $r\ge2$ 归纳得到 (3)。同理 $o(0)=1$ 给出加权和估值 $r$。

## 7. 结果边界和复算

* [Beukers–Delaygue，猜想 1.3–1.5](https://arxiv.org/pdf/1805.02467#page=3) 讨论的 $d=3$、参数 $-1$ 的单位根问题，对应这里的分裂型。$m=1$ 的全长比值极限由 (2) 直接确定。系数符号须单独核对。该 PDF 猜想 1.4 的显示式 $2(2B^2-A^2)$ 在 $p=17=3^2+2\cdot2^2$ 给出 $-2$，直接有限和 $S_{17}\equiv2\bmod17^2$。还应将该文引用的 $\eta$ 乘积与它列出的二次型分开。展开 $\eta(\tau)^2\eta(2\tau)\eta(4\tau)\eta(8\tau)^2$ 至 17 次，其第 11、17 次系数分别为 $14,2$。直接求和得 $S_{11}\equiv-14\bmod121$、$S_{17}\equiv2\bmod289$。这两例与系数乘以 $\chi_{-4}(p)$ 相合。本文使用 (15) 导出的 $\epsilon(4A^2-2p)$。此处的交错和与参数 $+1$ 的非交错和应分开。
* [Guo–Zudilin，第 3.3 节式 (3.10)、(3.11)](https://arxiv.org/pdf/2001.02311#page=12) 已给出 $m=1$、$o=4z+1$ 时全长和半长的 $p^{3r}$ 递推。本文把注意力放在共同边界、一般乘子和配对上。关于更早的撤回记录及重叠，见[说明](README.md)。
* [iis:2612.01410，定理 1.1、1.3](https://isitsolved.com/journal/2612.01410/prime-power-supercongruences-for-weighted-sums-of-cubes) 已给出包含 $X=-1/64$ 惰性型的两步估计和分别的插值。其定理 1.2 处理 $X=+1/64$ 的普通一步情形。当前笔记从同一配对得到交错情形、线性及二次权和两种截断的共同边界。相关工作的完整优先权仍需另核。
* 同目录的 **check_d3_pairing.py** 用 Python 3.9 以上标准库运行，无需输入。它用 $0,\ldots,11$ 上的精确有理数值做 Newton 插值，独立重建 $U$ 对 $1,16e,o$ 的作用模 $p^{12}$。因为第 $j$ 项系数至少含 $p^j$，高次部分按首一多项式 $\prod_{j=0}^{11}(z-j)$ 取余仍在 $p^{12}$ 中。随后直接作 $T$ 除法，核对三列及 $h_g$ 的阶。另由正交性把 (15) 左边的特征和化为 $\sum_{x,y\in\mathbb F_p^\times}\phi((1-x)(1-y)(1+1/(xy)))$ 独立算迹。
* 脚本分离 $\alpha_k$ 的 $p$ 次幂与单位部分，直接求模 $p^{36}$ 的全长、半长和。扣除 $a_m m^3$ 或 $a_{(m-1)/2}(m/2)^3$ 带来的精度损失后，再将 (1) 中 $g=1,o$ 的两边比较到 $p^{12}$。样本含 $p\mid m$、中央二项式有进位及连续进位情形。对 $p=3,5,7,11,13,17,19,23,29,31,41$，正常结束标记为 **D3_OK,11,264,528**，即 264 组截断、528 个归一化边界。惰性素数 $23$ 的 $g=1$ 样本有 $v_{23}(H(1))=6$，由 (1) 得两种截断都一致至少多一阶。有限检验只作辅助。
