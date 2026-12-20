# 连续任意数位的两条三角和

独立补充，供交叉审读。只用[反射稿](../clausen/reflection.md)第 2–7 节的算子、水平反射和整格引理。以下另证初始整除，不使用该稿第 8 节、移位 Clausen 平方公式、孙氏合稿或有限权压缩引理。第二个三角和使得首位奇、下一位偶及其后的数位也能逐个传递。

## 1. 定理

设 $p\ge5$，$u\in\mathbf Q\cap\mathbf Z_p$，$0<u<1$，$v=1-u$，$\nu=uv$，$u'=(u+[-u]_p)/p$，$h=\min([-u]_p,[-v]_p)$。记

$$
 a_n(u)=\frac{(u)_n(v)_n}{2^n(n!)^2},\quad
 P_{0,u}(n)=1,\qquad P_{1,u}(n)=\frac{n(n-1)-2\nu}{2},
$$
$$
 Z_s^i(u;m)=\sum_{a+b<mp^s}a_a(u)a_b(u)P_{i,u}(a+b)
 \qquad(i=0,1;\ m\ge1;\ s\ge0).
$$

这里 $a,b$ 为非负下标，$Z_s^0=L_s$。用反射稿的中心单数位算子

$$
 S_u f(x)=\sum_{b<p} w_b(x)f(px+b),\qquad
 w_b(n)=a_{pn+b}(u)/a_n(u'),\qquad
 D_uf=x^2f(x)-B_u(x)f(x+1),\quad B_u(x)=\tfrac12(x+u)(x+v).
$$

**命题。** 令 $j$ 为 $i+h$ 的模二余数。存在唯一 $c_i(u)\in\mathbf Z_p$ 和限制幂级数 $f$，满足

$$
 S_u(x^i)=c_i(u)x^j+D_{u'}f,\qquad v_p(c_i(u))=j.
$$

对于任意 $m,s\ge1$，有

$$
 \boxed{Z_s^i(u;m)-c_i(u)^2 Z_{s-1}^j(u';m)\in p^{3s}\mathbf Z_p.} \tag{A}
$$

不限制数位的奇偶顺序，允许同一数位两阈值相等、某个参数为零模 $p$ 及 $u=1/2$。

从 $i_0=0,\ u_0=u$ 出发，置 $u_{a+1}=u_a'$，$i_{a+1}\equiv i_a+h(u_a)\bmod2$，$C_r=\prod_{a<r}c_{i_a}(u_a)$。对 $s\ge r$，迭代给

$$
 L_s(u;m)-C_r^2 Z_{s-r}^{i_r}(u_r;m)
 \in p^{\,3(s-r+1)+2\sum_{a=1}^{r-1}i_a}\mathbf Z_p. \tag{B}
$$

确实第 $a$ 步误差下界为 $3(s-a)+2\sum_{b=1}^a i_b$，相邻差为 $-3+2i_{a+1}<0$。若 $r$ 是首次回到状态 0 的正步数，右边指数恰为 $3s+1-r$。首位偶时 $r=1$。首位奇时，$r$ 为下一次奇阈值出现的步数（含首位），中间允许任意多个偶阈值。轨道纯周期使得此 $r$ 总存在。若无序参数平稳且 $h$ 奇，两步矩阵的平方为 $-p$ 倍恒等，所以 $C_2=-p$。

## 2. 反射固定向量

先取 $u\ne1/2$，并假设整个轨道至少一个 $h>0$。下文所有 $T_{M,u}$ 为三角和泛函，$K_{M,u}$ 为最后一条反对角线的求和泛函，权重均为 $a_a(u)a_b(u)$。写 $B=B_u$，$\widetilde B=B_{u'}$，$R_u(x,y)=B(x)+B(y)$。因 $x^2-B(x)=D_u 1$，沿第一坐标作精确裂项，再加上第二坐标，得

$$
 T_{M,u}(P_{i,u}(x+y))
 =T_{M,u}(x^iy^i)-iK_{M,u}(R_u). \tag{C}
$$

反射稿的四维商上相应的向量为 $\mathcal Z_0=E_0$ 和 $\mathcal Z_1=E_2-2\kappa E_3$，因为 $\kappa=1/2-u$ 且 $\lambda_u(R_u)=1-2u$。由该稿 (11)，$\mathcal J_{1/2}$ 固定这两个向量。又由 (10) 及行列式，中心单数位矩阵在 $h$ 偶时为对角，奇时反对角，非零的第零行元素是单位，第一行元素恰有一位。这给出命题中 $g=S_u(x^i)=c x^j+D_{u'}f$ 的分解，其中 $c=c_i(u)$。

用反射稿的 $V,W$ 分别对 $b+d\ge p$ 与 $b+d=p-1$ 求和。设

$$
 H=-V(x^iy^i)-iW(R_u)+j c^2 R_{u'}
 -\frac12\Big\{\widetilde B(x) f(x+1)(g(y)+cy^j)
       +\widetilde B(y) f(y+1)(g(x)+cx^j)\Big\}. \tag{D}
$$

由 $g(x)g(y)-c^2 x^j y^j$ 的对称裂项，(C) 的两边数位分块后给出精确等式

$$
 Z_s^i(u;m)-c^2Z_{s-1}^j(u';m)=K_{mp^{s-1},u'}(H). \tag{E}
$$

在四维商上则由反射稿 (9) 得

$$
 \mathcal F(\mathcal Z_i)=c^2\mathcal Z_j+\lambda_{u'}(H) E_3 .
$$

由 (12) 的反射相容，两边被反射固定，而 $E_3$ 取负，故 $\lambda_{u'}(H)=0$。

## 3. 初始格和关键端点

记 $k=p-1-h$。按照 $[-a]_p=h$、$[-b_*]_p=k$ 排列输入 $\{a,b_*\}=\{u,v\}$，写 $\alpha=a'$，$\beta=b_*'$，当 $h=k$ 可任选。反射稿第 7 节引理对 $V(x^iy^i)$ 和 $W(R_u)$ 均适用，因 $R_u$ 在所有同根点和异根点均为零。由 $f\in p^2\mathbf Z_p\langle x\rangle$、$f/p^2$ 模 $p$ 是常数、$g\bmod p$ 为常数以及 $j c^2\in p^2\mathbf Z_p$，得到 $H\in p^2 I_{u'}$，且 $H(-\alpha,-\alpha)=0$。此外

$$
 Y=H/p^2\equiv A\,R_{u'}(x,y)+D\,(x+\alpha)(y+\alpha)\pmod p. \tag{F}
$$

用该稿的 $\zeta(n)$ 系数界即可见 $Y\in\mathcal K_{u'}$，一旦 $Y\equiv0\bmod p$ 还有 $Y/p\in\mathcal K_{u'}$。具体地 $[x^n]g$ 的估值至少为 $\zeta(n)$，$[x^n] f$ 的估值至少为 $\zeta(n+2)$。平移 $x\mapsto x+1$ 保留这一非降界，乘 $\widetilde B$ 后至少保留 $\zeta(n)$，各乘积再用 $\zeta(a)+\zeta(b)\ge\zeta(a+b)$。故 $H$ 的总次数 $n$ 系数估值至少为 $\zeta(n)$。

先设 $\alpha-\beta$ 为单位，求 $H(-\beta,-\beta)$。置 $r_b=w_b(-\beta)$，$X_b=b-p\beta$，则 $r_b=0$ 对 $b>k$，且

$$
 B(X_b)r_b=X_{b+1}^2r_{b+1}\quad (0\le b<p-1),
 \qquad B(X_{p-1})r_{p-1}=0.
$$

对求和范围 $0\le b,d<p$，将末式和递推用于 $b+d\ge p-1$ 的两项，得

$$
 \sum_{b+d\ge p-1}\big(B(X_b)+B(X_d)\big)r_br_d
 =\sum_{b+d\ge p}(X_b^2+X_d^2)r_br_d.
$$

因此 $(V(x^iy^i)+iW(R_u))(-\beta,-\beta)$ 对 $i=0,1$ 分别等于

$$
 \sum_{b+d\ge p}P_{i,u}(X_b+X_d)\,r_br_d. \tag{G}
$$

(D) 在此点的其他项全为零。

**不用平方公式的端点计算。** 置

$$
 a_*=u-p\beta,\quad b^*=v-p\beta,\quad c_*=1-p\beta,
 \qquad E(z)=\sum_{b=0}^k e_b z^b,\quad
 e_b=\frac{(a_*)_b(b^*)_b}{(c_*)_b b!}.
$$

一个上参数为 $-k$，故多项式确实终止，$b>k$ 时取 $e_b=0$。因 $c_*=(1+a_*+b^*)/2$，方程
$z(1-z)E''+c_*(1-2z)E'-a_*b^*E=0$
在 $z\mapsto1-z$ 下不变。$c_*$ 非整数，常数项确定原点幂级数解，由首项得 $E(1-z)=(-1)^k E(z)$。

又 $r_b=r_0\,2^{-b}e_b\, b!/(c_*)_b$。末因子对 $b<p$ 恒同余于 $1\bmod p$。当 $b+d\ge p$ 时 $e_b e_d\in p^2\mathbf Z_p$，因阈值 $h,k$ 互补，分别比较第一项的 $a$ 与第二项的 $b_*$、第一项的 $b_*$ 与第二项的 $a$，两处各有一个阈值被越过。故可写

$$
 E(z)^2=L(z)+p^2z^p J(z),\qquad L,J\in\mathbf Z_p[z],\quad \deg L,\deg J<p.
$$

由反射对称性，
$z^pJ(z)-(1-z)^pJ(1-z)=(L(1-z)-L(z))/p^2$
是次数 $<p$ 的整多项式。模 $p$ 取次数 $\ge p$ 的部分，得到 $J(z)+J(1-z)=0$。于是 $J(1/2)=J''(1/2)=0\bmod p$。

取 $\theta=z\,d/dz$。(G) 模 $p^3$ 等于

$$
 r_0^2\left.P_{i,u}(\theta)\big(p^2z^p J(z)\big)\right|_{z=1/2}.
$$

这里 $b!/(c_*)_b$ 的修正与 $X_b+X_d-(b+d)=-2p\beta$ 对每一项均多给一位。因 $\theta^2-\theta=z^2\,d^2/dz^2$，$z^p$ 的一阶、二阶导数模 $p$ 为零，上式对两个 $i$ 都在 $p^3$ 内。

于是 (F) 的第二系数 $D$ 为零。而 $\lambda_{u'}(Y)=0$ 与 $\lambda_\alpha(R_{u'})=1-2\alpha$ 使 $A$ 也为零。此处用 $\alpha-\beta$ 为单位，$\lambda$ 的模 $p$ 值仅依赖输入模 $p$，由反射稿第 7 节的 $J_Y,P_Y$ 估计保证。

## 4. 重合剩余类与递推

即使 $\alpha-\beta$ 不是单位，(F) 中 $A,D$ 也仅依赖最初一位 $[-u]_p$。它们由 $x^2$ 和 $xy$ 两个系数分别确定。具体如下。

* $w_b(x)$ 的 $[x^a]w_b/p^a\bmod p$ 对 $a=0,1,2$ 仅依赖最初一位。第 2 节的 $U(X)$ 的完整块模 $p$ 贡献 $1-X^{p-1}$，所以不影响前三项。提出 $p(x+\alpha)$、$p(x+\beta)$ 后的单位常数模 $p$ 同样只依赖最初一位。
* $V(x^iy^i)$ 的两型系数只涉及上述单位常数、$b^i d^i$ 和阈值。$W(R_u)$ 的系数由反射稿第 7 节局部引理给出，除首位权数据外只使用 $R_u$ 模 $p$ 的值与一、二阶导数。特别地，输入两阈值碰撞时，可用 $R_u(px+h,py+h)=p^2 R_{u'}(x,y)$ 直接代替例外对。
* $g$ 的前三个系数除以相应 $p$ 幂后的模 $p$ 值仅用首位权数据，因 $g=\sum_b w_b(x)(px+b)^i$。$f/p^2\bmod p=2[x^2]g/p^2\bmod p$。若 $j=0$，$g+c\bmod p$ 为首位所定常数。若 $j=1$，$g+cx\bmod p$ 为零，且 $c/p\bmod p=[x]g/p\bmod p$。这处理了 (D) 的其余项。

保持 $b_0=[-u]_p$ 不变，改取 $u^*=(b_0+p)/(p^2-1)$，其循环数位为 $b_0,1$。输出阈值互异且有一位正阈值。于是 $A=D=0$ 对原参数也成立。故 $H/p^3\in\mathcal K_{u'}$，标量为零。反射稿第 7 节加强引理逐步给 $W_{s-1}\cdots W_1H\in p^{3s}$。由 (E) 及 $K_{pM,u}(H)=K_{M,u'}(WH)$ 得 (A)。

最后对 $u=1/2$ 或轨道各 $h$ 全零的情形，以保留前 $N$ 个数位后追加一位 1 再循环的参数逼近，恰如反射稿第 9 节。固定非负整点上的权值连续，统一的 $\zeta$ 尾估计和 Newton 插值（亦可用系数紧性）给单步权的 Gauss 连续性。降次消元有界故 $c_i$ 同样连续。每个 $m,s$ 的有限同余取极限，且 $v_p(c_i)=j$ 保留。全证完毕。

## 5. 数值检验

[独立交叉积脚本](two_state_tests.py) 调用[对称平方系数递推](clausen_independent.py)，直接计算两个带权和，不使用数位权或 $c_i$。具体令
$G_n=[z^n]\,{}_2F_1(u,1-u;1;z/2)^2$，$G_{-1}=0,\ G_0=1$。由 $\theta^2 f=z(\theta f+\nu f)/(2-z)$ 对 $G=f^2$ 求三阶导数消去 $f,\theta f$，比较系数得

$$
 4n^3G_n=2(2n-1)(n(n-1)+2\nu)G_{n-1}-(n-1)((n-2)n+4\nu)G_{n-2}.
$$

到 $G_{N-1}$ 为止预留 $3v_p((N-1)!)$ 位，每步扣除 $3v_p(n)$ 位。用两个不同的 $(s,m)$ 消去式 (A) 或 (B) 中的乘子，检查必要的交叉积同余。在无序参数稳定且 $h$ 奇时也直接检查 $C_2^2=p^2$ 的公式。$p=5,7,11$ 共 2088 个逐步交叉积检验，348 个精确取等。另有 134 个首次返回检验，65 个精确取等，见[输出](two_state_tests.txt)。这些检验不能独立确定移动参数下的 $c_i$。

**小素数边界。** 若照搬到 $p=3,\ u=1/2$，两位 $h$ 都为奇数，纯两步结论在 $s=2,\ m=1$ 就失败。直接取 $a_j=32^{-j}\binom{2j}j^2$ 求和得

$$
 L_2(1/2;1)-9L_0(1/2;1)
 =-\frac{1045529792901}{137438953472}
 \equiv81\pmod{243}.
$$
