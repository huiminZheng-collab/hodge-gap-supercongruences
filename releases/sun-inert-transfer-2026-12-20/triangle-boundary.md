# 中心三角截断的精确边界与一阶障碍

2026-12-20。研究笔记。下文的一阶标量消失仍待证明。有限检验见[检验脚本](checks/multipliers.py)与[复算记录](checks/multipliers.txt)，未用来推出全称同余。

## 1. 记号与进位

取 $p\equiv5,7\bmod8$，$u=1/4,\ v=1-u$，
$$
 a_n=\frac{(u)_n(v)_n}{2^n n!^2},\qquad
 B(x)=\frac{(x+u)(x+v)}2,\qquad
 (df)(x)=x^2 f(x)-B(x)f(x+1).
$$
有 $(n+1)^2 a_{n+1}=B(n)a_n$。对非负整数指标置
$$
 T_N(F)=\sum_{i+j<N}a_i a_j F(i,j),\qquad
 J_N(H)=\sum_{i+j=N-1}a_i a_j H(i,j).
$$
中心平方恒等式给出 $T_N(1)=L(N)=\sum_{n<N}\binom{2n}nG_n/128^n$。

记 $\mathcal A=\mathbb Z_p\langle x\rangle,\ \mathcal R=\mathbb Z_p\langle x,y\rangle$，取系数上确界范数。对 $R=p^r$，$0\le b<R$，先在非负整数上定义 $w^{(R)}_b(x)=a_{Rx+b}/a_x$，解析延拓见下节。记
$$
 \begin{aligned}
 S_R f(x)&=\sum_{b<R} w_b^{(R)}(x) f(Rx+b),\\
 V_R F(x,y)&=\sum_{b+d\ge R} w_b^{(R)}(x)w_d^{(R)}(y) F(Rx+b,Ry+d),\\
 W_R H(x,y)&=\sum_{b+d=R-1} w_b^{(R)}(x)w_d^{(R)}(y) H(Rx+b,Ry+d).
 \end{aligned}
$$
各数字均在 $[0,R-1]$，省略下标时 $R=p$。按末 $r$ 位分组，
$$
 T_{RN}(F)=T_N((S_R\otimes S_R)F)-J_N(V_RF),\qquad
 J_{RN}(H)=J_N(W_RH).                                      \tag{1}
$$
特别地 $S_R=S^r,\ W_R=W^r$。对 $R=p^2$，进位来自高位或高位和为 $p-1$ 且低位进位，故
$$
 V_{p^2}1=V(S1\otimes S1)+W(V1).                            \tag{2}
$$

## 2. 解析权与单变量恒等式

对 $a=u,v$，记 $b_a=[-a]_p$、$a'=(a+b_a)/p$。$a'$ 置换两参数。对 $X=px$，单数字权为
$$
 w_b(x)=2^{-b}\langle2\rangle^{-(p-1)x}
 \prod_{a=u,v}\frac{\Gamma_p(1)\Gamma_p(a+X+b)}
                    {\Gamma_p(a)\Gamma_p(1+X+b)}
 \prod_{a:\ b>b_a}p(x+a'),\qquad
 \langle2\rangle=2/\omega_p(2).                         \tag{3}
$$
由完整块消去可在非负整数上验证。去掉 $2^{-b}\langle2\rangle^{-(p-1)x}$ 的余项是
$$
 \lim_l \prod_{a=u,v}\prod_{\substack{1\le j\le[a-1]_{p^l}\\p\nmid j}}(1+X/j)
 \ \prod_{a=u,v}\frac{(X+a)_b}{(1+X)_b}
$$
沿逐系数收敛子列在 $X=px$ 的取值。平移 $px$ 个位置后只余首尾单位因子。注意 $[a-1]_p=p-1-b_a$。因 $\log(2^{p-1})\in p\mathbb Z_p$，$w_b$ 的第 $i$ 项估值至少 $h(i)=i-v_p(i!)$。同一界适用于 $S(\mathcal A)$ 和多位权，因 $f(px+b)$ 第 $i$ 项在 $p^i$ 中，且 $h(j)+h(i-j)\ge h(i)$。这里要保留阶乘损失。

令 $Q=p^2,\ \eta=S^2 1$。所需单变量输入为
$$
 \eta=-p+df,\qquad f\in p^3\mathcal A.                  \tag{4}
$$
下面列出一条推导。$d$ 作用于 $x^j$ 的首项是 $x^{j+2}/2$，降次消元不损精度，故 $\mathcal A=d\mathcal A\oplus\langle1,x\rangle$，对多项式的有界商与余式映射按连续性延拓。相邻数字消去后
$$
 S d=p^2d C,\qquad Cg(x)=w_0(x)g(px).
$$
因此 $S$ 在二维商上作用。其迹可由 [周期权稿](greene-extension.md) 第 3 节同样的固定点与 Gross--Koblitz 计算获得，细节如下。

写 $q=p^r$。$C^r$ 的迹为 $1/(1-q)$，恰好消去 $S^r$ 的末端 $k=q-1$ 贡献 $q^2/(1-q)$。这里按直和取迹合法。$S$ 的输出行范数趋零，可用有限秩逼近，有限秩迹在范数下连续且在有界换基下不变。两个上参数在反射中不留 $(-1)^k$，而 (3) 的幂因子在周期 $k$ 上留下 $\omega_q^{-k}(2)$，因为 $2$ 的主单位部分恰好消去。具体地，$k=\sum_i d_i p^i$，周期点 $x_0=k/(q-1)$、$px_{i+1}=x_i+d_i$ 满足 $(p-1)\sum_i x_i=\sum_i d_i$。在每个 $q$-轨道上取 $\psi_a=\omega_{q^e}^{(q^e-1)a}$、$\chi=\omega_q^{-k}\circ N_{q^e/q}$，$e$ 为轨道长。与周期权稿同样逐轨道取 Gauss 商，$k<q-1$ 的固定点权为 $\omega_q^{-k}(2)\prod_O(-J(\chi,\psi_a))$。包括等号点，因分母所对应的乘积角色为 $\bar\psi_a\ne1$。正交关系给出约束 $\prod N(x_O)=1/2$。

* $q\equiv1\bmod4$ 时，记 $\theta$ 为四次角色，$\varphi$ 为二次角色。商上的迹为 $-\sum_x\theta(x(1-x)/(x-1/2))$，删去零分母，角色在零处延为零。令 $t=x(1-x)/(x-1/2)$，判别式 $t^2+1$，迹等于 $-\sum_t\theta(t)\varphi(t^2+1)$。$q\equiv5\bmod8$ 时配对 $t,-t$ 得零。$q\equiv1\bmod8$ 时写 $\rho^2=\theta$，按 $-t^2$ 求和得 $-\rho(-1)(J(\rho,\varphi)+J(\rho^5,\varphi))$。与周期权稿第 4 节同理，$J(\rho,\varphi)$ 被三次方及 $p$ 次方自同构固定，是整数 $\pm\sqrt q$，且两个和相等。由 $J(\rho,\varphi)=-1-2\sum_{\varphi(1-t)=-1}\rho(t)$ 知其模 $4$ 为 $-1$，因为后和为有理代数整数，模 $\zeta_8-1$ 约化后是偶数个 $1$ 的和。因此 $r=2h$ 时迹为 $2(-p)^h$，这里用到 $\rho(-1)=(-1)^{(q-1)/8}$。
* $q\equiv7\bmod8$ 时，商上迹为 $\sum_{N x=1/2}\theta(1-x)$，$\theta$ 是 $\mathbf F_{q^2}$ 上的四次角色。按周期权稿第 5 节的 $w/w^q$ 在范数一群上计数，固定 $N x=1/2$，得 $\sum_z\chi_4^3(z)\varphi(z+z^{-1})$，其中 $\theta(w)=\chi_4(w/w^q)$。因 $\chi_4(-1)=1,\ \varphi(-1)=-1$，依 $z,-z$ 配对为零。

特别地商上的一次、二次迹分别为 $0,-2p$，Cayley--Hamilton 给出 $\eta+p\in d\mathcal A$。再看 $S1\bmod p$。它为常数，等于 $P_m(0)$，其中 $m=\min(b_u,b_v)=\lfloor p/4\rfloor$，因数字和模 $p$ 是 $\,{}_2F_1(-m,m+1;1;1/2)$。$m$ 奇，故 $S1\in p\mathcal A$。对 $i\ge2$ 有 $v_p([x^i]\eta)\ge1+h(i)\ge3$。降次消元只用这些次数，故确有 (4)。

## 3. 准确的两步边界

令
$$
 G(x,y)=f(x)(\eta(y)-p)/2,\qquad
 H_2(x,y)=-V_Q1(x,y)-B(x)G(x+1,y)-B(y)G(y+1,x).
 \tag{5}
$$
(4) 给出 $\eta(x)\eta(y)-p^2=d_x G(x,y)+d_y G(y,x)$，第二项中的 $d_y$ 作用于 $G(y,x)$ 的第一自变量。求和分部得 $T_N(d_x G)=-J_N(B(x)G(x+1,y))$，所以对所有 $m\ge1,s\ge2$，
$$
 L(mp^s)-p^2L(mp^{s-2})=J_{mp^{s-2}}(H_2)=J_m(W^{s-2}H_2).
 \tag{6}
$$
这一步没有对 $m$ 施加单位或奇偶限制。

记 $I=\{H\in\mathcal R:H(-u,-v)=H(-v,-u)=0\}$。
以 $t=x+y+1$ 为坐标，首项在 $x=-u,-v$ 为零，故 $I=(B(x),t)$。因 $b_u+b_v=p-1$，每个 $b+d\ge p$ 至少触发两次 (3) 的例外因子，故 $V\mathcal R\subset p^2\mathcal R$。在端点 $(-a,a-1)$，写 $pa=j+a_*$，$j=\lfloor pa\rfloor$，$a_*\in\{u,v\}$。则 $j=b_{a_*}$，第一权在 $b>j$ 时为零，第二权在 $d>p-1-j$ 时为零。因此
$$
 V\mathcal R\subset p^2 I,\qquad WI\subset p^2 I.
$$
后一式的端点仅保留 $b=j$，其输入为下一个端点。在 $b+d=p-1$ 时至少有一次例外因子，只有 $b=b_u,b_v$ 时恰为一次，此时 $B(px+b)$ 额外含 $p$。而法向坐标总变为 $pt$，故两个生成元都满足所需估值。因 $S1,\eta\in p\mathcal A$，由 (2)、(4)、(5) 得
$$
 H_2\in p^4 I,\qquad
 L(mp^s)-p^2L(mp^{s-2})\in p^{2s}\mathbb Z_p .
 \tag{7}
$$
这里没有假定一阶障碍消失。

## 4. 反对角线上及其法向一阶

对 $R=p^r$ 有精确恒等式
$$
 w_b^{(R)}(x) w_{R-1-b}^{(R)}(-1-x)
   =R^2\,\frac{B(x)}{B(Rx+b)} .                         \tag{8}
$$
右侧在可去奇点取延拓值。只须证明单数字情形，逐位相乘即得。两权中的 $2$ 幂正好消掉。置 $z=px+b+a$，将第一权的 $a$ 与第二权的 $1-a$ 配对。分子中有 $\Gamma_p(z)\Gamma_p(-z)$，它在 $z$ 为单位时等于 $(-1)^{[z]^+_p}/z$，在非单位时为 $1$。两组分母的反射符号和常数相乘为 $1$。若 $b>b_a$，另有因子 $p(x+a')$；若 $b<b_a$，另有 $-p(x+a')$。这两种情形连同反射符号均给 $(-1)^{b-b_a}p(x+a')/z$。若 $b=b_a$，则 $z=p(x+a')$，整个因子为 $1$。对 $a=u,v$ 相乘，因 $b_u+b_v=p-1$，得到 (8)。

以下取对称 $H\in I$ 且各项有线性增长的系数估值，即系数随总次数至少以某正斜率衰减到零。这对 $H_2$ 成立，由 (3)、(4) 及有界的降次消元可知。设
$$
 H(x,-1-x)=B(x)F(x),\qquad
 F(x)=P(x)-P(x+1),\qquad P(0)=0 .
$$
在 $\mathbb Q_p$ 上存在唯一这样的解析离散原函数。存在性由逐项求和下降阶乘给出，$x^i$ 的损失至多 $\lfloor\log_p(i+1)\rfloor$。唯一性由非负整数稠密。因 $F(-1-x)=F(x)$，有 $P(-x)=-P(x)$。由 (8) 直接得
$$
 (W_R H)(x,-1-x)=R^2 B(x)\{P(Rx)-P(Rx+R)\},
 \qquad P_{\rm new}(x)=R^2 P(Rx).
 \tag{9}
$$
特别地，线上项无需恒零，迭代中离散差分自动带来第三个 $R$。

对 $a=u,v$ 定义
$$
 \ell_a(H)=\frac{H_y(-a,a-1)}{B'(a-1)}-P(-a).
 \tag{10}
$$
两个分母均为单位。由对称性和对线上等式求导可得
$$
 \frac{H_y(-u,-v)}{B'(-v)}+\frac{H_y(-v,-u)}{B'(-u)}
 =F(-u)=P(-u)+P(-v).
$$
故 $\ell_v=-\ell_u$。写 $Ra=j+a_*$，则
$$
 \boxed{\ell_a(W_R H)=R^2\ell_{a_*}(H).}                 \tag{11}
$$
证明时可取 $R=p$ 后反复迭代。在 $x=-a$ 固定、$t=x+y+1$ 变化时，按 $b$ 分类。

* $b>j$ 时第一权恒零。
* $b<j$ 时第二权在 $t=0$ 为零，故乘积对 $t$ 的导数是沿线乘积对 $x$ 导数的负数。用 (8) 并除以 $B'(a-1)=-B'(-a)$，得到 $R^2 F(-Ra+b)$。
* $b=j$ 时 $H$ 在下一个端点为零，只有对输入的求导有贡献。(8) 延拓后的值为 $R B'(-a)/B'(-a_*)$，链式法则再给 $R$，归一化后为 $R^2 H_y(-a_*,a_*-1)/B'(a_*-1)$。

求和使用 $\sum_{b<j}F(-Ra+b)=P(-Ra)-P(-a_*)$，再减去 (9) 的 $P_{\rm new}(-a)$，即得 (11)。

## 5. 已排除的捷径与未闭合步骤

$H_2$ 在两个端点消失。它在整条反对角线上不恒为零，法向导数也不逐项为零。以下是模 $p^{10}$ 的有限检查。

| $p$ | $H_2(0,-1)$ | $(H_2)_y(-u,-v)$ |
|---:|---:|---:|
| 5 | 7343750 | 4218750 |
| 7 | 248205776 | 183986229 |
| 13 | 109933545319 | 45598493330 |

复算方法如下。对每个两位权 $w_b^{(Q)}$ 在整数 $0,\ldots,14$ 上用 $a_{Q i+b}/a_i$ 作插值，精度 $p^{28}$。从次数 $15$ 起 $h(i)\ge 12$，高次单项式插到这些点时等于对首一多项式 $\prod_{j=0}^{14}(x-j)$ 的余式，故截断对系数的影响在 $p^{12}$ 内。Newton 插值对样值误差的损失至多 $v_p(14!)$。将各权之和加 $p$ 后，从最高次往下，用首项 $x^{j+2}/2$ 逐次消元求 (4) 的 $f$，代回 (5)，再求值、求导。改用 $0,\ldots,20$ 和精度 $p^{32}$ 结果不变。

[三角截断笔记](triangle.md)第 7 节完成了其余系数估计。剩下的**一阶消去条件**是
$$
 (H_2)_y(-u,-v)= B'(-v)P(-u).
$$
这条等式没有在本笔记中证明。(11) 表明如它失败，则边界的这一阶分量只有每步两位的增长。如它成立，三角截断笔记的整格论证即可推出猜测的 $3s-1$。仅知道 $H_2\in p^4 I$ 不能推出该精度。
