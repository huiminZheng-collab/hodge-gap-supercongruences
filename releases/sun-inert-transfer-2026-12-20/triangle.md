# 从平方级数到原始三角截断的惰性素数递推

2026 年 12 月 20 日　合稿封存后的研究笔记，单独存档。本文未包含在 GitHub 提交 `a9ad341b1a95` 或其时间戳中。用于独立审计，尚未查清一般结论的文献优先权。

## 1　两个截断的区别

令 $p\equiv5,7\bmod 8$ 为素数，$m\ge1$ 为任意整数。沿用[合稿](reference/sun_five.pdf)的原始卷积 $G_n$，记
$$
 \ell_s(m)=\sum_{n<mp^s}\binom{2n}nG_n\,128^{-n},
 \qquad b_s(m)=\sum_{k<mp^s}\frac{(4k)!}{256^k k!^4}.
$$
以下从零开始求和。约定负层均为零。新推导给出
$$
 \boxed{\ell_s(m)-p^2\ell_{s-2}(m)\in p^{2s+1}\mathbf Z_p\qquad(s\ge2).} \tag{A}
$$
两层时下界为五，$p=5,m=1$ 取等。三层起比只用合稿的 $m=1$ 误差界配合单重和递推得到的 $s+3$ 强。这里没有要求 $m$ 为奇数或素于 $p$。$p\mid m$ 时把该因子移入层数还可提高精度。

另一条路线用三参数算子的迹，见[迹与特征行列式](greene-extension.md)和[换列余子式](vector-five.md)。写 $e_s=b_s(m)-p^2b_{s-2}(m)$，则
$$
 v_p(e_s)\ge3s-1,\quad
 v_p(e_s-p^3e_{s-1})\ge4s-3,
 \quad v_p(e_s-(p^3+p^4)e_{s-1}+p^7e_{s-2})\ge5s-7
$$
分别适用于 $s\ge1,s\ge2,s\ge2$。列余子式的作用是将常数项取值换成 $\sum_{k<m}c_kg(k)$。这一步覆盖所有乘子。以下证明 (A) 只需要其中的 $b_2(1)\equiv p^2\bmod p^5$。

## 2　平方级数和单数位的两个算子

令 $u=1/4,\ v=3/4$，定义
$$
 a_k=\frac{(u)_k(v)_k}{2^k(k!)^2},\quad
 B(x)=\frac{(x+u)(x+v)}2,\quad
 Df(x)=x^2 f(x)-B(x) f(x+1).
$$
合稿式 (9) 给出 $\ell_s(m)=\sum_{i+j<mp^s}a_i a_j$。本笔记中的 $B(x)$ 是二次多项式。由[二阶算子笔记](square-transfer.md)，对 $0\le d<p$ 有整系数限制幂级数 $\phi_d$，在非负整数 $i$ 处取值 $a_{pi+d}/a_i$。设
$$
 Sg(x)=\sum_{d<p}\phi_d(x)g(px+d),\qquad g=S^2 1.
$$
所用的谱输入为 $g=-p+Df$，其中 $f\in p^3\mathbf Z_p\langle x\rangle$ 且 $f/p^3$ 模 $p$ 为常数。具体地，$S$ 在模掉 $D$ 的二维商上的迹为零，平方迹为 $-2p$，用 Cayley–Hamilton 即得第一式。$S1\in p\mathbf Z_p\langle x\rangle$ 来自 $P_{\lfloor p/4\rfloor}(0)=0\bmod p$。因此 $g$ 的 $i$ 次系数估值至少 $1+i-v_p(i!)$。在 $D$ 的降次除法中主元 $1/2$ 为单位，所以 $f$ 的第 $j$ 次系数估值至少 $j+3-\lfloor(j+1)/(p-1)\rfloor$。这里保留了 $2^{-(p-1)x}$ 带来的阶乘损失。

在 $\mathcal A=\mathbf Z_p\langle x,y\rangle$ 上，$V$ 对 $d+e\ge p$ 求和，$W$ 对 $d+e=p-1$ 求和，两者的求和项均为
$$
 \phi_d(x)\phi_e(y)F(px+d,py+e),\qquad 0\le d,e<p.
$$
记 $I$ 为在 $(-u,-v)$、$(-v,-u)$ 两点取零的理想。记 $h=\min([-u]_p,[-v]_p)$，$k=p-1-h$。若 $h=[-a]_p$，其中 $a\in\{u,v\}$，置 $\alpha=(a+h)/p,\ \beta=1-\alpha$。因 $h=\lfloor p/4\rfloor$，两类素数均有 $\alpha=1/4,\beta=3/4$。对每个数位有精确分解
$$
 \phi_d(x)=p^{r_d}(x+\alpha)^{[d>h]}(x+\beta)^{[d>k]}J_d(x),
 \qquad r_d=[d>h]+[d>k],
$$
其中 $J_d$ 模 $p$ 为非零常数。这由 $\phi_0$ 及剩余的单位因子直接看出。方括号用于真值时取 $0,1$。

**两条整除。** $V(\mathcal A)\subseteq p^2I$，$W(I)\subseteq p^2I$。对前者，每个进位对都满足 $r_d+r_e\ge2$。在 $(-\alpha,-\beta)$ 能有非零权的数位必须 $d\le h,e\le k$，所以不可能进位。交换坐标同理。对后者，反对角上只有 $(h,k),(k,h)$ 的权只含一个 $p$。这两对的代入点分别恒同余于 $(-a,a-1)$ 及其交换点，故输入在 $I$ 内即再给一个 $p$。在上述两个根点处，幸存的一对将根点精确送到另一个允许的根点，所以输出仍在 $I$。

## 3　把两层误差化为边界和

对 $M\ge1$，令
$$
 T_M(F)=\sum_{i+j<M}a_i a_j F(i,j),\qquad
 K_M(F)=\sum_{i+j=M-1}a_i a_j F(i,j).
$$
以 $\otimes$ 表示分离变量的乘积，逐位拆开有
$$
 T_{pM}(F)=T_M((S\otimes S)F)-K_M(VF),\qquad
 K_{pM}(F)=K_M(WF).
$$
后一式因为余数和至多为 $2p-2$，同余于 $p-1$ 时只能恰等于它。又利用 $(i+1)^2a_{i+1}=B(i)a_i$，沿第一坐标求和得到
$$
 T_M(Df\otimes b)=-K_M\big(B(x)f(x+1)b(y)\big).
$$
两次分块后，对 $g(x)g(y)-p^2$ 使用对称分解
$\big(Df(x)(g(y)-p)+Df(y)(g(x)-p)\big)/2$。从而
$$
 \begin{split}
 H={}&-V(S1\otimes S1)-WV(1)\\
     &-\tfrac12\left(B(x)f(x+1)(g(y)-p)+B(y)f(y+1)(g(x)-p)\right),\\
 \ell_s(m)-p^2\ell_{s-2}(m)={}&K_m(W^{s-2}H).
 \end{split}\tag{B}
$$
第 2 节直接给出 $H\in p^4 I$，这已经给出 $2s$。下一节多得一位。

## 4　两次取值足以控制整个函数

在 $\mathbf F_p[x,y]$ 中有
$$
 p^{-4}H\bmod p\ \in\
 \operatorname{span}\{B(x)+B(y),\ (x+\alpha)(y+\alpha)\}. \tag{C}
$$
逐项证明如下。

1. $p^{-2}V$ 作用在任何对称整输入上后，模 $p$ 仅余 $r_d+r_e=2$ 的项。输入取值模 $p$ 是常数。两种分拆 $2+0$ 及 $1+1$ 正好给出所列两型，其中 $0+2$ 由对称性并入第一型。应用于 $(S1/p)\otimes(S1/p)$ 即可。
2. 令 $A=V(1)/p^2\in I$。$W(A)/p^2$ 的一般数位同样处理。例外 $(h,k)$ 在除去一个 $p$ 后贡献 $y+\alpha$ 的常数倍，而
$$
 A(px+h,py+k)/p\equiv
 A_x(-a,a-1)(x+\alpha)+A_y(-a,a-1)(y+\beta)\pmod p.
$$
这是在精确零点的一阶展开。加入交换项后仍在所列空间。
3. $f/p^3$ 模 $p$ 为常数，$(g-p)/p\equiv-2\bmod p$，故末行贡献第一型。

取 $(x,y)=(0,0)$，由 (B) 得 $H(0,0)=\ell_2(1)-p^2$。合稿 Theorem 5.1 给 $\ell_2(1)-b_2(1)\in p^5$，而迹笔记给 $b_2(1)-p^2\in p^5$。于是这里为零。再取 $(-\beta,-\beta)$，第一个基函数为零，第二个取值 $(\alpha-\beta)^2$ 为单位。只要证明 $H(-\beta,-\beta)\in p^5$，第二个系数就消失。随后利用 $2B(0)=3/16$ 为单位可知第一个系数也消失。

## 5　第二个取值的移位 Clausen 恒等式

置 $q=p^2$，$K=(q-1)\beta$，$a_*=u-q\beta,\ b_*=v-q\beta,\ c_*=1-q\beta$。$B(-\beta)=0$，故 (B) 在此点只剩两位数位和至少为 $q$ 的尾部，带负号。两位权等于
$$
 \Phi_0(-\beta)\frac{(a_*)_d(b_*)_d}{2^d(c_*)_d^2},\qquad
 \Phi_0(x)=\phi_0(x)\phi_0(px).
$$
这里须注意分母是 $(c_*)_d^2$。不能直接套用高斯超几何函数的平方恒等式。

**修正一个下参数。** 令
$$
 d_i=\frac{(a_*)_i(b_*)_i}{2^i(c_*)_i i!},\qquad
 t_i=\frac{i!}{(c_*)_i}.
$$
真实系数是 $d_i t_i$。上参数之一为 $-K$，故 $i>K$ 时 $d_i=0$。对 $0\le i<q$ 有
$$
 t_i\equiv1+p\beta\sum_{j=1}^{\lfloor i/p\rfloor}j^{-1}\pmod{p^2}.
$$
这是把 $\prod_{j=1}^i(1-q\beta/j)^{-1}$ 中 $p$ 的倍数单列得到的。并且若 $i+j\ge q$，则 $v_p(d_i d_j)\ge2$。若另有 $(i\bmod p)+(j\bmod p)\ge p$，则至少为四。理由是两个分母的因子 $l-q\beta$ 和 $l$ 在 $1\le l<q$ 时同阶，分子平移 $q\beta$ 保留模 $p,p^2$ 的整除。每个层次的两个互补阈值和为该层模数减一。发生进位时，分别配对第一项的 $u$ 与第二项的 $v$、第一项的 $v$ 与第二项的 $u$，各贡献一位。

写 $i=pr+d,j=pt+e$，$0\le d,e<p$。若 $r+t=p-1$，则尾部强迫 $d+e\ge p$，故每个乘积替换 $t_i t_j$ 为 1 的误差至少有五位。若 $r+t\ge p$，整个低位方块都在尾部。忽略首项已经为零的块，设
$$
 U_r=\sum_{d<p}d_{pr+d}/d_{pr},\qquad
 \widetilde U_r=\sum_{d<p}d_{pr+d}t_{pr+d}/d_{pr}.
$$
各比值均整，末块可补零。模 $p$ 时 $U_r$ 是 $P_{\lfloor p/4\rfloor}(0)=0$，而 $t_{pr+d}\bmod p^2$ 与 $d$ 无关。于是 $\widetilde U_r-U_r\in p^2$。两块的乘积差在 $p^3$ 中，前因子 $d_{pr}d_{pt}$ 另给两位。综上
$$
 \sum_{i+j\ge q}d_i d_j t_i t_j\equiv\sum_{i+j\ge q}d_i d_j\pmod {p^5}. \tag{D}
$$
这一替换的精度有实际限制。$p=5$ 时去掉 $\Phi_0^2$ 后左右两个尾部分别除以 $5^5$，模五得 $3,4$。

**压缩修正后的尾部。** 因 $c_*=(1+a_*+b_*)/2$，先做二次变换，再用 Clausen 恒等式，便有
$$
 {}_2F_1(a_*,b_*;c_*;z)^2=\sum_{i=0}^K C_i[4z(1-z)]^i,\qquad
 C_i=\frac{(a_*)_i(b_*)_i((a_*+b_*)/2)_i}
             {(a_*+b_*)_i(c_*)_i\,i!}.
$$
可按原点的形式恒等式理解。两边都是多项式，$c_*$ 和 $a_*+b_*$ 都非整数。比较次数低于 $q$ 的部分，再代入 $1/2$，得 (D) 右边为 $\sum_{i<q} C_i(1-R_{q,i})$，其中沿用合稿 Lemma 5.2 的权重，超过 $K$ 的系数补零。

对 $i=pr+d>q/2$，三参数的平移都是 $q$ 的倍数，故进位下界与合稿 Lemma 3.2 相同。若 $2r=p-1$ 则 $2d>p$，两层合计至少四位，且 $1-R_{q,i}\in p$。若 $2r>p$，则 $v_p(C_{pr})\ge2$，$2d>p$ 时 $v_p(C_{pr+d})\ge4$。按合稿 Lemma 5.2 将 $R_{q,i}$ 换为 $R_{p,r}$，误差至少五位。此时全块均在上半段。若 $C_{pr}\ne0$，则
$$
 \sum_{d<p} C_{pr+d}/C_{pr}\equiv F(pr,1)\equiv0\pmod {p^2}.
$$
第一步是低位块内的分母全为单位，平移 $q$ 的倍数不改变模 $p^2$ 的比值。第二步由合稿 Lemma 4.1 的常数项和一次项得出，$F$ 为该处的三参数数位多项式。再乘 $C_{pr}(1-R_{p,r})$ 就有五位。低于半截的权重恒为一。这就证明了 $H(-\beta,-\beta)\in p^5$。

由 (C) 及两次取值，$H\in p^5I$。理想 $I$ 是整点评价核的交，除以公因子 $p$ 不影响这些零点。由 (B) 反复用 $W(I)\subseteq p^2I$，得到 (A)。

## 6　反例、适用范围与下一步

[任意乘子的复算](checks/multipliers.py)及[输出](checks/multipliers.txt)给出九个素数、385 组测试，另有 306 个截断以 $G_n$ 的整数递推核对。将 (A) 加强为 $3s-1$ 在这些试验中均成立。尚需证明消去反对角算子的一阶贡献，详见[边界笔记](triangle-boundary.md)。这个加强保留为猜想。

令 $E_s=\ell_s(1)-p^2\ell_{s-2}(1)$。照搬单重和的下一条递推会失败。$p=7$ 时 $E_2/7^5\equiv3$，$E_3/7^8\equiv1\bmod7$，故 $v_7(E_3-7^3 E_2)=8<9$。反例针对新增的四项递推，与孙氏五条原猜想均不冲突。可进一步检验双符号的因子 $1-p^6T^2$。

以上计算的复核入口是 [两位移位和原和的独立脚本](checks/shifted_center.py)。谱计算使用 Gross–Koblitz 和有限域字符和，不需要 BSD 或 abc。内容仍须独立复核，尤其是迹的符号、移位造成的分母差及 $p=5$ 的边界。

## 7　加强到 $3s-1$ 的充要条件

本节补齐[边界笔记](triangle-boundary.md)第 5 节留下的其余系数估计。先固定一个惰性素数 $p$。记 $\zeta(0)=0$，对 $d>0$ 取
$$
 \zeta(d)=d-\lfloor(d-1)/(p-1)\rfloor,\qquad
 \eta(d)=\max(0,\zeta(d)-3).
$$
令 $\mathcal K$ 为 $I$ 内对称且每个总次数 $d$ 的系数估值至少为 $\eta(d)$ 的函数。$\zeta$ 非降，且 $\zeta(i)+\zeta(j)\ge\zeta(i+j)$，由取整即得。对整输入，$V,W$ 输出的每个 $d$ 次系数至少有 $\zeta(d)$ 位，这是 $\phi_d$ 的行估计与代入 $px+b$ 的直接结果。

**初始格。** $H/p^5\in\mathcal K$。由 (B) 前两项的输入各带 $p^2$，相应 $d$ 次项都至少有 $2+\zeta(d)$ 位。对于 $B(x)f(x+1)$，第 2 节对 $f$ 的估计即 $v_p(f_j)\ge1+\zeta(j+2)$，故 $d$ 次项至少有 $1+\zeta(d)$ 位。$g-p$ 亦然。结合 $H$ 的整体五位整除即证。

**一阶泛函。** 对 $F\in\mathcal K$，设
$$
 J_F(x)=F(x,-1-x)/B(x),\qquad P_F(x)-P_F(x+1)=J_F(x),\qquad P_F(0)=0,
$$
$$
 \Lambda_a(F)=\frac{F_y(-a,a-1)}{B'(a-1)}-P_F(-a),\qquad a=u,v.
$$
$J_F$ 整，因 $B$ 的两个不同单位根都是分子零点。整系数多项式依首项单位的 $B$ 作降次除法，再取极限，给出 $J_F$ 的 $j$ 次系数估值至少 $\eta(j+2)$。故其约化至多一次，由 $J_F(-1-x)=J_F(x)$ 知约化为常数 $c$。对 $x^j$ 用下降阶乘求离散原函数，损失至多 $\lfloor\log_p(j+1)\rfloor$。当 $j\ge2$ 时，
$$
 \eta(j+2)-\lfloor\log_p(j+1)\rfloor\ge1.
$$
只需检查 $p=5$，$j=2,3,4$ 直接代入，$j\ge5$ 用 $\lfloor\log_5(j+1)\rfloor\le j/4$。差随 $j$ 趋于无穷。一次项系数已在 $p$ 内，所以 $P_F$ 整且 $P_F\equiv-cx\bmod p$。这也说明 $\Lambda_a(F)\bmod p$ 只依赖 $F\bmod p\mathcal A$，无需将两输入的差假设为 $p\mathcal K$ 中的元素。

由边界笔记式 (8)–(11) 的互反权和端点求导，若 $pa=j+a_*$ 且 $j=\lfloor pa\rfloor$，则
$$
 \Lambda_v(F)=-\Lambda_u(F),\quad
 \Lambda_a(WF)=p^2\Lambda_{a_*}(F),\quad
 WF(x,-1-x)=p^2 B(x)\sum_{i<p}J_F(px+i).
$$
这里 $a_*$ 仍为 $u$ 或 $v$。写 $\Lambda=\Lambda_u$。

**只剩一个标量。** 对 $F\in\mathcal K$，有 $WF/p^2\in\mathcal K$。按 (C) 第 2 步的计算，其约化在同一个二维空间内，而上一行给出它在 $y=-1-x$ 上为零模 $p$。因此其约化为某个常数乘
$$
 R=B(x)+B(y)+(x+\alpha)(y+\alpha)
   =\tfrac12(x+y+1)(x+y+2\alpha).
$$
有 $\Lambda(R)=1$ 及 $R(0,0)=\alpha=1/4$。故 $\Lambda(F)\in p\mathbf Z_p$ 时必有 $WF\in p^3\mathcal K$，额外的逐次系数要求由 $W$ 的 $\zeta(d)$ 估计保证。若 $\Lambda(F)$ 是单位，则 $WF/p^2$ 在 $(0,0)$ 的值是单位，且新泛函值仍为单位。

设 $F_0=H/p^5$。以下三件事等价。
1. $\Lambda(F_0)=0$。
2. 所有正整数 $m$ 和所有 $s\ge2$ 都有 $v_p(\ell_s(m)-p^2\ell_{s-2}(m))\ge3s-1$。
3. 只取 $m=1$ 时该界对每个 $s\ge2$ 成立。

若泛函为零，(B) 中每次 $W$ 提供三位，证明第一条推出第二条，第二条显然推出第三条。反之若 $d=v_p(\Lambda(F_0))<\infty$，则前 $d$ 次每次除 $p^3$ 后仍留在格内，泛函赋值逐次减一。接下来每次除 $p^2$，从这时的第一次起在原点取值始终是单位。故有精确预测
$$
 \boxed{v_p(\ell_s(1)-p^2\ell_{s-2}(1))=2s+1+d
                  \quad(s\ge d+3).}
$$
此时第三条失败。由此，任意固定素数只要有一个足够深的 $m=1$ 反例，便有无穷多个反例。反过来，$m=1$ 验到第 $s$ 层且该层满足加强界，只能推出 $\Lambda(F_0)\in p^{s-2}\mathbf Z_p$。目前没有证明这一标量恒为零。

## 8　直接计算这个标量

[obstruction.py](checks/obstruction.py) 的[输出](checks/obstruction.txt)逐一列出所用的截断精度、$H(0,-1)$、$H_y(-u,-v)$ 和 $\Lambda(H/p^5)$ 的余数。在
$$
 p=5,7,13,23,29,31,37,47
$$
八处得到 $\Lambda(H/p^5)\equiv0\bmod p^{30}$。计算直接作用于两位权，无需逐项枚举到 $mp^{32}$。第 7 节给出的有限推论是，接受这些整数运算结果时，八个素数在 $2\le s\le32$ 的加强界都适用于任意 $m\ge1$。这个推论依赖第 7 节证明和计算两部分。没有从数值零推断解析恒等式。

具体算法和精度核对如下。

1. 对 $0\le b<p^2$ 插值 $w_b(x)=a_{p^2x+b}/a_x$，取节点 $0,\ldots,D-1$，$D=54$，另在 $p=5,7,13$ 用 $D=61$ 重算。记 $P=\zeta(D)\ge41$。准确样值的插值多项式是对首一多项式 $\prod_{i<D}(x-i)$ 取余。被舍弃的高次系数在 $p^P$ 中，取余也保留这个界。样值误差另预留 $v_p((D-1)!)$ 位，覆盖 Newton 差分转系数的分母。用逐步分离 $p$ 因子的有理递推产生样值。
2. 用所有权重之和加 $p$，按第 2 节的差分算子（与此处的节点数 $D$ 重名）的首项系数 $1/2$ 作降次除法，从而恢复 $f$ 到绝对精度 $p^P$。代码检查仿射余式的两个系数同余于零。通过两位高次尾项的前缀和，直接算 $H(x,-1-x)$ 在上述整数节点的值及两端点所需导数。求导不会降低系数精度。
3. 整数节点上除 $B(i)$ 后，逐点检查所余绝对精度不少于 35 位。利用
$$
 P_H(-u)=-\sum_{j\ge0}\binom{-u}{j+1}\Delta^j J_H(0),\qquad
 \Delta g(i)=g(i+1)-g(i),
$$
其中 $J_H(x)=H(x,-1-x)/B(x)$。对每个多项式该式由 Newton 展开及二项式求和直接给出。$j\ge D$ 的差分杀掉所有低于 $D$ 次的单项式，其余单项式系数估值至少 $2+\zeta(D+2)>35$，因为 $H$ 的 $d$ 次系数有 $2+\zeta(d)$ 位。差分及 $\binom{-u}{j+1}$ 都整。于是用 $D$ 个样值就能得到 $P_H(-u)\bmod p^{35}$。最后除以 $p^5$，余 30 位。

运行 `python -B checks/obstruction.py`，以及 `python -B -O checks/obstruction.py`，两次输出相同。前三个素数的两种截断给出相同余数。若要攻击更强的无穷层猜想，最直接的反例证据是某一处 $\Lambda(H/p^5)$ 的非零数位，再用第 7 节的精确预测定位首个失败层。
