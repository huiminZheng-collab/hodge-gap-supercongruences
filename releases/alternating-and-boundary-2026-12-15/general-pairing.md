# 任意阶的配对与五次幂交错加权和

2026-12-15　供独立审阅的证明草稿。本笔记的先决引理是同目录 [d3-pairing.md](d3-pairing.md) 第 2 节的数位权、第 3 节的完备环方法和第 5 节的固定点迹。识别五次幂的一步常数另用 McCarthy–Osburn 已证的素数层同余，以及 Gross–Koblitz 公式。证明不依赖更高层的猜想。

## 1. 通用配对

设 $d\ge1$，$p$ 是奇素数，不要求 $p>d$。沿用 $R=\widehat{\mathbb Z_p[t,(1-t)^{-1}]}$、$\theta=t\partial_t$ 和 $U_i(z)$。令

$$
 T_tg=z^d g(z)-t(z+1/2)^d g(z+1),\quad
 U(t)g=\sum_{i=0}^{p-1}t^i U_i(z)^d g(i+pz),\quad
 Vg=p^d U_0(z)^d g(pz).
$$

长除 $f=\Pi_t f+T_t\Delta_t f$ 余式次数 $<d$，两张映射在 $R\langle z\rangle$ 上范数至多为 $1$。理由是 $T_t z^k$ 首项为 $(1-t)z^{d+k}$，分母为单位。和三次幂完全相同的逐位抵消给 $U(t)T_t=T_{t^p}V$。逐行有

$$
 [z^j]U(t)f\in p^j R,\quad
 [z^j]\Delta_{t^p}U(t)f\in p^{d+j}R,\quad
 [z^j]\Pi_{t^p}U(t)f\in p^j R. \tag{1}
$$

取列基 $1,z,\ldots,z^{d-1}$。$A(t)$ 表示乘 $z$ 后按首项可逆的多项式 $R_t(z)=z^d-t(z+1/2)^d$ 取余的矩阵。这只用来描述次数 $<d$ 的输入乘一次 $z$，并没有把差分算子的像当作理想。由

$$
 (\theta+z)T_t=T_t(\theta+z),\quad
 (\theta+pz)T_{t^p}=T_{t^p}(\theta+pz),\quad
 (\theta+pz)U(t)=U(t)(\theta+z)
$$

可知 $\Phi(t)=\Pi_{t^p}U(t)|_{\deg<d}$ 满足

$$
 \theta\Phi=\Phi A(t)-pA(t^p)\Phi. \tag{2}
$$

令

$$
 P(X,Y)=\frac{X^d-(-Y)^d}{X+Y}=\sum_{j=0}^{d-1}(-1)^jX^{d-1-j}Y^j,\quad
 Q(X,Y)=P(X+1/2,Y+1/2).
$$

把 $B(t)=P-tQ$ 视为系数矩阵，即 $B_{ij}=[X^iY^j]B$，下标从零起。反对角为 $(-1)^j(1-t)$，总次数超过 $d-1$ 的位置为零。故 $B$ 可逆，$B^\top=(-1)^{d-1}B$。记 $G=B^{-1}$。

**命题 1。** 对任意 $d\ge1$，

$$
 \Phi(t)^\top G(t^p)\Phi(t)=p^{d-1}G(t),\qquad
 \Phi(t) B(t)\Phi(t)^\top=p^{d-1}B(t^p). \tag{3}
$$

特别地，第一式必须使用 $G$。$B$ 的作用方向由第二式给出。

**证明。** $AB+BA^\top$ 对应于 $(X+Y)B$ 分别对两变量按 $R_t$ 取余。恒等式

$$
 (X+Y)B=R_t(X)-(-1)^d R_t(Y)+tQ
$$

给 $\theta B+AB+BA^\top=0$。取逆得 $\theta G=A^\top G+GA$。由 (2) 知 $\Phi^\top G(t^p)\Phi$ 满足同一个方程。在 $t=0$ 时，$G(0)(f,g)=[z^{d-1}]f(-z)g(z)$，而 $\Phi(0)g=U_0(z)^d g(pz)\bmod z^d$，$U_0(z)U_0(-z)=1$。所以初值是 $p^{d-1}G(0)$。对 $k\ge1$，$kI-(C\mapsto A(0)^\top C+CA(0))$ 在 $\mathbb Q_p$ 上可逆，因为 $A(0)$ 幂零。形式解唯一，再用 $R\hookrightarrow\mathbb Z_p[[t]]$ 得第一式。在分式域取逆即得第二式。$\square$

这里的计算在 $t=-1$ 可以直接代入。$t=1$ 不属于该环所允许的特化，不能据此推断非交错的退化情形。另一个限制是 $d$ 为偶数时配对为交替型，下文的两条各向同性直线论证并不适用。

## 2. 反射和两种截断

以下都在 $t=-1$，省去参数。设 $Jg(z)=g(-1/2-z)$、$Kg(z)=g(1/2-z)$，则 $JT=(-1)^dTK$。在 $B$ 的多项式表达中替换 $(X,Y)$ 为 $(-1/2-X,-1/2-Y)$ 会交换 $P$ 和 $Q$ 并乘上 $(-1)^{d-1}$。这说明 $JBJ^\top=(-1)^{d-1}B$、$J^\top GJ=(-1)^{d-1}G$。

下面固定奇数 $d$。若 $g$ 为次数小于 $d$ 的整多项式且 $Jg=\xi g$，分出进位尾段

$$
 M_g(z)=\sum_{i>(p-1)/2}(-1)^i U_i(z)^d g(i+pz)=(z+1/2)^d Q_g(z).
$$

与三次幂同样，$J(Ug-M_g)=\xi(Ug-M_g)$，$Q_g(-3/2-z)=\xi Q_g(z)$。这是因为数位配对产生的符号经奇次幂保留。于是

$$
 Ug-\xi JUg=T(Q_g(z-1)),\quad
 \Phi J=J\Phi,\quad h_g+\xi Kh_g=Q_g(z-1),\qquad h_g=\Delta Ug. \tag{4}
$$

$J$ 与 $\Phi$ 的交换性在这里只对奇数 $d$ 使用。

写 $\alpha_k=\binom{2k}{k}/4^k$、$a_k=(-1)^k\alpha_k^d$、$S_m(g)=\sum_{0\le k<m}a_kg(k)$，对奇数 $m$ 写 $F_m(g)=\sum_{0\le k\le(m-1)/2}a_kg(k)$。$g$ 取次数 $<d$ 的整多项式。用 $a_{k+1}(k+1)^d=-a_k(k+1/2)^d$ 和 (4) 得

$$
 \begin{aligned}
 S_{pm}(g)-S_m(\Phi g)&=-a_m m^d h_g(m),\\
 F_{pm}(g)-F_m(\Phi g)&=-\xi a_{(m-1)/2}(m/2)^d h_g(-m/2).
 \end{aligned} \tag{5}
$$

确切地说，半长在 $z=(m-1)/2$ 处的边界是 $a_z(m/2)^d(h_g(z+1)-Q_g(z))$。由于 (4)，括号正好等于 $-\xi h_g(-m/2)$。还要用到两个单位比值

$$
 a_{pm}/a_m=U_0(m)^d,\qquad
 a_{(pm-1)/2}/a_{(m-1)/2}=U_0(-m/2)^d. \tag{6}
$$

后式是 $i=0$ 与 $i=(p-1)/2$ 的数位反射，奇次幂符号抵消。

## 3. 五次幂的奇平面

取 $d=5$，$x=z+1/4$，$w=z+2z^2$，使用两条线的整基

$$
 o=4z+1=4x,\qquad b=o(w+1/4)=8(x^3+x/16).
$$

奇平面指 $Jg=-g$ 的次数 $<5$ 多项式。注意 $B$ 是对偶矩阵，所以在新基 $1,x,\ldots,x^4$ 中由 $B(X-1/4,Y-1/4)$ 读数。确切地说，若 $L$ 的列为新基在旧基的坐标，那么新矩阵是 $L^{-1}BL^{-\top}$。在基 $x,x^3$ 中，由 $P(X-1/4,Y-1/4)+P(X+1/4,Y+1/4)$ 得

$$
 B_-=\begin{pmatrix}-1/4&-2\\-2&0\end{pmatrix},\qquad
 G_-=\begin{pmatrix}0&-1/2\\-1/2&1/16\end{pmatrix}.
$$

反射保证奇偶块之间为零，故可按块取逆。于是 $G(o,o)=G(b,b)=0$，$G(o,b)=-16$。由 (3)、(4)，可逆的奇平面作用必保持或交换这两条各向同性直线。由于 $[z^3]b=8$、$[z]o=4$，(1) 给任何整输入的 $b$ 坐标属于 $p^3\mathbb Z_p$，$o$ 坐标属于 $p\mathbb Z_p$。因此只有

$$
 \begin{array}{lll}
 \mathrm I&\Phi o=\lambda o,\quad\Phi b=(p^4/\lambda)b,&v_p(\lambda)=1,\\
 \mathrm{II}&\Phi o=y b,\quad \Phi b=(p^4/y)o,&v_p(y)=3.
 \end{array} \tag{7}
$$

乘积恰为 $p^4$ 是配对保持因子给出的，不能从行估计单独推出。

在 (5) 取 $m=1$，$F_p(o)$ 在 I 模 $p^5$ 等于 $\lambda$，在 II 模 $p^5$ 等于 $y/4$。由 [McCarthy–Osburn 定理 1.2](https://arxiv.org/pdf/0708.3307#page=2)，另见 [Liu 定理 1.1](https://arxiv.org/pdf/1807.03987#page=1)，对每个奇素数有

$$
 F_p(o)\equiv
 \begin{cases}
 -p\Gamma_p(1/4)^4\pmod{p^3},&p\equiv1\bmod4,\\
 0\pmod{p^3},&p\equiv3\bmod4.
 \end{cases} \tag{8}
$$

比较估值，$p\equiv1\bmod4$ 恰对应 I，$p\equiv3\bmod4$ 恰对应 II。这里 (8) 只用素数层模 $p^3$ 的已知结论。$p=3$ 时 $F_3(o)=27/32$，$p=5$ 时 $F_5(o)=1-5/32+9(3/8)^5$，分别有估值 $3$ 与 $1$。

## 4. 两个整数迹

要把 I 的 $\lambda$ 精确识别，需要额外信息。设 $\tau$ 为奇块迹，$H=\operatorname{tr}\Phi$、$C=\operatorname{tr}(\Phi J)$，则 $2\tau=H-C$。下面证明

$$
 H,C\ \text{均为奇整数},\qquad |H|,|C|\le p^{5/2}. \tag{9}
$$

由 $U=\Pi U+T\Delta U$，$\Delta UT=V$，$JT=-TK$ 及行范数趋零的迹交换，

$$
 H=\operatorname{tr}U-\operatorname{tr}V,\qquad
 C=\operatorname{tr}(UJ)+\operatorname{tr}(VK).
$$

相关收敛性和固定点迹见 [三次幂笔记第 5 节](d3-pairing.md)，行估计现在是 (1)。仍将所有乘法特征在零点延为零，记二次特征为 $\phi$，Teichmüller 特征为 $\omega$，Jacobi 和为 $\mathcal J(\chi,\phi)=\sum_x\chi(x)\phi(1-x)$。

**普通迹。** 因为 $U_i(-i/(p-1))=-\mathcal J(\omega^{-i},\phi)$ 对 $0\le i\le p-2$ 成立，且 $U_{p-1}(-1)=p$，末支与 $V$ 消去，得到

$$
 H=\frac1{p-1}\sum_{\chi}\chi(-1)\mathcal J(\chi,\phi)^5
   =\sum_{\substack{x_j\in\mathbb F_p^\times\\\prod_{j=1}^5 x_j=-1}}
            \prod_{j=1}^5\phi(1-x_j).
$$

Jacobi 和的两种例外特征绝对值为 $1$，其余为 $\sqrt p$，故有 (9) 的界。模 $2$ 只需计数所有 $x_j\ne1$ 的元组。逐个分量取逆是对合，唯一固定元组为 $(-1,-1,-1,-1,-1)$，故 $H$ 是奇数。

**反射迹。** 置 $x_i=(i+1/2)/(p+1)$，$0\le i\le p$，$y_0=x_0$。固定点公式给

$$
 (p+1)C=\sum_{i=0}^{p-1}(-1)^i U_i(-x_i)^5+p^5U_0(y_0)^5. \tag{10}
$$

令 $\omega_2$ 是 $\mathbb F_{p^2}$ 上的 Teichmüller 特征，
$\chi_i=\omega_2^{-(p^2-1)x_i}$。指数为整数，它们穷尽 $\phi$ 向 $\mathbb F_{p^2}^\times$ 的 $p+1$ 个延拓。高斯和 $g_{p^2}$ 的加法特征由 $g_p$ 经迹映射拉回。设

$$
 D_i=\frac{g_{p^2}(\chi_i)}{g_p(\phi)}.
$$

用 [Gross–Koblitz 公式](https://arxiv.org/html/2308.01522v1)，因为 $\{p x_i\}=\{1/2-x_i\}$，有

$$
 D_i=(-p)^{[x_i>1/2]}
       \frac{\Gamma_p(x_i)\Gamma_p(\{1/2-x_i\})}{\Gamma_p(1/2)} .
$$

这里花括号指实数的小数部分，与 $p$ 进取余无关。我们需要精确的带号公式

$$
 D_i=(-1)^i U_i(-x_i)\quad(0\le i<p),\qquad D_p=pU_0(y_0). \tag{11}
$$

对 $i<p$，用 $i-px_i=x_i-1/2$，令 $v=1/2-x_i$，则 $a(v)=p-i$。反射式给

$$
 U_i(-x_i)=(-1)^i\frac{\Gamma_p(x_i)\Gamma_p(v)}{\Gamma_p(1/2)}
             (pv)^{[i>(p-1)/2]}.
$$

当 $v<0$ 时 $v$ 是 $p$ 进单位，$\Gamma_p(1+v)=-v\Gamma_p(v)$，给出第一式。末端 $i=p$ 有 $x_p=1-y_0$，而 $1/2-y_0=py_0$ 非单位。于是

$$
 \Gamma_p(3/2-y_0)=-\Gamma_p(1/2-y_0)
                  =1/\Gamma_p(1/2+y_0),
$$

从 $U_0(y_0)$ 的表达式得到第二式。这一端点没有额外的 $(-1)^p$。

由 (10)、(11)，$C=(p+1)^{-1}\sum_{i=0}^p D_i^5$。各非平凡高斯和的绝对值给 $|D_i|=\sqrt p$。整性可直接从

$$
 D_i=\sum_{\operatorname{Tr}_{p^2/p}v=1}\chi_i(v)
$$

看出。事实上，迹为零的纤维的特征和因 $\chi_i|_{\mathbb F_p^\times}=\phi$ 非平凡而为零，其余纤维按迹值缩放即可。对 $i$ 用特征正交性，得

$$
 C=\sum_{\substack{\operatorname{Tr}v_j=1\ (1\le j\le5)\\
                 \prod v_j\in\mathbb F_p^\times}}
        \phi\left(\prod v_j\right).
$$

逐个分量取 $p$ 次幂是对合，唯一固定元组的所有分量均为 $1/2$。故 $C$ 是奇整数，(9) 得证。

**精确识别。** 现设 $p\equiv1\bmod4$，令 $\rho=\omega^{-(p-1)/4}$、$u=\mathcal J(\rho,\rho)^2$。由高斯和商及 $\Gamma_p(1/2)^2=-1$ 得 $u=-\Gamma_p(1/4)^4$。$\mathcal J(\rho,\rho)\in\mathbb Z[\mathrm i]$ 的范数是 $p$，所以 $u\bar u=p^2$、$u+\bar u\in\mathbb Z$、$|u+\bar u|\le2p$。这里 $\bar u$ 表示先在高斯数域取共轭，再使用固定的 $p$ 进嵌入。$u$ 是 $p$ 进单位，由 (7)、(8) 得

$$
 \tau=\lambda+p^4/\lambda\equiv p(u+\bar u)\pmod{p^3}.
$$

由 (9)，$\tau$ 为整数，而且 $|\tau-p(u+\bar u)|\le p^{5/2}+2p^2<p^3$，最后的不等式对 $p\ge5$ 成立。因此两整数相等。比较乘积和估值，$\lambda=pu=-p\Gamma_p(1/4)^4$。此处包含 $p=5$，没有使用更大素数的任何渐近条件。

## 5. 全部层数、任意乘子和最优性的边界

**定理 2。** 对每个奇素数和 $o(k)=4k+1$，取下表参数。

| 条件 | $l$ | $\Lambda$ | $E$ |
|---|---|---|---|
| $p\equiv1\bmod4$ | $1$ | $-p\Gamma_p(1/4)^4$ | $5$ |
| $p\equiv3\bmod4$ | $2$ | $p^4$ | $8$ |

存在一个级数 $D(z)$，$[z^j]D\in p^{E+j}\mathbb Z_p$，对任意正整数 $m$ 有

$$
 \begin{aligned}
 S_{p^l m}(o)-\Lambda S_m(o)&=-a_m m^5 D(m),\\
 F_{p^l m}(o)-\Lambda F_m(o)&=+a_{(m-1)/2}(m/2)^5 D(-m/2).
 \end{aligned} \tag{12}
$$

半长一行要求 $m$ 奇。写 $k_S(m)=m$、$k_F(m)=(m-1)/2$，则 $W=S,F$ 均满足

$$
 v_p\!\left(W_{mp^r}(o)-\Lambda W_{mp^{r-l}}(o)\right)
 \ \ge\ E+5(r-l)+5v_p(m\alpha_{k_W(m)}),\qquad r\ge l. \tag{13}
$$

尤其半长取 $m=1$ 给出 [Swisher (A.3)，第 7 节，第 15 页](https://arxiv.org/pdf/1504.01028#page=15) 的两支，指数分别为 $5r$ 及 $5r-2$。第二支素数层为 $v_p(F_p(o))=3$。

**证明。** 在 I 取 $D=h_o$，用 (5) 和 $\xi=-1$ 即得。II 中 $\Phi o=y b$、$\Phi b=(p^4/y)o$，所以 $\Phi^2o=p^4o$。两次用 (5)，再由 (6) 得两种截断对应同一

$$
 D(z)=y h_b(z)+p^5 U_0(z)^5 h_o(pz).
$$

第一项的 $z^j$ 系数至少有 $3+5+j$ 阶，第二项至少有 $10+j$ 阶，故 $E=8$ 有效。特别是换线时只能从此处保证 $8$ 阶，一般不能把 $10$ 阶当作结论。将 (12) 中的 $m$ 换成 $mp^{r-l}$，由 (6) 可忽略二项式系数比值的估值，即得 (13)。$\square$

由 $D(u)-D(v)\in p^{E+1}(u-v)\mathbb Z_p$，两种截断按 (12) 中各自的带号因子归一化后，差属于 $p^{E+1+v_p(3m)}\mathbb Z_p$。此外，(13) 是否对固定 $p$ 取等，只需测一次 $m=1,r=l$ 的任一截断。若 $p^{-E}D(1)$ 为单位，则全部允许的 $m,r,W$ 均取等。否则全部至少多一阶。没有据此断言每个素数都精确取等。

* $p=3$ 时 $F_9(o)-3^4\equiv 3^8\bmod3^9$，因而换线支的统一指数 $5r-2$ 对每个 $r\ge2$ 都不能提高。
* $p=5$ 时 $F_5(o)+5\Gamma_5(1/4)^4\equiv 2\cdot5^5\bmod5^6$，因而保持两条线时的统一指数 $5r$ 也对每个 $r\ge1$ 都不能提高。这里 $u$ 是 $X^2+6X+25$ 的单位根，模 $5^5$ 可由 $u\leftarrow-6-25/u$ 从 $-6$ 起迭代求得。

这两项中的正负号来自半长的 $+1/32$ 因子，详见下节复核。另由 (13) 得精确估值

$$
 v_p(W_{p^r}(o))=
 \begin{cases}
 r,&p\equiv1\bmod4,\\
 2r+(r\bmod 2),&p\equiv3\bmod4,
 \end{cases}
$$

初值是 $W_1(o)=1$，第二支再用 $v_p(W_p(o))=3$，之后误差项的估值总更高。

## 6. 复算方式

[check_general_pairing.py](check_general_pairing.py) 只依赖 Python 3.9 以上标准库，不写文件。

1. 对 $p=3,5,7$、$d=1,\ldots,8$、$t=-1,2$，用 $z=0,\ldots,10$ 的精确有理数值插值出 $U(t)z^j$，直接按 $T_{t^p}$ 长除，检查 (3) 第二式模 $p^{11}$。这包括偶数阶、$d\ge p$ 和 $t^p\ne t$。由 (1)，次数至少 $11$ 的尾部先按首一多项式 $\prod_{i=0}^{10}(z-i)$ 取余仍全在 $p^{11}$ 中，故插值不损失精度。
2. 对 $p=3,5,7,11,13,17,19,23,29,31,37,41$，直接在 $\mathbb F_p$、$\mathbb F_{p^2}$ 用乘法卷积计算 (9) 的两个迹。分裂时有 $p=a^2+b_0^2$，取 $a$ 奇，则 $\tau=p(4a^2-2p)$。这是因为 $\mathcal J(\rho,\rho)$ 的实部为奇数，在和式中配对 $x$ 与 $1-x$ 后，唯一未配对的项是 $\rho(1/4)=\pm1$，再用高斯整数唯一分解即可。惰性时 $\tau=0$。
3. 另以直接有限和模 $p^{36}$ 验证 (13)，包含 $m$ 可被 $p$ 整除、端点进位及连续进位的样本。输出中的 lead 指 $D(1)/p^E\bmod p$，半长未归一化的首位须再除以 $32$。两种截断合计 $157$ 组。预期结束标记为 **PAIRING_OK,48,12,157**。

## 6.1 两个额外升阶的素数

对 $p=359,659$ 的两步分支，存在唯一的 $\theta_p\in\mathbb Z_p$ 使 $D(\theta_p)=0$，且对每个 $z\in\mathbb Z_p$ 有

$$
 v_p(D(z))=9+v_p(z-\theta_p).
$$

这里 $v_p(0)=+\infty$。下表给出有限证书。$u=D/p^9$，表中所有值均按模 $p$ 列出。

| $p$ | $u(1)$ | $u(2)$ | $u(-1/2)$ | $u(z)$ | $\theta_p$ |
|---|---|---|---|---|---|
| 359 | 112 | 302 | 186 | $281+190z$ | 110 |
| 659 | 526 | 253 | 606 | $140+386z$ | 85 |

**证明。** 对 $j=1,2$ 按 (12) 把 $S_{p^2j}(o)-p^4S_j(o)$ 除以 $-a_j j^5$。两个分母都是单位。由 [check_extra.py](check_extra.py) 中直接递推的有限计算，两次所得都被 $p^9$ 整除，除后得到前两列。该递推从 $\alpha_0=1$ 开始，逐次乘 $(2k-1)/(2k)$，将非单位因子单独记录，工作模数为 $p^{14}$。半长一列直接取 $32(F_{p^2}(o)-p^4)/p^9$。由于 $[z^j]D\in p^{8+j}\mathbb Z_p$，第一个值已迫使常数项被 $p^9$ 整除，故 $u$ 为整限制级数，模 $p$ 至多一次。插值得表中两条直线。斜率都非零，由 Hensel 引理各得唯一零点。把 $u(z)-u(\theta_p)$ 除以 $z-\theta_p$ 所得限制级数模 $p$ 为非零常数，故估值公式对所有输入成立。

另有只用七个节点的复核方法。记 $Y(j)=(U(4b))(j)$，$0\le j\le6$，令 $\nabla$ 表示向前差分。由 (1) 在模 $p^7$ 下可将 $Y$ 视为次数至多为六的多项式。设 $c_6=\nabla^6Y(0)/720$、$c_5=\nabla^5Y(0)/120-15c_6$。比较 $Th_{4b}$ 的最高两项，得 $h_{4b}(z)\equiv h_0+h_1 z\bmod p^7$，其中

$$
 h_1=c_6/2,\qquad h_0=c_5/2-7h_1/4 .
$$

$(S_p(o)/p^3,h_0/p^6,h_1/p^6)$ 模 $p$ 分别为 $(261,140,64)$ 和 $(138,469,41)$。由 $y/4\equiv S_p(o)\bmod p^5$ 及 $D=(y/4)h_{4b}+Vh_o$，得到相同的两条直线。

**推论。** 对这两个素数，(13) 的 $r\ge3$ 情形对每个允许的乘子及两种截断都精确高一阶，因为代入 $D$ 的参数均被 $p$ 整除，且 $\theta_p$ 是单位。当 $r=2$ 时，全长的额外阶数为 $1+v_p(m-\theta_p)$，半长为 $1+v_p(m+2\theta_p)$，均可随正整数乘子选择而任意大。

[check_odd_trace.py](check_odd_trace.py) 提供计算奇子空间的迹的另一种算法。在 (9) 后的迹一求和中令 $z=1-1/v$，则 $z^{p+1}=1$ 且 $z\ne1$，逆变换为 $v=1/(1-z)$。五元组满足 $\prod v_i\in\mathbb F_p^\times$ 当且仅当 $\prod z_i=-1$，因为 $(1-z)^p=-(1-z)/z$。此时 $\phi(\prod v_i)=\phi(\prod(1-z_i))$。利用范数一群的循环卷积可独立检查 $3\le p\le257$ 的 54 个奇素数。

## 7. 同题范围核查

检索截至 2026-12-15。判断同题时固定交错因子 $(-1)^k$、权重 $4k+1$、五次幂 $(\binom{2k}k/4^k)^5$、素数幂半长、两支系数和精度。仅证素数层、降低精度、只处理另一幂次或不含线性权重，都不能据此认定已覆盖 (13)。

* [McCarthy–Osburn，定理 1.2、第 3 节](https://arxiv.org/pdf/0708.3307#page=2) 证明素数层 (A.2)。原文用 $\binom{-1/2}k^5$ 与 $-p/\Gamma_p(3/4)^4$，分别由负二项式公式和反射式化为 (8)。[Swisher，§7](https://arxiv.org/pdf/1504.01028#page=15) 的 (A.3) 正是 (13) 取 $m=1$ 的半长两支。[Guo–Zudilin，§4](https://arxiv.org/pdf/2001.02311#page=27) 把保持两线的一支列为后续问题，并讨论相关 $q$ 类比。
* [Some q-supercongruences related to the (A.3) and (D.3) conjectures of Swisher](https://doi.org/10.1142/S179304212750014X) 的 [Crossref 摘要](https://api.crossref.org/works/10.1142/S179304212750014X) 报告部分 $q$ 类比及减弱版本。此次未读到全文，尚不能逐式划定其中所有特例。
* 已实读 [Shvets 的 DataCite 摘要](https://api.datacite.org/dois/10.5281/zenodo.25078524)。其 $d=5$ 正号普通素数结果为无 $4k+1$ 权的三阶精度，另宣称一般幂次两种符号的非加权普通素数二阶精度，未从摘要看到交错 $4k+1$ 权的 (A.3)。摘要也提到配对及 Tate 代数。该摘要另有 $d=3$ 两符号的普通素数三阶精度、$d=6$ 正号普通素数五阶精度、任意乘子及半长陈述，应在相应工作中披露。[Zenodo 记录](https://zenodo.org/records/25078524) 实测 HTTP 410，标注所有者于 2026-12-11 撤回，全文无法核对。撤回状态不足以判断原证明对错。[作者研究页](https://shvets.io/number-theory) 亦作交叉检查。
* [iis:2612.01410，定理 1.1–1.3](https://isitsolved.com/journal/2612.01410/prime-power-supercongruences-for-weighted-sums-of-cubes) 给出三次幂 $X^k$ 权的递推与插值，包含 (H.3)，和这里五次幂线性权公式不同。[Hexagon 2612.00906v1](https://hexagonmath.org/2612.00906v1) 和 [2612.00907v1](https://hexagonmath.org/2612.00907v1) 有数位转移、CM 和阶乘块方面的相关方法，所查结果中未确认同一条 (A.3)。

**工作判断。** 本轮没有核实到一个覆盖 (A.3) 两支全部层数的先行完整证明。索引、撤回稿及未取得的期刊全文均留有检索缺口。此结论不构成首创声明，也不表示本笔记经过同行评议。
