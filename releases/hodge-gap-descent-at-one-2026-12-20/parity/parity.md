# 全半参数在 1 处的反演、纯因子和截断递推

供核验的研究笔记。$d=2e\ge4$，$w=d-1$，$p$ 为任意奇素数。上参数为 $d$ 个 $1/2$，下参数全 1，取值 $+1$。记

$$
 a_k=\left(4^{-k}\binom{2k}{k}\right)^d,\qquad F(N)=\sum_{k=0}^{N-1} a_k .
$$

## 1　结论

在环面 $\prod_{i=1}^d x_i=1$ 上去掉 $x_i=1$，记所得开簇为 $V$。取

$$
 Y^2=\prod_i(1-x_i),\qquad I:(x,Y)\longmapsto (x^{-1},Y)
$$

的二次覆盖和几何反演。$I$ 保持方程因为 $d$ 为偶。用 $\mathcal L$ 表示覆盖的反变秩一局部系统，系数取特征零。第 3 节说明 $H=H^w_c(V,\mathcal L)$ 有一条低权线，纯商 $H^\circ$ 权 $w$，来自超几何族在 1 处的惯性不变量。以下 $\pm$ **按 $-I^*$ 的符号**分，不按 $I^*$ 分。

**定理。** $H^\circ_+$ 的秩为 $2\lfloor e/2\rfloor$，$H^\circ_-$ 的秩为 $2\lfloor(e-1)/2\rfloor$。对每个 $0\le j\le e-2$，霍奇型 $(w-j,j),(j,w-j)$ 各有一维，落在符号 $(-1)^j$ 中，此外没有其他霍奇型。故常数方向对应的 $+$ 部分同时拥有两个端点，$-$ 部分完全避开两端。当 $d\ge6$ 时，后者是真正非空的非极端纯因子。

令 $P_\pm(T)=\det(1-T\operatorname{Fr}_p\mid H^\circ_\pm)$，$\operatorname{Fr}_p$ 表示几何 Frobenius。记 $\lambda=(-1)^{e(p-1)/2}p^{e-1}$。第 2 节的数位算子 $U$ 及压缩 $Dg=Ug-(Ug)(0)$（定义在 $g(0)=0$ 上）的 Fredholm 行列式满足

$$
 \det(1-TU)=(1-\lambda T)P_+(T)P_-(T)
                \prod_{i\ge d}(1-p^iT), \qquad
 (1-\lambda T)P_-(T)\mid\det(1-TD).                     \tag{1}
$$

这里整函数整除保留全部重数。还有更强的常数轨道结论。令 $h=\deg P_+$，$Q_+(X)=X^hP_+(1/X)$，$X$ 在截断上表示 $N\mapsto pN$。存在 $g\in p^\kappa\mathbf Z_p\langle z\rangle$，使每个 $N\ge1$ 都有

$$
        (Q_+(X)F)(N)=-a_N N^d g(N).                       \tag{2}
$$

第 4 节给出可核的 $\kappa$。特别地，$p>d$ 时 $\kappa=d+hw/2$。对 $N=mp^s$，误差赋值至少 $\kappa+ds+dv_p(m)+v_p(a_m)$，无需普通性。普通时 $F(mp^s)\equiv\mu F(mp^{s-1})\bmod p^{2s}$，$\mu$ 是 $P_+$ 唯一单位倒根。这里没有假定 $H^\circ_+$ 在所有维数都简单。若它还分解，单凭反演尚不能认定最小极端因子的间隙。

**与文献和旧结果的关系。** [Roberts–Rodriguez Villegas，§9](https://arxiv.org/pdf/2109.00027#page=9) 已讨论反身参数的两个半超几何因子和第 16 阶霍奇型。普通时的二倍精度也有本项目更早的半参数证明。无穷远留数和数位转移参照 [Blanco Gómez 的四阶论文](https://doi.org/10.5281/zenodo.25032501) 及本项目四阶稿，伴随矩阵方法可对照本项目五次交错幂稿。这里着重证明反演在数位算子的奇异商上实现了哪一支几何因子，由此推出全阶纯因子消去和 (2)。另附 twisted.md 以扭曲幂迹独立检查符号。没有据此声称文献首创。

## 2　数位商和反射

$\mathcal A^\dagger$ 表示 $\mathbf Q_p$ 上系数赋值随次数至少正线性增长的级数，$\mathcal A^0=\mathbf Z_p\langle z\rangle$ 为通常整 Tate 代数。令 $n=(p-1)/2$，$Q(z)=(z+1/2)^d$，

$$
 \mathcal T f=z^df(z)-Q(z)f(z+1),\quad
 (Ug)(z)=\sum_{b=0}^{p-1}\phi_b(pz)g(pz+b),\quad
 Jg(z)=g(-1/2-z),\quad Kf(z)=f(1/2-z).
$$

采用数位权 $\phi_b(X)\in\mathbf Z_p[[X]]$，$\phi_b(pk)=a_{pk+b}/a_k$。例如对 $[(1/2)-1]_{p^l}=(p^l-1)/2$，取 $\prod_{1\le j\le (p^l-1)/2,\ p\nmid j}(1+X/j)^d$ 的逐系数收敛子列得 $\phi_0$，平移 $pk$ 并去掉倍数即得所需比值，再乘 $((X+1/2)_b/(1+X)_b)^d$ 即得 $\phi_b$。等价地，对 $v=pz+b$ 写

$$
 R(v)=\frac{\Gamma_p(1)\Gamma_p(1/2+v)}
             {\Gamma_p(1/2)\Gamma_p(1+v)},\qquad
 \phi_b(pz)=R(v)^d\big(p(z+1/2)\big)^{d[b>n]}.             \tag{3}
$$

由 Morita 伽马步比在非负整数处检查，再连续延拓。每个 $\phi_b(pz)$ 的第 $j$ 次项属于 $p^j$，除去末端因子时 $R(v)^d$ 仍整且具有同样的系数界，因该因子恰是尾段升阶乘中 $X+p/2$ 的 $d$ 次方。$U$ 将 $\mathcal A^0$ 送入过收敛级数环且第 $j$ 行在 $p^j$ 内。数位裂项与反射给

$$
 U\mathcal T=\mathcal T\,V_0,\quad V_0 f=p^d\phi_0(pz)f(pz),\qquad
 J\mathcal T=-\mathcal T K .                              \tag{4}
$$

用 (3) 及 Morita 反射式 $\Gamma_p(v)\Gamma_p(1-v)=\pm1$，可见 $R(-1/2-v)^d=R(v)^d$。记 $b>n$ 的尾部为 $Q(z)M_g(z)$，则 $M_g\in p^d\mathcal A^0$ 对整输入成立。若 $Jg=\epsilon g$，则 $b\le n$ 的头部在 $J$ 下有符号 $\epsilon$，尾商满足 $M_g(-3/2-z)=\epsilon M_g(z)$。头部的指标替换为 $n-b$，尾商的指标替换为 $p+n-b$。因此

$$
 Ug-\epsilon JUg=-\mathcal T(M_g(z-1)).                   \tag{5}
$$

**降次。** 存在有界系数的形式 Laurent 级数 $\Psi(z)=z^{-e}(1+O(z^{-1}))$ 满足
$\Psi(z+1)(z+1)^d=Q(z)\Psi(z)$。取 $P=p^l$，

$$
 R_l(z)=\frac{\prod_{j=1}^{(P-1)/2}(z+j)^d}
                    {\prod_{0\le j<P}(z+j)^e}.
$$

在无穷远展开，$z^eR_l(z)$ 的系数整，逐一模 $P$ 稳定，因为增加一层时分子分母增加同样数目的长度 $P$ 的完整区块。极限给 $\Psi$，查看 $R_l(z+1)/R_l(z)$ 得方程。留数 $\Lambda g=[z^{-1}]\,(\Psi g)$ 有 $\Lambda(z^j)=0$（$j<e-1$）和 $\Lambda(z^{e-1})=1$。由 $\Psi\mathcal T f=(1-E)(z^d\Psi f)$，$Ef(z)=f(z+1)$，知 $\Lambda\mathcal T=0$。代入 $-1/2-z$，用方程和归一化唯一性得 $\Psi(-1/2-z)=(-1)^e\Psi(z)$，从而 $\Lambda J=(-1)^{e-1}\Lambda$。唯一性来自两个解之比为 1 周期形式级数，首个非常数负次项在差分后不会消失。

另有 $\Lambda U=\lambda\Lambda$。简述无穷远留数证明以固定符号。对多项式 $g$，

$$
 [z^{-1}]\sum_{b=0}^{p-1}g(pz+b)p^e R_l(pz+b)
     =p^{e-1}[y^{-1}]g(y)R_l(y).
$$

左在 $|z|_p=p^{1/2}$ 处展开，右在无穷远展开。每个整数极点恰有一个同余类 $b$ 可贡献负次幂，只有简单分式项贡献留数。去掉 $p$ 倍数得 $p^eR_l(pz)=R_{l-1}(z)V_l(pz)$，其中 $V_l$ 为 $R_l$ 仅保留单位指标后的乘积。其系数同样逐项稳定，$V_l(0)\equiv(-1)^{en}\bmod P$，因为每对半参数留下 $\prod_{1\le j\le(P-1)/2,\ p\nmid j}j/(P-j)$。由平移得 $V_l(X)\to(-1)^{en}\phi_0(X)$。再将 $R_l(y+1)/R_l(y)$ 连乘 $b$ 次，极限给 $p^eR_l(pz+b)\to(-1)^{en}\Psi(z)\phi_b(pz)$，其中 $(pz)/(pz+P)$ 按负次幂展开。有界系数与所取半径保证收敛。取极限和连续性即证。

每个过收敛 $g$ 唯一写为 $g=\Pi g+\mathcal T\Delta g$，$\deg\Pi g<d-1$。对整多项式次数 $k\ge d-1$，求 $(1-E)G=[\Psi g]_{\ge0}$，用下降阶乘基只须除以 $1,\ldots,k-e+1$。于是
$\Delta g=[G/(z^d\Psi)]_{\ge0}$，常数选择无关。因 $G-z^d\Psi\Delta g$ 的最高次数至多 $e-1$，差分后至多 $e-2$，故余式次数至多 $2e-2$。这种消元和余式的分母损失均至多 $\lfloor\log_p(k-e+1)\rfloor$ 位。故可逐项延拓并保持过收敛。唯一性先在多项式上由最高项 $-(k+e)z^{k+d-1}$ 得出，再将 $\Delta\mathcal T=1$ 用部分和延拓。所有涉及一次降次的无穷计算都可在任意固定半径 $1<\rho<p$ 的级数代数中进行，降次允许把半径稍减。有限维余式投影在原半径上有界。

令 $L=\Pi U|_{\mathbf Q_p[z]_{<d-1}}$。由 (4)、(5)，$LJ=JL$，$\Lambda L=\lambda\Lambda$。用 $y=z+1/4$，则 $J(y)=-y$。故在 $\ker\Lambda$ 中，$J$ 偶支有以下基

$$
 B_j=y^j-\Lambda(y^j)y^{e-1},\quad
 j\in S=\{0,2,\ldots,2e-2\}\setminus\{e-1\}.              \tag{6}
$$

特别地 $B_0=1$。当 $e-1$ 为奇数时第二项自动为零。奇支的基同理由奇数 $j$ 取到。接下来证明 $L$ 在这两支上的行列式正是 $P_+,P_-$。

## 3　几何反演直接给出数位反射

这里使用同一研究包中 geometry.md 的 (1)–(3) 及其滤过引理。取全部 $a_i=1/2,m=2$，故撇号固定每一个参数，任意奇素数均为允许素数。该文有限覆盖 $y_i^2=1-x_i$ 的全负特征恰是 $Y=\prod_i y_i$ 所给二次商的反变部分。由于只有一个有序参数组，坐标置换已在此部分按符号作用。以下直接使用二次商，避免将反演逐一提升到每个平方根。

具体地，该文的普通上同调 $H^w(V,\mathcal L)$ 由
$$
 \mathcal P h=\left[(h(\Theta_1)1)\frac{\nu}{Y}\right],\quad
 \nu=d\log x_1\wedge\cdots\wedge d\log x_w,\qquad
 \Theta_i=x_i\partial_{x_i}+\frac{x_i}{2(1-x_i)}
$$
给出，微分在施加乘积约束前进行。$\mathcal P$ 识别次数小于 $d-1$ 的余式空间和整个普通上同调，且在其上 $L$ 对应 $p^w\Phi^{-1}$，$\Phi$ 为几何上拉的 Frobenius。对单坐标反演 $Ag(x)=g(x^{-1})$，在有理系数函数上
$$
 A\Theta_i A=-x_i\partial_{x_i}+\frac1{2(x_i-1)}
             =-\Theta_i-\tfrac12 .
$$
$Y$ 不变，$I^*\nu=(-1)^w\nu=-\nu$。所以
$$
                    -I^*\mathcal P h=\mathcal P(Jh).                 \tag{7}
$$
这里是向量本身的恒等式，无需从幂迹反推对应。反演在二次商上有理且与 Frobenius 及比较相容。几何稿的纯部为 $H_c^w\to H^w$ 的像，且为惯性不变量的纯商。此处所有上同调均取 $\mathcal L$ 系数。纯部权 $w$，在普通上同调中余维一。留数的非零特征值 $\lambda=\pm p^{e-1}$ 绝对值不同于纯部的 $p^{w/2}$，故 $\ker\Lambda$ 恰为该纯部。配对在反演下不变，因而两符号子空间正交，各自非退化。$\Phi$ 的配对乘子为 $p^w$，故在每一支上 $p^w\Phi^{-1}$ 与 $\Phi$ 的特征多项式相同。这同时解释 $H_c^w$ 中低权线与普通上同调中高权余商的区别。

最后按该文 (3)，$z^j$ 映到适配于霍奇滤过的基，次数为 $w-j-[j\ge e]$。换成 $y^j$ 是首一三角换基，保留这些次数。去掉 $j=e-1$ 及按 (6) 修正，其余向量的最高滤过次数不变，因为 $j<e-1$ 无需修正，$j>e-1$ 的修正项滤过更高。对 $0\le j\le e-2$，指数 $j$ 与 $d-2-j$ 恰对应霍奇次数 $w-j$ 与 $j$，且二者的 $J$ 符号同为 $(-1)^j$。结合 (7) 及 $-I^*$ 的有理性便得第 1 节所列霍奇型。这只断言 $H^\circ_\pm$ 两支的实际分裂，不默认它们各自不可再分。

## 4　整精度和递推

**精确消去。** 由 $U^f=\Pi U^f+\mathcal T\Delta U^f$ 可得 $\operatorname{Tr}U^f=\operatorname{Tr}L^f+\operatorname{Tr}V_0^f$，因为 $\Delta U^f$ 可用有限秩逼近（高次行衰减快于降次的对数损失），故 $\mathcal T\Delta U^f$ 可在取迹时换序。$V_0$ 的矩阵三角，对角项是所有 $p^{d+j}$（$j\ge0$）。将幂迹等式代入行列式即得 (1) 的第一式。为保留整函数整除的重数，令 $\mathcal W$ 为通常 Tate 空间内由过收敛的 $J$ 偶且 $\Lambda=0$ 的函数、以及 $\mathcal T$ 作用于所有过收敛函数的像所张成的代数和。按降次，它恰是余式落入 (6) 的过收敛元素。其在过收敛空间中的余商为 $L$ 的整个奇支再加可能的偶低权线。由 $\Lambda U=\lambda\Lambda$ 和 (5)，$\mathcal W$ 被 $U$ 保持，且 $1\in\mathcal W$。因而 $D$ 在非常数部分的相应余商作用相同。

不必假定 $\mathcal W$ 是通常 Tate 空间中的闭子空间。具体地，令 $A$ 表示上述有限维余商，$q$ 为过收敛级数到 $A$ 的投影，$\bar U$ 为其诱导的可逆作用（由几何识别，特征值均非零）。于是 $q'=\bar U^{-1}qU$ 连续延至通常 Tate 空间并与 $q$ 相同于过收敛部分。$q'U=\bar U q'$，$q'1=0$，故在非常数部分仍满射，且 $q'D=\bar U q'$。选取有限维补空间使矩阵分块三角，或对每个幂取迹，即知 $D$ 的整函数行列式有因子 $\det(1-T\bar U)=(1-\lambda T)P_-(T)$。后者用的是整条奇支，奇支里若含低权线只计一次。紧算子的核部分仍可由有限秩逼近，其 Fredholm 行列式为整函数。这给出 (1)。

**任意 $p$ 的递推界。** 设 $u=d-\lfloor\log_p(e+1)\rfloor$，为 (6) 的指标定义
$$
 b_j=\min(j,u),\qquad \kappa=u+\sum_{j\in S}b_j .            \tag{14}
$$
以下分别改进大素数时的 $b_j$。对 (6) 整线性组合 $a$，用 (5) 写
$$
 Ua=\tfrac12(Ua+JUa)-\tfrac12\mathcal T(M_a(z-1)).
$$
第一项在 $y$ 的偶次项 $k$ 上被 $p^k$ 整除。需降次的最低可能次数为 $d$。第 2 节的损失界给
$k-\lfloor\log_p(k-e+1)\rfloor\ge u$（$k\ge d$），故 $\Delta Ua\in p^u\mathcal A^0$。被保留的各行估值至少为 $b_j$，因为 $\Pi Ua$ 在 (6) 的坐标即 $y^j$ 系数。记 $R$ 为 (6) 上的限制矩阵。$Q_+(X)=\det(X-R)$。写
$$
 \operatorname{adj}(X-R)1=\sum_{i=0}^{h-1} a_i X^i.
$$
$a_i$ 的每个坐标至少被 $p^{t_i}$ 整除，其中 $t_i$ 是除去指数 0 后最小的 $h-1-i$ 个 $b_j$ 之和。确实相应余子式删去了第 0 行，再取 $i$ 个 $X$ 后保留这么多行。故由 (4) 及伴随矩阵等式
$$
 Q_+(U)1=\mathcal T g,\qquad
 g=\sum_{i=0}^{h-1}V_0^i\Delta U a_i\in p^\kappa\mathcal A^0 .
$$
这里 $di+u+t_i\ge\kappa$，因为删去的行权都不大于 $d$。对 $S_N(a)=\sum_{k<N}a_k a(k)$ 有 $S_NU=S_{pN}$ 及 $S_N\mathcal T g=-a_N N^d g(N)$，遂得 (2)。最后 $v_p(a_{mp^s})=v_p(a_m)$ 来自 $\phi_0(pm)$ 为单位。

**$p>d$ 的改进。** 此时 $u=d$，可把 $b_j$ 换为 $j+[j\ge e]$。确实第 2 节的 $\phi_0$ 构造或 $V_l$ 给
$$
 \sum_{t=0}^{p-1}\phi_t(X)a(t+X)
 \equiv(1-X^{p-1})^{-e}
          \sum_{t\in\mathbf F_p}\binom{X+t+n}n^{d}a(X+t)\pmod p .
$$
分子模 $p$ 是平移不变多项式，次数至多 $(e-1)(p-1)+d-2<ep$，因为平移求和使次数至少降 $p-1$。故它是 $X^p-X$ 的次数小于 $e$ 的多项式。对 $e\le j\le d-2<p-1$，相应系数模 $p$ 为零。换至 $y$ 并降次仍保留这额外一位。由 (6) 直接相加得 $\sum_{j\in S}b_j=hw/2$。

**二倍精度的短证。** 在通常 Tate 空间取整格 $\mathcal M=\mathcal A^{0,J+}+\mathcal T\mathcal A^0$ 的闭包。由偶次权、(4)、(5) 得
$$
 U\mathcal M\subseteq\mathbf Z_p\cdot1+p^2\mathcal M_0,\quad
 \mathcal M_0=\{g\in\mathcal M:g(0)=0\}.
$$
这里所有项都要减去各自的常数，$\mathcal T$ 的像未必常数项为零。闭包使用 $p^2\mathcal M_0$ 闭即可。若 $F(p)$ 为单位，在 $1+p^2\mathcal M_0$ 上 $a\mapsto Ua/(Ua)(0)$ 每次使差多两位（先减去常数再比较分母）。从 $1$ 开始迭代得 $h_s=U^s1/F(p^s)$，$h_s-h_{s-1}\in p^{2s}\mathcal M_0$，极限 $h$ 满足 $Uh=\mu h$，$\mu=(Uh)(0)$。由 $U$ 的行估计其行列式模 $p$ 为 $1-F(p)T$，故 $\mu$ 是唯一单位倒根。它属于 $P_+$，因为 $h$ 落入 $\ker q'$，且在该核中的单位倒根只可能来自 (1) 扣除 $\bar U$ 的因子后余下部分（核的 Fredholm 行列式由对 $U$ 同样的分块给出）。等价地，$h$ 过收敛且 $q'h=0$，若 $\Pi h=0$，写 $h=\mathcal T b$ 后有 $V_0 b=\mu b$，与 $V_0$ 严格压缩矛盾。最后由 $(Uh_{s-1})(0)-\mu\in p^{2s}\mathbf Z_p$ 和 $S_m$ 对整格取整值，得到所述二倍精度。

## 5　有限算术检验

运行 [twisted.py](twisted.py)，输出见 [twisted.txt](twisted.txt)。仅使用 Python 3.10 以上标准库。该程序通过两条路线交叉检验第 3 节的反演符号和附录中的迹公式。

* 以 $N$ 个整点由二项式比值精确插值数位算子，在 $y$ 基中用有理数降次，所得矩阵取迹并分奇偶。目标精度 $p^m$，选 $N\ge m+4$ 且 $N+1<p^5$，除阶乘时预留 $v_p((N-1)!)$ 位。次数 $\ge N$ 的项系数至少含 $p^N$，取节点首一多项式余式不丢精度。第 2 节的对数损失后模 $p^m$ 仍正确。$N$ 在这里为插值长度。
* 在 $\mathbf F_{q^2}$ 中枚举本原元 $g$ 的幂。通过枚举商环中 $g$ 的阶为 $q^2-1$ 同时认证域及本原元。普通迹直接作循环卷积。扭曲迹令 $\rho=g^{(q-1)/2}$，$\rho^2$ 生成 $C$，$\rho^{q+1}=-1$。对 $x=\rho^{2k}$，$(1-x)^{(q-1)/2}$ 等于 $\rho^{(q+1)/2-k}$ 乘一个符号。故求积约束下符号卷积应取模 $X^{q+1}+1$，再取常数乘 $(-1)^e$。这一路不调用伽马函数、反射矩阵或迹的 $p$ 进公式。

对 $d=4,6,\ldots,16$，$p=3,5,7,11,13,17,19,23,29$ 和脚本所列 $f=1$ 至 $4$ 的取值，112 对迹均相符。63 个矩阵中 60 个普通，另有 3 个非普通。可用 [check_half.py](check_half.py) 核对另附的 half.tsv，命令为 python -B check_half.py 加该表路径。该脚本用上面的数位商，移除各自的低权线后按 Weil 界唯一恢复整系数，无需对高次有限域枚举。$d=6,8,\ldots,24$ 的全部 20 个纯多项式与表中结果一致，见 [输出](check_half.txt)。这些检验可查符号、归一化和小素数端点，不能取代几何比较的证明。

另以 [recurrence.py](recurrence.py) 读同目录的两个模块重建 $P_+$，再从 $4^{-k}\binom{2k}k$ 的一阶步比直接求截断和。对 $d=4,6,\ldots,16$，$3\le p\le23$ 的指定组合，$1\le N\le2p$ 且 $Np^h\le100000$，逐一核对 (2) 的赋值下界。共 500 条合格，其中 368 条精确取等，含 $d=8,10$ 的 $p=11,13$，另含 $d=4,p=11$ 和 $d=6,p=23$ 的非普通例。运行 python -B recurrence.py，见[记录](recurrence.txt)。小素数的 (14) 是统一下界，未声称最优。
