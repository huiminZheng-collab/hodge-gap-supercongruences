# 交错二项式幂和的任意阶递推与层生成函数

2026-12-20 · 匿名算术证明草稿 · 供独立核对

## 1　五次幂定理

下文为局部推论，未声称文献优先权。旧稿已证明三次特征多项式对应的四项同余，以及零系数分支的两步同余。本稿将这两条关系各延长为任意阶的递推，给出首项检验、两个新的 31 进根和层生成函数的极点描述。第 6 节无需模性，对每个正整数次幂都适用。仅在把零系数分支换成全部非普通素数时，才用到[第 386 组的条件推论](paper/d5_constants.pdf)。

令 $p$ 是奇素数，$\alpha_k=\binom{2k}{k}/4^k$，$a_k=(-1)^k\alpha_k^5$。对 $m\ge1$ 取
$$
 S(m)=\sum_{0\le k<m}a_k,\qquad F(m)=\sum_{0\le k\le(m-1)/2}a_k,
 \qquad (XW)(m)=W(pm).
$$
$F$ 只允许奇数 $m$。约定

| $W$ | $k_W(m)$ | $x=x_W(m)$ | $b=b_W(m)$ |
|---|---|---|---|
| $S$ | $m$ | $m$ | $a_m m^5$ |
| $F$ | $(m-1)/2$ | $-m/2$ | $a_{(m-1)/2}(m/2)^5$ |

写 $\ell=\ell_W(m)=v_p(m\alpha_{k_W(m)})$，故 $v_p(b)=5\ell$。沿用[五次幂主稿](../d5-unweighted-2026-12-15/paper/d5_unweighted.tex)第 1 节定义的级 256 新形式系数 $c_p$，以及 $\epsilon=(-1/p),\,\delta=(2/p),\,\nu=\epsilon\delta,\,\theta=\nu p^2,\,E=\delta(c_p^2-\epsilon p^2)$。选取下列任一适用的 $(P,\kappa)$。

| 前提 | $P(T)$ | $\kappa$ |
|---|---|---|
| $p$ 为任意奇素数 | $Q(T)=T^3-ET^2+\theta ET-\nu p^6$ | $11$ |
| $c_p=0$ | $T^2-p^4$ | $9$ |

**定理 1。** 对任意整数 $h,a\ge0$，置
$$
 P_h(T)=P(T)\prod_{i=0}^{h-1}(T-p^{5+i}),\qquad
 B_h(a,m)=\kappa+5\ell+(5+h)a+5h+\frac{h(h+1)}2+h\,v_p(m).
$$
则
$$
 v_p\big((P_h(X)W)(mp^a)\big)\ \ge B_h(a,m).                 \tag{1}
$$
存在仅依赖 $p,P$ 的 $r_0,r_1,\ldots\in\mathbb Z_p$，使得令
$$
 C_h(z)=\sum_{j\ge0}p^j r_{h+j}\prod_{k=j+1}^{j+h}(1-p^k)\,z^j
$$
后，(1) 左右之差恰为 $v_p(C_h(p^a x))$。特别地，若 $r_h$ 是单位，则对两种截断、所有乘子和所有层同时取等。若 $r_h$ 被 $p$ 整除而 $r_{h+1}$ 为单位，则存在唯一 $\xi_h\in\mathbb Z_p$ 使精确余阶为
$$
 1+v_p(p^a x-\xi_h).
$$

例如 $c_p=0$ 时令 $D_a=W(mp^{a+2})-p^4W(mp^a)$。取 $h=1$ 给出
$$
 v_p(D_{a+1}-p^5D_a)\ge15+6a+5\ell+v_p(m).
$$
$p=31$ 时该式总取等。对每个 $h$，精度随 $a$ 增长的斜率是下界 $5+h$，代价是每提高一阶就多使用一层。

## 2　把边界算子化为缩放

只需主稿第 4 节的数位权、端点公式及第 6、7 节的端点系数界。为避免依赖公式编号，明确写出所用输入。设
$$
 U_0(z)=f_0(pz)\in1+pz\mathbb Z_p[[pz]],\qquad U_0(j)=\alpha_{pj}/\alpha_j\quad(j\ge0).
$$
记 $\mathscr R=\mathbb Z_p[[pz]]$，即系数满足 $[z^j]A\in p^j\mathbb Z_p$ 的级数环。主稿第 6 节由 $Q(L)=0$ 排除余式，第 7 节由 $L^2=p^4$ 与 $L1\in p^4$ 处理第二行。所得精确恒等式为
$$
 (P(X)W)(m)=-b Z_P(x),\quad Z_P\in p^\kappa\mathscr R,\quad
 b_W(pm)=p^5 U_0(x)^5 b,\quad x_W(pm)=px.                    \tag{2}
$$
主稿对两种端点都用同一 $Z_P$。在该稿源码中可分别查找标签 $\mathrm{eq:digits},\mathrm{eq:lift},\mathrm{eq:pol},\mathrm{eq:two}$ 及 $Z_q$ 后的逐项估值。

要让加权缩放 $Vg(z)=p^5U_0(z)^5g(pz)$ 变成纯缩放，需要一个单位 $J$ 满足 $J(z)=U_0(z)^5J(pz)$。迭代右侧且指定 $J(0)=1$ 唯一得到
$$
 J(z)=\prod_{i\ge0} U_0(p^i z)^5,\qquad
 R(z)=\frac{Z_P(z)}{p^\kappa J(z)}=\sum_{n\ge0}p^nr_n z^n.
$$
第 $i$ 个因子在 $\mathscr R$ 中同余于 $1\bmod p^i$，故乘积收敛。$J,J^{-1}\in\mathscr R$ 并在 $\mathbb Z_p$ 上取单位值。由 (2) 望远镜求积得
$$
 (P(X)W)(mp^a)=-p^\kappa bJ(x)
       \sum_{n\ge0}p^n r_n x^n (p^{5+n})^a .                \tag{3}
$$
右端在 $a\ge0$ 时一致收敛。作用 $\prod_{i<h}(X-p^{5+i})$ 后，$n<h$ 的项逐个消失。对 $n=h+j$，
$$
 \prod_{i<h}(p^{5+h+j}-p^{5+i})
   =(-1)^h p^{5h+\binom h2}\prod_{k=j+1}^{j+h}(1-p^k).
$$
所以
$$
 (P_h(X)W)(mp^a)=(-1)^{h+1}bJ(x)
   p^{\kappa+(5+h)a+5h+\binom{h+1}2} x^h C_h(p^a x).       \tag{4}
$$
这给出 (1) 与取等判据。若 $p\mid r_h$、$p\nmid r_{h+1}$，则 $C_h/p$ 模 $p$ 为斜率非零的一次式。Hensel 引理给唯一零点，且任意两点的差商皆为单位，得余阶公式。

这里实际端点永不会使原差分等于零。设 $s_2(k)$ 为二进制数位和。由二项式或相邻比可得
$$
 v_2(\alpha_k)=s_2(k)-2k,\qquad
 v_2(\alpha_k)-v_2(\alpha_{k-1})=-1-v_2(k) \quad(k\ge1).
$$
所以任一非空截断的二进赋值恰等于其末项的赋值，且同一截断随着层数增大赋值严格减小。$P_h$ 是首一整系数多项式，最高移位项的二进赋值严格最低，从而整个差分非零。这也保证余阶公式中的 $v_p(p^a x-\xi_h)$ 总是有限。

## 3　可以独立复核的首项与例外

运行 [checks/check_cascade.py](checks/check_cascade.py) 即可复核下表，完整首项列及校验结果在 [checks/cascade-check.txt](checks/cascade-check.txt)。无需第三方包。各 $h$ 的结论都对任意允许的 $m,a,W$ 成立。

| $p$ | 所用 $P$ | (1) 总取等的 $h$ | 其余已检查 $h$ |
|---|---|---|---|
| 31 | $T^2-p^4$ | $0\le h\le30$，除 6、13 | 6、13 |
| 7 | $Q$，$E=-79$ | $0\le h\le6$ | 无 |
| 13 | $Q$，$E=-231$ | $1\le h\le12$ | 0 |

具体地，$p=31$ 时按递增 $h$ 次序，$r_h$ 模 31 是
$$
(4,11,27,9,30,26,0,25,18,21,5,6,10,0,16,29,
10,28,7,27,13,16,12,13,29,22,8,25,2,8,22).
$$
例外两阶的附加估值为 $1+v_{31}(31^a x-\xi_h)$，其中

| $h$ | $C_h(z)/31\bmod31$ | $\xi_h\bmod31^8$ | $v_{31}(\xi_h)$ |
|---|---|---|---|
| 6 | $4+25z$ | $776164285766$ | 0 |
| 13 | $16z$ | $700604036665$ | 1 |

因此第 6 阶在 $a+v_{31}(m)\ge1$ 时恰多一位。第 13 阶在 $a+v_{31}(m)=0$ 时恰多一位，在 $a+v_{31}(m)\ge2$ 时恰多两位。各自的临界层 $a+v_{31}(m)=v_{31}(\xi_h)$ 上，固定 $a=0$，对每个整数 $j>v_{31}(\xi_h)$ 都有无穷多允许乘子使 $v_{31}(x-\xi_h)=j$，取相应的模 $31^{j+1}$ 剩余类即可。这里 $p=13,h=0$ 的 $\xi_0\equiv414062055\bmod13^8$ 恰好复现[旧稿](../d5-residues-2026-12-15/paper/d5_residues.tex)的已知例子。

**有限证书原理。** 对每个样本取 $N=p$。用有理项的相邻比在模 $p^{\kappa+N+10}$ 下计算到 $N p^{\deg P}$，每步先剥掉 $p$ 因子再做单位除法。对 $1\le i\le N$，$v_p(b_S(i))\le5$，由 (2) 取得 $Z_P(i)/p^\kappa\bmod p^N$。同时从 $\alpha_{pi}/\alpha_i$ 取 $U_0(i)^5$，程序用整数二项式交叉核对比值两端。两个级数均在 $\mathscr R$，故模 $p^N$ 只需次数 $<N$。节点 $1,\dots,N$ 两两之差均为单位，故可无损插值。记 $U=U_0^5$，由
$$
 J_j=(1-p^j)^{-1}\sum_{i<j} U_{j-i}J_i p^i\quad(j>0)
$$
求 $J$，再用单位级数除法求 $R$。于是 $r_h$ 可知至模 $p^{N-h}$，在例外处 $C_h/p$ 可知至模 $p^{N-h-1}$，足以确定表中根的八位。程序还用半截断所有奇节点独立核对由全截断得到的端点多项式。

## 4　层生成函数有无穷多个单极点

对固定 $m,W$ 令 $w_a=W(mp^a)$，$d_a=(P(X)W)(mp^a)$。在 $|t|_p<1$ 由 (3) 得
$$
 \sum_{a\ge0}d_a t^a =
   -p^\kappa b J(x)\sum_{n\ge0}\frac{p^n r_n x^n}{1-p^{5+n}t}. \tag{5}
$$
任意有限半径闭圆盘上，除有限项外分母都是解析单位，尾项一致收敛到解析函数。因此右端给整个 $p$ 进仿射直线上的亚纯延拓。每个 $r_n\ne0$ 都在 $t=p^{-5-n}$ 给一个真单极点，其他项在该点解析。若 $r_n$ 仅有限多个非零，则取 $h$ 比最大下标大时 (4) 恒零，违背二进末项判据。

令 $s=\deg P$。移位恒等式给
$$
 t^s\sum_{a\ge0}d_a t^a
  = t^s P(t^{-1})\sum_{a\ge0}w_a t^a-B(t),\qquad \deg B<s.
$$
在上述各点 $t^sP(t^{-1})\ne0$，因为 $P$ 的根的 $p$ 进赋值均不超过 4。对二次式这显然成立，对 $Q=(T-\theta)(T^2-D_pT+p^4)$ 由整系数与二次因子的常数项即可。故原层生成函数也在所有这些点有真单极点。无限支撑不等于断言每个 $r_n$ 均非零。

## 5　不依赖数位转移的非递归性

对任意正整数幂 $d$，用 $a_k=(-1)^k\alpha_k^d$ 重新定义 $S,F$。任意固定的奇素数 $p$ 和允许的 $m$，层序列 $w_a=W(mp^a)$ 都不满足非平凡的最终多项式系数线性递推。若有此类递推，即使系数域是任意零特征域，也可降到有理数。固定递推阶和次数后，关于有限个系数的齐次线性方程组的各行全在有理数域，行空间有有限基，故扩域不改变秩。

清分母后设递推为 $\sum_i B_i(a)w_{a+i}=0$，其中最高下标 $s$ 满足 $B_s\in\mathbb Z[a]$ 非零。$w_a$ 的二进估值等于 $d(s_2(k_a)-2k_a)$，其末下标 $k_a$ 分别为 $mp^a-1$ 或 $(mp^a-1)/2$。故 $v_2(w_{a+s-1})-v_2(w_{a+s})$ 至少按 $p^a$ 的速度增长。充分大时 $B_s(a)$ 非零且 $v_2(B_s(a))\le\log_2|B_s(a)|=O(\log a)$。最高移位的二进估值严格最低，矛盾。阶零的情形由 $w_a\ne0$ 即排除。

由此 $\sum w_a t^a$ 非 D-finite。否则对多项式系数常微分方程逐项比较，即得到上述递推。对同一移位的不同阶导数，其系数为各有不同次数的下降阶乘，不能全部抵消。此非递归性仅是初等旁证，核心结论仍是 (4)、(5) 的精确表达。

## 6　任意正整数次幂，含偶数次幂的半截断

本节把 (1)、(3) 至 (5) 推到 $d\ge1$，全程只用已有数位权和商空间构造。沿用第 5 节的 $a_k$，把表中 $b$ 的指数 5 换成 $d$。令
$$
 \sigma_S=1,\qquad \sigma_F=(-1)^{(p-1)(d+1)/2},\qquad
 \lambda_j=\sigma_W p^{d+j}.
$$

**定理 2。** 取下述秩 $d$ 的商矩阵 $L$，$P(T)=\det(T-L)\in\mathbb Z_p[T]$，$\kappa=d(d+1)/2$。则
$$
 \begin{aligned}
 P_h(T)&=P(T)\prod_{i<h}(T-\lambda_i),\\
 v_p\big((P_h(X)W)(mp^a)\big)&\ge
 \kappa+d\ell+(d+h)a+dh+\binom{h+1}2+h\,v_p(m).
 \end{aligned}
$$
精确余阶仍是 $v_p(C_h(p^a x))$，[反射补注](reflection.md)证明同一全秩构造下 $r_{n,F}=(-1)^{d+1}r_{n,S}$。层生成函数在无穷多个 $t=\lambda_n^{-1}$ 有单极点。若 $d$ 为奇数，还可改取偶子空间矩阵，令 $D=(d+1)/2$，则 $P$ 的次数降至 $D$，$\kappa=d+D(D-1)$，两种截断共用 $r_n$。这里一般的 $P$ 是 $p$ 进特征多项式，没有声称其系数在有理数域。

**证明。** 记 $n_0=(p-1)/2$。用[旧稿的任意阶配对第 1 节](../alternating-and-boundary-2026-12-15/general-pairing.md)在 $t=-1$ 的构造，取
$$
 \mathcal T h=z^dh(z)+(z+1/2)^d h(z+1),\quad
 \mathcal U g(z)=\sum_{i=0}^{p-1}(-1)^i U_i(z)^d g(i+pz),
 \quad U_i(z)=U_0(z)\frac{(1/2+pz)_i}{(1+pz)_i}.
$$
对次数小于 $d$ 的整多项式 $g$ 按 $\mathcal T$ 长除得 $\mathcal U g=Lg+\mathcal T h_g$，其中 $\deg Lg<d$。由于分母常数为单位，$U_i\in\mathscr R$，而 $i>n_0$ 时 $\widetilde U_i=U_i/(p(z+1/2))\in\mathscr R$。$\mathcal T z^j$ 的首项为 $2z^{d+j}$。先对多项式长除，后按 $p$ 进一致收敛取极限，可见 $[z^j]Lg\in p^j\mathbb Z_p$ 且 $h_g\in p^d\mathscr R$。定义
$$
 Q_g(z)=p^d\sum_{i>n_0}(-1)^i\widetilde U_i(z)^d g(i+pz)\in p^d\mathscr R .
$$
对 $W_g$ 在各项插入 $g(k)$，令
$$
 H_{g,S}(z)=h_g(z),\qquad H_{g,F}(z)=Q_g(-z-1/2)-h_g(1/2-z).
$$
两者仍在 $p^d\mathscr R$。对全截断分块，对半截断再去掉最后一块 $i>n_0$ 的尾和，利用 $a_{k+1}(k+1)^d=-a_k(k+1/2)^d$ 望远镜求和，得到
$$
 W_g(pm)-W_{Lg}(m)=-b_W(m)H_{g,W}(x),\qquad
 b_W(pm)=\sigma_W p^d U_0(x)^d b_W(m).                        \tag{6}
$$
具体说，半截断令 $u=(m-1)/2$，长除后总端点为 $+b_F(m)h_g(u+1)$，待扣尾和为 $b_F(m)Q_g(u)$。第二式对半截断用到 $U_{n_0}(u)=(-1)^{n_0}U_0(-m/2)$，由主稿第 4 节的数位反射或 $f_0(X)f_0(-X)=1$ 给出。再乘 $(-1)^{pu+n_0-u}=(-1)^{n_0}$ 就得到所列 $\sigma_F$。偶数 $d$ 时这一步不能丢掉符号。

令 $e=1$，写
$$
 \operatorname{adj}(TI-L)e=\sum_{i=0}^{d-1}g_i T^i,\qquad
 V_W h(z)=\sigma_Wp^d U_0(z)^d h(pz).
$$
因为 $(TI-L)\operatorname{adj}(TI-L)e=P(T)e$，将每个 $g_i$ 代入 (6) 并乘 $X^i$ 求和，得到
$$
 (P(X)W)(m)=-b_W(m) Z_{P,W}(x),\qquad
 Z_{P,W}=\sum_i V_W^i H_{g_i,W}.
$$
伴随矩阵乘 $e$ 的各余子式均删去第 0 行。在 $T^i$ 项中须从剩余行的 $L$ 部分选出 $d-1-i$ 行，故 $g_i$ 每个系数的估值至少为 $1+\cdots+(d-1-i)$。$V_W^i$ 再提高 $di$ 位，得到
$$
 Z_{P,W}\in p^\kappa\mathscr R,\qquad
 \kappa=\min_i\left(d+di+\binom{d-i}{2}\right)=d(d+1)/2.
$$
若 $d$ 为奇数，由[旧稿第 2 节同一数位反射](../alternating-and-boundary-2026-12-15/general-pairing.md)，$g(-1/2-z)=g(z)$ 的子空间在 $L$ 下稳定，且 $H_{g,F}=H_{g,S}$。取基 $1,(z+1/4)^2,\ldots,(z+1/4)^{d-1}$。第 $j$ 行系数有因子 $p^{2j}$，同样的删行论证给 $\kappa=\min_i(d+di+2\binom{D-i}{2})=d+D(D-1)$。

把 $J$ 中的 5 换为 $d$，以及 (3) 至 (5) 的频率 $p^{5+n}$ 换为 $\lambda_n$。式 (4) 右侧另乘无关估值的 $\sigma_W^{a+h}$，其余推导不变。若只有有限个 $r_n$ 非零，则某个 $P_h$ 在全部层给出非零首一多项式对应的精确线性递推，与第 5 节矛盾。故有无穷多真单极点。由 (5) 到原层生成函数时，只需舍去有限多个满足 $P(\lambda_n)=0$ 的下标。事实上，[旧配对恒等式 (3)](../alternating-and-boundary-2026-12-15/general-pairing.md)给 $p^{d-1}L^{-1}$ 整，故根的赋值不超过 $d-1$，不会发生碰撞。对偶子空间取全矩阵的特征值子集即可。$\square$

## 7　适用范围和复核入口

* [主稿](../d5-unweighted-2026-12-15/paper/d5_unweighted.tex)第 4、6、7 节提供 (2)。[补稿](../d5-residues-2026-12-15/paper/d5_residues.tex)给出七个 $h=0$ 取等样本和 $p=13$ 的 $h=0$ 单根。
* 任意阶公式、极点与两个 31 进根是本次从既有端点公式推出的内容，尚待外部独立审阅。
* 另一份独立核验只用半截断、精确的整数二项式和线性消元，见 [独立程序](checks/half_only.py)。复现时在本目录运行 `python checks/check_cascade.py`。程序只用标准库，分别累计 29791、2401、28561 项以内的截断。
