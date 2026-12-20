# 四分之一参数惰性素数的迹与逐层误差

2026-12-20　研究笔记，供独立复核。

## 1. 范围及结论

设素数 $p\equiv5,7\bmod8$，故 $p\ge5$。只讨论
$$
 \alpha=(1/4,1/2,3/4),\qquad
 c_k=\frac{(4k)!}{256^k k!^4}=\prod_{u\in\alpha}\frac{(u)_k}{k!},
 \qquad B_s=\sum_{k=0}^{p^s-1}c_k,\quad B_0=1,\ B_{-1}=0 .
$$
从 同系列的《All-layer supercongruences for the fourteen rigid hypergeometric data》（版本 `cy3-all-primes-2026-12-20`） 第 5 节和附录出发，以下重新处理奇秩的反射符号、非分裂循环和特征行列式。主要结果为
$$
 \begin{aligned}
 \det(1-TU)&=(1-p^2T^2)\prod_{i\ge3}(1-p^iT),\\
 E_s:=B_s-p^2B_{s-2}&\in p^{3s-1}\mathbf Z_p \qquad(s\ge1),\\
 E_s-p^3E_{s-1}&\in p^{4s-3}\mathbf Z_p \qquad(s\ge2).
 \end{aligned} \tag{1}
$$
第三式展开即 $B_s-p^3B_{s-1}-p^2B_{s-2}+p^5B_{s-3}\equiv0\bmod p^{4s-3}$。
$p=5$ 的第三式用到第 7 节的有限算术，前两式无此依赖。

特别地 $B_2\equiv p^2\bmod p^5$，故原笔记中的 $\lambda=B_2/p^2\bmod p$ 恒为 1。这里未假设 $\lambda$ 的数值。设
$$
 F_0=p,\qquad F_s=E_s/p^{3s-1}\quad(s\ge1).
$$
则 $F_s-F_{s-1}\in p^{s-2}\mathbf Z_p$ 对 $s\ge2$ 成立。可据 $F_2$ 预测其后每层误差的首位。中心截断 $L_s$ 的推论及其额外依赖在第 8 节。

## 2. 算子与有限截断

取 $\mathcal A=\mathbf Q_p\langle x\rangle$，范数为系数绝对值上确界，$|p|_p=p^{-1}$。以 $[\,\cdot\,]_m$ 表示模 $m$ 的最小非负剩余。单位乘积的截点记作 $n_{u,l}$，数位进位阈值记作 $b_u$，具体为
$$
 n_{u,l}=[u-1]_{p^l},\qquad n_u=n_{u,1},\qquad
 b_u=[-u]_p=n_{1-u}=p-1-n_u,\qquad u'=(u+b_u)/p.
$$
因为 $p\mid4u+4b_u$，故 $4u'$ 是 $1,2,3$ 之一。又 $pu'\equiv u\bmod1$，所以 $u\mapsto u'$ 置换 $\alpha$。由 $p(u'-1)+n_u=u-1$ 可知 $n_{u,l}=p n_{u',l-1}+n_u$ 对 $l\ge1$ 成立。例如 $p=7,u=1/4$ 时 $n_u=1$、$b_u=5$、$u'=3/4$。沿某子列逐系数取极限
$$
 f(X)=\lim_l\prod_{u\in\alpha}\prod_{\substack{1\le j\le n_{u,l}\\p\nmid j}}
 (1+X/j)\in\mathbf Z_p[[X]],\qquad
 \phi_d(X)=f(X)\prod_{u\in\alpha}\frac{(X+u)_d}{(1+X)_d}
 \quad(0\le d<p).
$$
各系数都在紧集 $\mathbf Z_p$ 内，代入 $X=px$ 后尾部范数至多为相应的 $p$ 的负幂，故收敛于 Tate 代数。把每个单位乘积的分子平移 $pa$，仅剩区间 $n_{u,l}+1,\ldots,n_{u,l}+pa$ 与 $1,\ldots,pa$ 的单位乘积之比。令 $l$ 趋于无穷，$n_{u,l}+1\to u$。在 $(u)_{pa}$ 中被删的因子恰为 $u+pt+b_u=p(t+u')$，$0\le t<a$。它们与 $(pa)!$ 中所删因子之比为 $(u')_a/a!$，对 $u$ 连乘即得 $c_a$。因此
$$
 \phi_d(pa)=c_{pa+d}/c_a\qquad(a\in\mathbf Z_{\ge0}).
$$
在稠密集上的取值确定解析函数。定义
$$
 (Ug)(x)=\sum_{d=0}^{p-1}\phi_d(px)g(d+px),\qquad
 H_j(X)=\sum_{d=0}^{p-1}\phi_d(X)(X+d)^j,\qquad h_{ij}=[X^i]H_j.
$$
则 $B_s=(U^s1)(0)$，单项式基的矩阵元为 $p^i h_{ij}$，其中 $h_{ij}\in\mathbf Z_p$。

后面用等价范数，取基 $e_i=p^{\eta_i}x^i$，其中 $\eta_0=\eta_1=0,\ \eta_2=1,\ \eta_i=2$ 对 $i\ge3$。矩阵元
$$
 M_{ij}=p^{i+\eta_j-\eta_i}h_{ij}
$$
的估值沿行一致趋于无穷。因而 $U$ 可由只留前 $n$ 行的有限秩算子在算子范数下逼近，满足这里所需的完全连续性。前 $n$ 行列方块只用于迹和行列式，未假设删列是算子范数收敛。每个闭合指标环的权重中 $\eta$ 的差相消，故迹与主子式在两组基下相同。

写 $D=(M_{ij})_{i,j\ge1}$，即对非常数输入施 $U$ 后去掉常数项。对 $U$ 和 $D$ 取前 $n$ 行列方块的行列式 $\det(1-TM_n)$ 的极限。任意主子式估值至少为其行下标之和，故同阶主子式绝对值趋零且可求和，$T^k$ 系数估值至少 $k(k-1)/2$。行列式在每个有限半径闭圆盘上收敛。固定幂次的迹是所有闭合指标环的和，含任一下标 $\ge n$ 的项估值至少 $n$。常数项到常数项的矩阵幂同理。有限矩阵的形式恒等式逐系数取限给出
$$
 \Delta(T)=\det(1-TU),\quad
 \log\Delta(T)=-\sum_{r\ge1}\operatorname{Tr}(U^r)T^r/r,\quad
 \sum_{s\ge0}B_s T^s=\frac{\det(1-TD)}{\Delta(T)}. \tag{2}
$$
最后一式只用逆矩阵的 $(0,0)$ 余子式。对数在 $\mathbf Q_p[[T]]$ 内进行。

## 3. 周期数位及奇秩符号

以下 $\Gamma$ 是 Morita 的 $\Gamma_p$，$\Gamma(0)=1$，步比在单位上为 $-x$，在非单位上为 $-1$。反射公式为 $\Gamma(x)\Gamma(1-x)=(-1)^{[x]_p^+}$，其中 $[x]_p^+\in\{1,\ldots,p\}$。令 $q=p^r$。复合 $r$ 次的一支为 $g\mapsto W(x)g(k+qx)$，其对角和为
$$
 \sum_{n\ge0}\sum_{j=0}^n [x^j]W\binom nj k^j q^{n-j}
 =\frac{W(k/(1-q))}{1-q}.
$$
当 $j$ 大时 $W$ 的系数趋零，而 $n-j$ 大时 $q^{n-j}$ 趋零，所以可重排。写 $k=\sum_{i=0}^{r-1}d_ip^i$，$0\le k\le q-1$，$x_0=k/(q-1)$，$x_{i+1}=(x_i+d_i)/p$，则 $x_r=x_0$。复合从最高位开始作用，固定点处的权重为 $W_k=\prod_i\phi_{d_i}(-px_{i+1})$。

在 $X=pz$ 有
$$
 \phi_d(X)=\prod_{u\in\alpha}\frac{\Gamma(1)\Gamma(u+X+d)}
 {\Gamma(u)\Gamma(1+X+d)}
 \prod_{u:\ d>b_u}p(u'+z).
$$
先在非负整数 $z$ 用第 2 节的单位乘积证明，再用连续性。末段 $(pz+u)_d$ 的索引为 $0,\ldots,d-1$，当且仅当 $d>b_u$ 时多一个非单位因子 $pz+u+b_u=p(z+u')$。设 $c_{i,u}=\mathbf1_{x_i>u}$，按有理数通常次序比较。我们有
$$
 u-x_i=p(u'-x_{i+1})+d_i-b_u,\qquad
 c_{i+1,u'}=\mathbf1_{d_i>b_u}+\mathbf1_{d_i=b_u}c_{i,u},
$$
其中第二式由 $p(x_{i+1}-u')=x_i-u+d_i-b_u$ 和 $-1<x_i-u<1$ 得到。第一式还表明 $u-x_i$ 是非单位当且仅当 $d_i=b_u$。循环重排所有 $c_{i,u}=1$ 的 $p(u-x_i)$，在 $d_i=b_u$ 处消去非零因子，即得
$$
 \prod_{i,u:\ d_i>b_u}p(u'-x_{i+1})
 =p^{\sum c_{i,u}}\prod_{i,u:\ c_{i,u}=1,\ d_i\ne b_u}(u-x_i).
$$
这恰抵消 $\Gamma(u-x_i)$ 移到分数部分时的单位因子。等号 $x_i=u$ 时不用移位。另一方面
$\Gamma(1)/\Gamma(1-x_i)=(-1)^{1+[x_i]^+_p}\Gamma(x_i)$，
且 $[x_i]^+_p=p-d_i$。三个参数留下的总符号为 $(-1)^{\sum d_i}=(-1)^k$。所以
$$
 W_k=(-1)^k\prod_{i,u}(-p)^{c_{i,u}}
 \frac{\Gamma(\{u-x_i\})\Gamma(x_i)}{\Gamma(u)} .
 \tag{3}
$$
$k=q-1$ 单独给 $W_{q-1}=q^3$，这个端点不能放进角色正交求和。

### 角色约定

有限域上的所有乘法角色在零处延为零，包括平凡角色。$\omega_Q$ 为 Teichmüller 角色，$g_Q$ 使用经绝对迹提升的固定非平凡加性角色。用 [Robert，定理 4](https://www.numdam.org/article/RSMUP_2001__105__157_0.pdf#page=13) 的 Gross–Koblitz 公式，也可对照 [Beukers，定理 1.3](https://arxiv.org/pdf/1805.02863#page=2)，后者的 $\omega$ 是这里 $\omega_Q$ 的逆。若 $Q=p^n$、$0\le y<1$ 且 $(Q-1)y$ 整，则对与加性角色相配的 $\pi^{p-1}=-p$ 有
$$
 g_Q(\omega_Q^{-(Q-1)y})=
 -\pi^{(p-1)\sum_{j=0}^{n-1}\{p^jy\}}\prod_{j=0}^{n-1}\Gamma(\{p^jy\}).
$$
对乘以 $q$ 在 $\alpha\bmod1$ 上每条轨道 $O$ 取代表 $u$，记 $e=|O|$、$Q=q^e$、
$A_O=\omega_Q^{(Q-1)u}$，$B_O=\omega_q^{-k}\circ N_{Q/q}$。Jacobi 和 $J(B,A)=\sum_x B(x)A(1-x)$ 的恒等式
$$
 J(B,A)=B(-1)J(B,\overline{BA})
       =B(-1)\frac{g_Q(B)g_Q(\overline{BA})}{g_Q(\bar A)}
$$
来自 $x=-v/(1-v)$。这里 $A\ne1$，故即使 $B=1$ 或 $BA=1$ 也成立。

对 $k<q-1$ 的一条轨道，三个 Gauss 和的参数依次是 $x_0,\{u-x_0\},u$。固定 $j\equiv-i\bmod r$，$\{p^jx_0\}=x_i$，对应上参数遍历 $p^{-i}O$，合并各轨道后仍是 $\alpha$。指数差 $x_i+\{u-x_i\}-u=c_{i,u}$。每轨道的 Gauss 商带一个负号，且
$\prod_O B_O(-1)=(-1)^{3k}=(-1)^k$ 正好消掉 (3) 的符号。若有 $a$ 条轨道，则
$$
 W_k=(-1)^a\prod_O J(B_O,A_O),\qquad
 \operatorname{Tr}(U^r)=\frac{q^3}{1-q}+\mathcal H_q ,
 \quad
 \mathcal H_q=(-1)^{a+1}
 \sum_{\prod_O N_{Q/q}(x_O)=1}\prod_O A_O(1-x_O).
 \tag{4}
$$
最后一步是对 $k=0,\ldots,q-2$ 作角色正交。各 $x_O$ 取遍相应域的非零元素。范数乘积为 **正一**。

## 4. 分裂的四次角色与 Greene 定理 4.38 的特例

先设 $q\equiv1\bmod4$，$\theta$ 为四次角色，$\varphi=\theta^2$。此处四次角色分裂指 $4\mid q-1$，与原始素数在 $\mathbf Q(\sqrt{-2})$ 中的惰性相容。三个轨道都长一，故 (4) 给
$$
 \mathcal H_q=\sum_{x,y\ne0}\theta(1-x)\bar\theta(1-y)\varphi(1-(xy)^{-1}).
$$
令 $v=(1-x)/(1-y)$、$t=xy$。被删去的 $x=1$ 或 $y=1$ 只给零项。给定 $v,t\ne0$，方程
$v y^2+(1-v)y-t=0$ 有 $1+\varphi((1-v)^2+4vt)$ 个根。$y=1$ 只可能在 $t=1$，也无贡献。常数项由 $\sum_v\theta(v)=0$ 消去，余下
$$
 \mathcal H_q=\sum_{v\ne0}\theta(v)
 \sum_t\varphi\big(t(t-1)((1-v)^2+4vt)\big)
 =\sum_{v\ne0}\theta(v)K(v^2),\qquad
 K(b)=\sum_x\varphi(x(x-1)(x-b)).
 \tag{5}
$$
第二个等号可直接验证。对 $v\ne0$，
$$
 K(v^2)=\sum_{x\ne0}\varphi(x+v^2/x-1-v^2)
       =\sum_z\varphi\big((z^2-4v^2)(z-1-v^2)\big).
$$
按 $z=x+v^2/x$ 数根，常数项为零。代入 $z=2v-4vt$，用 $\varphi(-1)=1$ 得到 (5) 的内和。此计算对 $v=\pm1$ 也适用。

若 $q\equiv5\bmod8$，则 $\theta(-1)=-1$，按 $v,-v$ 配对得零。若 $q\equiv1\bmod8$，取八次角色 $\rho^2=\theta$，则
$$
 \mathcal H_q=J(\rho,\varphi)^2+J(\rho^5,\varphi)^2. \tag{6}
$$
确实，右边展开后的因子 $\rho(xy)(1+\varphi(xy))$ 等于 $\sum_{v^2=xy}\theta(v)$。固定非零 $v$ 并取 $y=v^2/x$ 即得 (5)。

**文献交叉核对。** [Greene, Hypergeometric functions over finite fields](https://www.d.umn.edu/~jgreene/papers/Hypergeometric_Trans.pdf#page=21)，Trans. AMS 301 (1987)，定义 2.4 和式 (2.6) 在第 80 页，定义 3.10 在第 83 页，定理 4.38(ii) 在第 97 页。其约定为
$$
 \binom{A}{B}_G=\frac{B(-1)}q J(A,\bar B),\quad
 \binom{A\chi}{\chi}_G=q^{-1}J(\bar\chi,\bar A).
$$
故 $\mathcal H_q=q^2\,{}_3F_2(\varphi,\theta,\bar\theta;\varepsilon,\varepsilon;1)_G$。代入该定理 $A=\varphi,B=\theta,C=\varepsilon,D=\rho$，三个例外项全消失，且 $\binom{\rho}{\varphi\rho}_G=\binom{\rho}{\varphi}_G$，得到 (6)。上文两次二次方程数根独立证明了所用特例。

此时在本问题中 $r$ 必为偶数。$J(\rho,\varphi)$ 属于 $\mathbf Q(\zeta_8)$，按 $x\mapsto x^p$ 代换可知它在 $\zeta_8\mapsto\zeta_8^p$ 下不变。又
$$
 J(\rho,\varphi)=\rho(-1)J(\rho,\rho^3)
 =\rho^3(-1)J(\rho^3,\rho)=J(\rho^3,\varphi).
$$
故它也在三次方自同构下不变。由于 $p\bmod8$ 为 5 或 7，这两个自同构生成全群。该 Jacobi 和是有理整数，所有三个相关角色非平凡，故复绝对值为 $\sqrt q$（由 Gauss 商及 $|g(A)|^2=q$）。共轭 $J(\rho^5,\varphi)$ 同样如此，(6) 给出 $2q$。

## 5. 非分裂循环与全部迹

余下 $q\equiv7\bmod8$，有一条四次角色的二循环和一条二次角色的单循环。写 $N=N_{q^2/q}$，$\theta$ 为 $\mathbf F_{q^2}$ 上的四次角色，$\varphi$ 为 $\mathbf F_q$ 上的二次角色。由 (4) 得
$$
 -\mathcal H_q=\sum_{x\in\mathbf F_{q^2}^\times}
       \theta(1-x)\varphi(1-1/Nx).
$$
因 $4\mid q+1$，$\theta$ 在 $\mathbf F_q^\times$ 上平凡。映射 $w\mapsto w/w^q$ 的核恰为该群，像为 $V=\ker N$。写 $\theta(w)=\chi(w/w^q)$，其中 $\chi$ 在 $V$ 上阶为 4。于是 $\varphi(Nw)=\theta(w)^2=\chi^2(w/w^q)$。

对每个 $v\in V$ 取 $w/w^q=v$，把对应的 $1-x$ 写成 $aw$，$a\in\mathbf F_q^\times$。给定 $t=Nx\ne0$，方程
$1-(w+w^q)a+N(w)a^2=t$ 的判别式为 $N(w)(v+v^{-1}+4t-2)$。可把 $a=0$ 算入，因为 $t=1$ 的权重为零。常数项仍由 $\sum_v\chi(v)=0$ 消去，故
$$
 -\mathcal H_q=\sum_{v\in V}\chi^3(v)
    \sum_t\varphi\big(t(t-1)(v+v^{-1}+4t-2)\big).
$$
上式的 $t$ 已扩至全域，$t=0,1$ 均为零权重。因 $8\mid q+1$ 有 $\chi(-1)=1$，因 $q\equiv3\bmod4$ 有 $\varphi(-1)=-1$。变换 $(v,t)\mapsto(-v,1-t)$ 使和反号，故为零。

汇总得
$$
 \operatorname{Tr}(U^r)=(1+(-1)^r)p^r+\frac{p^{3r}}{1-p^r}
              =p^r+(-p)^r+\sum_{i\ge3}p^{ir}.
 \tag{7}
$$
将 (7) 代入 (2) 即得 (1) 的特征行列式。没有用到无限维特征向量的完备性。

### 只用偶次迹的独立检查与 Gauss 范数

第 6 节行估计表明 $M$ 除第零行外都在 $p^2$ 中。若不用奇次迹，$B_1\in p^2$ 也可直接用[合稿](reference/sun_five.pdf) Lemma 4.1 证明。由偶次迹即有
$$
 \Delta(T)\Delta(-T)=(1-p^2T^2)^2\prod_{i\ge3}(1-p^{2i}T^2).
$$
$\operatorname{Tr}U\in p^2$，且二次系数
$((\operatorname{Tr}U)^2-\operatorname{Tr}(U^2))/2\equiv-p^2\bmod p^4$。
$n\ge3$ 的主子式至少有 $n-1$ 行在 $p^2$ 中，故
$\Delta(Z/p)\equiv1-Z^2\bmod p$。$Z=\pm1$ 处导数为单位，任一零点至多为一重。乘积在这两点各有二重零，故 $\Delta$ 本身在 $T=\pm1/p$ 各有单零。

令 $R(T)=\Delta(T)/(1-p^2T^2)$。它是整函数，因系数可写为
$[T^n]R=-\sum_{j\ge1}p^{-2j}[T^{n+2j}]\Delta$，利用两个零点分别对奇偶级数求值即得。对 $T=p^{-3}Z$ 用 Tate 代数的 Gauss 范数，非零级数除以最大绝对值的一个系数使其约化成非零多项式，故范数乘法性来自 $\mathbf F_p[Z]$ 无零因子。于是
$$
 \|R(p^{-3}Z)\|^2
 =\|(1-Z^2)\prod_{i>3}(1-p^{2i-6}Z^2)\|=1.
$$
故 $[T^n]R\in p^{3n}\mathbf Z_p$，形式逆的系数也有相同估计。这已足够证明 $E_s$ 的下界。要判定下一因子为 $1-p^3T$ 及第 7 节带正负号的递推，此处另用第 5 节奇次迹的计算。

## 6. 三列消失和第一层误差

记 $h=(p-1)/2$、$P(X)=\prod_u\binom{X+n_u}{n_u}$。完整单位块模 $p$ 等于 $1-X^{p-1}$，而
$\sum_u n_{u,l}=3(p^l-1)/2$。故第 2 节中每个有限乘积模 $p$ 恰为
$P(X)(1-X^{p-1})^{3(p^{l-1}-1)/2}$。由 $n_u+1\equiv u\bmod p$ 及 $d<p$，在 $\mathbf F_p[[X]]$ 中有
$$
 \frac{P(X+d)}{P(X)}
 =\prod_u\frac{(X+n_u+1)_d}{(1+X)_d}
 =\prod_u\frac{(X+u)_d}{(1+X)_d}.
$$
这里 $P(0)=1$，且 $(1+X)_d$ 的常数项为单位。因此
$$
 H_j(X)\equiv\sum_{d\in\mathbf F_p}P(X+d)(X+d)^j
                  \pmod{(p,X^{p-1})}.
$$
右边按 $\mathbf F_p$ 平移不变，由幂和公式次数至多 $\deg P+j-(p-1)=h+j$。次数小于 $p$ 的平移不变多项式为常数，因此
$$
 h_{ij}\equiv0\pmod p\qquad
 (1\le i<p-1,\ h+j<p).
 \tag{8}
$$
特别地 $p\ge5$ 时 $j=0,1,2$ 对 $i=1,2,3$ 全消。这证明 $M$ 非首行全部在 $p^2$ 中，配合 (7) 也能反推出 $B_1\in p^2$。

$D$ 第 1 列属于 $p^2$，第 $j\ge2$ 列属于 $p^3$。这可以从 (8) 和 $M_{ij}=p^{i+\eta_j-\eta_i}h_{ij}$ 直接读出。故 $\det(1-TD)$ 的第 $s\ge1$ 个系数属于 $p^{3s-1}$。由 (2)、(7)，
$$
 1+\sum_{s\ge1}E_sT^s
 =\frac{\det(1-TD)}{\prod_{i\ge3}(1-p^iT)}.
 \tag{9}
$$
分母的逆级数第 $s$ 个系数属于 $p^{3s}$，即证第一层误差下界。这里 $D$ 为删首行列后的矩阵，与中心笔记中带下标的 $D_s$ 无关。

## 7. 第二层误差和 $p=5$ 证书

写
$$
 Q(Z)=p\det(1-p^{-3}ZD)=\sum_{n\ge0}Q_n Z^n.
$$
令 $N_{ij}=D_{ij}/p^{3-\mathbf1_{j=1}}$，则 $i,j\ge1$ 时
$$
 N_{ij}=p^{r_i-\mathbf1_{j\le2}}h_{ij},\qquad r_i=\max(0,i-3),\qquad
 Q_n=(-1)^n\sum_{|I|=n}p^{1-\mathbf1_{1\in I}}\det N_{I,I}. \tag{10}
$$
这里 $N$ 全部整。我们证明
$$
 v_p(Q_n)\ge n-2\quad(n\ge0). \tag{11}
$$
$n\le2$ 显然。$n\ge6$ 时每个主子式至少有
$\sum_{i=1}^n r_i-2=(n-3)(n-2)/2-2\ge n-2$ 位。

$p\ge7$ 且 $3\le n\le5$ 时，如果 $I\subseteq\{1,\ldots,5\}$，则 (8) 对其所有行及 $j=1,2,3$ 成立。两列的分母损失被抵消，第 3 列额外得一位。因此下界是
$\sum_{i\in I}r_i+\mathbf1_{3\in I}$，对 $n=3,4,5$ 分别至少为 $1,2,4$。
若有下标 $\ge6$，该行至少有两位，已覆盖 $n=3,4$。$n=5$ 还有另一行下标至少为 4，该行至少有一位（下标 4 用 (8)，更大下标用 (10)）。

$p=5$ 只剩 $Q_3,Q_4,Q_5$。以下单位归一化不依赖 (11)，只用已证的 (9)。取 $m=5^{17}$，用整递推
$$
 a_0=1,\quad a_k=a_{k-1}(4k-3)(4k-2)(4k-1)(4k)/k^4,\quad c_k=a_k/256^k
$$
取到 $k=3124$。除 $k^4$ 在普通整数中精确进行，再对 $c_k$ 取模。结果为
$$
 (B_0,\ldots,B_5)\bmod m=
 (1,668023768925,429395937525,260896957500,677525391250,571496203125).
$$
由 $17-(3\cdot5-1)=3$ 得
$(F_0,\ldots,F_5)\bmod125=(5,7,75,0,25,25)$。式 (9) 变成
$$
 \sum_{s\ge0} F_s Z^s
 =\frac{Q(Z)}{(1-Z)\prod_{k\ge1}(1-p^k Z)}. \tag{12}
$$
模 125 只需乘回 $(1-Z)(1-5Z)(1-25Z)$，于是
$(Q_0,\ldots,Q_5)\bmod125=(5,102,8,10,25,0)$，证明 (11)。可复现计算见下方脚本的 `certificate()`。

由 (11) 和 (12)，$[Z^s] (1-Z)\sum F_nZ^n$ 在 $p^{s-2}$ 中，因为 $\prod_{k\ge1}(1-p^k Z)^{-1}$ 的第 $j$ 个系数在 $p^j$ 中。故 $F_s-F_{s-1}\in p^{s-2}$，乘回 $p^{3s-1}$ 即得 (1) 第三式。特别地
$$
 F_\infty=\lim_s F_s=
 \frac{p\det(1-p^{-3}D)}{\prod_{k\ge1}(1-p^k)},\qquad
 F_\infty-F_s\in p^{s-1}\mathbf Z_p\quad(s\ge1).
$$
取值 $Z=1$ 的对象为 (12) 两侧先乘 $1-Z$ 后所得的收敛级数。

## 8. 后果、检验和待审边界

* $F_s\equiv F_2\bmod p$ 对 $s\ge2$ 成立。$p=7,13$ 时直接算 $F_2\bmod p$ 分别为 $2,5$，故 $v_p(E_s)=3s-1$ 对所有 $s\ge2$ 成立。$p=5$ 时 $F_4\equiv25\bmod125$，于是所有 $s\ge4$ 都有 $v_5(E_s)=3s+1$。相同结论不能只由 $\lambda=1$ 推断。
* 由 (1) 两步迭代，$B_{2j}\equiv p^{2j}\bmod p^{2j+3}$，$B_{2j+1}\equiv p^{2j}B_1\bmod p^{2j+6}$，$j\ge0$。第一条给 $v_p(B_{2j})=2j$。
* 若另接受[合稿](reference/sun_five.pdf)第 3 至 5 节的跨层权重引理及其结论，写 $L_s=\sum_{n<p^s}\binom{2n}{n}G_n/128^n$，$D_s=L_s-B_s$。由 $\lambda=1$ 有 $D_{2j+1}\equiv p^{2j}D_1\bmod p^{2j+4}$，又 $D_{2j}\equiv0\bmod p^{2j+3}$。故 $L_{2j}\equiv p^{2j}\bmod p^{2j+3}$，$L_{2j+1}\equiv p^{2j}L_1\bmod p^{2j+4}$。两式给出 $L_s-p^2L_{s-2}\in p^{s+3}\mathbf Z_p$ 对 $s\ge2$ 成立。此结论没有把 $B_s$ 的 $3s-1$ 或 $4s-3$ 精度转移给 $L_s$。
* [独立脚本](checks/greene_checks.py) 与 [原始输出](checks/greene_checks.txt) 可从本目录运行 `python -B checks/greene_checks.py`。除 $p=5$ 证书外均为诊断。取 $p=5,7,13,23,29,31$ 直接枚举 $\mathbf F_p$ 和 $\mathbf F_{p^2}$ 的角色和，并用整数系数比值构造 $U(x^j)(a)$ 样值。对 $a=0,\ldots,d-1$ 作 Newton 插值，模 $p^d$ 可删去所有 $i\ge d$ 行，反解下降阶乘基最多损失 $v_p((d-1)!)$ 位。取 $d-v_p((d-1)!)\ge16$ 后逐项核对前六个迹模 $p^{16}$。独立逐层和检查另含 $p=37,47$，未发现反例。
* 尚待第三方审核的环节包括奇秩反射符号、非分裂循环的计数、无限维取限和 $p=5$ 有限证书。未作完整文献优先权调查。特别应查既有三参数超同余及有限域超几何求和公式的应用范围，这些推导不主张优先权。本笔记没有处理普通素数上的对应精化、$F_\infty$ 的一般非零性或更高阶中心误差。
