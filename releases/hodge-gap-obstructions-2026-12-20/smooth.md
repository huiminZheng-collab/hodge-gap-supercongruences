# 从霍奇滤过到截断商的整精度　光滑纤维

2026-12-20　内部研究稿，供反审。这里的结论按指定的几何实现陈述。与其他规范化的比较见第 6–8 节，奇异点不在本论证内。

## 1　对象和结论

取 $d\ge 2,\ w=d-1$。设 $\alpha=(a_1,\ldots,a_d)$ 是 $(0,1)$ 内的有理数多重集，公分母为 $m$，乘以 $(\mathbf Z/m)^\times$ 后取小数部分使多重集不变。令
$$
 A_n=\prod_j (a_j)_n/(n!)^d,\qquad F(M)=\sum_{0\le n<M}(-1)^n A_n .
$$
取奇素数 $p\nmid m$ 且 $F(p)$ 为单位。这里 $\tau=-1$，所以 $1-\tau$ 为单位且 $\tau^p=\tau$。

固定几何模型。取超几何族
$$
 Y_t:\quad \prod_{j=1}^d(1-y_j^m)=t,\qquad t\ne 0,1,\infty .
$$
在 $W_w H^w$ 取指标 $i_j=m(1-a_j)$ 的 $\mu_m^d$ 特征部分 $H_i$，基向量以 Asakura 的 $\omega_i$ 和 $\theta^j\omega_i$ 表示，$\theta=t\,d/dt$。为使 Frobenius 维持固定标号，取 $i$ 的所有互异排列的特征部分之和，再取置换群的符号等型部分 $H$。这是一个有理投影，按排列取一次，平均用特征零系数。向 $i$ 分量投影在 de Rham 侧是同构，详见第 4 节。令 $V=H|_{-1}$ 为滤过 Frobenius 空间，$\varphi$ 采用几何上拉的约定，权 $w$ 的配对乘子为 $p^w$。

**命题。** 设 $V=A\oplus C$ 是滤过与 Frobenius 同时相容的直和，即两者均稳定且每级滤过也是直和。设 $A$ 包含最高滤过线，$\operatorname{gr}^0 A\ne0$，且
$$
 \operatorname{Fil}^{w-r+1} A=\operatorname{Fil}^w A,\qquad 1\le r\le w .
$$
则 $A$ 有唯一单位根 $\gamma_p$，并且
$$
 \boxed{F(Np^s)-\gamma_p F(Np^{s-1})\in p^{rs}\mathbf Z_p
       \quad (N,s\ge1).} \tag{1}
$$
这包括 $N=1$ 的商断言。若 $A$ 是此实现中含极端霍奇线的有理动机直和因子，霍奇对称性把 [RRV 猜想 1](https://arxiv.org/pdf/1803.10834v1#page=3) 的间隙换成这里的滤过条件。命题没有假设动机投影在任何预先给定的整格上整。第 5 节也区分仅指定一个稳定子空间时可得到的结论。

## 2　可变参数的数位算子

令 $Q(x)=\prod_j(x+a_j)$，$a'=(a+[-a]_p)/p$。撇号置换上参数。下式的绝对值用 Gauss 范数，$\mathcal T=\mathbf Z_p\langle x\rangle$。对 $0\le b<p$，可取 $\phi_b(X)\in\mathbf Z_p[[X]]$ 满足
$$
 \phi_b(pk)=A_{pk+b}/A_k,\qquad
 \phi_b(X)=\phi_0(X)\prod_j \frac{(X+a_j)_b}{(1+X)_b}.
$$
确实，取 $n_{a,l}=[a-1]_{p^l}$，对 $\prod_a\prod_{1\le j\le n_{a,l},\ p\nmid j}(1+X/j)$ 取逐系数收敛子列。代 $pk$ 后，分子平移使乘积成为每个 $a$ 在 $n_{a,l}+1$ 至 $n_{a,l}+pk$ 的单位部分除以 $1$ 至 $pk$ 的单位部分。令 $l\to\infty$，被去掉的 $p$ 倍数给 $\prod_a(a')_k/(k!)^d=A_k$，即得。此处及下文连乘分母 $k!$ 每个参数计一次。特别地 $A_k$ 逐位归纳整，且 $\phi_0(0)=1$。

定义
$$
 D_t f=x^d f(x)-t Q(x)f(x+1),\qquad
 U_t h(x)=\sum_{b=0}^{p-1}t^b\phi_b(px)h(px+b).
$$
数位间裂项给出
$$
 U_tD_t f=p^dD_{t^p}(\phi_0(px)f(px)). \tag{2}
$$
末位需用 $Q(px+p-1)\phi_{p-1}(px)=p^d Q(x)\phi_0(p(x+1))$，可先在非负整数核对再延拓。在 $t=-1$ 记 $U=U_{-1}$，$S_N(h)=\sum_{k<N}(-1)^k A_k h(k)$，有 $S_N U=S_{pN}$。

在 $|t|_p=|1-t|_p=1$ 上以 $D_t$ 作降次，写
$$
 h=\Pi_t h+D_t\Delta_t h,\qquad \deg\Pi_t h<d .
$$
主元是 $1-t$，每一步范数至多一。多项式上的唯一分解由连续性延至限制幂级数，包括 $\Delta_t D_t=1$。对整输入，$U_t$ 的第 $j$ 行含 $p^j$，故
$$
 [x^j]\Pi_{t^p}U_t h\in p^j,\qquad
 [x^j]\Delta_{t^p}U_t h\in p^{d+j} . \tag{3}
$$
第二式因原次数至少为 $d+j$ 才能影响商的 $j$ 次项。

记 $P=\langle 1,x,\ldots,x^w\rangle$，$B(t)=\Pi_{t^p}U_t|_P$。它的系数在 $\mathbf Q_p[t,t^{-1},(1-t)^{-1}]^\dagger$。具体地，在 $|t|,|1-t|^{-1},|t|^{-1}\le R$ 的严格邻域，$R>1$ 足够接近 1 时 $|1-t^p|^{-1}\le R^p$，由 $(1-t)^p$ 与 $1-t^p$ 的差被 $p$ 整除得出。一次降次至多损失 $R^{2p}$，而 $U_t x^j$ 的 $x^k$ 系数范数至多 $R^{p-1}p^{-k}$。取 $R^{2p}<p$ 即给所需几何收敛。也可让 $t=0$ 包含在扩大的定义域内。

## 3　水平性与行列式

在 $P$ 中 $x$ 乘法后按 $x^d-tQ(x)$ 约化的矩阵记为 $C_t$。这是连接 $\theta+x$ 在商上的矩阵，因为
$$
 (\theta+x)D_t=D_t(\theta+x),\qquad
 (\theta+px)U_t=U_t(\theta+x).
$$
对靶商使用 $\theta+px$。从而 $B$ 是从源到 Frobenius 拉回的水平映射，满足
$$
 \theta B=BC_t-pC_{t^p}B.
$$
这里方向很重要。$\operatorname{Tr} C_t=dt/(2(1-t))$，因为 $\sum a_j=d/2$。在零点 $B(0)$ 为 $\phi_0(px)h(px)$ 模 $x^d$，对角为 $1,p,\ldots,p^w$。取行列式微分方程并在零点定常数，得
$$
 (\det B(t))^2=p^{dw}\left(\frac{1-t^p}{1-t}\right)^d . \tag{4}
$$
此等式由幂级数恒等式延至上述连通有理域，故 $B^{-1}$ 也是过收敛的。特别地
$$
 B(-1)=\operatorname{diag}(1,p,\dots,p^w)\,M,\qquad M\in\mathrm{GL}_d(\mathbf Z_p) . \tag{5}
$$
这里只用 (3) 和行列式赋值，无须选平方根的符号。

## 4　几何上的标量归一化

本节使用 [Asakura I v3 推论 3.11](https://arxiv.org/pdf/2003.10652v3#page=24)、[Asakura II v3 定理 3.3 与 §4](https://arxiv.org/pdf/2102.07946v3#page=6) 和 [Kedlaya v3 引理 2.3.6、注 4.1.3](https://arxiv.org/pdf/1912.13073v3#page=17)。Asakura 的维数记号为这里的 $w$。其 II §4.2 明确只取 $p\nmid m$，强条件 $p>m$ 属于后面的调节子部分。所有 $n_j=m$，所有 $i_j$ 非零模 $m$。

由 Asakura，$H_i$ 的 de Rham 模块由 $\omega_i$ 循环生成，关系为
$\theta^d-t\prod(\theta+a_j)$，第 $j$ 个基向量 $\theta^j\omega_i$ 生成 $\operatorname{gr}^{w-j}$，对应 $x^j$。角标的负号给互补参数。置换坐标带 $\omega_i$ 到相应的 $\omega_{\pi i}$ 乘以置换符号，这可直接由 II 式 (3.3) 及 $d\log\prod(1-y_j^m)=0$ 在相对微分中看出，导数基有相同规则。因此在所有互异排列之和中，符号分量由各排列基的等系数和构成，投向任一分量是同构。指标特征投影在改变根的编号时由单位同时相乘而重排，故其和有理。这里使用投影只是选取有理实现，后面始终在一个有序基内取格。

Asakura II 定理 4.4 后的构造、引理 4.5 与式 (Q5) 给出过收敛几何 Frobenius
$$
 \Phi:\sigma^* H_{i'}\longrightarrow H_i,\qquad
 i'=p^{-1}i\bmod m,\quad \sigma(t)=t^p .
$$
$i'$ 正是撇号参数的指标，按上述基识别其矩阵即为符号分量的矩阵，无额外置换符号。可在 $\mathbf Q_p$ 上取该矩阵。具体地，族及导数基定义在 $\mathbf Q_p$，总相对同调的 Frobenius 从 $\mathbf F_p$ 基底而来，按导数基写出的各块不因扩充非分歧常数域而变。等价地可在 Witt 系数上写半线性 Frobenius，去掉系数自同构后按有理基取矩阵。$\Phi|_{t=-1}=\varphi$。由互补参数也是排列，$H$ 上有非退化配对且 $\varphi$ 的乘子为 $p^w$，这是把 (Q5) 在相反标号的两分量间使用，再限制到等系数和。各项配对由同时置换不变且同号，特征零下乘以排列数无损。

因下参数都是 $1$，无一上参数与下参数差为整数。奇点 $0,1,\infty$ 互异模 $p$，指数均 $p$ 整，撇号仅重排参数。为核对 Kedlaya 引理 2.3.6(a)，在 $-1$ 附近先取小圆盘上的局部水平基。$t\mapsto t^p$ 在 $-1$ 的开剩余盘上迭代趋于 $-1$，在每个更小闭盘上一致收敛。用前面构造的 $B^{-1}$ 反复拉回，再于 $-1$ 用常数矩阵归一化，局部解唯一性使基相容，得到整个开盘上的平凡化。结合代数不可约性和该文注 4.1.3 的等秩唯一性（对偶、变基不改变唯一性），$\Phi$ 和 $B^{-1}$ 作为同方向过收敛 Frobenius 交织子相差一个常标量。这里使用的是该文 §4 的唯一性，不使用 §5.3 的计算归一化，也不要求下参数互异。

为确定标量，写 $f(t)=\sum_{n\ge0}A_n t^n$，$L_t(h)=\sum_{n\ge0} A_n t^n h(n)$。对 $t$ 依赖的输入逐系数代入。裂项和拆数位给
$$
 L_tD_t=0,\qquad L_{t^p}(U_t1)=f(t).
$$
在 Asakura II 引理 4.3 的秩一商 $H_i/VH_i$ 上，$\theta^j\omega_i$ 的像等于 $(\theta^j f/f)\omega_i$。确实 $\widehat\eta_{-i}=f\eta_{-i}$ 水平且 $Q(\omega_i,\eta_{-i})$ 为非零常数，对 $Q(\omega_i,\widehat\eta_{-i})$ 求导即得。故 $B(t)1$ 在对应的拉回商上映为 $f(t)/f(t^p)$ 倍的首向量。此计算可在 II §4 中的 $p$ 进完备 Laurent 环内作，$B$ 的条目在 $0$ 处正则。引理 4.5 和定理 4.6 给 $\Phi$ 在该商上的乘子 $p^w f(t^p)/f(t)$，因参数重排。于是
$$
 \Phi B=p^w\,\mathrm{Id},\qquad B(-1)=p^w\varphi^{-1}. \tag{6}
$$
特别地由非退化配对，$B(-1)$ 和 $\varphi$ 有相同特征多项式。为只得到收敛速度，甚至只须知道二者乘积为常数及该常数估值为 $w$，后者由配对与 (4) 给出。

## 5　整格论证

记 $L=\bigoplus_{j=0}^w\mathbf Z_p x^j$，$B=B(-1)$。由 (5)、(6)
$$
 \varphi=M^{-1}\operatorname{diag}(p^w,p^{w-1},\ldots,1),\qquad
 \varphi(L\cap\operatorname{Fil}^j V)\subset p^j L .
$$
对任一稳定子空间 $Z$ 取饱和格 $L_Z=Z\cap L$，并对诱导滤过取适配格基 $v_i$，各基向量所在最高滤过次数记 $k_i$。因每级滤过与格的交饱和，这样的基存在。在 $A$ 内可把最高向量取为 $1$。得
$$
 p^{-k_i}\varphi v_i\in L_Z,\qquad v_p(\det\varphi|_Z)\ge\sum_i k_i .
$$
对 $Z=A,C$ 相加，左边等于 $dw/2$，右边因滤过直和也等于 $dw/2$。故两不等式均取等，$p^{-k_i}\varphi v_i$ 在各自格内构成基。不曾要求 $L=L_A\oplus L_C$。由 (6) 反向作用于这组基，得到
$$
 B(L_A)=\sum_i p^{w-k_i}\mathbf Z_p v_i
 \subseteq\mathbf Z_p1+p^r L_A . \tag{7}
$$
这一步正是滤过间隙提供的额外整除。只知道斜率缺口，没有适配的首向量和滤过，不能这么推。

取闭格 $\mathcal M=\{h\in\mathcal T:\Pi_{-1}h\in L_A\}$，$\mathcal M_0=\ker(h\mapsto h(0))\cap\mathcal M$。由 (2)、(3) 和 (7)，
$$
 U\mathcal M\subseteq\mathbf Z_p1+p^r\mathcal M_0 .
$$
事实上 $U h=B\Pi_{-1}h+D_{-1}\Delta_{-1}Uh$，后一项 $g$ 属于 $p^d\mathcal M$，其常数项一般不消失。因 $1\in\mathcal M$，有 $g-g(0)1\in p^d\mathcal M_0$，前项同样减去常数后属于 $p^r\mathcal M_0$。对 $h\in1+p^r\mathcal M_0$，$a(h)=(Uh)(0)$ 是单位，$T(h)=Uh/a(h)$ 仍在此集合内。若 $h-h'\in p^j\mathcal M_0$，分别相减非常数部分及分母即得 $T(h)-T(h')\in p^{j+r}\mathcal M_0$。令 $h_s=T^s1$，则
$$
 h_s-h_{s-1}\in p^{rs}\mathcal M_0,\qquad
 a(h_{s-1})-a(h_\infty)\in p^{rs}\mathbf Z_p .
$$
第二式用 $h_s-h_{s-1}\in p^{rs}$ 及其后的尾和。$U h_\infty=\mu h_\infty$，$\mu=a(h_\infty)$，其投影在 $A$ 内模 $p$ 为 $1$。由 (5)，$B$ 模 $p$ 只有第零行可能非零，首元模 $p$ 为 $F(p)$，故只有一个单位根。由配对 $\varphi$ 也只有这一个单位根，$C$ 的所有滤过次数至少为一，故 $\varphi(L_C)\subseteq p L_C$，单位根属于 $A$。若只假设 $A$ 取等，无补空间，$A$ 含最低滤过次数零时同样需说明单位根归属，见下方说明。最后用 $U^s1=F(p^s)h_s$ 及 $S_N$ 即得 (1)。

**更弱的假设。** 不需要补空间，只要求 $A$ 在 $\varphi$ 下稳定、滤过取交、满足上述两端和间隙条件，且 $v_p(\det\varphi|_A)=\sum k_i$。在此假设下 (7) 和收敛的证明不变。为定位单位根，反设全空间的 $\varphi$ 单位特征线 $E$ 不在 $A$ 中。该线由唯一的单重单位根在 $\mathbf Q_p$ 上定义。取 $Z=A+E$，则其行列式赋值等于 $A$ 的。因 $\operatorname{gr}^0 A\to\operatorname{gr}^0 V$ 满射，新的一维可减去 $A$ 中的向量使之落在 $\operatorname{Fil}^1 V$，从而 $Z$ 的滤过次数总和至少比 $A$ 多一，与上面的格不等式矛盾。这里没有把有理滤过的满射当成格的满射。若连 $\operatorname{gr}^0 A\ne0$ 也删去，仍有向全空间单位根的收敛，无法仅凭最高线定位 $\varphi$ 的单位根。

## 6　适用边界

这是对具体的 Asakura 几何实现的陈述。对 $\tau=-1$ 的任意参数数目均适用，既不要求单独的 $a_j$ 被撇号固定，也不要求 $p>d$。不假定给定参数一定有非平凡的 $A$。第 7、8 节给出标准迹比较和如何从整族实现转移到这里。单有某一个纤维的半单化特征多项式分解不足以确认其滤过子空间。

在 $\tau=1$ 或 $p=2$ 的 $-1$ 纤维，$1-t$ 不是单位，(3) 的整除论证以及光滑纤维的比较均不能直接套用。该文不声称整个 RRV 猜想已证。

## 7　标准迹规范，含非分裂情形

下面把两个比较分开。第一个确定 $B(-1)$ 的特征多项式。第二个在整族上工作，目的是把其他标准实现中的子表示带过来。两者都使用 [Costa–Kedlaya–Roe I，式 (2.22) 和定理 2.26](https://arxiv.org/pdf/2005.13640#page=4) 的迹约定，下参数取 $\beta=0^d$（即 $1^d$ 模 $\mathbf Z$），$D=0$，$0\notin\alpha$。关于最后这个条件见 [同作者 II，定理 4.10 与注 4.12](https://arxiv.org/pdf/2310.06971#page=8)。

### 7.1　数位周期给出所有幂的标准迹

取 $q=p^f$。由 (2)，在 $P\oplus D_{-1}\mathcal T$ 中 $U$ 为分块下三角形，对角块是 $B$ 及加权代入 $h\mapsto p^d\phi_0(px)h(px)$。取 $f$ 次方的迹，得
$$
 \operatorname{Tr}B^f=\operatorname{Tr}U^f-\frac{q^d}{1-q}.
$$
第二块在单项式基上是三角的。取迹在这里无需额外的矩阵假设，逐行衰减给出有限秩逼近，有限秩迹的绝对值至多为算子范数（外积分解或逐项看对角），故取迹可交换连续相似变换。更直接地，秩一算子 $v\ell$ 的对角和为 $\ell(v)$，有限秩情形由相加得到。

每个长 $f$ 的数位串对应 $x\mapsto k+qx$，$0\le k\le q-1$，其迹是权在 $-k/(q-1)$ 的值除以 $1-q$。对每个权的单项式按二项式定理求对角和即可。写 $k=\sum_{i=0}^{f-1} b_i p^i$，$x_0=k/(q-1),\ x_{i+1}=(x_i+b_i)/p$，$x_f=x_0$，不含符号的周期权为 $W_k=\prod_i\phi_{b_i}(-p x_{i+1})$。符号是 $(-1)^k$。由整数点的去倍数公式及连续性，对 $y\in\mathbf Z_p$ 有
$$
 \phi_b(py)=\prod_{a\in\alpha}
 \frac{\Gamma_p(1)\Gamma_p(a+py+b)}
      {\Gamma_p(a)\Gamma_p(1+py+b)}
 \prod_{a:\ b>[-a]_p}p(y+a').
$$
这只用 Morita 伽马的单位步比 $-x$ 与非单位步比 $-1$。这里第二个乘积另行计算。设 $c_{i,a}=[x_i>a]$（实数比较），$C_k=\sum_{i,a} c_{i,a}$，则
$$
 c_{i+1,a'}=[b_i>[-a]_p]+[b_i=[-a]_p]c_{i,a},\qquad
 a-x_i=p(a'-x_{i+1})+b_i-[-a]_p .
$$
由前式把额外的 $p(y+a')$ 循环重标，先取所有 $c_{i,a}=1$ 处的 $p(a-x_i)$，再除掉 $c_{i,a}=1,\ b_i=[-a]_p$ 处的 $(a-x_i)$。分母非零。利用后式，这恰好给 $p^{C_k}$ 与所有 $c_{i,a}=1$ 处的单位因子乘积。将负伽马自变量上移一步即得，对 $k>0$
$$
 W_k=(-1)^{fd}(-p)^{C_k}
 \prod_{i,a}\frac{\Gamma_p(\{a-x_i\})}{\Gamma_p(a)\Gamma_p(1-x_i)} .
$$
$W_0=1$，$W_{q-1}=q^d$，后者恰抵掉第二块。对 $1\le k\le q-2$，$x_i$ 为 $p$ 乘轨道的逆序，参数在每一圈被重排。式 (2.22) 的 $\eta_k(\alpha)-\eta_k(\beta)=C_k-fd,\ \xi_k(\beta)=d$，故
$$
 \operatorname{Tr}B^f=\frac1{1-q}\sum_{k=0}^{q-2}(-1)^k W_k
 =H_q(\alpha,0^d\mid -1). \tag{8}
$$
由 Newton 恒等式得到整个局部多项式。这也给出不经比较 $\Phi B$ 的单位标量就能识别解析单位根的办法。奇秩中 $(-1)^{fd}$ 不可丢。

### 7.2　有理参数各截面的 étale 迹

令 $\ell$ 为任意系数素数，令 $H_\ell$ 为上述符号投影在 étale 上的相对实现。它在 $X=\mathbf P^1_\mathbf Q-\{0,1,\infty\}$ 上是局部系统。对任意 $z\in X(\mathbf Q)$，取充分大的好素数 $b\ne\ell$，$b\nmid m$，$z,1-z$ 为 $b$ 进单位。以下仅需每个固定 $z$ 排除有限个 $b$。

全非零标号的普通上同调集中在 $w$ 次，且纯，见 Asakura II 定理 3.2、仿射消失及复比较。由对偶，紧支撑也只余此次数。自然映射 $H^w_c\to H^w$ 在该部分为同构。以下给出边界证明，只需在特征零证明，固定截面后用构造性与基变换传至几乎所有好素数，先添 $m$ 次单位根即可同时处理有限群的作用。

在 $\prod x_j=z,\ x_j=1-y_j^m$ 的环面上，去掉诸 $x_j=1$。全非零指标对应的秩一局部系统沿每个 $x_j=1$ 有非平凡单值性，补回时无该指标的分歧点贡献（固定点的惯性投影为零）。在余特征格 $\sum n_j=0$ 内，以各坐标正负划分锥，射线都是 $e_i-e_j$。具体地，正坐标和负坐标绝对值各按下标排成相邻区间，两串总长相同。取两串分点的共同细分，每个子段长度乘以相应的 $e_i-e_j$，得到原向量。这给出不引入新射线的光滑完备扇。确实固定分点顺序后每段长度均为坐标的整线性函数，线性反演给出单模性，出现相等或零长度时删去相应段即为公共面。用该扇紧化此环面，在射线 $e_i-e_j$ 处恰有 $x_i$ 趋零、$x_j$ 趋无穷，故局部单值性来自 $j$ 处的非平凡字符。锥对应的轨道上能与 $x_i=1$ 相交的仅有在锥上取值恒零的坐标字符。这些字符在轨道上独立且生成饱和子格，因为是 $\mathbf Z^d/\mathbf Z(1,\ldots,1)$ 的真坐标子集，在轨道字符格内仍饱和。开环面中 $z\ne1$ 也排除全部坐标同时为一。故边界连同这些闭包为简单正规交叉，每个边界点的局部上同调因至少一个非平凡圆周字符而消失。这证明上述同构，也表明计算可在开环面作。

记 $\pi$ 为 $b^{-1}$ 乘标号的置换，同一完整轨道有重复时对各副本分别做。等系数和投到一个分量后，迹为带坐标置换的 Frobenius 迹乘 $\operatorname{sgn}\pi$，置换方向取使标号回到自身的一种。对每个循环 $O$ 取代表 $a$、长度 $e$，$\psi_O=\omega_e^{(b^e-1)a}$，$\omega_e$ 是 Teichmüller 特征，特征在零点延为零。指标给出的互补或逆字符不影响乘积，因 $1-\alpha$ 正是 $\alpha$ 的重排。投影的紧支撑迹公式给
$$
 (-1)^{d-1}\operatorname{sgn}\pi
 \sum_{\prod_O N x_O=z}\prod_O\psi_O(1-x_O),\qquad
 x_O\in\mathbf F_{b^e}^{\times}. \tag{9}
$$
具体地，令 $a=c_O/m_O$ 为既约分数。在该循环的各坐标先取 Kummer 商 $y'_j=y_j^{m/m_O}$，所取字符在相应核上平凡，因而可以在此商计算。循环长度只保证 $m_O\mid b^e-1$。沿循环逐次作 $b$ 次幂，最后一圈的甲板因子为 $(1-x_O)^{(b^e-1)/m_O}$，以分子 $c_O$ 取字符（互补选择相当于取逆）。在每个非分歧纤维对甲板群作字符平均，恰提取这个因子的字符值。对 $i$ 的稳定子重排也只差置换符号，已由符号投影补偿。

对乘积约束作 Fourier 反演，记 $x=k/(b-1),\ 0\le k\le b-2$，$\chi_O=\omega_e^{-(b^e-1)x}$。求和项为 $[z]^k\prod J(\chi_O,\psi_O)$，外有 $1/(b-1)$。对平凡字符也取零点为零，代 $y=-v/(1-v)$ 得
$$
 J(\chi,\psi)=\chi(-1)\frac{g(\chi)g((\chi\psi)^{-1})}{g(\psi^{-1})}.
$$
分母字符非平凡。按 [Beukers 定理 1.3](https://arxiv.org/pdf/1805.02863#page=2) 的 Gross–Koblitz 公式（该文的字符为逆 Teichmüller），循环上三个参数依次是 $x,\{a-x\},a$，后两项遍历该循环。故 Gauss 商的负号总共为 $(-1)^{\#O}$，与 (9) 前的符号合成 $-1$。$\prod\chi_O(-1)=(-1)^{kd}$，对 $k>0$ 由反射 $\Gamma_b(x)\Gamma_b(1-x)=(-1)^{b-k}$ 得总符号 $(-1)^d$，提取 $1/(1-b)$ 后恰为上节的单圈 $W_k$，$k=0$ 时为 1。于是 étale 迹也是标准的 $H_b(\alpha,0^d\mid z)$，没有要求 $b\equiv1\bmod m$。

## 8　从整族到子表示，不把特例处的半单化当作分解

**实现层的推论。** 给定 $X$ 上秩 $d$ 的 $\mathbf Q_p$ 局部系统 $\mathscr H$，假设它在每个有理截面 $z$ 处几乎所有好素数 $b$ 上的几何 Frobenius 迹为上述标准迹。若其 $-1$ 纤维在 $G_{\mathbf Q_p}$ 下有包含两端的子表示，de Rham 滤过满足第 1 节的间隙条件，则 (1) 成立，且 $\gamma_p$ 是该子表示的晶体单位根。这里要求的是实际子表示，单有子商时另需证明能作此选择。无需预先选择 $p$ 整投影。

证明分两步。先在整个 $X$ 上比较 $\mathscr H$ 和 $H_p$。后者几何绝对不可约，因为 Asakura II 定理 3.3 给出相应复数超几何方程，正则奇异及无整差使复单值表示不可约（亦见 Kedlaya 命题 3.1.11）。有理 Betti 实现经复比较和 étale 比较给出同一性质。具体地，有理矩阵生成的代数在复数上为全矩阵代数，故扩系数到 $\overline{\mathbf Q}_p$ 后也如此。两局部系统取不变格。对任意 $n$，取合并的模 $p^n$ 有限像所对应的连通有限 étale Galois 覆盖。Hilbert 不可约性给出一条有理截面，特化的 $G_{\mathbf Q}$ 映到这个有限像上满射。对该截面用 Chebotarev 和第 7.2 节，两个迹在有限像上模 $p^n$ 相等。截面可随 $n$ 改变。令 $n$ 趋于无穷，用 Brauer–Nesbitt，半单化相同。一侧已经不可约，故两局部系统本身同构。**此时**才特化到 $-1$，得到不丢失扩张信息的同构。

再用好约化比较。Asakura II 命题 3.1 给出 $\mathbf Z_p$ 上的光滑射影紧化 $\overline Y$，边界是相对简单正规交叉。$W_w H^w(Y)$ 是 $H^w(\overline Y)$ 除以各边界分支 $H^{w-2}(-1)$ 的 Gysin 像之和，见 II §4.2 的正合列以及特征零权谱序列。对这些光滑射影项作晶体比较，Gysin 由对偶与拉回相容，故商也晶体，带滤过 Frobenius 即该正合列的实现。也可用 [Nizioł §4.3，式 (4.27) 与注 4.28](https://arxiv.org/pdf/1804.03873#page=33) 的开簇周期比较。群作用不需要延拓到指定紧化。其在商上的兼容由开簇的函子性得到，或在特征零用图闭包作为射影紧化间的对应，限制到开簇后就是原来的拉回，故作用在商上；de Rham 比较识别这个作用，Frobenius 是 Asakura II §4.2 给出的商作用。取有理投影后得到第 1 节的 $V$。晶体表示的子表示仍是晶体表示，比较函子严格且正合，弱可容性给出第 5 节所需的行列式等式。因此第 5 节适用。

这条推论把对其他实现的要求写成可检查的整族迹条件。它不要求断言在任意动机范畴中有代数对应，不从固定纤维的特征多项式猜测该纤维的滤过。关于原文动机措辞的精度问题，见 Costa–Kedlaya–Roe I 注 2.17。

## 9　独立算术比较

随附的 smooth/check_smooth.py 从升阶乘拆分赋值和单位部分，在连续非负整数点计算 $U(x^j)$，用 Newton 插值和 $D_{-1}$ 降次计算矩阵。取 $L=d(d-1)/2+5$，预留 $v_p((L-1)!)$ 位供插值。高次项的系数在 $p^L$ 内，对首一节点多项式取余不损失精度，由 (3) 前的有界降次，矩阵精确到模 $p^L$。用整数提升上的 Newton 恒等式算出整个 $\det(1-TB)$，包括非常规素数的项。

另一条路径用 PARI/GP 2.15.5 的 hgminit 和 hgmeulerfactor，约定为升幂次的局部多项式。两路逐系数比较共 87 例（$2\le d\le8$，$p=3,5,7,11,13$ 中适用者），其中 73 例 $F(p)$ 是单位，45 例存在分母 $b$ 使 $p\not\equiv1\bmod b$。全部相符。另在 15 个奇数阶全半参数例中核对了 $x\mapsto-1/2-x$ 在多项式空间上的矩阵与 $B$ 模 $p^L$ 交换。计算只用于查符号、常数与降次的错误，不能替代滤过子空间或实现比较的证明。
