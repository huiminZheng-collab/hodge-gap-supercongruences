# Clausen 三角和的变参数反射与边界标量的消失

2026-12-20，独立推导稿，供复核。基于本项目《五条同余》、原惰性素数笔记 triangle.md 与 triangle-boundary.md 的商空间、边界及其中的离散原函数。本文加入对称变量提升与水平反射的论证，同时处理移动参数。后文数位压缩调用该合稿已列出的两个有限引理。没有调用几何 Frobenius 识别，结论限于本文规定的截断。

## 1　结果和参数范围

令 $p\ge5$ 为素数，$u\in\mathbf Q\cap\mathbf Z_p$，$0<u<1$，$v=1-u$。记
$$
 b_a=[-a]_p,\qquad a'=(a+b_a)/p,\qquad h(u)=\min(b_u,b_v),\qquad u_i=u^{(i)}.
$$
这里 $[-a]_p\in[0,p-1]$。有 $u'+v'=1$，$u_i$ 是纯周期轨道。写
$$
 A_n(u)=\frac{(u)_n(v)_n}{(n!)^2},\quad a_n(u)=2^{-n}A_n(u),\qquad
 L_s(u;m)=\sum_{i+j<mp^s} a_i(u)a_j(u).
$$

主定理允许两阈值相同、某一上参数模 $p$ 为零，以及 $u=1/2$。证明先取 $u\ne1/2$ 且至少有一个 $h(u_i)>0$，最后一节以连续性去掉这两项辅助条件。$S_i,D_i$ 表示第 2 节的单数位映射和差分算子在参数 $u_i$、变量 $z=1/2$ 的特化。

* 若 $h(u_0)$ 偶，令 $r=1$。
* 若 $h(u_0),h(u_1)$ 都奇，令 $r=2$。

则有唯一 $c\in\mathbf Z_p$ 和限制幂级数 $f$ 使
$$
 S_{r-1}\cdots S_0 1=c+D_r f,\qquad v_p(c)=r-1.
$$
对任意正整数 $m$ 和 $s\ge r$，
$$
 \boxed{L_s(u;m)-c^2 L_{s-r}(u_r;m)\in p^{\,3s+1-r}\mathbf Z_p.} \tag{1}
$$
特别地，$\{u',v'\}=\{u,v\}$ 且 $h(u)$ 奇时 $c=-p$。这包括 $u=1/4$、$p\equiv5,7\bmod8$ 的全部原始三角和，因而给出原笔记 §7 的标量为零。若参数集平稳且 $h(u)$ 偶，则 $c$ 是二维商上唯一单位根。两步情形对应连续两个奇阈值，不需要 $u_2=u$。

证明的前半部更一般。对任意数位段，若段内奇阈值的总数为偶，则二维商上 $1$ 回到常数方向。在 $u\ne1/2$ 时，由此产生的三角边界函数的标量严格为零。数位相撞时加强整除依靠额外的同根零点和第 8 节的数位独立性。

## 2　变量提升与单数位映射

取
$$
 R=\mathbf Q_p\langle z,z^{-1},(1-z)^{-1}\rangle^\dagger,\quad
 C=z^p+(1-z)^p,\quad t=\frac{z^p}{C},\quad \gamma=\frac{\theta t}{t},\quad \theta=z\frac{d}{dz}.
$$
这里的 $\dagger$ 环指在三个所列生成元上的幂级数，系数估值至少是总次数的某个正倍数减常数，按通常关系取商。附加的 $x,y$ 采用同一增长条件。$C\in1+p\mathbf Z_p[z]$，$C^{-1}$ 由几何级数给出。关键是 $t(1-z)=1-t(z)$ 及 $t(1/2)=1/2$，所以反射交换变量时不更换提升。

记 $d_u(x)=(x+u)(x+v)$，$B_z(x)=z d_u(x)$，输出参数下 $B_t(x)=t d_{u'}(x)$。权函数为
$$
 w_b(x)=z^b C^x w_b^0(x),\qquad
 w_b^0(n)=A_{pn+b}(u)/A_n(u')\quad(n\in\mathbf Z_{\ge0}),\qquad 0\le b<p.
$$
为说明 $w_b^0$ 的存在，沿同一子列逐系数取
$$
 U(X)=\lim_{\ell\to\infty}
 \prod_{a=u,v}\prod_{\substack{1\le j\le [a-1]_{p^\ell}\\p\nmid j}}(1+X/j)
 \in\mathbf Z_p[[X]].
$$
在 $X=pn$ 处平移 $pn$，中间单位因子相消，保留下两端单位块。删掉的非单位因子产生 $(a')_n/n!$，故
$$
 w_b^0(x)=U(px)\frac{(px+u)_b(px+v)_b}{(1+px)_b^2}.
$$
各分母在常数项为单位，第 $j$ 次系数至少有 $j$ 位。$C^x=\sum_{j\ge0}\binom{x}j(C-1)^j$ 的第 $j$ 项总次数至多 $(p+1)j$，估值至少 $j-v_p(j!)$，故这些表达式都属于上述环。在中心 $z=t=1/2$，$w_b(n)=a_{pn+b}(u)/a_n(u')$。

定义
$$
 D_z f=x^2 f(x)-B_z(x)f(x+1),\quad
 S f=\sum_{b<p}w_b(x)f(px+b),\quad C_0 f=w_0(x)f(px).
$$
$D_t$ 用输出参数。所有 $b$ 从 0 起算。权递推给出
$$
 B_z(px+b)w_b(x)=(px+b+1)^2w_{b+1}(x)\quad(b<p-1),\qquad
 B_z(px+p-1)w_{p-1}(x)=p^2 B_t(x)w_0(x+1).
 \tag{2}
$$
于是 $SD_z=p^2D_tC_0$。逐次消最高项，$D_z x^n$ 的首项是 $(1-z)x^{n+2}$，得到二维商
$$
 M_{u,z}=R\langle x\rangle^\dagger/D_z R\langle x\rangle^\dagger=R\,1\oplus R\,x.
$$
准确地说，对单项式 $x^n$ 作除法，商和余式系数为 $z,(1-z)^{-1}$ 的整系数多项式，次数至多 $2n+2$，因每步消元至多引入两个生成元。无 $p$ 进损失，故连续延拓且保留某个正的增长率。唯一性可由多项式上的互逆在系数上确界范数的完备化中连续延拓。输出变量 $t$ 的同样论证先在独立变量中进行，再令 $t=z^p/C$，$(1-t)^{-1}=C/(1-z)^p$。负幂 $C^{-k}$ 的几何展开中第 $j$ 项有至少 $j$ 位，次数 $O(j)$，所以代入仍有线性增长。下文的二元消元逐变量相同。

$\theta+x$ 在输入商诱导联络，输出为 $\theta+\gamma x$，因为 $(\theta+x)D_z=D_z(\theta+x)$。由
$$
 \theta w_b=(px+b-\gamma x) w_b
$$
知单数位映射 $F:M_{u,z}\to M_{u',t}$ 水平，即与联络交换。写 $\nabla$ 为输入联络，$e_0=1,e_1=x$，$\rho=z/(1-z),\nu=uv$，则
$$
 \nabla e_0=e_1,\qquad \nabla e_1=\rho(e_1+\nu e_0).
 \tag{3}
$$
输出把所有参数换成相应的新值后再乘 $\gamma$。$F$ 对系数是 $R$ 线性的，立足于同一变量 $z$，这里不对输入函数的系数额外作一次 Frobenius 代入。

## 3　边界泛函与三角商

令 $I_{u,z}$ 为在 $(-u,-v),(-v,-u)$ 取零的二元函数的理想。对 $H\in I_{u,z}$ 定义
$$
 J_H(x)=H(x,-1-x)/B_z(x),\quad
 P_H(x)-P_H(x+1)=J_H(x),\quad P_H(0)=0,\quad
 \lambda_a(H)=\frac{\partial_y H(-a,a-1)}{B_z'(a-1)}-P_H(-a)\quad(a=u,v).
 \tag{4}
$$
$B_z'$ 指对空间变量求导。因两根在 $\mathbf Q_p$ 中不同，$J_H$ 存在，除法首项为单位倍的 $z$。将 $x^j$ 展开为下降阶乘的整线性组合，每个 $l$ 阶基元的离散原函数只需除以 $l+1$，损失至多 $\lfloor\log_p(j+1)\rfloor$。这仍给出正斜率，归一化后唯一，因非负整数稠密。记 $\lambda=(\lambda_u-\lambda_v)/2$。转置 $H^\top(x,y)=H(y,x)$ 后 $P_{H^\top}(x)=-P_H(-x)$，对线上恒等式求导得 $\lambda_u(H^\top)=-\lambda_v(H)$，故 $\lambda$ 转置不变，对称时恰是 $\lambda_u$。注意 $\lambda(x+y+1)=1/B'_z(-v)$ 是 $R$ 中的单位。

对输入参数引入形式线性符号 $T(G)$ 和 $K(H)$，第一个允许任意二元输入，第二个只允许 $H\in I_{u,z}$。施加如下关系。

1. $T(G)=T(G^\top)$，$K(H)=\lambda(H)E_3$，其中 $E_3$ 是一个自由符号。
2. $T(D_x G)=-K(B_z(x)G(x+1,y))$ 以及交换 $x,y$ 的关系，$D_x$ 指 $D_z$ 作用于第一自变量。

得到的 $R$ 模 $E_{u,z}$ 是秩四自由模，基为
$$
 E_0=T(1),\quad E_1=T((x+y)/2),\quad E_2=T(xy),\quad E_3.
$$
事实上，两变量各自分解为余式和差分后，唯一须检查的是 $T(D_xD_yG)$ 的两个消元顺序。两次所得边界之差至多差符号，等于
$$
 H=B_z(x)y^2G(x+1,y)-B_z(y)x^2G(x,y+1).
$$
取 $Q(x)=x^2G(x,-x)$，则 $J_H=Q(x+1)-Q(x)$，$P_H=-Q$，且 $\partial_yH(-a,a-1)/B_z'(a-1)=-Q(-a)$。故两种消元有相同标量。转置后的余式和边界也相同。这给出了对每个原符号的相容正规形映射，证明所列四个基元独立。于是有短正合列
$$
 0\longrightarrow R E_3\longrightarrow E_{u,z}\longrightarrow\operatorname{Sym}^2 M_{u,z}\longrightarrow0.
 \tag{5}
$$

在 $T,K$ 上取 $\nabla=\theta+x+y$。这保持上述关系。对边界的理由为 $\theta\lambda(H)=\lambda(\theta H)-\lambda(H)$，又 $\lambda((x+y+1)H)=0$。对于 $D_x$ 的边界，$\theta B_z=B_z$ 正好补上 $x\mapsto x+1$。设 $\kappa=1/2-u$，则
$$
 \begin{aligned}
 \nabla E_0&=2E_1,\\
 \nabla E_1&=\rho(E_1+\nu E_0)+E_2-\kappa(1+\rho)E_3,\\
 \nabla E_2&=2\rho(E_2+\nu E_1),\\
 \nabla E_3&=0 .
 \end{aligned}\tag{6}
$$
这里 $\lambda((B_z(x)+B_z(y))/2)=\kappa$，而 $\lambda((yB_z(x)+xB_z(y))/2)=0$。前者的 $J=1$，后者的 $J=-1/2$，直接由 (4) 得出。

## 4　边界的传递

置 $V,W$ 分别对 $b+d\ge p$ 和 $b+d=p-1$ 求和，通项为
$$
 w_b(x)w_d(y)H(px+b,py+d),\qquad 0\le b,d<p.
$$
在 $x=-a',y=a'-1$ 时，非零权需要 $b\le b_a,d\le p-1-b_a$。所以 $V$ 将所有输入送入输出理想 $I_{u',t}$，$W$ 将 $I_{u,z}$ 送入 $I_{u',t}$。反对角权满足
$$
 w_b(x)w_{p-1-b}(-1-x)=p^2 B_t(x)/B_z(px+b).
 \tag{7}
$$
给出不依赖 $\Gamma$ 的证明。由截去非单位因子，$w_0^0(x+1)/w_0^0(x)$ 是
$$
 \prod_{a=u,v}\prod_{0\le j<p,\,j\ne b_a}(px+j+a)
 \Big/\prod_{j=1}^{p-1}(px+j)^2 .
$$
它在 $x\mapsto-1-x$ 下不变，故 $w_0^0(x)w_0^0(-x)$ 为 1 周期，取 $x=0$ 即知恒为一。$C^x$ 的互逆保留此式。由 (2) 的端点式和 $B_z(-1-x)=B_z(x)$ 即得 (7) 的 $b=0$，相邻位再用 (2)。右端可去奇点按延拓值理解。

令输出的边界泛函带下标 $t$，输入带下标 $z$。(7) 导致
$$
 J_{WH,t}(x)=p^2\sum_{b<p}J_{H,z}(px+b),\qquad
 P_{WH,t}(x)=p^2 P_{H,z}(px),\qquad
 \lambda_{t}(WH)=p^2\lambda_z(H). \tag{8}
$$
为证末式，取 $a=u,v$，$pa'=a+j$，$j=b_a$。在 $(-a',a'-1)$ 按 $y$ 求导并除以 $B_t'(a'-1)$。当 $b>j$ 时第一权恒零。当 $b<j$ 时第二权为零，乘积对 $y$ 的导数等于沿反对角导数的负值，(7) 给出贡献 $p^2 J_{H,z}(-pa'+b)$。当 $b=j$ 时输入函数为零，由 (7) 的可去值及链式法则得到 $p^2\partial_yH(-a,a-1)/B_z'(a-1)$。前面各项的和为 $p^2(P_{H,z}(-pa')-P_{H,z}(-a))$。减去输出原函数即得每个 $\lambda_{a'}$ 的式子，然后取半差。

定义
$$
 \mathcal F(T(G))=T((S\otimes S)G)-K(VG),\qquad
 \mathcal F(K(H))=K(WH).
 \tag{9}
$$
这是 $E_{u,z}\longrightarrow E_{u',t}$ 上的水平映射。边界商的相容性是 (8)，差分的相容性除 $SD_z=p^2D_t C_0$ 外还用
$$
 W(B_z(x)G(x+1,y))-V(D_xG)
   =p^2 B_t(x)((C_0\otimes S)G)(x+1,y).
$$
固定第二数位 $d>0$，第一位从 $p-d$ 到 $p-1$ 裂项，起点与 $W$ 对应的项相抵，剩下 (2) 的端点。$d=0$ 时仅有 $W$ 的端点。水平性由权导数公式直接得到，输出联络是 $\theta+\gamma(x+y)$。特别地，$\mathcal F$ 在 (5) 的商上诱导 $\operatorname{Sym}^2 F$，在 $E_3$ 上诱导 $p^2$。

## 5　无全局水平标量与反射

**引理。** 假设轨道中某一 $h(u_i)>0$。若 $l:\operatorname{Sym}^2 M_{u,z}\longrightarrow R$ 水平，则 $l=0$。

**证明。** 环 $R$ 的元素在 0 的某个内半径严格小于 1、外半径为 1 的开圆环上有 Laurent 展开，负次项系数的估值至少按正斜率向上增长，非负次项系数有统一赋值下界。具体地，把每个 $(1-z)^{-k}$ 展为幂级数，系数均整，负次数 $-n$ 需要至少 $n$ 个 $z^{-1}$，即得此估计。展开是单射，可把元素经整数幂的 $p$ 缩放到整系数表示，再对每个 $p^j$ 约化为有理式，其到 $(\mathbf Z/p^j)((z))$ 的展开是单射，因通分只乘 $z$ 和 $1-z$。若所有约化消失，则原函数为零。这也证明 $R$ 的 $\theta$ 常数仅为 $\mathbf Q_p$。

$M_{u,z}$ 的水平对偶解，按 $1,x$ 取列，形为 $(Y,\theta Y)$，其中
$$
 \theta^2 Y=z(\theta+u)(\theta+v)Y.
$$
在刚才的 Laurent 展开环中允许外半径 1 内收敛的幂级数，并添加形式符号 $L$，规定 $\theta L=1$。一组基本解为
$$
 A=\sum_{n\ge0}A_n(u)z^n,\qquad Y=A L+D,\qquad
 D=\sum_{n\ge1} A_n(u) z^n
 \sum_{j=0}^{n-1}\left(\frac1{j+u}+\frac1{j+v}-\frac2{j+1}\right).
$$
直接将 $\theta$ 换为 $\theta+\epsilon$ 比较一次项即可验证，因常数处误差为 $\epsilon^2$。$A_n(u)$ 由二项式整性为整，$u,v$ 有理确保内和最多损失 $O(\log n)$ 位，因此两级数的系数与上述线性衰减的负项可相乘。Wronskian 为 $A\theta Y-Y\theta A=1/(1-z)$，可由 (3) 及常数项算出。对称平方后即得三个基本解，首坐标分别为 $A^2,AY,Y^2$，基本矩阵及其逆在同一含 $L$ 的开圆环系数环内。这一环的 $\theta$ 常数仍为 $\mathbf Q_p$，因比较最高 $L$ 次，首项系数必须是常数，若次数为正，下一项的 $\theta$ 导数就必须是非零常数，与 Laurent 常数项不可能相符。以基本矩阵的逆乘水平解可知，$l$ 只能是三个解的常数组合。其首坐标不含 $L$，故只剩 $A^2$ 的常数倍。这样也排除了 0 处未先验禁止的本性奇点。

若 $l\ne0$，则 $A^2$ 来自 $R$，因 Laurent 系数整，其模 $p$ 展开必为 $\mathbf F_p(z)$ 中的有理函数。具体地，先选 $N\ge0$ 使 $p^N A^2$ 有整表示，模 $p^{N+1}$ 通分，分子 Laurent 展开被 $p^N$ 整除，故可将分子各项同除以 $p^N$ 再约化。另一方面，$w_b^0(x)\equiv A_b(u)\bmod p$ 表明
$$
 A(z;u)\equiv P_0(z)A(z^p;u_1),\qquad
 P_i(z)=\sum_{b=0}^{h(u_i)}\frac{(-h(u_i))_b(h(u_i)+1)_b}{b!^2}z^b
 \quad\bmod p.
$$
$P_i$ 为移位 Legendre 多项式，$P_i(1-z)=(-1)^{h(u_i)}P_i(z)$。可由 $P_i(z)=(d/dz)^h[z^h(1-z)^h]/h!$ 看出，且 $P_i(0)=1$，次数为 $h<p$。它的根均单，因在 $0,1$ 以外满足二阶方程，若根重数 $2\le m<p$ 则最低项中二阶导数给出非零的 $m(m-1)$ 矛盾。沿周期 $D_0$ 复合得到
$$
 (\overline A^2)^{1-p^{D_0}}=\prod_{i=0}^{D_0-1}P_i(z)^{2p^i}.
$$
取右侧的任一根，重数在 $1$ 与 $2(p^{D_0}-1)/(p-1)$ 之间，严格小于 $p^{D_0}-1$，与左侧为有理函数的该次幂矛盾。引理得证。

**二阶反射。** 定义 $J_z:M_{u,z}\to M_{u,1-z}$ 为
$$
 e_0\longmapsto e_0,\qquad e_1\longmapsto-\rho e_1 .
$$
始终用同一个 $\theta$，所以右侧联络系数应乘以 $\theta(1-z)/(1-z)=-\rho$。直接用 (3) 和 $\theta\rho=\rho(1+\rho)$ 可证水平性与 $J_{1-z}J_z=1$。$(1-z)e_0\wedge e_1$ 是水平基，$J_z$ 将它送到新水平基的负数。在此行列式基下 $F$ 的乘子为 $p$。它由水平性是常数，而 $F$ 的构造不引入 $z^{-1}$，在 $z=0$ 可直接计算。此处 $t=0$，$w_0^0(0)=1$，余项按 $x^2$ 取余，故 $1\mapsto1+\mu x,\ x\mapsto p x$。因此
$$
 \det F=p(1-t)/(1-z).
$$
反射共轭 $F^*=J_{1-t}F(1-z)J_z$ 仍为水平映射 $M_{u,z}\to M_{u',t}$，因为 $t(1-z)=1-t(z)$，且具有相同行列式。水平自同态 $F^{-1}F^*$ 只能是常数倍恒等。其去迹部分 $N$ 经 $(a,b)\mapsto (Na)\wedge b$ 及水平行列式基给出 $\operatorname{Sym}^2 M_{u,z}\to R$ 的水平映射，故由引理为零。行列式相等遂给出符号 $\pm1$，比较 $F(1)$ 常数坐标的模 $p$ 约化 $P_0(z)$ 及反射 $P_0(1-z)$ 可确定为
$$
 J_{1-t}F(1-z)J_z=(-1)^{h(u)}F(z).
 \tag{10}
$$

**四阶反射。** 从 $E_{u,z}$ 到 $E_{u,1-z}$ 取
$$
 \mathcal J_z E_0=E_0,\quad \mathcal J_z E_1=-\rho E_1,\quad
 \mathcal J_z E_2=\rho^2 E_2-\kappa(1+\rho)^2 E_3,\quad
 \mathcal J_z E_3=-E_3.
 \tag{11}
$$
这是对合。代入 (6) 即验证水平性。例如 $E_1$ 的边界系数要求 $-\kappa \rho(1+\rho)=-\kappa(1+\rho)^2+\kappa(1+\rho)$，$E_2$ 的边界系数要求 $\theta(1+\rho)^2=2\rho(1+\rho)^2$。由 (10)，$\mathcal J_{1-t}\mathcal F(1-z)\mathcal J_z$ 和 $\mathcal F(z)$ 在 (5) 的商上相等，因两个符号的平方为一。在子模上它们都乘 $p^2$，差从输入的 $\operatorname{Sym}^2 M_{u,z}$ 落到输出的平凡直线。上述引理给出严格恒等式
$$
 \boxed{\mathcal J_t\mathcal F(z)=\mathcal F(1-z)\mathcal J_z.}\tag{12}
$$
这里输出反射总用参数 $u'$。本步没有假定待证的标量消失。

## 6　中心的直接推论

现在令 $z=1/2$，每步输出仍是 $t=1/2$。取 $r\ge1$，假设 $0,\ldots,r-1$ 中 $h(u_i)$ 为奇数的次数为偶。由 (10)，单数位的二维商矩阵在 $h$ 偶时为对角，在 $h$ 奇时为反对角，因为此时 $J_z=\operatorname{diag}(1,-1)$。每步行列式为 $p$。第一列模 $p$ 的非常数系数总为零，第二列亦然，由 $w_b(x)\bmod p$ 是常数及 $px+b\equiv b$ 看出。因此每步非零的第一行系数为单位，非零的第二行系数赋值是一。特别地有
$$
 g=S_{r-1}\cdots S_0 1=c+D_r f.
$$
若 $r=1$ 且 $h_0$ 偶，则 $c$ 为单位。若 $r=2$ 且 $h_0,h_1$ 都奇，写两个反对角矩阵的上右和下左项为 $a_i,b_i$，则 $a_i$ 为单位，$b_i=-p/a_i$，故 $c=a_1b_0=-p a_1/a_0$ 恰有一位。在后一种情况下若无序参数集平稳，则两矩阵相同，反对角矩阵平方即 $-p$ 倍恒等。

置 $q=p^r$，多位权 $w^{[r]}_b(n)=a_{qn+b}(u)/a_n(u_r)$ 由单数位权复合。$V_{[r]}$ 按 $0\le b,d<q,\, b+d\ge q$ 求和。写 $B_r(x)=\tfrac12(x+u_r)(x+1-u_r)$。由 (9) 的复合及 $g(x)g(y)-c^2$ 的对称裂项，$\mathcal F_{r-1}\cdots\mathcal F_0 E_0$ 的正规形为 $c^2E_0+\lambda_{u_r}(H)E_3$，其中
$$
 H=-V_{[r]}1-\tfrac12\big[
 B_r(x)f(x+1)(g(y)+c)+B_r(y)f(y+1)(g(x)+c)\big].
 \tag{13}
$$
这里 $\lambda_{u_r}$ 采用 $u_r$ 作为有序首参数，第一个输入 $H$ 对称。复合的进位也可直接看出，最高的数块若已进位则其余数位任意，若恰差一才由其余数位的进位决定。所有输出均在端点理想。由 (12) 和 $\mathcal J_{1/2}E_0=E_0$，该正规形为 $\mathcal J_{1/2}$ 的 $+1$ 本征向量。又 $\mathcal J_{1/2}E_3=-E_3$，故
$$
 \boxed{\lambda_{u_r}(H)=0.}\tag{14}
$$
这是在 $\mathbf Q_p$ 中的严格消失。前述“若奇阈值数为偶”的条件用于确保没有 $E_2$ 项，没有利用整除猜想。

## 7　整数格与相同根点的附加零

这一节也处理阈值相撞的数位。先令 $u\ne1/2$，使两根在 $\mathbf Q_p$ 中不同。令
$$
 \zeta(0)=0,\qquad\zeta(j)=j-\left\lfloor\frac{j-1}{p-1}\right\rfloor\ (j\ge1),
 \qquad \eta(j)=\max(0,\zeta(j)-3).
$$
$\zeta$ 非降，$\zeta(j)+\zeta(k)\ge\zeta(j+k)$。对称整函数 $Y\in I$ 若在一个额外的同根点 $(-a,-a)$ 为零（$a=u$ 或 $v$），称其满足附加零条件。记 $\mathcal K_u$ 为这些函数中总次数 $j$ 的每个系数估值至少为 $\eta(j)$ 的部分。附加零条件保留二者任选之一的含义，不要求该集合对加法封闭。

在本节用 $u,v$ 指任一步的输入，$u',v'$ 指输出，$B(x)=d_u(x)/2$，$\widetilde B(x)=d_{u'}(x)/2$。令 $h=\min(b_u,b_v)$，$k=p-1-h$，记 $b_a=h$，$\alpha=a'$，$\beta=1-\alpha$。当 $h=k$ 时可任选 $a$，如有输入同根零则取其对应的 $a$。权满足
$$
 w_b(x)=p^{r_b}(x+\alpha)^{[b>h]}(x+\beta)^{[b>k]}U_b(x),
 \qquad r_b=[b>h]+[b>k],
$$
其中 $U_b$ 在模 $p$ 约化为非零常数。由 §2 的权公式在中心特化和 $\log(2^{p-1})\in p\mathbf Z_p$，第 $j$ 次系数估值至少 $j-v_p(j!)\ge\zeta(j)$。对整输入的 $S,V,W$ 输出也有 $\zeta(j)$ 界，因代入 $px+b$ 的次数 $i$ 部分至少有 $i$ 位。

**局部引理。** 对任意整对称输入 $G$，$V G$ 属于 $p^2 I$ 且满足附加零条件。对满足附加零条件的整对称 $Y\in I$，$W Y$ 同样属于 $p^2 I$ 且满足附加零条件。两者除以 $p^2$ 后的模 $p$ 约化都在
$$
 \operatorname{span}\{\widetilde B(x)+\widetilde B(y),(x+\alpha)(y+\alpha)\} . \tag{15}
$$
对 $h=k$ 的 $W$ 这里采用刚才规定的 $a$。

证明。$V$ 的数位各有 $r_b+r_d\ge2$。模 $p$ 仅留 $2+0,0+2,1+1$，由对称性得 (15)。在 $(-\alpha,-\alpha)$，非零权要求 $b,d\le h$，不可能进位。当 $h<k$ 时这也使 $W Y$ 在该点为零，且 $W$ 除了 $(h,k),(k,h)$ 都按同一整除和基函数处理。例外对 $(h,k)$ 有一位因子 $p(y+\alpha)$，输入在 $(-a,a-1)$ 一阶展开后再给
$$
 p((x+\alpha)Y_x+(y+\beta)Y_y)\pmod{p^2}.
$$
同转置项相加给 (15)。混合根点的消失已由 §4 证明。

当 $h=k$，唯一例外对为 $(h,h)$。在 $(-\alpha,-\alpha)$ 处的输入是 $(-a,-a)$，故仍有附加零。写 $b_*=1-a,\ \delta=b_*-a=p(\beta-\alpha)$，以下各导数在 $(-a,-b_*)$ 取值。由同根零和混合零以及 $Y(x,-1-x)=B(x)J_Y(x)$，
$$
 Y_y=-\delta Y_{yy}/2+O(\delta^2),\qquad
 Y_x-Y_y=\delta J_Y(-a)/2 .
 \tag{16}
$$
此处 $O(\delta^2)$ 指被 $\delta^2$ 整除，Taylor 展开使用整二项式系数，取同根零时已除以非零的 $\delta$。又 $Y_{xx}\equiv Y_{yy}$ 且 $J_Y(-a)\equiv 2(Y_{yy}-Y_{xy})\bmod p$，由对称性和线上二阶导数得出。记 $A=x+\alpha,\ D=y+\beta$，在混合零点向 $(pA,pD)$ 展开到二阶，将 (16) 代入得
$$
 \frac{Y(px+h,py+h)}{p^2}\equiv
 Y_{yy}(\widetilde B(x)+\widetilde B(y))
       +Y_{xy}(x+\alpha)(y+\alpha)\pmod p .
$$
因 $w_h$ 模 $p$ 为常数，结论成立。特别地，单靠混合零点在碰撞时是不够的。

**加强引理。** 若 $Y\in\mathcal K_u$ 且 $\lambda_u(Y)=0$，则 $W Y/p^3\in\mathcal K_{u'}$ 且新标量仍为零。

证明。先说明 $J_Y\bmod p$ 为常数 $d$ 且 $P_Y\equiv-dx\bmod p$。除以 $B$ 时从最高项降次，$J_Y$ 的第 $j$ 次系数估值至少 $\eta(j+2)$；其约化至多一次，再用 $J_Y(-1-x)=J_Y(x)$ 消掉一次项。对 $j\ge2$ 有 $\eta(j+2)-\lfloor\log_p(j+1)\rfloor\ge1$，只需检查 $p=5$，$j=2,3,4$ 直接代入，$j\ge5$ 可用 $\lfloor\log_5(j+1)\rfloor\le j/4$。因此取离散原函数后模 $p$ 仍只看常数项。

取 $Z=W Y/p^2$。它仍满足 $\eta$ 界、附加零、$\lambda_{u'}(Z)=0$，且 (8) 给 $J_Z\equiv\sum_{b<p} d=0\bmod p$，从而 $P_Z\equiv0$。将 (15) 限制到反对角线，$Z\bmod p$ 必为某个常数乘
$$
 \widetilde B(x)+\widetilde B(y)+(x+\alpha)(y+\alpha)
 =\tfrac12(x+y+1)(x+y+2\alpha).
$$
若输出两根模 $p$ 互异，在 $(-\alpha,-\beta)$ 对 $y$ 求导，右侧基函数给 $(2\alpha-1)/2$，而左侧导数由 (4) 为零模 $p$。若输出两根相撞，用 (16) 于 $Z$，取其同根零对应的 $a$，再用 (4) 可得 $Z_{yy}\equiv P_Z(-a)\equiv0\bmod p$。右侧基函数的该二阶导数等于一。两种情形皆得到 $Z\equiv0$。最后 $W$ 输出的 $\zeta$ 界保证除以 $p^3$ 后仍满足 $\eta$ 界，证毕。

## 8　初始边界的额外一位

取 §1 的 $r=1$ 或 $r=2$。在 $r=2$ 时 $S_0 1\in p\mathbf Z_p\langle x\rangle$，因其常数约化为 $P_0(1/2)=0$。所以 $g$ 的第 $j$ 次系数估值至少 $r-1+\zeta(j)$。由降次消元
$$
 v_p([x^j] f)\ge r-1+\zeta(j+2).
$$
特别是 $f/p^{r+1}$ 模 $p$ 为常数，$(g+c)/p^{r-1}$ 同样如此。$V_{[1]}1=V_0 1$，两位时
$$
 V_{[2]}1=V_1(S_0 1\otimes S_0 1)+W_1(V_0 1).
$$
由 §7 局部引理，$H$ 属于 $p^{2r} I$，且 $Y=H/p^{2r}$ 满足 (15) 的约化限制。这里 $r=2$ 且 $h_1=k_1$ 时，$W_1$ 选择 $V_0 1$ 的同根零，$V_1$ 的约化只含第一基函数，因单数位不可能出现 $r_b=1$。附加零可直接用 $q=p^r$ 位权看出。设 $\alpha,\beta$ 为第 $r$ 个参数对中满足
$$
 q\alpha-a=[-a]_q\le(q-1)/2,\qquad q\beta-b_*=[-b_*]_q\ge(q-1)/2
$$
的次序，$\{a,b_*\}=\{u,1-u\}$。若相等任选。该 $\alpha$ 与 (15) 的选取一致，因高位阈值相等时由较低位决定。$w_b^{[r]}(-\alpha)$ 对 $b>[-a]_q$ 恒为零，故 $H(-\alpha,-\alpha)=0$。$V_{[r]}$ 的两个分解和 $B_r f(g+c)$ 部分总次数 $j$ 的估值均至少 $2r-2+\zeta(j)$。因此 $Y\in\mathcal K_{u_r}$，且若能证明 $Y\equiv0\bmod p$，还有 $Y/p\in\mathcal K_{u_r}$。

### 8.1　输出参数不碰撞

若 $\alpha-\beta$ 为单位，(15) 中的第二系数由 $Y(-\beta,-\beta)$ 单独检出。一旦它为零模 $p$，(14) 及 §7 的原函数估计给出第一系数也为零，因为
$$
 \lambda_\alpha(B_r(x)+B_r(y))=1-2\alpha .
$$
这里没有要求 $\alpha$ 或 $\beta$ 是单位。

以下证明 $H(-\beta,-\beta)\in p^{2r+1}$。这一步沿用原 triangle.md §5 的低位分组和移位修正，记 $K=q\beta-b_*$，$a_*=u-q\beta,\ b^*=1-u-q\beta,\ c_*=1-q\beta$。两位权或单数位权的相邻递推给出
$$
 w_i^{[r]}(-\beta)=w_0^{[r]}(-\beta)\, d_i t_i,\quad
 d_i=\frac{(a_*)_i(b^*)_i}{2^i(c_*)_i i!},\qquad t_i=\frac{i!}{(c_*)_i}\quad (i<q).
$$
有一个上参数等于 $-K$，$d_i=0$ 若 $i>K$。$c_*$ 和 $a_*+b^*$ 不是整数，因原参数的最简分母与 $p$ 互素且大于二。(13) 在此处只含负的高次尾部。对 $i+j\ge q$，$d_i d_j$ 至少有两位，若 $r=2$ 且 $(i\bmod p)+(j\bmod p)\ge p$ 则另有两位。理由是平移 $q\beta$ 保留 $p,\ldots,p^r$ 的整除，分母指标 $n<q$ 有 $v_p(n-q\beta)=v_p(n)$。每发生一次进位就将一个因子的两个参数分别与另一个的互补参数配对，各得一位。单数位时 $t_i\equiv1\bmod p$，故可在尾部去掉 $t_it_j$，误差在 $p^3$ 中。

若 $r=2$，则 $t_{pa+d}\equiv1+p\beta\sum_{j=1}^a1/j\bmod p^2$。写 $i=pa+d,j=pb+e$，若 $a+b=p-1$，尾部强迫 $d+e\ge p$，故替换误差至少五位。若 $a+b\ge p$，整块都在尾部，各块首项乘积至少有两位。除去首项为零的整块，其余块比 $d_{pa+d}/d_{pa}$ 整，允许末尾补零，且模 $p$ 的块比之和为 $P_0(1/2)=0$。因此乘上 $t_{pa+d}$ 再求和与不乘的差在 $p^2$ 中。两个低位块总和的乘积差在 $p^3$ 中，连同首项即至少五位。于是
$$
 \sum_{i+j\ge q}d_i d_j t_i t_j\equiv\sum_{i+j\ge q}d_i d_j\pmod {p^{2r+1}} .
$$

因 $c_*=(1+a_*+b^*)/2$，经典二次变换和 Clausen 平方公式作为原点形式恒等式给出
$$
 {}_2F_1(a_*,b^*;c_*;z)^2=\sum_{i=0}^{K}C_i(4z(1-z))^i,\qquad
 C_i=\frac{(a_*)_i(b^*)_i((a_*+b^*)/2)_i}
             {(a_*+b^*)_i(c_*)_i\,i!}.
$$
这里可直接核对变换。记 $A=a_*,\,D=b^*,\,c=c_*$，$X=4z(1-z)$。把 $f(X)$ 代入参数为 $A,D,c$ 的 Gauss 方程，得到 $X(1-X)f''+(c-(c+1/2)X)f'-ADf/4=0$。记标准化后的系数为 $f''+P f'+Q f=0$。平方 $Y=f^2$ 满足 $Y'''+3P Y''+(P'+4Q+2P^2)Y'+(2Q'+4PQ)Y=0$。代回 $P,Q$，以 $\theta_X=X\,d/dX$ 写即 $\theta_X(\theta_X+A+D-1)(\theta_X+c-1)Y=X(\theta_X+A)(\theta_X+D)(\theta_X+(A+D)/2)Y$。原点常数为一，递推给出所列 $C_i$。

取次数 $\ge q$ 的部分并代入 $z=1/2$，尾部为 $\sum_{0\le i<q} C_i(1-R_{q,i})$，超过 $K$ 取 $C_i=0$，其中
$$
 R_{N,i}=\sum_{j=0}^{\min(i,N-1-i)}(-1)^j\binom ij2^{i-j}.
$$
这里用合稿 sun_five.tex 中标签 cl:compression 的引理 5.2 及 cl:q 的引理 4.1。前者为
$$
 R_{pM,pa+d}-R_{M,a}\in p^{r+[2d<p]}\mathbf Z_p,\qquad pM=p^r .
$$
后者在 $h_0$ 奇时给
$$
 \sum_{d<p}\frac{(pa+u)_d(pa+1-u)_d(pa+1/2)_d}{(1+pa)_d^3}\equiv0\pmod{p^2}
$$
（该引理的常数项在 $p^2$，一次项在 $p$，高次项代 $X=pa$）。这两个陈述均允许源参数有相同剩余类。

当 $2i<q$ 时 $R_{q,i}=1$。当 $2i>q$ 时 $v_p(C_i)\ge2$，因为 $u,1-u$ 的两个阈值互补且 $1/2$ 的阈值在中间，所有平移均为 $q$ 的倍数。$r=1$ 时 $1-R_{p,i}\in p$，已足够。$r=2$ 时写 $i=pa+d$。若 $2d>p$ 则 $C_i$ 至少有四位，于是将 $R_{q,i}$ 换成 $R_{p,a}$ 的误差均在 $p^5$ 中。换完后仅余 $2a>p$ 的全块。非零块首项 $C_{pa}$ 至少有两位，$1-R_{p,a}$ 至少有一位，且块和
$$
 \sum_{d<p} C_{pa+d}/C_{pa}\equiv0\pmod{p^2}
$$
由第二个引理得出，因为块比的分母皆为单位而各参数仅平移了 $p^2$ 的倍数。此即所需的额外一位。

### 8.2　将末端碰撞一并纳入

这里给出一个更强的数位独立性论证。$H/p^{2r}$ 的模 $p$ 约化按 (15) 写作
$$
 A\{B_r(x)+B_r(y)\}+D(x+\alpha)(y+\alpha).
$$
系数 $A,D$ 分别由 $x^2,xy$ 的系数唯一确定，**只依赖最初 $r$ 位** $b_{u_0},\ldots,b_{u_{r-1}}$。基函数本身当然仍含输出参数。由此只需在保持这些位不变时选择一个末端无碰撞的有理参数即可。为使这一点完全可核对，列出逐项证明。

1. 单数位中 $[x^j]w_b(x)/p^j\bmod p$ 对 $j=0,1,2$ 仅依赖本位。§2 的 $U(X)$ 中每个完整的 $p$ 位单位块模 $p$ 贡献 $\prod_{j=1}^{p-1}(1+X/j)=1-X^{p-1}$，不影响前三项，另有一段长度由 $[a-1]_p$ 确定的余块。尾部 $(px+u)_b(px+v)_b/(1+px)_b^2$ 及中心指数因子也有该性质。$U_b\bmod p$ 是仅依赖本位的常数，由把例外因子逐个提出后的单位乘积直接可见。
2. $r=1$ 时，$V_0 1/p^2$ 中按 §7 的 $2+0,1+1$ 两型计数，所得系数只看第一位。$f/p^2\bmod p$ 是 $2[x^2]g/p^2\bmod p$，由 1 确定，$g+c\bmod p$ 也只看第一位。
3. $r=2$ 时令 $g_0=S_0 1$。有 $g_0/p\equiv a_0+a_1x\bmod p$。$a_1$ 只看第一位，$a_0$ 只看前两位，因为 $g_0(0)=\sum_{b<p}a_b(u)$ 只含单位分母，模 $p^2$ 仅需 $u\bmod p^2$。此行的 $a_0,a_1$ 是仿射系数，勿与超几何项混淆。若记第 2 步权为 $w_b$，则
$$
 [x^2]g/p^3\equiv\sum_{b<p}
 \left\{\frac{[x^2]w_b}{p^2}(a_0+b a_1)
       +\frac{[x]w_b}{p}a_1\right\}\pmod p.
$$
因为 $(g_0/p)(px+b)$ 的二次项被 $p^3$ 整除。故 $f/p^3\bmod p$ 由前两位确定。$g(0)/p$ 及 $c/p$ 的约化同样如此。
4. $V_1(g_0\otimes g_0)/p^4$ 的两系数由 1 和 3 确定。对于 $W_1(V_0 1)/p^4$，输入 $V_0 1/p^2\bmod p$ 由前两位完全确定，因为第一个输出参数的模 $p$ 类正由下一位决定。§7 局部引理给出的两系数仅使用权的单位部分模 $p$、输入的模 $p$ 值及其一、二阶导数模 $p$。即使碰撞情形 (16) 也未对任意未知系数除以 $p$ 后再取余。故只需前两位。这就证明所需独立性。

若固定了 $b_0,\ldots,b_{r-1}$，取
$$
 u^*=\frac{\sum_{i<r} b_i p^i+p^r}{p^{r+1}-1}.
$$
因为 $p u_{i+1}=u_i+b_i$，这个参数的位串循环为 $b_0,\ldots,b_{r-1},1$。它处于 $(0,1)$，至少一位 $h>0$，且输出位 $b_r=1$ 无碰撞。由 §8.1，$A,D$ 均为零，故换回原参数亦然。这里即使原参数在某位与 $1/2$ 模 $p$ 相同也成立，因为 §7 已对碰撞数位作了单独展开。由此得到
$$
 H/p^{2r+1}\in\mathcal K_{u_r},\qquad\lambda_{u_r}(H/p^{2r+1})=0 .
 \tag{17}
$$

## 9　恢复真正的截断与去除剩余限制

对中心参数 $w$ 定义
$$
 T_{M,w}(G)=\sum_{i+j<M}a_i(w)a_j(w)G(i,j),\qquad
 K_{M,w}(Y)=\sum_{i+j=M-1}a_i(w)a_j(w)Y(i,j).
$$
此处的 $K_{M,w}$ **没有**模掉 $\lambda$ 的核。按数位分组得到
$$
 T_{pM,u}(G)=T_{M,u'}((S\otimes S)G)-K_{M,u'}(VG),\qquad
 K_{pM,u}(Y)=K_{M,u'}(WY).
$$
$T_{M,w}(D_x G)=-K_{M,w}(B(x)G(x+1,y))$ 由 $(i+1)^2 a_{i+1}=B(i)a_i$ 沿第一坐标相消，交换坐标同理。将 (13) 代入这些准确的有限求和式得到
$$
 L_s(u;m)-c^2 L_{s-r}(u_r;m)
 = K_{m,u_s}\left(W_{s-1}\cdots W_r H\right).
$$
由 (17) 与 §7 加强引理，右侧至少有 $2r+1+3(s-r)=3s+1-r$ 位。$a_i(w)$ 的整性来自 $ (w)_i/i!=(-1)^i\binom{-w}i$ 的二项式整性，故不限制 $m$。

最后去掉 $u\ne1/2$ 及“某个 $h>0$”两个剩余限制。在 §8.2 的 $u^*$ 公式中将 $r$ 换为任意趋于无穷的 $N$，所得 $u^*_N$ 与原参数前 $N$ 位相同、轨道含一位 $h=1$，且任意固定次撇号变换后的参数也逐一趋于原参数。每个固定步的数位权在每个非负整数处连续，因为是相应的有限乘积之比，极限的分母 $A_n(u_i)$ 非零。§7 的 $\zeta(j)$ 界统一，因此这些幂级数在 Gauss 范数下趋于极限权。具体可用系数逐次抽子列的紧性，统一尾估计保证 Gauss 收敛，而在非负整数处的值唯一确定极限。降次消元的连续性见 §2，故各步二维商矩阵和 $c$ 同样连续。固定 $s,m$ 的有限同余取极限即给 (1)，$v_p(c)$ 及二维商对角或反对角的断言也传到极限。若 $u=1/2$，不在重合根处直接套用带分母的 (4)。

**最终范围。** (1) 对每个 $p\ge5$、所有 $u\in(0,1)\cap\mathbf Q\cap\mathbf Z_p$、任意 $m\ge1$ 成立，数位条件仍为第一位偶对应 $r=1$，或首两位都奇对应 $r=2$。若首位奇而下一位偶，本文没有给它强行指定同一条两步纯量公式。论证依赖的两条局部压缩引理位于同一项目 releases/sun-five-congruences-2026-12-20/paper/sun_five.tex。第 6 节的普遍边界标量消失适用于任意奇数位个数为偶的数段及不同有理根，允许零阈值的纯周期情形（连续性见下段）。

对 $u\ne1/2$ 且所有 $h=0$，若只关心 (14)，同一极限可经过 $\lambda$。在任一固定 $r$ 下，$H$ 的系数估值均有统一的正斜率下界（权的 $\zeta$ 界、固定次组合及最高项消元）。$J_H$ 作除法时保留该界，$P_H$ 只损失对数位，端点导数分母在极限非零，故可对 (14) 取极限。此连续性对 (1) 的最后一步并非必需。
