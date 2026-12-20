# 四分之一参数二阶算子的平方转移

2026-12-20　研究笔记，待独立复查。这里的 $a_k$ 与三参数笔记中的 $c_k$ 不同。取素数 $p\equiv5,7\bmod8$，令
$$
 A=\mathbf Q_p\langle x\rangle,\qquad A^0=\mathbf Z_p\langle x\rangle,\qquad
 a_k=\frac{(1/4)_k(3/4)_k}{(k!)^2\,2^k},\qquad
 \alpha=\{1/4,3/4\}.
$$
采用系数 Gauss 范数，$|p|_p=p^{-1}$。写
$$
 Sg(x)=\sum_{d=0}^{p-1}\phi_d(x)g(px+d),\qquad
 \phi_d(n)=\frac{a_{pn+d}}{a_n}\quad(n\ge0),\qquad
 Df(x)=x^2 f(x)-\frac{(x+1/4)(x+3/4)}{2}f(x+1).
$$

**结论。** $S$ 在二维商 $A/DA$ 上的特征多项式是 $T^2+p$。所以对所有 $g\in A$ 存在唯一 $f_g\in A$ 满足
$$
 S^2g+pg=Df_g .
$$
特别地 $f=f_1$ 满足
$$
 S^2 1=-p+Df,\qquad
 v_p([x^j]f)\ \ge\ 1+\inf_{i\ge j+2}\big(i-v_p(i!)\big)
 \ \ge\ j+3-\left\lfloor\frac{j+1}{p-1}\right\rfloor
 \quad(j\ge0). \tag{1}
$$
对一般 $g\in\mathbf Z_p+\mathbf Z_p x$，上述下界减一后成立。第 6 节给出任意初始截断长度的端点公式。

## 1. 数位因子及系数估计

$[y]_{p^l}$ 表示最小非负剩余。分清两种指标
$$
 n_{u,l}=[u-1]_{p^l},\qquad b_u=[-u]_p=p-1-n_{u,1},\qquad
 u'=(u+b_u)/p.
$$
有 $0<u'<1$，$4u'$ 为奇整数，且 $pu'\equiv u\bmod1$，故 $u\mapsto u'$ 置换 $\alpha$。沿某子列逐系数取极限
$$
 V(X)=\lim_l \prod_{u\in\alpha}
 \prod_{\substack{1\le j\le n_{u,l}\\p\nmid j}}(1+X/j)
 \in\mathbf Z_p[[X]].
$$
各系数都在紧集 $\mathbf Z_p$ 中，代入 $X=px$ 后在 $A$ 中收敛。令 $C=2^{p-1}\in1+p\mathbf Z_p$，则
$$
 \phi_d(x)=2^{-d}\exp(-x\log C)\,V(px)
       \prod_{u\in\alpha}\frac{(px+u)_d}{(1+px)_d}.
 \tag{2}
$$
为验证整数点，先置 $x=n\ge0$，把每个单位乘积的分子平移 $pn$，只剩 $n_{u,l}+1,\ldots,n_{u,l}+pn$ 与 $1,\ldots,pn$ 中单位的乘积之比。因 $n_{u,l}+1\to u$，极限为 $(u)_{pn}/(pn)!$ 的单位因子之比。被删的因子 $u+pt+b_u=p(t+u')$ 与分母中被删因子之比相乘给 $(u')_n/n!$。按 $u$ 连乘再补上 $2$ 的幂和余下 $d$ 个因子，得到 $\phi_d(n)=a_{pn+d}/a_n$。这也给出解析延拓的唯一性。特别地 $\phi_0(0)=1$ 且 $\phi_0\in1+pA^0$。

除指数因子外，(2) 乘 $g(px+d)$ 对 $g\in A^0$ 的第 $i$ 次系数在 $p^i\mathbf Z_p$ 内。先对多项式展开再用稠密性即可。指数因子第 $j$ 次系数估值至少 $j-v_p(j!)$，故
$$
 v_p([x^i]Sg)\ge i-v_p(i!)\qquad(g\in A^0).
 \tag{3}
$$
这给出 $S(A^0)\subseteq A^0$，且 $S$ 能以有限秩截行算子在算子范数下逼近，因为 (3) 的右边趋向无穷。此处只需完全连续性，无需假设截列在算子范数下收敛。

对 $g=1$，还可利用惰性多得一位。令 $m=\lfloor p/4\rfloor$。模 $p$ 时 $\{1/4,3/4\}=\{-m,m+1\}$，且 $m$ 为奇数。故
$$
 (S1)(0)=\sum_{d=0}^{p-1}a_d
 \equiv \sum_{d=0}^m\frac{(-m)_d(m+1)_d}{(d!)^2\,2^d}
 =P_m(0)=0\pmod p ,
$$
其中 $P_m$ 为 Legendre 多项式，用到 $P_m(1-2z)$ 的有限超几何展开及奇偶性。所有非常数系数已由 (3) 被 $p$ 整除，故 $S1\in pA^0$。

## 2. 除法及商迹

$D(x^j)$ 是次数 $j+2$ 的整系数多项式，首项系数为 $1/2$。对多项式从高次向低次消元得到唯一分解 $H=Df+R$，$\deg R<2$。各步均无分母损失，且
$$
 |[x^j]f|_p\le\sup_{i\ge j+2}|[x^i]H|_p,\qquad
 \max(\|f\|,\|R\|)\le\|H\|.
$$
因此除法及其逆映射都连续延拓，给出 $A=DA\oplus\langle1,x\rangle_{\mathbf Q_p}$，并保持上述估计。严格地说，两种复合在稠密的多项式子空间都是恒等映射，故在完备空间上也如此。

令 $Wf(x)=\phi_0(x)f(px)$。在非负整数 $x$，利用 $a_{k+1}(k+1)^2=a_k(k+1/4)(k+3/4)/2$，按 $d$ 求和时内部项相消，只剩
$$
 (SDf)(x)=(px)^2\frac{a_{px}}{a_x}f(px)
       -(p(x+1))^2\frac{a_{p(x+1)}}{a_x}f(p(x+1)).
$$
因此 $SD=p^2DW$ 在 $A$ 中成立。由 (3) 的同一证明 $W$ 完全连续。记 $\bar S$ 为 $S$ 的二维商作用。按上述分解，$S$ 的对角块为 $p^2W$ 和 $\bar S$。$W$ 在单项式基下为下三角，因 $\phi_0(0)=1$ 对角为 $p^j$。故
$$
 \operatorname{Tr}(\bar S^r)=
 \operatorname{Tr}(S^r)-\frac{p^{2r}}{1-p^r}\quad(r\ge1). \tag{4}
$$
这里迹可直接按基取对角和。有限秩算子写为有限个 $v\otimes\ell$ 之和，每项对角和为 $\ell(v)$，且迹的绝对值不超过算子范数。由有限秩逼近，对角和连续延拓且在有界可逆换基下不变。应用于上述分块得到 (4)。

## 3. 周期迹的归一化

只需求 $r=1,2$。写 $q=p^r$，$\Gamma=\Gamma_p$ 为 Morita 函数，$\Gamma(0)=1$，步比在单位上为 $-x$，非单位上为 $-1$，故 $(\Gamma(x)\Gamma(1-x))^2=1$。对 $U_d(x)=2^d C^x\phi_d(x)$，其中 $C^x=\exp(x\log C)$，有
$$
 U_d(x)=\prod_{u\in\alpha}\frac{\Gamma(1)\Gamma(u+px+d)}
 {\Gamma(u)\Gamma(1+px+d)}
 \prod_{u:\,d>b_u}p(u'+x).
 \tag{5}
$$
先在非负整数点用 (2) 的单位乘积，再用连续性。末段 $(u+px)_d$ 在 $d>b_u$ 时恰有一个非单位因子 $u+px+b_u$。

$S^r$ 的一支为 $g(x)\mapsto w(x)g(k+qx)$。对角和是 $w(k/(1-q))/(1-q)$，因为第 $n$ 个对角元为
$\sum_{j\le n}[x^j]w\binom nj k^j q^{n-j}$，可由 $[x^j]w\to0$ 和 $|q|_p<1$ 重排。写 $k=\sum_{i=0}^{r-1}d_ip^i$，$0\le k\le q-1$，令 $x_0=k/(q-1)$，$x_{i+1}=(x_i+d_i)/p$，则 $x_r=x_0$，固定点处的权重为 $w_k=\prod_i\phi_{d_i}(-x_{i+1})$。

记 $\omega$ 为 Teichmüller 角色，$\langle 2\rangle=2/\omega(2)$。由 $\sum_i d_i=(p-1)\sum_i x_{i+1}$，额外的幂因子是
$$
 \prod_i 2^{-d_i} C^{x_{i+1}}
 =2^{-\sum_i d_i}\langle2\rangle^{\sum_i d_i}=\omega(2)^{-k}.
 \tag{6}
$$
因此约束中的参数是有限域里的 $1/2$。这里没有将其 Teichmüller 提升等同于有理数 $1/2$。

按有理数通常次序令 $c_{i,u}=\mathbf1_{x_i>u}$。由
$$
 u-x_i=p(u'-x_{i+1})+d_i-b_u,\qquad
 c_{i+1,u'}=\mathbf1_{d_i>b_u}+\mathbf1_{d_i=b_u}c_{i,u}
$$
可将所有 $c_{i,u}=1$ 的 $p(u-x_i)$ 循环重排。消去 $d_i=b_u$ 时的非零因子得
$$
 \prod_{i,u:\ d_i>b_u}p(u'-x_{i+1})
 =p^{\sum c_{i,u}}\prod_{i,u:\ c_{i,u}=1,\ d_i\ne b_u}(u-x_i).
$$
$u-x_i$ 恰在 $d_i=b_u$ 时为非单位，故此式中的单位因子由 $\Gamma(u-x_i)$ 移到分数部分时抵消。$x_i=u$ 时不移位。对分母使用两个参数的平方反射公式，(5) 和 (6) 给
$$
 w_k=\omega(2)^{-k}\prod_{i,u}(-p)^{c_{i,u}}
 \frac{\Gamma(\{u-x_i\})\Gamma(x_i)}{\Gamma(u)}.
 \tag{7}
$$
端点 $k=q-1$ 的所有 $x_i=1$，代入给 $w_{q-1}=q^2$。这正好抵消 (4) 的第二项。

### 用 Gauss 和读出有限域约束

所有乘法角色包括平凡角色均延拓为在零处取零。$J(B,A)=\sum_y B(y)A(1-y)$，$g_Q$ 是 $\mathbf F_Q$ 上经绝对迹提升的非平凡加性角色对应的 Gauss 和。对 $A\ne1$，
$$
 J(B,A)=B(-1)J(B,\overline{BA})
       =B(-1)\frac{g_Q(B)g_Q(\overline{BA})}{g_Q(\bar A)} .
$$
第一步取 $y=-v/(1-v)$。第二步分母角色非平凡，故包含 $B=1$ 和 $BA=1$。唯一专门输入是 [Robert 定理 4](https://www.numdam.org/article/RSMUP_2001__105__157_0.pdf#page=13) 的 Gross–Koblitz 公式，也可对照 [Beukers 定理 1.3](https://arxiv.org/pdf/1805.02863#page=2)。对 $Q=p^n$、$(Q-1)y\in\mathbf Z$、$0\le y<1$，取与加性角色相配的 $\pi^{p-1}=-p$，则
$$
 g_Q(\omega_Q^{-(Q-1)y})=-\pi^{(p-1)\sum_{j=0}^{n-1}\{p^jy\}}
                         \prod_{j=0}^{n-1}\Gamma(\{p^jy\}).
$$
这里 $\omega_Q$ 表示 Teichmüller 角色本身。

令 $O$ 遍历乘以 $q$ 在 $\alpha\bmod1$ 上的轨道，$u$ 为一代表，$e=|O|$，$Q=q^e$，$A_O=\omega_Q^{(Q-1)u}$，$B_O=\omega_q^{-k}\circ N_{Q/q}$。对 $k<q-1$，Gauss 商的三个参数依次是 $x_0,\{u-x_0\},u$。当 $j\equiv-i\bmod r$ 时 $\{p^jx_0\}=x_i$，对应上参数遍历 $p^{-i}O$，合并所有轨道后仍为 $\alpha$。每一对的指数差为 $x_i+\{u-x_i\}-u=c_{i,u}$。每个商有一个负号且 $\prod_O B_O(-1)=1$，故若有 $a$ 条轨道，则
$$
 w_k=(-1)^a\omega_q(2)^{-k}\prod_O J(B_O,A_O).
$$
对 $k=0,\ldots,q-2$ 作角色正交，利用 (4) 和已分出的端点，得到
$$
 \operatorname{Tr}(\bar S^r)=(-1)^{a+1}
 \sum_{\prod_O N_{Q/q}(z_O)=1/2}\prod_O A_O(1-z_O).
 \tag{8}
$$

## 4. 第一次迹为零

若 $q\equiv1\bmod4$，写 $\theta$ 为四次角色，$\varphi=\theta^2$。两条轨道各长一，故
$$
 \operatorname{Tr}(\bar S^r)=
 -\sum_{t\ne0}\theta(1-t)\bar\theta(1-1/(2t))
 =-\sum_v\theta(v)\varphi(v^2+1). \tag{9}
$$
确实，令 $v=t(1-t)/(t-1/2)$。给定 $v\ne0$，方程
$t^2+(v-1)t-v/2=0$ 的判别式为 $v^2+1$，根不可能为 $0,1,1/2$。常数项因 $\sum_v\theta(v)=0$ 消失。若 $q=p\equiv5\bmod8$，由 $\theta(-1)=-1$ 直接配对 $v,-v$。

若 $q=p\equiv7\bmod8$，则 (8) 只有一条二循环，故为
$\sum_{N z=1/2}\theta(1-z)$，其中 $\theta$ 是 $\mathbf F_{p^2}$ 上四次角色，$N=N_{p^2/p}$。它在 $\mathbf F_p^\times$ 上平凡，可写成 $\theta(w)=\chi(w/w^p)$，其中 $\chi$ 在 $V=\ker N$ 上阶为 4。写 $\varphi$ 为 $\mathbf F_p$ 上的二次角色，有 $\varphi(Nw)=\chi^2(w/w^p)$。

对 $v\in V$ 取 $w/w^p=v$，对应的 $z$ 形如 $1-aw$，$a\in\mathbf F_p^\times$。方程 $1-a(w+w^p)+a^2Nw=1/2$ 的判别式是 $Nw(v+v^{-1})$，且 $a=0$ 不可能为根。常数项因 $\sum_v\chi(v)=0$ 消失，余下
$$
 \operatorname{Tr}(\bar S)=\sum_{v\in V}\chi^3(v)\varphi(v+v^{-1})=0.
$$
最后一步用 $8\mid p+1$ 得 $\chi(-1)=1$，而 $\varphi(-1)=-1$，再配对 $v,-v$。

## 5. 第二次迹及负号

取 $q=p^2$，因 $8\mid q-1$ 可选八次角色 $\rho^2=\theta$。用
$\sum_{v^2=y}\theta(v)=\rho(y)+\rho^5(y)$，对 (9) 换元 $y=v^2$，再令 $y=-z$ 得
$$
 \operatorname{Tr}(\bar S^2)=
 -\rho(-1)\big(J(\rho,\varphi)+J(\rho^5,\varphi)\big).
 \tag{10}
$$
设 $J=J(\rho,\varphi)\in\mathbf Z[\zeta_8]$。代换 $x\mapsto x^p$ 表明 $J$ 在 $\sigma_p$ 下不变，这里 $\sigma_j(\zeta_8)=\zeta_8^j$。又
$$
 J=\rho(-1)J(\rho,\rho^3)=\rho^3(-1)J(\rho^3,\rho)=J(\rho^3,\varphi),
$$
所以它也在 $\sigma_3$ 下不变。因 $p\equiv5,7\bmod8$，两者生成全群，故 $J$ 为有理整数，$J(\rho^5,\varphi)=J$。非平凡 Gauss 和的复绝对值为 $\sqrt q$，故 $J=\pm p$。

为确定符号，对 $J$ 作四个自同构的平均，$\rho(x)$ 除 $\pm1$ 以外的值都被消去。因此
$$
 J=\sum_{\substack{x\in(\mathbf F_q^\times)^4\\x\ne1}}\rho(x)\varphi(1-x)
 \equiv -1\pmod4 .
$$
理由是 $\rho$ 在四次幂子群上为非平凡二次角色，去掉 $x=1$ 后其和为 $-1$。那些 $\varphi(1-x)=-1$ 的项在 $x\leftrightarrow x^{-1}$ 下两两配对，因 $\varphi(-1/x)=1$ 及 $\rho(x^{-1})=\rho(x)$。可能的固定点 $-1$ 有 $\varphi(2)=1$，故改变符号对总和造成的差是 4 的倍数。

若 $p\equiv5\bmod8$，则 $q\equiv9\bmod16$，$\rho(-1)=-1$ 且 $J=-p$。若 $p\equiv7\bmod8$，则 $q\equiv1\bmod16$，$\rho(-1)=1$ 且 $J=p$。两种情形都有 $\rho(-1)J=p$，故 (10) 为 $-2p$。

至此 $\operatorname{Tr}\bar S=0$ 且 $\operatorname{Tr}(\bar S^2)=-2p$。二维特征多项式为 $T^2+p$，Cayley–Hamilton 给 $S^2g+pg\in DA$。当 $g\in\mathbf Z_p+\mathbf Z_p x$ 时，$Sg\in A^0$ 且 $pg$ 无次数 $\ge2$ 的项。对 $S^2g+pg$ 用第 2 节除法和 (3)，得到 $v_p([x^j]f_g)\ge\inf_{i\ge j+2}(i-v_p(i!))$。若 $g=1$，则 $S1\in pA^0$，对 $S1/p$ 再用一次 (3) 即得 (1) 的第一界。由 $v_p(i!)\le\lfloor(i-1)/(p-1)\rfloor$ 及 $i-\lfloor(i-1)/(p-1)\rfloor$ 单调不减得到第二界。

## 6. 任意截断的端点公式

令 $N\ge1$，$r\ge2$，$A_r(N)=\sum_{k<Np^r}a_k$，$J_N(g)=\sum_{k<N}a_kg(k)$，各求和从零开始。由定义 $J_N(Sg)=J_{pN}(g)$，另外 $J_N(Dg)=-N^2a_N g(N)$ 恰为望远镜求和的末端。对 $S^2 1+p=Df$ 施 $S^{r-2}$，再用第 2 节恒等式，得到
$$
 A_r(N)+p A_{r-2}(N)
 =-p^{2r-4}N^2 a_{Np^{r-2}} f(Np^{r-2}).
 \tag{11}
$$
这里 $W^j f(N)=a_{Np^j}f(Np^j)/a_N$。因 $\phi_0$ 处处为单位，$v_p(a_{Np^j})=v_p(a_N)$，所以 (11) 的估值至少
$$
 2r-1+2v_p(N)+v_p(a_N).
$$
更精确地，(1) 给 $f\in p^3 A^0$、$f(x)-f(0)\in p^4x A^0$，因此
$$
 \frac{A_r(N)+pA_{r-2}(N)}{p^{2r-1}N^2a_{Np^{r-2}}}
 \equiv-\frac{f(0)}{p^3}\pmod{p^{r-1+v_p(N)}}.
$$
例如 $N=1$ 时第一次非零候选位可从 $r=2$ 读出，因 $a_{p^{r-2}}/a_1\equiv1\bmod p$ 有
$$
 A_r(1)+pA_{r-2}(1)\equiv
 p^{2r-4}\big(A_2(1)+p\big)\pmod{p^{2r}}.
$$

本推导只涉及给定的二阶算子及其 $2^{-k}$ 加权系数，尚未证明一般参数或其他中心截断的同样界。未作优先权检索。

## 7. 有限核对

按 $a_0=1$、$a_k/a_{k-1}=(4k-3)(4k-1)/(32k^2)$，将各因子的 $p$ 次幂单独记录后对单位部分作模 $p^{2h+3}$ 的递推。以下 $h$ 为实测末层，最右一列在 $2\le r\le h$ 内逐层相同。

| $p$ | $h$ | $(A_r(1)+pA_{r-2}(1))/p^{2r-1}\bmod p$ |
|---:|---:|---:|
| 5 | 6 | 2 |
| 7 | 5 | 2 |
| 13 | 4 | 11 |
| 23 | 3 | 12 |
| 29 | 3 | 24 |
| 31 | 3 | 11 |

表中首位都非零。结合第 6 节，这六个素数取 $N=1$ 时所有 $r\ge2$ 的估值均为 $2r-1$。这里只需有限核对 $r=2$，也可直接用 $a_k=\binom{2k}{k}\binom{4k}{2k}/128^k$ 对 $k<p^2$ 求和。
