# 附录　反演在范数一环面上的扭曲迹

本文独立核对 parity.md 主文的 (7) 在 Frobenius 作用下的迹。使用该文第 1–2 节及几何稿关于 $H_c^w$ 集中性的结论。下文公式编号仅限本附录，$\mathcal T,V_0$ 同主文。

## A　普通迹与扭曲迹的解析公式

固定 $q=p^f$。取 $\omega$ 为 Teichmüller 特征（零点取零），$\varphi$ 为 $\mathbf F_q$ 的二次特征，$C=\{x\in\mathbf F_{q^2}^\times:x^{q+1}=1\}$。记

$$
 B_k=\sum_{x\in\mathbf F_q^\times}\omega(x)^{-k}\varphi(1-x),\qquad
 Z_l=\sum_{x\in C}\omega(x)^l\omega(1-x)^{(q-1)/2}.
$$

本节的 $B_k$ 只在迹公式中表示 Jacobi 和。我们证明

$$
 \boxed{\operatorname{Tr}L^f=-\frac1{q-1}\sum_{k=0}^{q-2}B_k^d,\qquad
 \operatorname{Tr}(JL^f)=\frac1{q+1}\sum_{l=0}^q Z_l^d.}       \tag{7}
$$

**迹拆分。** 在通常 Tate 空间上，$\Delta U^f$ 由第 2 节的对数损失界和行衰减得到有限秩逼近。具体地先截 $U^f$ 高次数行，作降次后误差范数仍趋零。$\Pi U^f$ 同理。因而可取迹、逐有限秩近似作循环换位。$U^f=\Pi U^f+\mathcal T\Delta U^f$，首项的迹等于 $\operatorname{Tr}L^f$，第二项用 (4) 得 $\operatorname{Tr}V_0^f$。插入 $J$ 后第二项变为 $-\operatorname{Tr}(V_0^f K)$。对整解析权 $a(z)$，加权代入 $g\mapsto a(z)g(A+Bz)$，$|A|\le1, |B|<1$，在此处权都过收敛。其迹为 $a(A/(1-B))/(1-B)$，对权的单项式逐项用二项式求和即得。令 $U^fg(z)=\sum_{k<q}w_k(z)g(qz+k)$，其中 $w_k(m)=a_{qm+k}/a_m$，$V_0^f g=q^dw_0(z)g(qz)$。所以

$$
 \operatorname{Tr}L^f=\frac{\sum_{k<q} w_k(-k/(q-1))-q^d}{1-q},
$$
$$
 \operatorname{Tr}(JL^f)=
 \frac{\sum_{k<q}w_k(-(k+1/2)/(q+1))+q^d w_0(1/(2(q+1)))}{1+q}.       \tag{8}
$$

这两个式子的边界项符号相反。

**Gauss 和。** 取 $G_Q(\chi)$ 为 $\mathbf F_Q$ 上配以同一首域加性特征经迹拉回的 Gauss 和。用

$$
 B_k=\omega^{-k}(-1)\frac{G_q(\omega^{-k})G_q(\omega^k\varphi)}
                                  {G_q(\varphi)}
$$

（代 $x=-t/(1-t)$，包括平凡字符）。对 $Z_l$，取非零 $\zeta\in\mathbf F_{q^2}$ 满足 $\zeta^q=-\zeta$。把 $x=t^{q-1}$ 且 $\chi=\omega^{(l-1/2)(q-1)}$，则 $\chi|_{\mathbf F_q^\times}=\varphi$。对 $x\ne1$，存在唯一代表使 $t-t^q=\zeta$，即 $\operatorname{Tr}(t/\zeta)=1$。由此

$$
 Z_l=\omega(\zeta)^{(q-1)/2}\sum_{t-t^q=\zeta}\chi(t)
 =(-1)^l\,\frac{G_{q^2}(\chi)}{G_q(\varphi)} .                       \tag{9}
$$

确实，在 $G_{q^2}$ 中按迹分类，迹零处之和为零，非零迹处提取 $\varphi$，剩余因子为 $\omega(\zeta)^{l(q-1)}=(-1)^l$。

对 $0<u<1$、$u\ne1/2$ 记

$$
 D(u)=p^{[u>1/2]}\,
       \frac{\Gamma_p(\{1/2-u\})}{\Gamma_p(1/2)\Gamma_p(1-u)}.
$$

由 [Gross–Koblitz 公式，Beukers 定理 1.3](https://arxiv.org/pdf/1805.02863#page=2) 和 Morita 反射式，

$$
 B_k^d=\prod_{j=0}^{f-1} D(\{p^j\theta\})^d,\quad
       \theta=k/(q-1),\quad 0<k<q-1,\quad \theta\ne1/2;
$$
$$
 Z_{-k}^d=\prod_{j=0}^{f-1}D(\{p^j\theta\})^d,\quad
       \theta=(k+1/2)/(q+1),\quad 0\le k\le q.                 \tag{10}
$$

在第二式 $\omega$ 的负指数除以 $q^2-1$ 即 $\theta$，且 $q\theta\equiv1/2-\theta\bmod1$。故 $2f$ 项中相隔 $f$ 的两项小数部分为 $u,\{1/2-u\}$，减去分母的 $1/2$ 后恰给 $[u>1/2]$。所有符号经偶数次方消失，特别地 $(-p)^d=p^d$。第二式的奇数分子保证各小数部分均不为 0 或 $1/2$。

**数位权。** 对 (8) 的 $k<q$，写 $k=\sum_{i=0}^{f-1}b_i p^i$，$x_f=\theta,\ x_i=px_{i+1}-b_i$。普通迹取 $x_0=\theta$，扭曲迹取 $x_0=1/2-\theta$。则

$$
 w_k(-\theta)=
 \left(\prod_{i=0}^{f-1}R(-x_i)
            \prod_{b_i>n} p(1/2-x_{i+1})\right)^d .            \tag{11}
$$

先略去普通迹的三个例外指数 $0,(q-1)/2,q-1$。其余各 $x_i$ 在 $(-1/2,1)$，不会等于 $0,1/2$。置 $c_i=[x_i>1/2]$，$\langle a\rangle=a$ 若 $a$ 是单位，否则为 1。由 $c_{i+1}=[b_i>n]+[b_i=n]c_i$，有

$$
 \prod_{b_i>n}p(1/2-x_{i+1})
 =\prod_{i=0}^{f-1}\big(p\langle1/2-x_i\rangle\big)^{c_i}
       \cdot\begin{cases}
       p(1/2-\theta)&\text{扭曲且 }\theta>1/2,\\
       1&\text{其他情形}.
       \end{cases}                                             \tag{12}
$$

把左边先补成所有 $c_{i+1}=1$ 的乘积再除去 $b_i=n,c_i=1$ 的项即可。仅在 $b_i=n$ 时 $1/2-x_i$ 为非单位，此时 $1/2-x_i=p(1/2-x_{i+1})$。

对 $x_i>0$，(12) 的逐项因子正好把 $R(-x_i)$ 变成 $D(x_i)$，差一个符号。对 $x_i<0$，还需要因子 $p\langle-x_i\rangle$，因为 $\{x_i\}=1+x_i$。负数只在扭曲且 $\theta>1/2$ 时出现。设首个非零数位在 $a$，则恰有 $x_0,\ldots,x_a<0$，且 $x_i=x_0/p^i$ 至 $a$，只有 $x_a$ 为单位。这些附加因子的积为 $-p x_0$，正好由 (12) 的端点补足，符号无碍。最后 $\{x_i\}=\{p^{f-i}\theta\}$，而对扭曲迹，$D(\{q\theta\})^d=D(\theta)^d$，由 $D$ 的表达式和反射即可见。于是 (11) 就是 (10) 的相应项。

普通迹三个例外词 $0,(q-1)/2,q-1$ 在 (11) 中分别为 $1,1,q^d$，前二等于平凡、二次字符的 Jacobi 和的偶次幂，最后一项与 (8) 抵消。扭曲迹尚有 $k=q$。置 $u=1/(2(q+1))$，$\theta=1-u$。式 (10) 右边为

$$
 q^d\prod_{j=0}^{f-1}
 \left(\frac{\Gamma_p(1/2+p^ju)}
            {\Gamma_p(1/2)\Gamma_p(p^ju)}\right)^d
       =q^d\prod_{j=1}^{f}R(p^j u)^d=q^d w_0(u).
$$

对 $j\ge1$ 使用非单位步比；$j=0$ 的因子用 $p^fu=1/2-u$ 和反射式移至 $j=f$。这正是 (8) 的附加项。(7) 证毕。

## B　扭曲迹所对应的几何对象

在 $V$ 上施用 Grothendieck 迹公式。普通 Frobenius 的交错迹为 $\sum_{\prod x_i=1}\prod\varphi(1-x_i)$，即 $\sum B_k^d/(q-1)$。对于几何反演与 Frobenius 的合成，固定的基点满足 $x_i\in C$，其上双覆盖的反变迹为

$$
 \left(\prod_i(1-x_i)\right)^{(q-1)/2}
     =\prod_i\omega(1-x_i)^{(q-1)/2}.
$$

左边在 $\mathbf F_q$ 中取值 $\pm1$，右边是该值的特征零提升。确实乘积被 $q$ 次幂保持。$x_i=1$ 可按零处理。按 $C$ 上的字符求和，得 $\sum_l Z_l^d/(q+1)$。也可先按反演作二次下降，再对下降的模型用普通迹公式。因 $w$ 奇，若紧支撑反变上同调只在 $w$ 次，(7) 就识别了 $L$ 与 Frobenius、$J$ 与 $-I^*$ 的两支幂迹。集中性也可不依赖几何稿的 Frobenius 比较。几何稿 §2 在特征零计算普通上同调只在中间度，取对偶并用其 §§4–5 的相对正规交叉紧化特化即可传至所有奇特征。
