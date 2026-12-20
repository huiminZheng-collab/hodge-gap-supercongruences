# 光滑纤维中全乘子同余的有限判据

本地附录，供交叉核验。沿用[光滑稿](../smooth.md)第 1–3 节记号，固定 $\tau=-1$，奇素数 $p$，$F(p)$ 为单位。只用数位转移和降次，以下不依赖几何比较。范围还容许仅在撇号下稳定的上参数多重集。若这种放宽使得 $\sum a_j\ne d/2$，无需使用该稿的行列式等式。

## 1. 判据

记 $\mathcal T=\mathbf Z_p\langle x\rangle$，$D=D_{-1}$，$\Pi=\Pi_{-1}$，$\Delta=\Delta_{-1}$，令 $L=\bigoplus_{j=0}^{d-1}\mathbf Z_p x^j$，$B=\Pi U|_L$。所需的代数输入是

$$
 \Pi U=B\Pi,\qquad UD=p^d D S,\qquad
 \Delta U(\mathcal T)\subseteq p^d\mathcal T,\qquad
 S f(x)=\phi_0(px)f(px).
$$

$B$ 的每行 $j$ 都被 $p^j$ 整除，模 $p$ 的第零行首元为 $F(p)$，因此 $B$ 有唯一单位根 $\mu\in\mathbf Z_p^\times$，重数一。置

$$
 G_s=U^{s-1}(U-\mu)1,\qquad
 g=\Pi G_1=(B-\mu)1\in L.
$$

记 $Q(X)=X^n+q_1 X^{n-1}+\cdots+q_n$ 为在 $\mathbf Q_p$ 上使得 $Q(B)g=0$ 的最小次数首一多项式。若 $g=0$，取 $Q=1,\ n=0$。Cayley–Hamilton 给出 $Q$ 整且 $n\le d-1$，因为 $\det(X-B)/(X-\mu)$ 已可消去 $g$。

固定整数 $1\le r<d$，令

$$
 L_* = n+\max\left(1,\left\lceil\frac{rn}{d-r}\right\rceil\right)-1.
$$

**命题。** 对所有 $N,s\ge1$ 都成立的

$$
 F(Np^s)-\mu F(Np^{s-1})\in p^{rs}\mathbf Z_p
$$

等价于下列两个条件同时成立。

1. $v_p(q_i)\ge ri$ 对所有 $i=1,\ldots,n$ 成立，等价地，$Q$ 的每个根的赋值均不低于 $r$，零根的赋值取无穷。
2. 对每个 $s=1,\ldots,L_*$，有 $A_j G_s(j)\in p^{rs}\mathbf Z_p$ 对所有 $0\le j<p^{rs}$ 成立。第 3 节将此区间缩减为每层最多 $rs$ 个指定下标。

这里是给定精确 $Q$ 后的有限判据。确定 $Q$ 的次数、识别精确为零的特征方向一般仍需理论输入。固定精度计算 $B$ 或前若干层并不能无条件证明这些精确消失。

## 2. 证明

由数位分块，命题左侧的差等于 $\sum_{j<N}(-1)^j A_jG_s(j)$，故检验所有 $N$ 等价于检验每个非负整数 $j$ 的加权值。取 $J=rs$，$j_0=[j]_{p^J}$。对 $G_s\in\mathcal T$ 有 $G_s(j)\equiv G_s(j_0)\bmod p^J$。又逐级计数给出

$$
 v_p(A_j)=\sum_{a\in\alpha}\sum_{h\ge1}
 {\bf1}\big\{[j]_{p^h}>[-a]_{p^h}\big\}\ \ge\ v_p(A_{j_0}).
$$

事实上 $h\le J$ 的低位相同，$h>J$ 时 $[j]_{p^h}\ge j_0$。这就证明条件 2 在各指定层的完整性。

置 $E=Q(U)G_1$。由 $\Pi E=0$，且 $\Delta 1=0$，$\Delta U$ 的值全在 $p^d\mathcal T$ 内，得到 $E\in p^d D\mathcal T$。因此

$$
 G_{s+n}+\sum_{i=1}^n q_i G_{s+n-i}
 =U^{s-1} E\in p^{ds}D\mathcal T,\qquad s\ge1. \tag{A}
$$

若两条件成立，则在 $s\ge L_*+1-n$ 时有 $ds\ge r(s+n)$。于每个 $j$ 处求值并乘 $A_j$，(A) 右边有足够精度，左边其余项由条件 1 逐项达到所需精度。自第 $L_*+1$ 层归纳即得充分性，包括 $n=0$ 时无初始条件的情形。

反之，假设全乘子、全层均成立且 $n>0$。写 $W(t)=t^nQ(1/t)$。由 (A) 得到

$$
 H(t)=W(t)\sum_{s\ge1}G_s t^{s-1}
 =H_{<n}(t)+t^n\sum_{s\ge1}(U^{s-1} E)t^{s-1},
$$

这里 $H_{<n}$ 为前 $n$ 项。右端在 $|t|_p<p^d$ 内取值于 $\mathcal T\otimes\mathbf C_p$ 的完备化并收敛。若 $Q$ 有非零根 $\lambda$ 满足 $v_p(\lambda)<r$，取 $t_0=\lambda^{-1}$。在每个非负整数 $j$ 处，左边标量级数 $\sum G_s(j)t_0^{s-1}$ 均收敛，因为 $A_j$ 固定非零且 $A_jG_s(j)\in p^{rs}\mathbf Z_p$。于是 $H(t_0)$ 在所有 $j$ 处为零。它属于 $\mathbf C_p\langle x\rangle$，沿 $j=p^k$ 向零逼近可知恒为零。

另一方面，$\Pi H(t)=\Pi H_{<n}(t)$，其值是独立向量 $g,Bg,\ldots,B^{n-1}g$ 的组合，末向量系数恰为 $t^{n-1}$。在 $t_0$ 处不可能为零。矛盾排除了所有低斜率根。根的条件与系数条件等价，因为 $p^{-rn}Q(p^rX)$ 是首一多项式，它的根全整当且仅当系数全整。这证明必要性。

## 3. 每层至多 $rs$ 个乘子差就够

取 $J=rs$，$G_s$ 的第 $i$ 次系数在 $p^i\mathbf Z_p$，因为 $U$ 的逐行估计及 $\mu$ 的整性，故模 $p^J$ 可以截成次数 $<J$ 的多项式 $f$。在 $0,\ldots,p^J-1$ 中依次选择 $j_0,\ldots,j_{J-1}$，使第 $a$ 步选择的 $j_a$ 极小化

$$
 v_p(A_j)+\sum_{b<a}v_p(j-j_b).
$$

此前指标处代价为无穷，故所有选点互异。以 $P_a(x)=\prod_{b<a}(x-j_b)$ 展开 $f=\sum c_a P_a$，$c_a\in\mathbf Z_p$ 因 $P_a$ 首一。若选点处 $A_{j_a} f(j_a)$ 均被 $p^J$ 整除，则归纳到第 $a$ 步时，先前各 $A_j c_b P_b(j)$ 已对所有 $j$ 达标，后续项在 $j_a$ 处为零。因此 $A_{j_a}c_a P_a(j_a)$ 达标，极小性使其在所有 $j$ 处达标。命题条件 2 即得。这是加权的 Newton 插值，选点仅依赖 $\alpha,p,J$。

实际选点也不必遍历 $p^J$ 个数。把已选指标按从低到高的数位分组。对每个仍有已选指标匹配的低位前缀，列出它的已占下一位并继续分组。未占下一位只需保留值最小者作为一个候选，并把更高位全置零。因为差的赋值已经由首次不匹配的位置确定，此后最小补全使上式所有阈值计数均最小。初始空前缀也这样处理，首个所选点为零。第 $a$ 步至多检查 $1+aJ$ 个候选。
