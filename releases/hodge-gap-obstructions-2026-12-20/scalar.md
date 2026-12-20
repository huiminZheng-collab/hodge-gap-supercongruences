# 一般目标斜率的单标量检验

本节补充[首败定理](spectral/FIRST-FAILURE.md)第 2–3 节。一个易错之处是混淆了两个运算。除法必须保留原多项式及其所有重数。检测**余式本身为零**时则可更换取范数所用的多项式。这样即使原来的有限代数含幂零元，也可用一个标量检测所有无限精度的条件。标量不是唯一的，且对一般斜率不必由它的赋值唯一确定首败层。

## 1　结论

取奇素数 $p$，有理上参数多重集 $\alpha\subset(0,1)\cap\mathbf Z_p$ 在 $a\mapsto(a+[-a]_p)/p$ 下稳定。下参数全为 $1$，$\tau=\pm1$。令

$$
 F_s=\sum_{k<p^s}\tau^k\prod_{a\in\alpha}\frac{(a)_k}{k!},
 \qquad F_1\in\mathbf Z_p^\times,\qquad
 \sum_{s\ge0}F_sT^s=\frac{B(T)}{(1-\mu T)C(T)}.
$$

$B,C,\mu$ 用首败稿第 1 节的数位算子行列式定义。特别地 $B(0)=C(0)=1$，$v_p(B_i),v_p(C_i)\ge h_i=i(i+1)/2$。给定正整数 $r$，置

$$
 l=\max_{i\ge0}\{ri-v_p(B_i)\},\quad
 B^\circ(t)=p^l B(t/p^r),\qquad C^\circ(t)=p^l C(t/p^r).
$$

$l$ 的确定只需 $i\le2r-2$。先作以下有限检验

$$
             v_p(C_i)\ge ri-l\qquad(1\le i\le2r-2). \tag{I}
$$

若有一条失败，全层断言即假。以下假设 (I) 成立，于是 $C^\circ$ 整。写形式 Weierstrass 分解 $B^\circ=W U_0$，其中 $U_0$ 是整形式幂级数单位，$W$ 首一，$W\bmod p=t^m$，$m$ 是 $B^\circ\bmod p$ 的最低非零次数，$m\le 2r-2$。若 $l=0$，则 $m=0$，此时无需额外检验。否则令

$$
 \eta(t)=\operatorname{rem}_{W}(C^\circ)\in\mathbf Z_p[t]_{<m},\qquad
 E(t)=\begin{cases}W(t)&l=1,\\W(t)+p&l>1,\end{cases}
 \qquad \boxed{\mathcal D_r=\operatorname{Res}_t(E(t),\eta(t)).} \tag{II}
$$

**定理。** 在 (I) 通过且 $l>0$ 时，所需的全部精确条件归结为

$$
 \left(\forall s\ge1,\quad v_p(F_s/F_{s-1}-\mu)\ge rs\right)
 \quad\Longleftrightarrow\quad \mathcal D_r=0.
$$

若希望得到不另列 (I) 的函数，可在 (I) 失败时返回 $1$，在 (I) 通过且 $l=0$ 时返回 $0$。对 $r=2$ 总有 $l\le1$，且 $l=1$ 时 (I) 自动成立，无需变形。对 $r>2$，(I) 和 (II) 在概念上有不同作用，分别控制有界的精度亏损和必须精确消失的余式。这里的“单标量”指一个 $p$ 进等式，求它仍可需要 $m$ 个余式系数，也没有把精确判零化成一次固定精度的数值检验。

**证明。** 反演一个常数项为 1 的形式级数保持整性。因此目标等价于 $C^\circ/B^\circ$ 整，必要条件含 $C^\circ$ 整，这恰为 (I)。其余条件就是 $C^\circ$ 属于 $\mathbf Z_p[[t]]$ 中的主理想 $(W)$，即 $\eta=0$。因 $v_p(W(0))=l$，两种情形的 $E$ 都是 Eisenstein 多项式。取其根 $\pi$，则 $\mathbf Q_p(\pi)$ 是 $m$ 次全分歧扩张。$\deg\eta<m$，故 $\eta(\pi)=0$ 当且仅当 $\eta=0$，其域范数正是 (II)。证明也给出

$$
 N:=v_p(\mathcal D_r)=\min_{0\le i<m}\{m v_p(\eta_i)+i\}. \tag{III}
$$

事实上 $v_p(\pi)=1/m$，不同非零项的赋值模 $1$ 两两不同，无法抵消。若直接用 $E$ 代替 $W$ 求余，会改变要检验的理想。若直接取 $C^\circ(\pi)$，其中来自商的 $W(\pi)$ 在变形后一般不为零。

## 2　首败层的界

仍设 (I) 通过且 $l>0$，令 $\mathcal R=\mathbf Z_p[t]/W$。若 $\eta\ne0$，首败层为 $q=\max\{a:\eta\in t^a\mathcal R\}$。有

$$
 \left\lfloor\frac{N}{m(l-1)+1}\right\rfloor\le q\le N . \tag{IV}
$$

当 $m=1$ 时 $q=\lfloor N/l\rfloor$，当 $l=1$ 时 $q=N$。一般情况下，对 $0\le a\le N$ 检验 $t^{-a}\eta$ 在原商的幂基下是否整，即可二分求得准确首败层。若 (I) 未通过，须按首败稿定理 1 先截断 $C^\circ$ 并与首项不整的位置取最小值。

**证明。** 将 (III) 的最小值公式用在 $\mathcal R[1/p]$ 中次数 $<m$ 的标准代表元上，记其为 $w$。以 $W$ 降次时 $t^m$ 被替换为权重至少 $m$ 的项，故 $w(xy)\ge w(x)+w(y)$。$w(x)\ge0$ 恰表示 $x\in\mathcal R$。乘 $t$ 至少增重 1。由

$$
 t^{-1}=-(t^{m-1}+W_{m-1}t^{m-2}+\cdots+W_1)/W_0
$$

（$m=1$ 时分子为 1），乘 $t^{-1}$ 至多减重 $m(l-1)+1$。正反两个方向即得 (IV)。一次情形中 $t$ 生成 $(p^l)$，故给出等式。

## 3　零因子的压力测试

取首败稿末尾的合成算子，$p=5,r=3$。它给

$$
 W=(t-p)^2,\qquad C^\circ=(p^2-pt)(1-t),\qquad
 \eta=p(p-1)(t-p).
$$

原环中 $\eta$ 非零但平方为零，原范数会误判。$E=(t-p)^2+p$ 时
$\mathcal D_3=p^3(p-1)^2=2000$，赋值 3。直接在原环可见 $\eta\in t\mathcal R$ 而 $\eta\notin t^2\mathcal R$，故 $q=1$。例如令 $\epsilon=t-p$，有 $t^{-a}\eta=p^{1-a}(p-1)\epsilon$。这个例子也说明变形范数的赋值和首败层是不同的量。它只是线性代数检验，没有宣称来自超几何参数。

[计算程序](spectral/deformed.py)和[结果](spectral/deformed.txt)按原多项式求余后比较两种范数。对于实际超几何数据，判据描述给定目标 $r$ 下的解析同余。把目标与几何上的霍奇间隙等同，仍需单独的几何论证。

## 4　较紧的界

在 $m,l\ge2$ 时，脚本还检查了

$$
 \max\left(0,\left\lfloor\frac{N-1}{m(l-1)}\right\rfloor\right)
 \ \le q \le\ \left\lfloor\frac{(N+1)(m-1)}m\right\rfloor . \tag{V}
$$

置 $a=m(l-1)$。用 $W(t)=0$ 正反向归纳，对 $k\ge1$ 有

$$
 w(t^k)\ge f(k):=k+\left\lfloor\frac{k-1}{m-1}\right\rfloor,\qquad
 w(t^{-k})\ge-ak-1.
$$

第一式在 $k<m$ 显然。对 $k\ge m$，用 $t^k=-\sum_{i<m}W_i t^{k-m+i}$，其中 $i\ge1$ 的项权重至少为 $m+f(k-m+1)=f(k)$。常数系数项在 $k=m$ 时有权重 $ml\ge m+1$，在 $k>m$ 时有 $ml+f(k-m)\ge f(k)$，因两个取整值相差至多二。第二式用 $W_0t^{-k}=-\sum_{i=1}^m W_i t^{i-k}$，其中 $W_m=1$。除以 $W_0$ 后 $i<m$ 的项系数最多损失 $a$，$i=m$ 的项最多损失 $ml\le am$，故 $i<k$ 的项由归纳成立。若 $i\ge k$，则 $w(t^{i-k})=i-k$，最后一项的界为 $-a-k\ge-ak-1$，其他项至少为 $-a$。这证明两式。用 $w(t^{-k}\eta)\ge N-ak-1$ 和 $N\ge f(q)$（$q\ge1$）即得 (V)。

实际超几何数据也会出现数值上很大的差别。例如 $p=5,\tau=1,\alpha=(1/3,2/3,1/2,1/2,1/2,1/2),r=3$，在归一化后精度 $5^{14}$ 下，原结式为零模 $5^{14}$，变形结式的赋值为 7，实际首败层为 1。前一个数值本身无法证明精确为零。[低权线稿第 1–2 节](geometric.md)用无穷远留数进一步证明了原结式的精确消失。这里也没有假设该参数的几何间隙为 3。
