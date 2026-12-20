# The diagonal in orders between $4P$ and $6P$

Let $P=3^t$ with $t\ge2$, $Q=3P$, $1\le b<P$, $e=Q-b$, $g=e-1$. Work in retained order $2e$. Use the notation of the [reflected flag](reflected-flag.md) for $U,v_j,N_j,\tau_i,D$ and $B$. Let $m$ be the nullity of the first low square and assume $m>0$. Put $j_0=e-3m$, the first missing pivot by filtered-reflection.md of the short-interval notes.

**Proposition.** Suppose $\tau_i$ is constant on each parity for $0\le i<g$ with $i\equiv g\bmod3$. Then $\tau_i$ is constant on each parity for all $0\le i<g$. For $j_0\le i<g$ with $i\not\equiv g\bmod3$ there exists $j\le b-1$ with $v_j(i)\ne0$.

## 1. Available rows and columns

The first kernel recursion (1) of hankel.md in the short-interval notes gives $m=\nu_0(b)$, since the largest power of three through $2e-1$ is $Q$. Hence $b\ge2$ and $m\le b/3$. To see the latter bound, for any integer $a>0$ choose the largest power of three $L\le2a-1$. If $a\ge L$ then $a\le(3L-1)/2$ and $\nu_0(a)=a-L\le a/3$. If $a<L$ use induction at $L-a<a$. Thus $j_0\ge Q-2b>P$.

For $0\le j<j_0$, the first kernel forces $N_j=0$. In the digit formula of §1 of the reflected flag, the total number of upper parameters is now $2e$. With $u_j=v_j/2$ it gives
$$
     u_j(i)=[i\equiv j\bmod2]\,[X^i]
          \left(\frac{1+X}{1-X}\right)^e (1+X)^j,\qquad i<g .
$$
Equation (3) of second.md, triangular change to shifted inputs and projection to the parity of $j$ yield
$$
       (D-\tau_j)u_j\in\operatorname{span}\{u_l:l<j,\ l\equiv j\bmod2\}
                                 \qquad(0\le j<j_0).                     \tag{1}
$$

## 2. Parity

Apply §§2–4 of short-parity.md in the short-interval notes, replacing its parameter $b$ by $e$, its $P$ by $Q$ and its $\eta$ by $P$. Its formula on rows $i<g$ agrees with the series just given, since $g<Q$. Its diagonal hypothesis (3) is assumed here, and its equation (2) is (1). We check that the links used there work with the new bounds.

1. For $2\le i<j_0$, $i\not\equiv g\bmod3$, the predecessor calculation in §2 there uses only the series through degree $i<Q$ and $g\equiv e-1\bmod3$. Thus if $u_j(i)=0$ for all $j<i$ then $e\equiv0$ or $-1\bmod 3L$ where $L\le i<3L$ is a power of three.
2. When $e=3a\pm1$, the corresponding $2a\pm1$ lies strictly between $P$ and $2P$, because $2P<e\le3P-2$. Thus $r=3^{v_3(2a\pm1)}\le P/3$. In §3 there the links to the anchored class use row $3r$ of $u_1$ for the plus sign and row $3r+1$ of $u_0$ for the minus sign. Both rows are available.
3. When $e\equiv-1\bmod3$, $3^{v_3(e+1)}=3^{v_3(b-1)}\le P/3$. When $3\mid e$, $3^{v_3(e)}=3^{v_3(b)}\le P/3$. For either such power $H$, rows through $2H$ and columns through $\max(H+1,5)$ are available. The two-block links and the separate $H=3$ check of §3 there apply. In particular every no-predecessor exception in item 1 is covered, as it has $i<H$.

Thus §4 there gives $\tau_i=\tau_{i\bmod2}$ for $i<j_0$. Each column $u_j$ for $j<j_0$ is killed by $D-\tau_{j\bmod2}$, since (1) and induction give that its square kills the column, and $D$ is diagonal.

## 3. Visibility

For $j_0\le i<g$, $i\not\equiv g\bmod3$, take $j=b-1$ or $b-2$ to have the parity of $i$. Since $i<Q$ we have
$$
                 u_j(i)=[X^i]\frac{(1-X)^b}{(1+X)^{b-j}} .
$$
The principal part calculation of §4 of the reflected flag applies, as $i>j$. It gives $2^b(-1)^i$ or $2^b(-1)^i(i+1-b/2)$ respectively. Both are nonzero by the residue condition. This proves visibility and hence parity on the remaining rows.

See the [upper flag check](check_upper_flag.py) and [output](check_upper_flag.txt) for a direct calculation. This check forms the translate columns by binomial expansion and compares their actual missing pivots with the Hankel recursion before examining diagonal constraints.
