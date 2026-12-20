# Separating a single parity on the short interval

Over $\mathbf F_3$ let $A=3^k$ with $k\ge2$ and $A/3<b<A$. Take $a\in\ker K_b$, where
$$
 K_b(i,j)=[i+j\text{ even}]\,(i+j+2)\binom{i+j}i,\qquad 0\le i,j<b .
$$
For $1\le\delta<A$ define
$$
        F(\delta)=\sum_{\substack{j<b\\ j\equiv\delta\ (2)}}a_j\binom{\delta-1}j.
$$
Each argument gives only one parity. Use layers $q=v_3(\delta)$, $0\le q<k$.

**Proposition.** Suppose $F$ vanishes at layer zero. For $1\le q<k$ put $Q=3^q$. Whenever $F$ vanishes at all lower layers, suppose that on each parity of $d$ we have
$$
 F(Qd)=c\,\binom ds/d
         \quad(1\le d<A/Q,\ 3\nmid d),\qquad 0\le s<A/Q,              \tag{1}
$$
with $c,s$ fixed on the given parity and layer. If $c\ne0$, also assume
$$
             a_m=0\quad (m<b,\ m<Q(s-1)) .                             \tag{2}
$$
Then $a=0$.

## 1. A support lemma for Pascal matrices

For $L=3^l$ let $T=(\binom ij)_{0\le i,j<L}$, $E=(T+T^2)/2$ and $O=(T-T^2)/2$. These keep the even and odd differences of indices respectively. Binomial convolution gives $T^3=I$, hence
$$
       O^3=0,\qquad E=I-O^2,\qquad E^{-1}=I+O^2,\qquad OE=O.
$$
Write $C_L(i,j)=[i+j\text{ even}]\binom{i+j}i$. Then $C_L=R E$ for signed reversal $R_{i,L-1-i}=(-1)^i$, by expanding $(1+X)^L=1+X^L$ as in nullity.md of the second-digit notes.

Let $L=3B\ge3$. A vector supported before index $2B$ and killed by $O$ is zero. Indeed it is fixed by $T$ since $T$ is invertible. Reverse the coefficients into $f(z)=\sum_{i<L} v_i z^{L-1-i}$. Translation $f(z-1)$ gives $Tv$ in these coordinates, since
$$
        (-1)^{j-i}\binom{L-1-i}{j-i}=\binom ji \quad(i\le j<L)
$$
in the field. A fixed polynomial with this support is divisible by $z^B$, and hence by $(z^3-z)^B$, of degree $L$. This proves the assertion.

Suppose $u$ is supported before index $a_0$, $E u$ before index $a_1$, with $0\le a_i\le L$ and $a_0+a_1\le L+1$. If $Ou=0$ then $u=0$ since $Eu=u$ and $\min(a_0,a_1)\le2B$. Suppose instead that $u$ vanishes at indices below $j$ and
$$
                   Ou=c\,Oe_j\ne0 .
$$
Then either $j=0$ with $\{a_0,a_1\}=\{1,L\}$, or $j=1$ with $\{a_0,a_1\}=\{2,L-1\}$.

Indeed both $u,Eu$ vanish before $j$ by triangularity, so $j<\min(a_0,a_1)\le2B$. The one with shorter support bound, denoted $w$, satisfies $O(w-ce_j)=0$, and hence $w=ce_j$. The other vector is $c E^{\pm1}e_j$, nonzero at $j$ and at all later indices $i$ of matching parity with $\binom ij\ne0$. This uses $E^{-1}=2I-E$. For even $j$ take $i=L-1$, forcing the claimed bounds and $j=0$. For odd $j$ put $D=3^{v_3(j+1)}$. The index $i=L-1-D$ dominates $j$ digit by digit, so the longer support bound is at least $L-D$. The shorter is at least $j+1$, hence $j\le D$. Since $j+1$ is an even multiple of $D$, this gives $D=j=1$ and both bounds are forced.


## 2. The two residue classes

At the start of layer $q$ suppose that $a$ is supported on $m=Q(u+1)-1$, $Q=3^q$. This holds initially with $q=0$. Write
$$
      A/Q=3L,\qquad h=\lceil b/Q\rceil,\quad h_0=\lfloor b/Q\rfloor .
$$
Fix parity $p$. On that parity put $v_u=a_{Q(u+1)-1}$ for $0\le u<h_0$, padding by zeros, and set all entries of the other parity to zero. The parity of $m$ is the parity of $u$. The digit identity
$$
 (1+X)^{Qd-1}=(1+X)^{Q-1}(1+X^Q)^{d-1}
$$
gives $F(Qd)=\sum v_u\binom{d-1}u$ for $d\equiv p\bmod2$.

Write $U_i=v_{3i}, V_i=v_{3i+1}$, $0\le i<L$. For $d=3r+1$ the values on $r$ of parity opposite to $p$ are the entries of $OU$. For $d=3r+2$ the values on $r$ of parity $p$ are the entries of $EU+OV$. In each case $0\le r<L$ and the other entries of the indicated vector are zero by parity. This uses the same digit identity at exponent three.

At $q\ge1$ one has $C_h v=0$ on the first $h$ indices, using the leading square of the infinite matrix $C$. In fact rows $Qr$ of $K_b$ give this identity since $Qr+m+2\equiv1$ and $\binom{Qr+m}{Qr}=\binom{r+u}r$ in the field. Each parity separates. For $L=1$ this proves $v=0$ since $C_h$ is invertible for $h\le3$. Otherwise $L\ge3$.

At $q\ge1$, rows $3r+2$ of $C_h v=0$ give $(C_L U)_r=0$ for $r<\lfloor h/3\rfloor$. Then if $U=0$, rows $3r+1$ give $(C_L V)_r=0$ for $r<\lfloor(h+1)/3\rfloor$. These assertions follow from carries in the last digit. The last two conclusions also hold at $q=0$ by using the same rows of $K_b$ directly. Indeed the surviving weights at $3r+2,3i$ and at $3r+1,3i+1$ are units. Thus the support bounds of §1 for $U$ and, once $U=0$, for $V$ are
$$
 \begin{array}{c|cc}
        & a_0 & a_1\\ \hline
 U &\lceil h_0/3\rceil & L-\lfloor h/3\rfloor\\
 V &\lfloor(h_0+1)/3\rfloor & L-\lfloor(h+1)/3\rfloor .
 \end{array}                                                          \tag{3}
$$
Their sums are at most $L+1$ and $L$ respectively. At layer zero §1 now gives $U=0$ from $OU=0$ and then $V=0$ from $OV=0$. The same applies whenever $c=0$ in (1).

## 3. Eliminating the last possible coordinate

Suppose $q>0$ and $c\ne0$. Set $s=3j+t$, $0\le t<3$. By (2), $v_u=0$ if $u<s-1$. Thus $U$ vanishes below $j$. The vector $OU$ equals $c\binom1t$ times the projection of $T e_j$ to parity opposite to $p$. If $j$ has that opposite parity, the value of $OU$ at $j$ is zero by strict triangularity, so the scalar must vanish. Otherwise the projection is $O e_j$. Hence either $U=0$ or §1 applies with $j=0$ or $1$. The latter possibilities require the sum of the two support bounds to equal $L+1$.


For $j=0$ the first line of (3) forces $h\in\{1,2,3L-2,3L-1\}$. For $j=1$ it forces $h\in\{4,5,3L-5,3L-4\}$. In the first list $C_h$ is invertible. In the second list every nonzero vector of its kernel has nonzero coordinate $1$, contradicting $v_u=0$ for $u<s-1$ since $s\ge3$ in this case.

Here is a verification of both claims. At $h=1,2,4,5$ use the entries directly, with the latter two kernels generated by $e_1+e_3$. For $h=M-m$ with $M=3L$ and $m=1,2,4,5$, the case $M=9$ is already included for $m=4,5$. Pad a kernel vector $v$ by zeros to length $M$ and set $z=R C_M v$, supported before $m$. The identity
$$
                 R C_M^{-1} R=-C_M-R
$$
follows from $C_M=R E_M$ and $E_M^{-1}=2I-E_M$. Thus $Rv=-(C_M+R)z$ vanishes in its first $m$ coordinates. Since $2m\le M$ in the cases still to check, $C_m z=0$ on this prefix. This settles $m=1,2$. For $m=4,5$, normalize a nonzero $z$ to $e_1+e_3$. Then $v=-R C_M z-z$ has $v_1=1$, using $\binom{M-1}1=-1$ and $\binom{M+1}3=0$ in the field. This proves both claims, and hence $U=0$.

Finally $OV$ equals $(c/2)\binom2t$ times the projection of $Te_j$ to parity $p$. The vector $V$ vanishes before $j$ since $3(j-1)+1=3j-2<s-1$. When $j$ has parity $p$, evaluating at $j$ gives zero on the left and forces the scalar to vanish. Otherwise the projection is $Oe_j$. Since the second line of (3) has sum at most $L$, §1 gives $V=0$ in every case.

Both parities have now been treated. The evaluations in §2 give $F=0$ at this level and the remaining support has $u\equiv2\bmod3$, hence $3Q\mid m+1$. This proves the induction step. After level $k-1$ we have $A\mid m+1$ on the support, impossible for $m<b<A$. This proves the proposition.

## 4. Failure without the support bound

For $A=27$, $b=12$ and $a=e_5+e_{11}$, direct substitution gives $K_b a=0$. At layer zero all values are zero by the last digit. On layer one with $Q=3$ the even values are zero, and at the odd units $d=1,5,7$ the three values are $0,2,2$, precisely $\binom d3/d$. There are no further conditional tests in the proposition, since this layer has a nonzero value. Here $s=3$ would require $a_5=0$ by (2). Thus removing (2) makes the abstract proposition false. The zero triangle for the actual transfer supplies the missing constraint.

The [direct test](check_dual.py) stacks the sampled rows below the rows of $K_b$ and performs column elimination separately on each parity. It checks the zero case and excludes nonzero sampled binomials under the support bound. See the [output](check_dual.txt).
