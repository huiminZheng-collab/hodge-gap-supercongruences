# A binomial criterion on the entire radical

All entries and identities in this note are over $\mathbf F_3$. Let $\eta=3^k\ge27$ and $12\le b<\eta$. Use the matrix from [the nullity calculation](nullity.md),
$$
 K_b(r,j)=[r+j\text{ even}]\,(r+j+2)\binom{r+j}r,
                     \qquad 0\le r,j<b .
$$
Let $a\in\ker K_b$ and define for $\epsilon=0,1$
$$
 F_\epsilon(\delta)=
       \sum_{\substack{0\le j<b\\j\equiv\epsilon\ (2)}}
                   a_j\binom{\delta-1}j,
                 \qquad 1\le\delta<3\eta.
$$
At layer $q$ the argument has $v_3(\delta)=q$.

**Proposition.** Suppose both functions vanish at layer zero. For $1\le q<k$, assume the following implication whenever both functions vanish at every lower layer. For each $\epsilon$ there exist $c\in\mathbf F_3$ and an integer $0\le s<3\eta/3^q$ such that
$$
 F_\epsilon(3^q d)=c\,\binom ds/d
       \qquad(1\le d<3\eta/3^q,\quad 3\nmid d).                        \tag{1}
$$
The choices may depend on $q,\epsilon$ but are fixed across the indicated $d$. Then $a=0$.

**Proof.** Inductively suppose that both functions vanish below layer $q$, and that the support of $a$ is contained in
$$
                 j=Q(u+1)-1,\qquad Q=3^q .
$$
These conditions hold vacuously for $q=0$. Put $v_u=a_{Q(u+1)-1}$ for $0\le u<\lfloor b/Q\rfloor$, and extend $v$ by zero. The parity of $j$ is that of $u$. Since
$$
 (1+X)^{Qd-1}=(1+X)^{Q-1}(1+X^Q)^{d-1},
$$
we have $F_\epsilon(Qd)=\sum_{u\equiv\epsilon\ (2)}v_u\binom{d-1}u$.

Write $w$ for $v$ with all entries of the other parity set to zero. Let $M=\eta/Q$. As $d$ runs through the units in the indicated interval, write $d=3l+1,3l+2$ for $0\le l<M$. The two values of $F_\epsilon(Qd)$ are respectively
$$
       \sum_{j<M} w_{3j}\binom lj,\qquad
       \sum_{j<M}(w_{3j}+w_{3j+1})\binom lj .                           \tag{2}
$$
This follows by expanding in powers of $X^3$. At $q=0$ both sums vanish, so all $w_{3j}$ and $w_{3j+1}$ are zero by the unit triangular Pascal matrix. At $q\ge1$ write $s=3j_0+t$, $0\le t<3$, in (1). The two right sides of (1) are
$$
      c\binom1t\binom l{j_0},\qquad
      \frac c2\binom2t\binom l{j_0}.
$$
Hence the same triangularity leaves at most $w_{3j_0},w_{3j_0+1}$ among positions congruent to zero or one modulo three. Only one can be nonzero since their parities differ.

To exclude this last possibility set $h=\lceil b/Q\rceil$. For $q\ge1$, the rows of $K_b a=0$ at indices $Qr$, $0\le r<h$, give
$$
        C_h w=0,\qquad C_h(r,u)=[r+u\text{ even}]\binom{r+u}r
                                      \quad(0\le r,u<h).                \tag{3}
$$
Indeed $Qr+j+2=Q(r+u+1)+1$, and extracting the coefficient of $X^{Qr}$ from $(1+X)^{Q(r+u)+Q-1}$ gives $\binom{r+u}r$. The two parities are independent in (3). The possible final zero coordinate when $Q\nmid b$ causes no loss of rows.

If $h\le2$, $C_h$ is invertible with diagonal entries drawn from $1,2$. Otherwise suppose there is exactly one nonzero $w_u$ with $u\not\equiv2\bmod3$. We choose a row $r<h$ of the same parity as $u$ and prime to three for which $\binom{r+u}r\ne0$. Such a row kills all positions $2\bmod3$ by a carry in the final ternary digit, contradicting (3).

* For $u=3j$ take $r=1$ if $j$ is odd and $r=2$ if $j$ is even.
* For $u=3j+1$ with $j$ even take $r=1$.
* For $u=3j+1$ with $j$ odd put $m=v_3(j+1)$ and take $r=3^{m+1}+1$. Since $j+1$ is even it is at least $2\cdot3^m$, so $r\le u<h$. The digit of $j$ at position $m$ is zero or one. Thus $r+u$ is formed without carries, also in the final digit.

In every case the nonvanishing follows by expanding $(1+X)^{r+u}$ digit by digit. This proves that $v$ is supported at $u\equiv2\bmod3$. Both functions consequently vanish at layer $q$ by (2), and the indices of $a$ are now of the form $3Q(u'+1)-1$. This completes the induction. After layer $k-1$ the smallest possible index is $\eta-1\ge b$, proving $a=0$.
