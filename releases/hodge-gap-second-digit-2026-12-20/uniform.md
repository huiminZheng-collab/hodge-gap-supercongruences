# Integral projection without a bound on either kernel

Use the actual digit transfer at $+1$, the complete upper parameter orbits, and the pure lattice $L$ specified in the [introduction](README.md). Set $p=3$. Remove all pairs with residues $(0,1)$ and let $h$ be the remaining order. Let
$$
        b\ge2,\qquad k=\lceil\log_3 b\rceil,\qquad P=3^t,\qquad
        t\ge\max(3,2k),\qquad h=2P+2b .                                 \tag{1}
$$

For the wider range $t\ge k+3$ when $k\ge4$, see [the extension](periodic.md).

**Theorem.** Every filtered self-adjoint endomorphism commuting with the transfer and integral on the graded pieces preserves $L$. Consequently the orthogonal projection onto any actual stable subspace with symmetric induced degrees preserves $L$. In particular the common reduction $R$ of that subspace and its orthogonal complement is zero.

There is no restriction on the number of removed pairs. The original and retained low squares have nullity $b$. The retained Bockstein has nullity $\nu(b)$ given by [the recurrence](nullity.md), with no condition on this integer in (1). Both nullities can grow simultaneously. For $A=3^m\ge9$ and $b=A+(A-1)/2$, the second nullity is $(A-3)/2$.

**Corollary.** These data are ordinary, as verified in [the initial argument](growing.md). Under the local geometric hypotheses of the introduction, every actual extreme factor of gap $r$ gives
$$
        F(N3^s)-\gamma F(N3^{s-1})\in3^{rs}\mathbf Z_3
                             \qquad(N,s\ge1).
$$
Use the previously archived estimate for integral projection in dimension at least four and the dimension-two result for $3<d-1$ in the other case. The even order and symmetric degrees on the pure flag exclude a middle grade, so these exhaust the possibilities. No claim about existence of such a proper factor is needed.

## Proof of the theorem

When $K_b$ is invertible this is the [growing-kernel theorem](growing.md). This includes $b=\eta=3^k$ and all sizes $2\le b\le9$. At $b=10,11$ use [the two-row theorem](singular.md) with $A=9$. In the remaining cases take
$$
           12\le b<\eta,\quad T=3\eta,\quad
           n=P-2b,\quad g=P+b-1,\quad I=\{b,\ldots,n-1\}.
$$
Suppose there is a denominator. Use the resulting nonzero alternating matrix $Z$ of the central reduction. The [middle interval lemma](middle.md) applies. In particular $Z_{I,I}=0$, and **each fixed column** $Z_{:,j}$ restricts on $I$ to a covector in the radical $\mathcal R$ defined there. More precisely, choose a covector in $\mathcal R$ whose restriction agrees with this column. By §3 of the two-row proof there is a corresponding $a^{(j)}\in\ker K_b$. For $j\in I$ take $a^{(j)}=0$ since $Z_{I,I}=0$. Thus the pole argument below need only treat $j\notin I$. Keep all these choices fixed.

For $1\le\delta<T$ with $\eta\nmid\delta$ and $M=4,7$ put
$$
              y=MT-\delta,\qquad i=g-y,\qquad l=i-b=P-y-1 .
$$
Then $i\in I$ and $b\le l<P-1$ since $P\ge27\eta$. The two choices give one index of each parity of $l$. Put $\epsilon=l\bmod2$. By the interpolation calculation in §3 of the two-row proof, up to a fixed nonzero scalar on each parity,
$$
 Z_{ij}=\sum_{\substack{m<b\\m\equiv\epsilon\ (2)}}a^{(j)}_m\binom{l}m
       =\sum_{\substack{m<b\\m\equiv\epsilon\ (2)}}a^{(j)}_m\binom{\delta-1}m
       = F^{(j)}_\epsilon(\delta).                                    \tag{2}
$$
Indeed the row factor $(-1)^{l-P}$ is constant on each parity, and $l\equiv\delta-1\bmod T$ with $m<T$. The parity of $y$ equals $\epsilon$. Since $v_3(y)=v_3(\delta)$, the rows are indexed by precisely the valuation layers in [the binomial criterion](all-radical.md).

Apply the [pole argument](general-pole.md) and the proof of the binomial criterion **simultaneously for every column**, one layer at a time. At layer zero the pole argument gives zero for every entry in the chosen rows. Thus (2) and the two triangular interpolations of the criterion leave only coordinates with $3\mid m+1$ in each $a^{(j)}$.

Inductively let $1\le q<k$. Suppose all chosen rows at lower layers vanish and every remaining coordinate satisfies $3^q\mid m+1$. For each fixed column and parity, on $\delta=3^q d$ with $3\nmid d$ the pole argument makes (2) a scalar times **one** function $\binom ds/d$, where $0\le s<T/3^q$. Zero is allowed. In particular this step uses the vanishing at lower layers for the entire matrix on the chosen rows. The interpolation and the rows of $K_b$ in the proof of the criterion now imply $3^{q+1}\mid m+1$ on the remaining support and vanishing at layer $q$, for every column. This proves the induction.

Only layers $q<k$ are needed. The two arguments $\delta=\eta,2\eta$ play no part. At the end $\eta\mid m+1$ is impossible for $0\le m<b$. Hence all the covectors are zero. This gives $Z_{I,:}=0$ on the whole middle interval. The final assertion of the middle interval lemma contradicts $Z\ne0$. This completes the proof.

## Checks and scope

The [pole check](check_poles.py) tests both choices of $M$ at all the indicated arguments for $3\le k\le8$ with $P=27\eta$, the threshold in the [extension by periodicity](periodic.md). It tests the positions used to eliminate higher poles, including rows with more than one exceptional shift, the boundary binomials and sample periodic representatives. For $k=3,4$ it also uses exact integer binomials at the indicated calibration positions. The [counts](check_poles.txt) are checks on arithmetic steps. The proof is uniform and requires no finite enumeration in $b$ or $t$.

The [periodicity argument](periodic.md) extends (1) to $t\ge k+3$ when $k\ge4$. Even the extended orders leave other intervals at three and the general odd-prime case open. The related case $b=1$, $t\ge2$ has a [separate proof](single-entry.md).
