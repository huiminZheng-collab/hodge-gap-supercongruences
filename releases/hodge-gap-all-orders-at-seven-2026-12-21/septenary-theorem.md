# All layers at seven under the geometric hypotheses at one

**Research notes for review, 21 December 2026.** This is a computer-assisted deduction using the earlier comparison, descent and bounded-order results. The proof assembles the new parts below. It makes no claim to have established the comparison for an arbitrary proposed motive.

## Statement

Let $d\ge3$ and let the upper parameters be a multiset of complete primitive rational orbits in $(0,1)$, with denominators prime to seven. An orbit of denominator $m$ consists of the $j/m$ with $1\le j<m$ and $\gcd(j,m)=1$. Take all lower entries equal to one and the argument $+1$. Set
$$
 A_j=\prod_\alpha\frac{(\alpha)_j}{j!},\qquad
 F(M)=\sum_{0\le j<M} A_j,\qquad a=\#\{\alpha:\alpha\in7\mathbf Z_7\}.
$$
We assume $F(7)$ is a unit and use exactly the [local geometric hypotheses](../hodge-gap-ternary-reflection-2026-12-20/README.md) §1, with $p=7$. In particular the ordinary open Kummer realization is compared with the digit transfer using $B=7^{d-1}\Phi^{-1}$ on the finite quotient. Use the stated pure part with its opposite flag and the residue-line convention in even order. There is an actual Frobenius-stable subspace $A$ of this pure part containing the top class $1$, with the induced filtration, weak admissibility, symmetric Hodge degrees with simple endpoints $0,d-1$ and the specified nondegenerate polarization. We retain the weak admissibility and polarization on the pure part. Write $\gamma$ for the unique unit eigenvalue and $r$ for the first positive Hodge degree of $A$. These hypotheses apply throughout, including to exclusions on $r$ inferred by contradiction.

**Theorem.** For every $N,s\ge1$,
$$
              v_7\big(F(N7^s)-\gamma F(N7^{s-1})\big)\ge rs.        \tag{1}
$$
For $a\ge7$ the gap is strictly less than $a$ and the estimate improves to $rs+1$. For $a=6$ one has $r\le7$, for $a=2$ one has $r\le3$, and for $a=1,d>50$ one has $r\le2$.

## Proof by cases

By complementation the individual counts at the seven residues are $(a,a,t,u,k,u,t)$. Remove the $a$ pairs of residues zero and one. The retained order is $h=d-2a$. The [bounded-order projection result](../hodge-gap-projection-at-one-2026-12-20/README.md) §2 proves (1) for $h\le50$. The listed exception at seven would have $a=0,h=49$ with all residues equal to one half, and is nonordinary. This suffices for every invocation of the cutoff $d\le50$ below. The refinements outside (1) are proved by the indicated branch arguments within their stated ranges. For $r=1$ the [geometric descent bound](../hodge-gap-descent-at-one-2026-12-20/descent.md) already has zero loss.

1. If $a=0$ all denominators belong to $2,\ldots,6$, since any larger permitted denominator has the primitive numerator seven. The [reflection calculation](half.md) covers the all-half list. Otherwise, with $d>50$, use the [mixed proof](mixed.md) for $r\ge3$ and for the case of all three counts divisible by seven. At $r=2$ the [joint rank test](bridge.md) handles every remaining list. It uses the [four singular classes](singular.md) when no leading minor through six is a unit. Here $x=t$, $y=u$ and $k$ counts halves since only denominator two contributes a central residue. This exhausts the no-deletion case.
2. For $a=1,d>50$ the [single-deletion proof](seven-one.md) excludes $r\ge3$. For $a=2$ the [double-deletion proof](seven-two.md) excludes $r\ge4$ for all orders. In both ranges $a\ge r-1$ and the [tail argument](../hodge-gap-descent-at-one-2026-12-20/challenge/small-extension.md) §4 proves (1).
3. For $a=3,4,5$ apply the [middle-order proof](middle.md). Its first reduction uses principal minors and the tail estimate. In the class with nonzero $t$ and all three retained counts divisible by seven, the [two-column theorem](two-columns.md) improves the multiplicities to multiples of 49 and gives five inverse moments modulo 343. This determines the five free orbit counts to the precisions needed. The only final nonfree class has denominators $18,20,20$. Its normalized second row gives an explicit contradiction to the third-iterate bound.
4. For $a\ge6$ use the [large-deletion proof](many/README.md). When $a\ge7$, the asymptotic estimate it needs for each fixed multiplier follows from geometric descent. The argument eliminates arbitrary free multiplicities by integer moment relations, and gives the extra digit by the centered iterates. At $a=6$ the final step uses a geometric cofactor bound and gives $r\le7$, sufficient by the same tail argument.

In particular $F(7^{s-1})$ is a unit by the ordinary digit reduction, giving the ratio form at $N=1$. No integral projector in arbitrary order is required by this proof.

## What carries over to other primes

The [finite quotient and paired subspaces](bridge.md) §§1–2 work for arbitrary odd primes with the stated unit-minor and flag hypotheses. The two rational summands impose simultaneous restrictions on both forward and inverse transfer images. The [two-column proof](two-columns.md) works for $p\ge5$ in its stated range. Its inverse-moment step uses a single polynomial identity instead of a rank enumeration by prime. The [rank-one return test](singular.md) §1 and the [reflection argument](half.md) also apply beyond seven. The small lists, high-cost arithmetic and remaining residue tests are specific to seven. The general sharp estimate at all odd primes and the general integral projection problem remain open in this work.
