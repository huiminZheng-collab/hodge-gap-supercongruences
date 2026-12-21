# Internal review and reproducibility

## What is being tested

The [theorem](quinary-theorem.md) concerns all positive multipliers and all layers at $+1$ for an ordinary prime five. It uses the previous [local hypotheses](../hodge-gap-ternary-reflection-2026-12-20/README.md) §1, including the filtration and opposite flag pairing, and the [geometric transfer and descent](../hodge-gap-descent-at-one-2026-12-20/descent.md). The actual stable factor is essential. Its positive slopes are bounded below by its gap using weak admissibility, the unique unit root and polarization. The quotient includes the even-order residue line, whose slope is $\lfloor d/2\rfloor-1$. The new left-eigenvector exclusions across this line use smaller slopes. The entire cofactor divisibility does not require such a comparison of slopes.

This review checks the interfaces to the earlier geometric calculation, the [bounded-order projection theorem](../hodge-gap-projection-at-one-2026-12-20/README.md) §2 and the [tail estimate](../hodge-gap-descent-at-one-2026-12-20/challenge/small-extension.md) §4. It does not reprove that entire chain. At $d\le50$ the retained order is at most 50. The only listed exception for five has $a=0$ and is nonordinary. If $d>50$ and the retained order is small, the new refinements for one and two deletions still apply. A failed necessary test on a hypothetical gap excludes that gap under the assumptions. It cannot provide a counterexample without verifying the geometric input.

To read the separate proofs, $U$ is the full digit operator and $B$ acts on the finite quotient. With $\lambda U=\gamma\lambda$ and $\lambda(1)=1$, put $cf=f-f(0)$, $Jf=f-\lambda(f)$, $T=cUJ$ on zero-constant series. The first seed is $v_*=cU1$ and $Y_s=JT^{s-1}v_*$ for positive $s$. Normalizing row $i$ divides its entries by $5^i$. The matrices in the one- and two-deletion slope tests are centered. In the three- and four-deletion determinant proof the full uncentered operator includes row zero. In the all-half argument $J$ instead denotes reflection and $J_0$ is the centering map. The small-pair note uses $h$ for the residue-three count called $k$ in the main theorem. The term “free” in the moment tests refers to orbits with zero deletion cost.

## Reproduction

Run the following from the extracted release directory.
~~~text
python -B verify_release.py
python -B replay.py
~~~
The signature verifier requires Python cryptography. The [runner](replay.py) uses Python 3.9 or later with only the standard library. It copies the calculation scripts and [digit interpolation](transfer_check.py) into an empty temporary directory. It regenerates the input tables there. The child processes run with assertions enabled even if the driver was started with optimization. Direct optimized execution of calculation scripts is rejected. The checks compare stdout and generated tables to the recorded files after line-ending normalization.

| Branch | Main programs | Coverage |
|---|---|---|
| No deletion | [Low rows](five_empty.py), [stable image](line_check.py), [mixed rows](five_mixed_four.py), [three-variable lifts](five_mixed_seven.py), [logarithms](five_mixed_log.py), [all halves](five_half_rows.py) | The three progressions left by the first tests are excluded using two orbits. The mixed proof handles unbounded multiplicities by a logarithmic estimate and Frobenius. |
| One | [Few pairs](few_pairs.py), [large counts](one_large.py) | 35,300 representatives for $0\le t\le9$. For larger $t$ the first 400 classes leave eight, followed by lifts and the fifth principal sum. |
| Two | [Zero pairs](five_zero_two.py), [initial minors](five_two_nonprimary.py), [singular classes](five_two_singular.py) | For positive $t$ the exceptional classes go from 5,125 representatives to seven. All 875 next lifts fail. |
| Three and four | [Zero pairs](five_zero_t.py), [residue screen](five_rows.py), [secondary classes](five_secondary.py), [primary classes](singular_five.py) | The primary computation starts with 170 and 613 nonfree lists. A third iterate and a shifted-minor check treat the final triple. |
| At least five | [Moments](quinary_moments.py), [even coefficients](quinary_even.py), [lifts](quinary_lift.py), [cost six](quinary_last.py), [cost five](quinary_five.py) | Bounds on a positive integer give a finite list of nonfree orbits. The partial congruences on free multiplicities and the explicit small branches cover all remaining counts. |

The runner also checks seven companion scripts. The output of each program is the file with the same stem and extension .txt, except that five_rows.py writes to standard output recorded in [low_rows_counts.txt](low_rows_counts.txt). Three regenerated tables are [five_rows.txt](five_rows.txt), [five_even_rows.txt](five_even_rows.txt) and [five_lift_rows.txt](five_lift_rows.txt). These are produced by quinary_moments.py, quinary_even.py and quinary_lift.py, respectively.

## Cross-checks and limits

* The [all-half check](audit_five_half.py) iterates using the actual digit weights on 753 ordinary orders. The [review](audit-five-half.md) distinguishes these tests from the argument for all orders. As an optional independent check of §9 of five-empty.md, run **python -B review_seven.py** with SymPy installed. This uses Hermite normal form and shifted samples. It agrees with [the separate table](review_seven.txt). The word “seven” here denotes a gap test at five.
* The [one-deletion recalculation](audit_one_five.py) uses unit prefixes, five digits and Newton identities. In [480 phase-preserving shifts](audit_fifth_shift.py) an uncentered coefficient at degree five loses precision. The centered columns recover the requisite precision as explained in [the review](review-one-five.md). For [two deletions](audit_two.py) the same alternative digit computation yields the same seven intermediate classes by count, and no final survivors.
* The [primary check](review_primary.py) recomputes the arithmetic reductions at three and four deletions. The [final-row calculation](last_low_crosscheck.py) checks shifted minors and a conditional third coefficient using independent rational interpolation. The [moment check](audit_price.py) verifies constants in the larger-cost argument. Neither checking constants nor testing shifts replaces the bounds proving exhaustive coverage.

The notes and code have had internal adversarial review with AI assistance. The checks are not external peer review or a proof-assistant verification. No claim is made that every hypothesized factor exists, that the general conjecture follows, or that an exponent is optimal.

## Corrections before release

A fresh calculation of the reflection rows found a transcription error in the pre-release version of [the all-half proof](five-half.md), table (9). For $d\equiv86\bmod100$ the entry $D_{62}$ is $2$ modulo five, since $Q_{62}=0$, $Q_6=4$ and $\lambda(y^2)=2$ modulo five. The table now agrees with the [calculation](five_half_rows.txt) in all entries. The exclusion in that class uses $Q_2/5$ and $D_{22}$, so the correction leaves the argument intact. The companion review now separates the bound two for the two-step lattice from the bound four in the last lattice. The left-spectrum argument specifies the scalar extension in the nonvanishing step.

The additional internal review used independent digit calculations for the no-deletion progressions, the all-half rows and the one- and two-deletion tests. It reproduced the seven intermediate two-deletion classes and all 875 exclusions, and checked centered precision in 424 further changes of representatives. Its local scratch programs are separate from the reproducible calculations shipped here.

## Another check on the final class

For the three- and four-deletion test the additional review independently recovered the nonfree lists, checked the two shifted weights of the minors and the lifts at $t=0$. For at least five deletions it matched all 78 intermediate lifts as a set. Here is a second way to exclude the last row in [the low-row calculation](five-low-proof.md) §6. It uses §5, including (8), but avoids the final comparison of Fredholm coefficients.

Keep the assumption $r\ge6$ and use the notation there, including the **uncentered** $D_{ij}$. For $(9,14,18)$ the entries $\nu/5$ are $1/9,1/14,1/18$. Thus $(z_0,z_1,z_2)=(1/2268,41/2268,5/21)$ for $\Pi_*$. Write $\pi_i=5^{3-i}z_i$ for the coefficients of $\Pi$. We have $\pi_2=150\bmod625$, $\pi_1=50\bmod125$, $\sum\nu^2=\pi_2^2-2\pi_1=25\bmod125$. Also $L_3=0\bmod25$ by using counts $(98,7,13)$ modulo 25, with contributions $6,24,54,696,2388,4908$ per orbit for denominators $2,3,4,9,14,18$.

Write $Q_1=A_0'\Pi_* W$, with $A_0'=\mu\prod_\nu(1-\nu)\equiv-1\bmod25$ and
$$
 W=(1+5z)^{-d}\prod_{\alpha\not\equiv0\bmod5}(1+5z/\alpha).
$$
Put $s_i=\sum_{\alpha\not\equiv0\bmod5}\alpha^{-i}-d=-3+E_i-\sum_\nu((1+\nu)^{-i}-1)$. Hence $s_1=-3\bmod125$ and $s_2=-3\bmod25$. The first two positive coefficients of $W$ are $-15,150\bmod625$. Since $z_2=30\bmod625$, this gives
$$
 [z^2]Q_1\equiv-(30-15\cdot37+150\cdot7)\equiv100\bmod625 .
$$
Here the expression in parentheses is divisible by 25. We also get $[z]Q_1=3\bmod5$ and $[z^3]Q_1=-1\bmod25$. For $P_i=[z^i]P$, §5 gives $P_1=-5C\equiv250\bmod625$, hence $P_2/125=P_1^2/250\equiv250\bmod625$ by oddness of the logarithm. Since $L_3=0\bmod25$, $P_3/125$ vanishes modulo 25. Applying the seed formula $g=c(P/125+P\sum_{j\ge1}Q_j)$ gives
$$
 g_2\equiv250+250\cdot3+100\equiv475\bmod625,\qquad
 g_3\equiv-1,\quad g_4\equiv15\bmod25 .
$$
Only digit one is needed here. The low and high bounds give $g_1,g_j\in25\mathbf Z_5$ for $j\ge5$.

On row two, $D_{22}=1\bmod25$ and the other positive columns vanish modulo 25 by divisibility of the low coefficients of $\Pi$ and of $C$. Also $D_{20}=5g_2$. Equation (4) gives $[X^2]\mathcal U\Pi=0\bmod625$, so $D_{23}\equiv-\pi_2\bmod625$. The corresponding formula for $X\Pi$ gives $D_{24}\equiv-\pi_2-\pi_1\equiv50\bmod125$. Since $\lambda(g)$ costs at least three digits,
$$
  5b_2\equiv475+150+50\cdot15\equiv125\bmod625 .
$$
But $b\in5Z$ by the row bounds and the computation of $b_3$ in §5. The bound $\operatorname{ord}Y_3\ge12$ and $cY_3=5^6Tb$ force $5^{-2}[z^2]Tb\equiv0\bmod625$. Modulo 125 the same expression equals $b_2$, contradicting $b_2\equiv25\bmod125$. This uses only the stated congruence classes, including the phase. The third iterate in the original exclusion is likewise conditional on the hypothetical gap. An individual representative can fail the required bounds earlier.
