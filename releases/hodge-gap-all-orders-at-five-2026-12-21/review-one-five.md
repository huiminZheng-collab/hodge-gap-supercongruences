# Independent review at five with one deletion

I reviewed left-spectrum.md, one-large.md, one_large.py, few-pairs.md and the supporting digit code under the stated local geometric hypotheses. I found no blocking defect for the claimed $d>50$, $a=1$ result. The argument is conditional on the geometric inputs and is computer assisted.

## Linear algebra

On $V=A\oplus W$ a left eigenvector on $A$ extends by zero on $W$, even if the eigenvalue occurs on both. In a basis extending that splitting, write $B=\left(\begin{smallmatrix}B_V&u\\0&b\end{smallmatrix}\right)$ when $H/V$ is a line. The extension of the row $f$ has final coordinate $f(u)/(\xi-b)$. The slope restriction ensures the denominator is nonzero. The rescaling to a primitive vector absorbs any loss of integrality. For $h\in H\cap\ker\lambda$, $Jch=h$, so $\Psi(ch)=Bh$, proving that the pullback to centered inputs is nonzero. The sequence $p^i\eta(z^i)$ tends to zero. Its primitive normalization and the column equation give the claimed support modulo the maximal ideal even at fractional slopes.

For nonzero $m_n$ the point $(n+1,H_n)$ is a vertex of the full Newton polygon. The left incident slopes are at most $n$, the right ones at least $n+1$. This uses row divisibility for every degree. It does not infer the individual first slopes without the intervening units. Under the stated exclusion one has $\ell_{n+1}\ge H_n$, giving the necessary seed tests. For clarity I would call $q$ an **integer** in left-spectrum.md (2). Indeed $H_i-qi+\binom q2=(i-q)(i-q+1)/2$ is nonnegative for integer $i,q$ and every actual use has integer $q$.

## Precision and independent arithmetic

Unmodified one_large.py and few_pairs.py regenerated their 25 and 11 output lines exactly. The independent check in audit_one_five.py imports no target files. It computes unscaled weights from the unit prefix for each primitive fraction through $[\alpha-1]_{5^5}$ and uses all five digits at large representatives. For a full unit block $P_l(X)=\prod_{1\le j\le5^l,\ 5\nmid j}(1+X/j)$ one has $P_{l+1}\equiv P_l^5\bmod5^{l+1}$ by grouping lifts and summing the linear corrections. Since $P_2\equiv1-X^{20}\bmod5$, $P_5\equiv1\bmod(625,X^9)$. Any translated full block of length $5^5$ has the same product modulo 625 by periodicity. This proves the prefix cutoff. The higher digits are recovered by the rising-factorial ratios.

The check iterates the left functional from evaluation at one, restores the fourth-root phase by changing $t$, and computes $c_i$ by Newton traces on an integer lift of the first eight centered rows. Divisions in the Newton identities are exact before the last reduction. Every omitted principal minor costs at least four extra digits for $i\le5$. The 400 initial classes, the large lifts and all 35,300 small cases agree. The last eight values of $c_5\bmod625$ in increasing denominator order are
$$
        375,\quad550,\quad75,\quad575,\quad200,\quad300,\quad450,\quad150.
$$

The critical fifth-degree gain is genuine. When the exponents change by $5^h$ at fixed phase, the normalized free-unit product can change in degree five at order $h-1$ owing to $\binom{5^h}{5}$. In the centered columns digit zero multiplies this by $-\lambda(z^j)$, divisible by five, and digit one multiplies it by a weight with constant term divisible by five. The change in $\lambda$ costs $h$ already by the scaled operator congruence. Higher rows through eight only need precision $h-1$ by row-sum cost. In audit_fifth_shift.py all 480 selected changes at $h=2,3,4$ change the uncentered degree-five seed at order $h-1$. All preserve every centered row through five and all five principal sums modulo $5^h$. The latter check illustrates the mechanism. The period argument itself covers arbitrary lifts.

For $t\le9$, the first omitted digit has cost at least $1+h$ with $h$ the number of residue-three entries and $h\ge31$. The half weight at each retained digit is a unit of period dividing 100 in both truncated rings. The centered correction modulo 25 is justified since $U$ reduces to evaluation at zero, $\lambda(z^j)\equiv0\bmod5$ for $j>0$ and $\gamma\equiv1\bmod5$. The low minor tests, the special cases at zero, one and five pairs and the exclusion of $[3,4)$ use those precisions only.

Reproduce with Python 3.9 or later and assertions enabled. The companion logs are audit_one_five.txt and audit_fifth_shift.txt.
