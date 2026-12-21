# The two auxiliary samples with a single orbit of denominator six

Consider the earlier two samples with list $xO_2+yO_3+zO_4+O_6$. Work in $x,y\ge0$, $z\ge6$. Only the specific leading-square tests at $(p,n)=(5,4),(7,6),(11,6)$ are considered. They have infinitely many simultaneous survivors, even with $x,y,z\ge6$.

Put $D=D_{p,2}^xD_{p,3}^yD_{p,4}^zD_{p,6}$ with
$$
 D_{p,m}(T)=\prod_{1\le i<m,\ (i,m)=1}
           \prod_{j=1}^{[i/m-1]_p}(1+T/j),\qquad
 H_{ij}=[T^i]\sum_{b=0}^{p-1}D(T+b)(T+b)^j,\quad 0\le i,j<n .
$$
These are polynomials and coefficients over $\mathbf F_p$ using least nonnegative residues. The output unit agrees with 1 through the required degrees. For every invertible leading square of size $2\le m\le n$, the test requires $H_{10}=0$, $H_{00}=0\Rightarrow H_{01}=0$ and constancy of the ratios $H_{i1}/H_{i0}$ over $i<m$ with nonzero denominator.

## Reconstructing the samples

Both sample selection rules are implemented in the samples function of [check.py](check.py). At 7 the 114 triples are sorted by $x_7,z_7,y_7$. Both procedures require $x_7+y_7+z_7\equiv s_5\bmod2$ before choosing $y=y_7+7t$. Hence only even $t$ among $0,\ldots,11$ pass the later parity check. But $y_7$ is only a residue modulo 7. Its parity can change on lifting. The prefilter is a sampling choice. It is unnecessary for CRT compatibility.

The larger sample adds 140 to small $y$, and uses only the first 15 triples at 7 with eleven lifts of $x$. The smaller sample retains 240 entries with $y<6$. They are valid because $z\ge6$ already removes all inactive shifts. The sizes 1,710 and 2,574 and their zero hit counts are correct. The samples intersect in 202 actual integer triples.

## Exhausting the relevant classes

The zeros of $D_{p,4}$ and $z\ge6$ restrict the shifts to $0,1$ at 5 and 7 and $0,1,2$ at 11. The shift 2 at 11 must be retained even though $D_{11,6}(T+2)$ has zero constant term. At each retained shift the three variable factors have unit constant terms. Since $n<p$, raising them to power $p$ gives constants modulo $T^n$, hence the power $p(p-1)$ gives 1.

At 5 the factors for 3 and 4 agree, and the fifth powers for 2 and 3 agree at both shifts. Hence the test depends only on $(x\bmod5,s=(x+y+z)\bmod20)$. At 7 the seventh power for 3 is 1 at both shifts. Thus one can use $(x\bmod42,y\bmod7,z\bmod42)$. At 11 use each coordinate modulo 110. Direct enumeration gives 5 pairs at 5 and 114 triples at 7. All four parity combinations of $(x_7,z_7)$ occur.

A triple $(u,v,w)$ modulo 110 is compatible with the pair $(x_5,s_5)$ and the triple $(x_7,y_7,z_7)$ precisely when
$$
 u\equiv x_5\bmod5,\quad u+v+w\equiv s_5\bmod10,\quad
 u\equiv x_7\bmod2,\quad w\equiv z_7\bmod2.
$$
Necessity follows by reduction. For sufficiency lift $x,z$ by the CRT on 42 and 110, fixing their actual integer values. The conditions on $y$ modulo 7 and 110 are compatible. Their solutions differ by 770, which allows either residue modulo 20 with the prescribed value modulo 10. Thus the total sum condition modulo 20 can always be arranged.

The five pairs remain distinct after reducing the second entry modulo 10. Thus there are $5\cdot22\cdot110\cdot11=133100$ relevant triples modulo 110. Exactly 44 pass at 11. The script constructs a simultaneous lift for each survivor and rechecks all three primes. In particular $(x,y,z)=(2310,1330,90)$ passes. Adding arbitrary nonnegative multiples of $4620=\operatorname{lcm}(20,42,110)$ to the three coordinates independently preserves the tests. This gives an infinite family for these fixed filters, without any geometric counterexample.

Run the following command with python-flint installed.

    python -B check.py

See [the direct computation](check.py) and [the recorded output](check.txt).

## Enlarging the two tests

Use $z\ge10$ for the full table below. The same test at 5 through size 5 must restore the common multiplier
$$
               (1-T^4)^{-d/2}\equiv1+(d/2)T^4\bmod T^5,\qquad
               d=x+2(y+z+1).
$$
It still depends only on $(x\bmod5,s=(x+y+z)\bmod20)$ because $d/2\equiv s+1-x/2\bmod5$. The allowed pairs shrink to $(0,10),(3,10)$. At 11, through size 10, the output multiplier is still 1 and all variable factors on shifts $0,1,2$ still have period 110. Every other shift has order at least $z$. These statements use the normalizations of the [uncentered compression lemma](../framework.md). The size bound $10\le\lfloor(d-1)/2\rfloor$ follows from $d\ge22$.

The [additional verifier](strong.py) evaluates the actual powers on all translates at the 44 compatible lifts. First it verifies the preceding short tests on all of them. It then records the first invertible leading size with a contradiction. “Ratio” means two defined ratios differ and “first” means $H_{10}\ne0$. Both columns in the table report first failures separately, so the tallies sum to 44.

| Result at 5 | Result at 11 | Count |
|---|---|---:|
| Pass | Ratio at 7 | 14 |
| Pass | Ratio at 8 | 4 |
| Pass | Ratio at 9 | 2 |
| Ratio at 5 | Pass through 10 | 4 |
| Ratio at 5 | First at 7 | 6 |
| Ratio at 5 | Ratio at 7 | 10 |
| Ratio at 5 | Ratio at 8 | 4 |

Thus every old survivor is excluded. The 5-adic test through size 5 alone leaves 53,240 compatible triples modulo 110 before checking 11. There is no need for the prime 7 in this exclusion because its four available parity pairs impose no further restriction. Assuming the same geometric gap and the local filtered comparison at 5 and 11, the lemma forces $r=1$.

In fact the exclusion uses 11 only through size 9. It therefore extends to $z=9$, since the inactive shifts vanish modulo $T^9$ and then $d\ge20$. This last deduction uses only the sizes required after the 5-adic test. The entire size-10 distribution is asserted only for $z\ge10$.

    python -B strong.py

See [the extended transcript](strong.txt).
