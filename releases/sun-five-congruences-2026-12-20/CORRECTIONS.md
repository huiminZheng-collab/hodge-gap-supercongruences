# Corrections to the earlier proof of Conjecture 2.4

The [replacement article](paper/sun24_revised.pdf) and its [source](paper/sun24_revised.tex) supersede the argument for Z.-H. Sun's Conjecture 2.4 in *A finite Euler–Clausen transfer for Apéry-like sums, with an application to a conjecture of Zhi-Hong Sun*. The [combined paper](paper/sun_five.pdf) gives the same replacement. The three weighted pairs and three central cases stand with their stated prime restrictions. No result in the new proof depends on the old kernel calculation or parameter-derivative appendix.

These line numbers refer to `source/main.tex` at commit `1ea509d93126c81f127a72213750697dbbc81641` of `sun-conjecture-2-4-proof-candidate`. The source SHA-256 is `ad2aaed9fecbba7d4fb4a90b1a7f0ba498f3d9393855072ea542a593b3491639`. The earlier review record belongs to that version.

## Reflection and degree bounds

Lines 598–620 incorrectly treated a high-degree part as symmetric. At cutoff five the high part of $z^3(1-z)^3$ is $3z^5-z^6$. Its values at zero and one differ even modulo five. The difference of the **complete** symmetric polynomial with its reflection is zero. The expression $-2z^pV(z)$ on line 607 is invalid. The bound $2b-p+2(p-1)<2p$ on line 610 fails already at $p=7$, $b=5$. For the reduction of the divided defect one can use the bound $2b\le 2p-2$.

The replacement projects the symmetry of $T_N=H_N+z^NV$ with $V$ divisible by $p^2$. For $N=p^s$ we may replace $(1-z)^NV(1-z)$ by $(1-z^N)V(1-z)$ modulo $p^3$. Comparing the two ranges of degrees proves the reflection formula. At $N=p$ the old polynomial $D_p(z)$ equals $-z^pV(z)$, so $V/p^2\equiv-R_p\bmod p$.

## The primitive and the Taylor expansion

The extra divisibility claimed at line 788 is false. For example, $h_5\equiv1$ and $c_5\equiv4$ modulo five in the old notation. Integrality suffices to discard the displayed terms multiplied by $p^3$ at that precision.

At line 858, one cannot use $R_p(0)=0$. The earlier definition gives $R_5(z)=z+2$ modulo five. The primitive vanishes at zero because its terms have a factor $s=z(1-z)$.

In the proof at lines 1374–1381, $E_p$ is defined over the residue field. After choosing a lift, the corresponding statement for $H_p-A_p^2$ is a congruence modulo $p^3$. Also, vanishing of the first parameter derivative $U(1/2)$ modulo $p$ alone cannot remove $-pU(1/2)/4$ modulo $p^3$. At $p=5$ one has $U(1/2)=-65/64$ and $V(1/2)=229/768$. Direct calculation gives $A_5(1/2)\equiv25$ but $25V(1/2)/16\equiv75$ modulo 125. The weaker conclusion $A_p(1/2)\in p^2\mathbb Z_p$ still follows in that step. The replacement derives the center directly from a quadratic differential identity.

## Special values

The parenthetical strengthening at lines 1045–1046 requires the extra term $-p^2/(4x^2)$ for the split evaluation of $T_p(-3969)$ modulo $p^3$. The reduction modulo $p^2$ used in the weighted sum is unchanged.

The two zero residues in the appendix at lines 1187 and 1192 are incorrect. Here $W_p(M)$ is the original weighted sum before multiplying by the pairing factor.

| Prime | Modulus | First argument | First residue | Second argument | Second residue | Factor |
| --- | --- | --- | --- | --- | --- | --- |
| 7 | 49 | 72 | 7 | 576 | 42 | −8 |
| 5 | 25 | 48 | 20 | −192 | 5 | 4 |
| 5 | 25 | 63 | 10 | −4032 | 15 | 64 |
| 13 | 169 | 63 | 65 | −4032 | 104 | 64 |

The last two rows illustrate the third pair, for which the new proof never divides by 65. The third pair is omitted at seven. See the [direct checks](checks/sun_checks.py) and [output](checks/sun_checks.txt).

This is a replacement of the proof of the conjecture. The auxiliary assertions of the old appendices have not been recertified as a group.
