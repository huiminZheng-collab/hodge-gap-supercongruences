# Gap two at seven, final two classes

Scope covers the two five-dimensional systems, the extra test at six and
all higher-digit decisions in lift.py. I assume the geometric
decomposition and the candidate list. The independent replay is
**python -B audit_bridge.py**, with the transcript in [audit_bridge.txt](audit_bridge.txt).
It uses [transfer.py](transfer.py) and [first.py](first.py) in this directory.

## Correction to the draft

The line before (4) was corrected to read \(Sa=pL a+p^5Y u\). Indeed writing the
two coefficients first as \(\alpha,\beta\) gives \(p^4\mid\beta\)
from row five, \(p\mid\alpha\) from row one, then \(p^5\mid\beta\)
from row five again. Set \(L=\alpha/p\) and \(Y=\beta/p^5\).
The program uses exactly this \(L\). Equation (5) is the elimination
of the coefficients at \(w,f\) through coordinates five and three.
After division by \(p^2,p^4\) its residuals are integral as printed.

## Compression and lifting

Each added row \(j>n\) enters row \(i\) of \(D_*,q_*\) at cost
\(j-i\). Thus reducing all inputs through \(n+h-1\) and iterating
\(h\) times suffices. The program's last matrix uses \(P_{h-1}\),
where one further digit is gained, and the seed uses \(P_h\).
The interpolation denominator loses at most one digit by the
factorial of thirteen. Even the weaker precision \(13-i\) suffices
after removal of the row factor \(7^i\).

In the two classes all omitted digits start in \((7,X)^x\) with
\(x\ge9\). The sum of the index and its required precision is at most
eight. In digits zero and one write \(g_m\) for the unscaled weight and
use the two extra ratios \(g_5/(g_3g_4)\), \(g_6/g_4\). Both are one
modulo seven. The product of constants for \(g_2^kg_4^xg_3^y\) modulo
seven is fixed by the phase. For a lift by one digit it changes by one
modulo \(7^h\) in the multiplicative sense, since each exponent
difference is divisible by \(7^{h-1}\) and the phase cancels.

Consequently the five logarithmic derivatives at orders \(h=2,3\),
through degree five after dividing the increment by \(7^{h-1}\),
are the truncated logarithms of the constant-normalized \(g_2,g_4,g_3\)
and the two ratios minus one divided by seven. The latter include
their constants. In these directions the uncentered variation \(F\)
gives
\[
 \delta\lambda_j=(F_{0j}-\bar\lambda_j F_{00})/\bar U_{00},
 \qquad
 \delta D_{ij}=F_{ij}-F_{i0}\bar\lambda_j-\bar U_{i0}\delta\lambda_j .
\]
Here \(U\) and its variation are row-normalized. For \(n=5\) row six
varies by a multiple of \(7^{h-1}\), and row seven by a multiple of
\(7^{h-2}\), each negligible after the compression factors. The fixed
point \(P\) itself is unchanged modulo \(7^{h-1}\). Thus this direct
variation is already the variation of the compressed matrix. At six
the seventh row can matter, and the proposed program correctly tests
the inverse entry at precision 49 directly.

## Independent calculation

The replay obtains digit rows by the shifted equation, retaining all
seven digits, and starts the normalized functional at evaluation at one.
It uses the first \(n\) rows of the fifth power of the scaled centered
matrix of size eleven, normalized to an identity head by exact rational
inversion. Taking another power followed by normalization is precisely
the contraction of (1). The replay tests all projective completions using
coordinate minors and (3), finding the same unique directions.
It then uses three-row determinants for the seven residuals and splits
the affine search into \(7^3\) and \(7^4\) lists whose sums must agree.
Both direct lift checks and the derivative check pass, including the
inconsistent step modulo 343. Two different nonnegative representatives
of every second-digit survivor give identical quotients. Boundary tests
also cover \(x=9,10\).

There is a shorter check of (6). Let \(E=(D^{(6)})^{-1}\).
Both reductions have \(E_{65}=0\) and \(E_{66}\) a unit. If
\(w'_6/7\) were a unit then \(7^5 S^{-1}w'\) would be integral
with unit last coordinate. Together with \(e_1,w'\) this gives a
unit minor on rows \(1,5,6\), forcing a slope sum at least twelve
instead of nine. The proof in the draft also works.

The two classes each have seven candidates modulo 49. In the first
the inverse entry is always 14. In the second it runs over every
multiple of seven exactly once. The sole survivor
\((8,31,19,3,3,15,0)\) has no lift modulo 343.
