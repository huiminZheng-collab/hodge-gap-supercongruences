# An explicit quadratic correction for cubic supercongruences at split primes

Anonymous research preprint, 20 December 2026. [Paper](paper/d3_lift.pdf) · [LaTeX source](paper/d3_lift.tex) · [Recorded checks](checks/replay.txt)

For a prime $p\equiv1\bmod4$, let $N=mp^r$ with $m$ positive and odd, $r\ge1$. Put

$$
U_N(\lambda)=\sum_{k=0}^{(N-1)/2}\prod_{i=1}^3
   \frac{((1-N\lambda_i)/2)_k}{k!},
\qquad Q(\lambda)=3\sum_i\lambda_i^2+\left(\sum_i\lambda_i\right)^2.
$$

Theorem 1 gives an explicit recurrence for all triples in $\mathbb Z_p^3$, allowing the lower sum to be a nonunit. With $\mu=-\Gamma_p(1/4)^4$ and Euler numbers defined by the hyperbolic secant, it reads

$$
U_N(\lambda)\equiv
\mu\left(1+\frac{N^2}{12}E_{\varphi(p^r)-2}Q(\lambda)\right)U_{N/p}(\lambda)
\pmod{p^{3r}}.
$$

The earlier manuscripts on deformed cubic sums and the Euler obstruction gave a quadratic lift and its first digit. This paper determines the form at every precision. A terminating transformation has a fixed point at which two derivatives are related exactly. Interpolation transfers that identity to the correction. Dixon summation determines its scalar. The proof of existence of the correction is included in Sections 4–6. The harmonic sum to Euler number conversion is the split case of a [known prime-power congruence](https://www.impan.pl/shop/publication/transaction/download/product/82378#page=1).

## What the formula distinguishes

- At $m=1$ two triples with the same quadratic value have congruent successive quotients modulo $p^{3r}$. The pair $(1,-2,0),(2,0,0)$ tests this with different sums of squares.
- For the normalized half-index sum of [Z.-H. Sun](https://arxiv.org/pdf/2004.07172v2#page=9) and the positive cubic sum, the quotient difference has valuation $2r$ whenever $p$ does not divide $E_{p-3}$. At the [known Euler primes](https://arxiv.org/abs/1212.3602) 149, 241 and 2946901 its valuation is exactly $2r+1$ for every positive layer.
- Zero displacement recovers the split branch of [Swisher's (H.3)](https://arxiv.org/pdf/1504.01028#page=16), including a full-length version. The conclusions here concern the positive cubic family at split primes. The general Hodge-gap and alternating fifth-power questions remain separate.

This is a proof draft for review. The timestamp dates the committed material and makes no statement about priority, correctness or external review.

## Verification

Use Python 3.9 or later. The mathematical checks need only the standard library. Execute from this directory.

~~~sh
python -B checks/lift.py
python -B checks/exceptions.py
~~~

[The recurrence checks](checks/lift.py) use exact fractions for the derivative identity at 61 even degrees, then direct modular summation for 836 cases including 87 nonunit lower sums. They independently compute the multiplier by a quadratic unit root and test equal quadratic values and full summation at 76 layers each. [The exceptional-prime checks](checks/exceptions.py) use two reductions of the quarter harmonic sum, compare them with literal sums at twelve small primes and evaluate the first layer directly at the three specified primes. The larger prime takes the most time. The concatenated [output](checks/replay.txt) was reproduced with and without Python optimization.

For typesetting, copy the source into a clean directory and run the following command three times. Two builds used TeX Live 2024 with SOURCE_DATE_EPOCH set to 1797724800 and FORCE_SOURCE_DATE set to 1.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error d3_lift.tex
~~~

For archive verification use Python with the cryptography package. See the [unblinding protocol](AUTHORSHIP-PROTOCOL.md), [RFC 3161 evidence](timestamp/VERIFICATION.md) and [rights notice](RIGHTS.md).

~~~sh
python -B verify_release.py
~~~
