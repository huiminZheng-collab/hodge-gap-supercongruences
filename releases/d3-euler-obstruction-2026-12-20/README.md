# The Euler number in deformed cubic supercongruences

Anonymous research supplement, 20 December 2026. [Paper](paper/d3_euler.pdf) and [LaTeX](paper/d3_euler.tex).

Let $p\equiv1\bmod4$ be prime. For an odd integer $N>0$, put

$$
S_N(\lambda)=\sum_{k=0}^{(N-1)/2}\prod_{i=1}^3
  \frac{((1-N\lambda_i)/2)_k}{k!},
\qquad R_r(\lambda)=\frac{S_{p^r}(\lambda)}{S_{p^{r-1}}(\lambda)}.
$$

The two triples $(1,0,0)$ and $(0,0,0)$ give a normalized half-index sum of [Z.-H. Sun](https://arxiv.org/abs/2004.07172) and the positive cubic binomial sum. Write $F=S_p(0,0,0)\bmod p$, a unit. Use Euler numbers from the power series for the hyperbolic secant.

## Results

The finite identity of Theorem 1 evaluates the entire quadratic correction as

$$
C_p(\lambda)=\frac{F E_{p-3}}{12}
  \left(3\sum_i\lambda_i^2+\left(\sum_i\lambda_i\right)^2\right)\pmod p.
$$

It follows from terminating hypergeometric identities with two independent variables. The finite proof is self-contained apart from the classical Chu–Vandermonde summation and the beta integral.

The all-depth results in Sections 3 and 4 use **From Dixon summation to deformed cubic supercongruences**, frozen in release **d3-sun-transfer-2026-12-20** of the same repository, commit **37a604ae98184e7c34a4477c617a9419f8cb30e0**. That manuscript supplies both the split recurrence and the stronger estimates on individual digit rows needed in Theorem 5. Its PDF SHA-256 is f5cf463b0360390e0597f34ffe96f33aea229cd1875abdc6e3a1809e7a0d2b7b.

- The correction lifts to a unique quadratic form over the $p$-adic integers. After the quadratic term is included, the error in the recurrence is divisible by $p^{3r}$ at layer $r$.
- For any two triples, the difference of their quotients divided by $p^{2r}$ is constant modulo $p^r$ from that layer onward.
- For the specified Sun and cubic pair the valuation of the quotient difference is exactly $2r$ unless $p$ divides $E_{p-3}$. At 149 and 241 it is exactly $2r+1$ at every layer. The Euler divisibility examples themselves are [known](https://arxiv.org/abs/1212.3602). At 2946901 only the lower bound $2r+1$ is asserted here.

The note is a draft for mathematical review. Its conclusions on the layer quotients depend on the cited preprint. It makes no assertion about a general Hodge-gap conjecture or alternating fifth powers.

## Reproduction

Use Python 3.9 or later and the standard library for the mathematical checks. Run from this directory.

~~~sh
python -B checks/coefficients.py
python -B checks/layers.py
~~~

[The finite sums](checks/coefficients.py) are checked for all 609 primes congruent to one modulo four up to 10000. A second computation from the integer Euler recurrence covers primes through 257. A separate test checks the quarter harmonic sum at 2946901. [Direct layer tests](checks/layers.py) cover 224 cases and include both finite computations used in Corollary 6. The column printed for each layer records two digits, even though the theorem about stabilization only controls the first digit at layer one. The concatenated [output](checks/replay.txt) was reproduced in both standard and optimized Python.

To typeset the paper, copy the source into a clean directory and run the following command three times. The recorded build used TeX Live 2024, SOURCE_DATE_EPOCH set to 1797724800 and FORCE_SOURCE_DATE set to 1.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error d3_euler.tex
~~~

For the separate archive checks, run the command below with Python and the cryptography package. See the [unblinding protocol](AUTHORSHIP-PROTOCOL.md), [timestamp verification](timestamp/VERIFICATION.md) and [rights notice](RIGHTS.md).

~~~sh
python -B verify_release.py
~~~
