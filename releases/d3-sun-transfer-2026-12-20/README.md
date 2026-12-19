# From Dixon summation to deformed cubic supercongruences

Anonymous mathematical preprint, 20 December 2026. [Read the paper](paper/d3_transfer.pdf) or [inspect the LaTeX](paper/d3_transfer.tex).

For a positive odd integer $N$, put $h_N=(N-1)/2$ and

$$
U_N(\lambda)=\sum_{k=0}^{h_N}\prod_{i=1}^{3}
  \frac{((1-N\lambda_i)/2)_k}{k!}.
$$

The three parameters lie in $\mathbb Z_p$. The zero triple gives the positive cubic binomial sum $F_N$. The triple $(1,0,0)$ gives the normalized half-index sum $H_N=4^{1-N}G_{h_N}$ from [Sun's Section 2](https://arxiv.org/pdf/2004.07172v2#page=9). On the diagonal $(1,1,1)$ the sum is an alternating binomial cube. Its exact value and the reflection of its summands determine the constant and linear coefficients of the general recurrence.

## Results and limitations

Write $e=v_p(M)$ for a positive odd $M$.

- For $p\equiv1\bmod4$, the multiplier taking $U_M$ to $U_{pM}$ modulo $p^{2e+3}$ is $-\Gamma_p(1/4)^4+p^2M^2 C_p(\lambda)$, where the paper gives a finite quadratic form. At $p=5$ the successive quotient for $H$ minus that for $F$ is $2\cdot5^{2r}$ modulo $5^{2r+1}$ when $M=5^{r-1}$. The simple difference $H_{5^r}-F_{5^r}$ has valuation two for every $r\ge1$.
- For $p\equiv3\bmod4$, the two-step error $U_{p^2M}-p^2U_M$ has valuation at least $3e+4$ for $p\ge7$ and at least $\max(2e+3,3e+2)$ at three. For any two triples, the leading residue of the determinant of successive layers alternates in sign. For $H,F$ starting at $N=1$, its valuation is exactly $2r-1$ at three and $2r$ at seven.
- At zero displacement the stronger exponents for the one-step and two-step errors are $3e+3$ and $3e+5$ for $p>3$. This covers the half-length sums of [Swisher's (H.3)](https://arxiv.org/pdf/1504.01028#page=16) at these primes and also the full-length sums. At three the two-step exponent is $3e+4$, and $v_3(F_9-9)=4$. See [Guo](https://arxiv.org/abs/2310.15207) for earlier split congruences at both cutoffs.
- Undoing the normalization gives Sun's 2.6 and 2.7. The inert statement 2.6 already has a [dedicated proof](https://arxiv.org/abs/2609.23355), from which the cancelled digit blocks and cubic difference operator are taken. The new argument here uses polynomial division, reflection and Dixon summation. At seven the exponent in 2.6 is exact at every even layer for starting multiplier one.

This is a proof draft for review. The calculations below are finite tests. The paper makes no priority claim. It neither resolves the general Hodge-gap question nor determines the extremal trace for alternating fifth powers.

## Reproduction

Use Python 3.9 or later. The two mathematical checks use only the standard library. Run from this directory.

~~~sh
python -B checks/direct.py
python -B checks/identities.py
~~~

[Direct summation](checks/direct.py) uses integer arithmetic and a quadratic unit root, independently of the proof's digit operators. It tests 1,230 positive-layer cases at the odd primes through 41 and checks all ordered pairs of its ten triples at inert primes. [Rational checks](checks/identities.py) use exact fractions for 120 further cases and 102 reflected rows, including cancellation of an entire two-digit block at once. They also check 1,990 bounds on losses in triangular division. [Recorded output](checks/replay.txt) is the concatenation in that order. It was reproduced with and without Python optimization.

To typeset the paper, copy the source into a clean directory and run the following command three times with a current TeX Live installation. The recorded build used TeX Live 2024, with SOURCE_DATE_EPOCH set to 1797724800 and FORCE_SOURCE_DATE set to 1.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error d3_transfer.tex
~~~

For the separate archive checks, run the command below with Python and the cryptography package. See the [unblinding protocol](AUTHORSHIP-PROTOCOL.md), [timestamp verification](timestamp/VERIFICATION.md) and [rights notice](RIGHTS.md).

~~~sh
python -B verify_release.py
~~~
