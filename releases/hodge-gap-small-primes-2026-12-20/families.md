# Three infinite families with geometric gap one

We work at $+1$, with all lower parameters equal to $1$. For an upper multiset $\alpha$ of size $d$ write
$$
       A_k=\prod_{a\in\alpha}\frac{(a)_k}{k!},\qquad
       F(p)=\sum_{k=0}^{p-1}A_k .
$$
In each construction $p$ is an **auxiliary prime** used to choose the parameter list and to test its gap. The conclusion concerns an actual extreme factor with rational coefficients. We require the same rational projector to realize that factor in the filtered cohomology at this auxiliary $p$, with the comparison, stability, weak admissibility, polarization, containment of the highest line and symmetric Hodge degrees of [the pairing argument](kernel.md), §4. In particular the Hodge degrees of the factor there must be those of the factor under consideration. A factorization of a local Euler polynomial, or a subspace available only at a different prime, does not give this hypothesis.

Under these assumptions each family below has first positive Hodge degree $r=1$. This identifies the gap of the factor wherever the same Hodge realization is used. It does not assert that the entire pure part is simple.

For the calculations, $[x]_p$ denotes the least nonnegative representative modulo $p$ of a $p$-integral rational number. For $0\le k<p$ we have
$$
       \frac{(a)_k}{k!}\equiv(-1)^k\binom{[-a]_p}{k}\pmod p,\qquad
       H_k:=\frac{(1/2)_k}{k!}=\frac{\binom{2k}{k}}{4^k}.
$$
Binomial coefficients with lower index larger than the nonnegative upper index are zero.

## 1. Odd sizes $d=p+2$ and $d=2p+1$

Let $p\ge5$ be prime, $s\in\{2,3,4,6\}$, $a=1/s$, $u=[-a]_p$. Take $d-2$ copies of $1/2$ and the pair $a,1-a$. Assume $u$ is even. The choice $s=2$ gives the all-half family.

Here $H_k^{d-2}\equiv H_k\bmod p$ for all $0\le k<p$, including the zero residues. The other two parameters reduce to $-u,1+u$. Hence
$$
 F(p)\equiv\sum_{k=0}^{u}H_k\frac{(-u)_k(1+u)_k}{(k!)^2}
       =\frac{\binom{u}{u/2}^2}{4^u}\not\equiv0\pmod p .
$$
For the equality define the Legendre polynomials by
$(1-2yt+t^2)^{-1/2}=\sum_{v\ge0}P_v(y)t^v$.
Expanding $((1-t)^2+4xt)^{-1/2}$ first in $x$ gives
$P_u(1-2x)=\sum_{k=0}^u(-u)_k(1+u)_k x^k/(k!)^2$.
The constant Laurent coefficient of $((2-z-z^{-1})/4)^k$ is $H_k$, by expanding $(1-z)^k(1-z^{-1})^k$. Thus the sum is the constant Laurent coefficient of $P_u((z+z^{-1})/2)$. The generating function becomes $(1-zt)^{-1/2}(1-t/z)^{-1/2}$, giving $H_{u/2}^2$ for even $u$ and zero for odd $u$.

Section 5 of [the pairing argument](kernel.md) now gives $r=1$ at both sizes. For each fixed $s$ there are infinitely many choices, since $p\equiv1\bmod 2s$ gives $u=(p-1)/s$ even. For completeness, given finitely many primes, take a sufficiently large positive integer $K$ divisible by them and by $2s$. Any prime divisor of the cyclotomic value $\Phi_{2s}(K)>1$ is new and prime to $2s$, since $\Phi_{2s}(0)=1$. The order of $K$ modulo that prime is $2s$ by separability of $X^{2s}-1$, as required.

## 2. Even size $d=2p$

Let $p\ge5$ be prime and take $2p-2$ copies of $1/2$ with the pair $a,1-a$ for $a\in\{1/3,1/4,1/6\}$. Put $u=[-a]_p$. The complementary threshold is $p-1-u$. The pair contributes zero modulo $p$ when $k>\min(u,p-1-u)$ and $k<p$. For $0\le k\le\min(u,p-1-u)\le(p-1)/2$ the number $H_k$ is a unit, so $H_k^{2p-2}\equiv1\bmod p$. Vandermonde's identity gives
$$
 F(p)\equiv\sum_{k=0}^{p-1}\binom uk\binom{p-1-u}k
      =\binom{p-1}u\ne0\pmod p.
$$
Moreover
$$
 \sum_{x\in\alpha} x(x-1)
     =-\frac{2p-2}{4}+2a(a-1)
     \equiv\frac{(1-2a)^2}{2}\ne0\pmod p .
$$
This rules out $r\ge2$ by the $d=2p$ test in §5 of [the pairing argument](kernel.md).

## 3. The full primitive orbit of denominator $p+1$

Let $p$ be any odd prime for $d=p+2$, or any prime $p\ge5$ for $d=2p+1$. Include the complete list
$$
      \left\{\frac{j}{p+1}:1\le j\le p,\quad\gcd(j,p+1)=1\right\}
$$
and append $d-\varphi(p+1)$ copies of $1/2$, where $\varphi$ is Euler's totient. The listed fractions form one complete primitive orbit, and $p$ divides none of the denominators. The orbit contains $p/(p+1)$, so $A_k\equiv0\bmod p$ for every $1\le k<p$. Therefore $F(p)\equiv1\bmod p$, and the corresponding size tests of §5 of [the pairing argument](kernel.md) give $r=1$.
