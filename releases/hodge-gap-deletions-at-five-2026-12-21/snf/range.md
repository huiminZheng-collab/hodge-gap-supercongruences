# An elementary starting range at five

Use [the odd-step lemma and the five rows of §2](ODD-STEPS.md), but no prior upper bound on $a$. This note proves the initial reduction to $a\le208$ and $m<25000$ directly. In fact its first bound is deliberately generous.

For $m>5$ with $5\nmid m$, inclusion-exclusion gives
$$
             |a_m-\varphi(m)/5|\le 2^{\omega(m)}.
$$
If $m\ge3600$ and $\omega(m)\le5$, the five smallest allowed primes give $m/\varphi(m)<5$, so $2^{\omega(m)}\le32<\varphi(m)/10$. If $\omega(m)\ge6$, then $2^{\omega(m)}/\varphi(m)$ is at most the product of $2/(p-1)$ over $p=2,3,7,11,13,17$, less than $1/10$. Thus for $m\ge3600$,
$$
                  \varphi(m)\le10 a_m,\qquad m\le2\varphi(m)^2\le200 a_m^2 .
$$
For the middle inequality multiply the factors $(p-1)^2p^{j-2}$ for $p^j\Vert m$. Only the factor for $p=2$ can be less than one, and it is at least $1/2$.

Suppose $a\ge209$ and $r\ge2$. Complementarity gives $b\ge a-1\ge19$, so the coverage of the first 19 labels by the five rows applies **without** assuming $b=a$. It uses only the fixed 19 positions. The cofactor identities, fixed divisors and positivity proofs also do not depend on any bound on $a$ or $m$. Thus for one of the five rows we have
$$
              5^{a-19}\le5^{b-L_0}\le \sum_{m>5} k_m D_m.
$$
Here $L_0\le18$. From the displayed coefficients the sum of their absolute values is less than $10^6$, and the largest exponent is 13. Since the proper divisors together contribute less than $F(m)$ in absolute value, $D_m<2\cdot10^6 m^{13}$. Now $m\le 200 a^2$ in this range and $\sum_{m>5}k_m\le a$. But
$$
               2\cdot10^6 a (200 a^2)^{13}<5^{a-19}.
$$
At $a=209$ this follows by integer comparison. The consecutive ratio on the left is at most $(210/209)^{27}<5$. This is a contradiction.

For $a\le208$, any $m\ge3600$ in the list satisfies $m\le200\cdot208^2<50\,000\,000$. The first nine primes other than five have product $1\,293\,938\,646$. The product of $p/(p-1)$ over the first eight is less than five. Hence $m<5\varphi(m)\le50a_m\le10400$. The weaker cutoff $m<25000$ in the scripts therefore suffices. When $a\le35$ even $m\ge3600$ is impossible. The exact admissible list can then be obtained by the elementary weight sieve in [cuts.py](cuts.py).

This proof uses the coefficient and binary-label checks in [bounds.py](bounds.py). It replaces the older initial numerical search. In particular the use of $b\ge a-1$ in this reduction precedes the finite verification that $b=a$ in the relevant padded cases.
