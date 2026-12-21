# Logarithmic tests at five

Use the [filtered setting and compression](framework.md) with $p=5$. Write $d\ge5$, $a$ for the number of zero residues, $G=\lfloor(d-1)/2\rfloor$, $b=\min(a,G)$. Here $a\ge2$, so $b\ge2$. Complementarity gives $d\ge2a$. Assume $r\ge2$. With $k_m$ denoting all orbit multiplicities, including the three small denominators, set
$$
 M_m=m^{\varphi(m)}\prod_{\ell\mid m,\ \ell\ {\rm prime}}\ell^{\varphi(m)/(\ell-1)},\quad
 M=\prod_m M_m^{k_m},\quad L(m)=\frac{\log(M_m^4)}5,\quad
 T_u=\sum_m k_m(J_u(m)-\varphi(m)).
$$
Here $J_u(m)=\sum_{j\mid m}\mu(m/j)j^u$ and $J_1=\varphi$. We prove the logarithmic row $\sum_m k_m L(m)\equiv0\bmod5^{a-1}$ and the commutator estimate needed in [the odd-step test](snf/ODD-STEPS.md).

## 1. Precision at the last row

Every nonzero digit weight on $5T$ is in $5^a\mathbf Z_5\langle T\rangle$ since each zero residue contributes a numerator factor divisible by 5, and all the digit denominators are units. Write $P(T)=\phi_0(5T)$, $P(0)=1$, and $M_f$ for multiplication by $f$ modulo $T^b$. On the first $b$ coordinates the leading scaled block is lower unitriangular on reduction. With $R=\operatorname{diag}(5^i)_{0\le i<b}$ the compressed transfer satisfies
$$
                        S=M_P R+O(5^a).
$$
If $b=a$ this follows from the row bounds, including the tail. If $b=a-1$ then $d=2a\ge6$. All residues are 0 or 1, so the digit polynomial in [formula (1)](framework.md) is $(1-X^4)^a$ and the output unit cancels it at shift zero. Thus $\phi_0(X)\equiv1\bmod5$. The reduction error is in $5^a$ by the sharper division estimate there. The omitted row $b$ in the first $b$ columns has zero reduction after dividing by $5^b$, since only the coefficients $[X^b]X^j$ with $j<b$ occur. Higher rows already cost $a$ digits. This proves the same estimate in the boundary case.

Let $E$ be the integral upper triangular projector on this quotient and $\Xi$ its diagonal, with $\chi_0=1,\chi_1=0$. Put
$$
              A(T)=\prod_{h\ge0}P(5^hT),\qquad Q=M_A^{-1} E M_A .
$$
The product converges, and coefficients of degree $i$ of $P,A$ and their inverses lie in $5^i$. Since $M_A R M_A^{-1}=M_P R$, one has $[Q,R]\equiv0\bmod5^a$. For $i\ne j$ this gives $v_5(Q_{ij})\ge a-\min(i,j)$. The diagonal reduces to $\Xi$ since $M_A\equiv I\bmod5$. Idempotence implies $v_5(Q_{ii}-\chi_i)\ge2(a-i)$.

The condition that column $j$ lies in $5^{a-j}$ is preserved by integral left multiplication and by right multiplication by any $M_f$ whose degree $i$ coefficient lies in $5^i$. Apply this to $Q-\Xi$. Then $E-M_A\Xi M_A^{-1}$ has the same column bounds. Upper and lower triangularity, with identical diagonals, give them separately for $M_A\Xi M_A^{-1}-\Xi$. Right multiplication by $M_A$ proves them for $[M_A,\Xi]$.

Scaling subdiagonals, taking inverses and using the product rule for commutators give the same bounds for multiplication by $P=A/A(5T)$. Multiplying each subdiagonal by its index and then multiplying by $M_{1/P}$ gives them for $TP'/P$ too. Hence whenever $0\le j<j+u<b$ and $\chi_{j+u}\ne\chi_j$,
$$
 v_5([T^u]P),\quad v_5([T^u]TP'/P)\ \ge a-j .
$$
In particular $v_5(P'(0))\ge a$. Using $b-j$ instead is always safe.

## 2. Factorial identities and the logarithmic row

With $C_j=\sum_{m:j\mid m}\mu(m/j)k_m-[j=1]d$, Möbius inversion of the product of $(i/m)_n$ for $1\le i\le m$ gives
$$
 \sum j C_j=0,\quad \sum j^u C_j=T_u,\quad
 M=\prod j^{jC_j},\qquad A(n)=M^{-n}\prod_j((jn)!)^{C_j}.
$$
Here $A(n)$ denotes the original hypergeometric coefficient, unrelated to the auxiliary product in §1. To verify the factor $M_m$, sum $\mu(m/j)jv_\ell(j)$ over divisors $j\mid m$ for each prime $\ell\mid m$. The two possible exponents of $\ell$ in the nonzero summands give $\varphi(m)(v_\ell(m)+1/(\ell-1))$. Cancellation of multiples of five gives
$$
 P(n)=M^{-4n}\prod_j\left(\prod_{1\le i\le5jn,\ 5\nmid i} i\right)^{C_j}.
$$
At $n=5^t$ each translated block of length $5^{t+1}$ has the unit product of the initial block modulo $5^{2t+2}$. The first correction in the product expansion contains the sum of inverses, divisible by $5^{t+1}$ by pairing opposite units, and the higher corrections already have the required order. The initial blocks cancel since $\sum j C_j=0$. Taking difference quotients gives $P'(0)=-\log(M^4)$. This proves the claimed logarithmic row.

## 3. Higher coefficients

For $u\ge3$ odd put $s=u-1$ and $A_t(s)=\sum_{1\le i\le5^{t+1},\ 5\nmid i}i^{-s}$. With $H=5^t$, factorial cancellation on nonnegative integers and analytic continuation give
$$
 \frac{P(T+H)}{P(T)}
   =M^{-4H}\prod_j\prod_{1\le i\le 5jH,\ 5\nmid i}(5jT+i)^{C_j}.
$$
Remove the constant, take the logarithm, divide by $H$ and compare the coefficient of $T^s$. The left side after these operations tends to $[T^s]P'/P$ by Taylor expansion. One has $A_t(v)\in5^t\mathbf Z_5$ for all $v>0$ by grouping five successive blocks at each stage. Each translated block sum for exponent $s$ differs from the initial one by a multiple of $5^{2t+1}$, since its linear term contains $5^{t+1}A_t(s+1)$. Thus
$$
 [T^u]TP'/P=-\frac{5^s}{s}T_u\lim_{t\to\infty}5^{-t}A_t(s).
$$
The limit exists since $A_{t+1}(s)-5 A_t(s)$ lies in $5^{2t+2}$, using $5\mid\sum_{h=0}^4 h$ in the linear correction. For $u\equiv1\bmod4$ the limit reduces to $A_0(s)\equiv-1\bmod5$, giving valuation $u-1-v_5(u-1)+v_5(T_u)$. For $u\equiv3\bmod4$ see [the second residue class](snf/ODD-STEPS.md).
