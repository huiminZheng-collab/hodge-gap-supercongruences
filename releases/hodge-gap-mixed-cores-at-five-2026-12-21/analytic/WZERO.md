# Two nonzero shifts of minimum cost

**Theorem.** In the linear setting of [the local framework](../../hodge-gap-deletions-at-five-2026-12-21/framework.md) at five, the list
$$
         xO_2+(a-k)O_6+kO_{12},\qquad x\ge0,\quad 0<k<a,\quad
         4\le a\le15,
$$
has first positive grade one. Only the prime five is used. All exponents are integers.

## 1. A necessary congruence on every crossing

Assume $r\ge2$. The numbers of parameters of residues $0,1,2,3,4$ are respectively $a,a,0,X,0$, with $X=x+2k\ge2$. Thus $G\ge a$. Put
$$
 Q(T)=(T+1)^{a-k}(T+3)^k\bmod5,\qquad
 \lambda_j=3^X+3^a2^j\bmod5 .
$$
With $P(T)=\phi_0(5T)$ the size-$a$ compressed transfer satisfies
$$
 S_{ij}\equiv5^jP_{i-j}+5^a\lambda_j Q_i\pmod{5^{a+1}},
 \qquad 0\le i,j<a,                                                \tag{1}
$$
where $P_n=0$ for $n<0$. Indeed the first factor divisible by five in a nonzero shift is $5T+5/6$ or $5T+5/12$. Removing its factor of five gives $Q$ on reduction. In digit one the other factors contribute $3^X$. In digit two the constants per parameter after removal are $1/2,1,1$ for residues $0,1,3$. The input contributes $2^j$. Digits three and four have order at least $a+X$. These are the only changes needed in [the first-correction proof, §1](FIRST.md). The division estimate there has $G+1$ digits, the compression tail map $H$ vanishes on reduction, and $v_5(E_{ij})\ge a-i$ for $i<j$. In particular a crossing $\chi_i\ne\chi_j$ with $i>j$ forces $S_{ij}\equiv0\bmod5^{a+1}$.

In fact every such crossing of length $u=i-j$ gives
$$
 [T^u]\log P\equiv P_u\equiv-5^{a-j}\lambda_jQ_i
                                      \pmod{5^{a-j+1}}.             \tag{2}
$$
For clarity, consider a nonlinear logarithmic term consisting of $t\ge2$ positive parts of total length $u$. If an ordering of its parts crosses before the last part, use that crossing $l\to l+s$. The coefficient $P_s$ contributes at least $a-l$ digits by (1). The preceding lengths contribute at least $l-j$ and the following lengths at least one. A loss of $e>0$ digits in the multinomial coefficient $(t-1)!/\prod m_v!$ requires every positive multiplicity $m_v$ to be divisible by $5^e$, since multiplying the coefficient by any such $m_v$ makes it integral. Each other copy of part $s$ contributes at least one more than its length. Thus $5^e-1\ge e$ further digits cover the loss. If every ordering first crosses at its last part, each occurring part $v$ may be put last, giving $v_5(P_v)\ge a-i+v$. The product then contributes at least $u+t(a-i)$ digits, and the multiplier loses at most $v_5(t)$ digits by the ordinary multinomial formula. Since $(t-1)(a-i)-v_5(t)\ge1$, (2) follows.

For even $u$ the reciprocal identity $P(T)P(-T)=1$ makes the logarithmic coefficient zero. Thus $\lambda_j Q_i=0$ on every such crossing. For $u=1$ write $T_1=L$, $d_1=1$, $\rho_1=-1$, so that $P_1=-5L$. For $u\ge3$ odd use $d_u=c_u-v_5(u)$ and $\rho_u$ from [the odd coefficient calculation](FIRST.md#3-consequences-for-the-simultaneous-rows). Then with $N=a-j-d_u\ge1$ condition (2) becomes
$$
       \rho_u T_u\equiv-5^N\lambda_j Q_i\bmod 5^{N+1}.             \tag{3}
$$
Here $\rho_u$ may be any integral lift of its residue, since the congruence first forces $5^N\mid T_u$.

The crossing $0\to1$ prescribes $L\equiv5^{a-1}\lambda_0 Q_1\bmod5^a$. At a fixed phase $x\bmod4$ this determines $x\bmod5^a$ uniquely, since $L(2)=\log(4^4)/5$ is a unit. This suffices for every (3) because $N+1\le a$. In the [standalone check](wzero.py) the logarithms use $(M_m^{4\cdot5^{20}}-1)/5^{21}$ with the numerator computed modulo $5^{41}$. Terms after the linear term in the exponential have order at least 42. The program tests the four phases and every binary word starting in $1,0$. It allows a crossing only if the corresponding necessary condition holds. No word is left for $5\le a\le15$. For $a=4$ precisely the four classes in the next table have passing words.

## 2. The four remaining classes

Here $x\ge123$ and $G\ge6$. In the table $x_0$ is the least nonnegative representative modulo 2500 and the last two columns give pairs of compressed entries divided by $5^4$ and reduced modulo 25.

| $k$ | $x\bmod4$ | $x\bmod625$ | $x_0$ | $H_{34}\bmod25$ | row 2, columns 0 and 1 | row 3, columns 0 and 1 |
|---:|---:|---:|---:|---:|---:|---:|
|1|3|123|123|20|$(3,15)$|$(0,0)$|
|2|1|271|1521|10|$(23,15)$|$(10,20)$|
|3|0|169|2044|0|$(0,6)$|$(20,15)$|
|3|3|294|919|0|$(14,20)$|$(0,15)$|

In the table $H$ denotes the tail part of $\pi=(I,H)$, with columns indexed by their original degrees. Write $U_{ij}=[T^i]U(T^j)$. The four classes all have $5\mid X$. Up to degree three, the zero-digit weight in the unscaled variable reduces to 1. Indeed the $a$ pairs of residues 0 and 1 cancel their output unit, and the remaining half weight is a fifth power. The normalized leading four-square thus reduces to the identity. By the fixed point equation and $H\in5$, one has
$$
 H_{34}\equiv5^{-3}U_{34}\bmod25,\qquad H_{2l}\equiv0\bmod25\quad(l\ge4).
$$
The second congruence uses the fact that the upper right block has order at least four before row division. Since all rows from five onwards cost at least five digits, the entries in the table are obtained from
$$
 S_{ij}\equiv U_{ij}+[i=3] H_{34}U_{4j}\pmod{5^6}
                 \qquad (i=2,3,\ j=0,1).                          \tag{4}
$$
A crossing at any of these entries forces $S_{ij}\equiv0\bmod5^6$. In $SE$ the terms $S_{il}E_{lj}$ with $l<j$ cost at least $i+4-l\ge6$. In $ES$ the only possible extra term has $i=2,l=3$. It costs at least $2+4$ since $v_5(E_{23})\ge2$ and $S_{3j}$ has order at least four by the identity reduction.

The table is computed from rational samples at $0,\ldots,7$ modulo $5^8$. The series tail from degree eight vanishes to this precision on the samples and the greatest Newton interpolation loss is $v_5(7!)=1$. Thus the coefficients used modulo $5^6$ are certified. The same entries work for every lift of $x_0$. At each of digits zero, one and two the half weight is a unit, and raising it to $2500=4\cdot5^4$ gives 1 modulo $5^5$ after scaling. The weights at shifts one and two already cost four digits. At shift zero the half weight has constant one and its change in degree $i>0$ has order at least $4+i-\lfloor\log_5 i\rfloor$ by the binomial estimate. Its degree-one change costs five digits, and multiplying into a row of degree at least two costs at least one more. Digits three and four already vanish modulo $5^6$. These bounds preserve every entry used in (4).

In each class some row has both entries nonzero modulo $5^6$. This forces its label to agree with both $\chi_0$ and $\chi_1$, which proves the theorem.
