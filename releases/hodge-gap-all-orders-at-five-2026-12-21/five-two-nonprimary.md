# Two deletions at five with positive $t$

Assume the geometric hypotheses of the descent theorem at $+1$ and $p=5$. Let the multiplicities of the upper parameters in residues $0,1,2,3,4$ be $2,2,t,k,t$, with $t\ge1$ and $k\ge0$. If the gap satisfies $r\ge4$, then
$$
                  5\mid t,\qquad 5\mid k,\qquad t+k\equiv2\pmod4.       \tag{1}
$$
Thus the primary analysis is only needed for $t\ge5$ satisfying (1). In all other positive-$t$ cases, the gap is at most three and the short-block criterion of small-extension.md §4 gives $v_5(E_{N,s})\ge rs$ for all $N,s\ge1$, since $m_0=2\ge r-1$.

**Proof.** Set $q_{ij}=5^{-i}[z^i]Uz^j\bmod5$, using the uncentered digit operator. Put $m_n=\det(q_{ij})_{0\le i,j\le n}$. For $1\le n\le3$, a nonzero $m_n$ and $r\ge4$ force $q_{10}=\cdots=q_{n0}=0$. Indeed weak admissibility and the unit root place all positive slopes on $A$ at or above $r$. Apply (2) of left-spectrum.md at $q=n+1$ and $s=1$. The initial minor gives the coefficient of degree $n+1$ of $\det(1-uU)$ valuation $n(n+1)/2$, and hence $\ell_{n+1}\ge n(n+1)/2$. This forces $\operatorname{ord}(U-\gamma)1\ge n+1$. No extension of an eigenvector across the even-order residue line is needed.

Through degree three the prefactor in (8) of descent.md contributes only its constant term. Thus
$$
 q_{ij}=[X^i]\sum_{b=0}^4 D(X+b)(X+b)^j,\qquad
 D(X)=\prod_{h=1}^4(1+X/h)^{n_h},\quad
 (n_1,n_2,n_3,n_4)=(2+2t+k,2+t+k,2+t,2).
$$
The four positive digits have orders $2,2+t,2+t+k,2+2t+k$. Write $A_1=[X]D=2t-k$. Since $m_1=1$, we have $A_1=0$. Also $\sum n_h/h^2=0$ in $\mathbf F_5$, so $[X^2]D=A_1^2/2=0$. At digit one,
$$
 D(1+X)=\mu X^2(1+LX+O(X^2)),\qquad
 \mu=3^{t+k},\qquad L=n_1/2+n_2/3+n_3/4=3+2t.
$$
Consequently $q_{20}=\mu\ne0$, so $m_2=m_3=0$. Since $m_2=1+\mu$, this forces $\mu=-1$, equivalently $t+k\equiv2\bmod4$. The first two rows are now the first two coordinate rows. With $q_{22}=0$ and $q_{23}=-1$, we have $m_3=q_{32}$.

If $t\ge2$, only digits zero and one contribute to $q_{32}$. They give $A_1+\mu(2+L)=-2t$. Thus $5\mid t$ and then $5\mid k$. For $t=1$, we have $k\equiv2\bmod5$, so digits three and four still do not contribute. The extra digit two has
$$
 [X^3]D(2+X)=3^{4+k}2^{3+k}(1/3)^3(6/4)^2=4
$$
in $\mathbf F_5$. Hence $q_{32}=-2+2^2\cdot4=4\ne0$, a contradiction. This proves (1).

The optional script five_two_nonprimary.py independently checks all phase classes using the actual translated binomial polynomials. The conclusion above uses no enumeration.
