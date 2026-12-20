# A finite layer test from the columns of the projector

We use the setting of [contraction on the image of the projector](projected.md). In particular $p$ is odd, $F(p)$ is a unit, the actual stable extreme factor $A$ has dimension at least four, and $1\le r\le g-1$. Let $L=L^\natural$ with basis $b_i$ indexed by the actual degrees $i\in I$, omitting the central degree in even order. Let $P$ be the filtered orthogonal projector onto $A$. Write
$$
 u_i=\min\{a\ge0:p^a P b_i\in L\},\qquad u=\max_{i\in I}u_i,\qquad
 m_0=\#\{v\in\alpha:v\in p\mathbf Z_p\}.
$$
Set $h=g-r\ge1$ and define
$$
 \begin{split}
 u_*&=\max\big(\{0\}\cup\{u_i-\min(i,g)+r:i\in I,\ i\ge r\}\big),\\
 H_j&=\sum_{a=0}^{j-1}\min(a,h)\quad(j\ge0),\\
 G_j&=\max(H_j-u,\ H_{j-1}-u_*)\quad(j\ge1).
 \end{split}                                                        \tag{1}
$$
In particular $H_0=H_1=0$. The column bound $u_*$ discounts denominators occurring in higher rows of the transfer.

**Proposition.** For all $N,s\ge1$,
$$
 v_p\big(E_{N,s}\big)\ge rs-\max(0,u_*-m_0),\qquad
 E_{N,s}=F(Np^s)-\gamma F(Np^{s-1}).
$$
For each fixed $N$, sharp precision $rs$ for all $s$ is equivalent to sharp precision just at the layers
$$
                       G_s+m_0<0 .                                  \tag{2}
$$
These layers form an initial segment of length at most $\max(0,u-m_0)$. In particular no test is required if $u_*\le m_0$. The assertion uses the actual projector and does not require integral full row normalization.

## 1. Lattice and row estimates

Let $\mathcal T^0=\mathbf Z_p\langle z\rangle$. We recall the input from the small-prime lattice theorem and the descent identities. On $L$ the finite transfer $B$ has row $i$ in $p^{\min(i,g)}$, and $R_0L\subseteq p^g\mathcal T^0$. The two identities on the finite and tail parts are
$$
 Ux=Bx+\mathcal D R_0x,\qquad
 U\mathcal D f=p^d\mathcal D S f .
$$
Here $S$ preserves $\mathcal T^0$ and its rows tend uniformly to zero, as is also immediate from $S f(z)=\phi_0(pz) f(pz)$. The normalized left unit functional $\lambda$ is integral on $L$, with $\lambda(1)=1$, $\lambda B=\gamma\lambda$ and $\lambda P=\lambda$.

Put $\rho=P-1\lambda$. For $i<r$ the flag implies $P b_i=\lambda(b_i)1$, so $\rho b_i=0$ and $u_i=0$. Thus
$$
               0\le u_*\le u,\qquad u-h\le u_* .                       \tag{3}
$$
The second inequality includes the case of a largest denominator in a high column. Consider the finite free lattice $Y=\rho L=P(L\cap\ker\lambda)$ and choose a $\mathbf Z_p$-linear section $\sigma:Y\to L\cap\ker\lambda$ of $P$ there. Such a section exists by lifting a basis of $Y$. Commutation of $B$ with $P$ gives
$$
           By=\rho B\sigma(y),\qquad (B-\gamma)1=\rho B1 .
$$
The first identity uses $\lambda B\sigma(y)=0$.

On $Z=Y\oplus p^{-u}\mathcal T^0$ put
$$
 J(y,f)=y+\mathcal D f,\qquad
 T(y,f)=p^{-r}\big(By,\ R_0y+p^d S f\big),\qquad
 v=p^{-r}\big((B-\gamma)1,\ R_0 1\big).
$$
We have $JZ\subseteq p^{-u}\mathcal T^0$, $p^r JT=UJ$ and $p^r Jv=(U-\gamma)1$.

View $[v,T]$ as the map $(a,y,f)\mapsto av+T(y,f)$ on $\mathbf Z_p\oplus Z$. Its finite output is $p^{-r}\rho B(a\mathbf 1+\sigma(y))$. Expanding by the rows of $B$ in lattice coordinates gives
$$
              [v,T]=
   \sum_{i=r}^{g-1} p^{i-r}(\rho b_i,0)\,\ell_i + p^h V,              \tag{4}
$$
with integral rows $\ell_i$ and an integral operator $V$. Indeed $\ell_i$ takes the $i$th coordinate of $B(a\mathbf 1+\sigma(y))$ divided by $p^i$. Each higher row carries $p^g$ before normalization. The tail output belongs to $p^{h-u}\mathcal T^0$ since $Y\subseteq p^{-u}L$, $R_0 L\subseteq p^g\mathcal T^0$ and $d\ge g$. This is precisely divisibility by $p^h$ in the chosen tail lattice. In particular $v\in Z$ and $T$ preserves $Z$.

Every $j$-rowed minor of $[v,T]$ has valuation at least $H_j$. Indeed in a multilinear expansion of its columns each displayed rank-one summand in (4) can occur at most once in a nonzero term. The possible costs are $0,1,\ldots,h-1$ once each, followed by $h$ with unrestricted multiplicity.

For any bounded integral functional $L'$ on $\mathcal T^0$, write $e=L'J$. Its entries have valuation at least $-u$. Moreover **each entry of $e[v,T]$ has valuation at least $-u_*$**. In the finite output this follows from the cost $\min(i,g)-r$ and $\rho b_i\in p^{-u_i}L$ for each $i\ge r$. In the tail the cost after evaluation is at least $h-u\ge-u_*$ by (3). The same estimates hold on cutting off the tail in both input and output while retaining the full finite lattice.

## 2. Two expansions of a cofactor

Set
$$
 C(t)=\det(1-tT),\qquad
 B_j(L')=[t^{j-1}]\, C(t)\, L'J(1-tT)^{-1}v\quad (j\ge1).
$$
Then $C(t)\in 1+t\mathbf Z_p[[t]]$ and
$$
                       v_p B_j(L')\ge G_j .                           \tag{5}
$$
To prove this, first use finite sections retaining all of $Y$. The generating function before coefficient extraction is the determinant
$$
                    \det\begin{pmatrix}
                      1-tT&v\\ -e&0
                    \end{pmatrix}.
$$
Expansion in the last row and the identity columns leaves, in degree $j-1$, one evaluation entry and a minor with column $v$ and $j-1$ columns of $T$. This gives $H_j-u$. Alternatively add to the last row the linear combination of the upper rows with coefficients $e$. The last row becomes $(-teT,ev)$. In degree $j-1$ each term now contains an entry of $e[v,T]$ and a minor of size $j-1$ from $[v,T]$, giving $H_{j-1}-u_*$. For $j=1$ the empty minor equals one. This proves both bounds.

The tail output rows of $T$ tend uniformly to zero in lattice coordinates, since the finite input has a finite basis and the tail block is $p^{d-r}S$. The tail coordinates of $v$ also tend to zero. Thus the coefficients of the determinants converge as the cutoff increases. In the bordered determinant a term involving any omitted index requires the corresponding upper output row to contribute an entry of $[v,T]$, and the evaluation row is bounded. Equivalently the finite-section resolvent applied to $v$ converges coefficientwise by iteration on $Z$. This proves (5) and the formal unit assertion.

## 3. Recovery of the omitted digits

Let $\mathcal L_N f=\sum_{n<N}A_n f(n)$. The digit identity $\mathcal L_N U=\mathcal L_{pN}$ and the identities with $J$ give
$$
     \sum_{j\ge1}B_j(\mathcal L_N)t^{j-1}
        = C(t)\sum_{s\ge1}p^{-rs} E_{N,s}\,t^{s-1}.                    \tag{6}
$$
For $M=\lceil N/p\rceil$ the functional
$$
                      L'=(\mathcal L_M U-\mathcal L_N)/p^{m_0}
$$
is integral. Each omitted index has a positive last digit, so the first step of the last digit block contributes all $m_0$ divisible numerator factors and no divisible denominator. Applying the identity $UJ=p^r JT$ to the resolvent gives
$$
 B_j(\mathcal L_N)=p^r B_{j+1}(\mathcal L_M)
              -E_{M,1}[t^j]C(t)-p^{m_0}B_j(L').                       \tag{7}
$$
The middle term is integral since it involves the original unscaled error. As $G_j$ is nondecreasing and tends to infinity, (5) starts a downward induction in $j$ simultaneously for all $N$. Equation (7) gives
$$
              v_p B_j(\mathcal L_N)\ge \min(0,G_j+m_0).
$$
Since $G_1=-u_*$, division by the formal integral unit $C(t)$ in (6) proves the stated precision. For a fixed $N$ the coefficients on the left of (6) are already integral outside the initial segment (2). Integrality on that segment is equivalent on the two sides, again by the unit property. Finally $H_j\ge j-1$ for $j\ge1$, so (2) implies $j\le u-m_0$. This proves the finite test.
