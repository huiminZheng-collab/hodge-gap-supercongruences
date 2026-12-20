# The projection calculation at three

**Theorem.** At $p=3$, for $3\le d\le31$, assume the ordinary extreme-factor hypotheses at $+1$ of the descent theorem. Then
$$
      F(N3^s)-\gamma F(N3^{s-1})\in 3^{rs}\mathbf Z_3
                              \qquad(N,s\ge1)
$$
for every such factor with first positive Hodge degree $r$. There is no condition at an auxiliary prime.

We retain [the projection argument](bands.md), §§1 and 4, and [the row correction](skew.md). At three the simpler restrictions on $Z$ indexed by the difference of degrees do not suffice. We lift the commutation equation one or two more digits as necessary, keeping the higher digits of the unknown projector as independent variables.

## 1. A finite precision bound

Write $D=d-2$, $g=\lfloor(d-1)/2\rfloor$, $e=\lfloor d/2\rfloor$, $\delta=d/2$, $\eta=(-1)^{d-1}$. Low indices are $0,\ldots,g-1$ and high indices are $e,\ldots,D$. Use the basis of skew.md §5, so that the inverse pairing is
$$
 C_*=\begin{pmatrix}0&\eta J\\J&0\end{pmatrix}.
$$
Here $J$ reverses the order of $g$ coordinates. The high basis polynomials have exactly half their original coefficients in degrees below $g$ and are unchanged in higher degrees. This follows from $A=-C[I_-,I_-]$ in the change of basis there. Let $U_j$ denote the low normalized digit column on this basis vector modulo three. The output change adds multiples of $3^g$ to low rows and hence preserves their normalized reductions. Retain the explicit correction $R$ of skew.md (7) without further symmetrization.

For high $i$ and low $k$ put
$$
                  S_{ik}=9\cdot3^{k-i}R_{ik}.
$$
This is integral when $D\le29$. To compute it modulo 27, let $P_b,V_m$ be the coefficients at infinity of skew.md §1, with $V$ reciprocal to $P$. By the grouped formula (10) there,
$$
 S_{ik}\equiv
 \sum_{\substack{m,b\ge0,\ m+b\le2\\2q=i-k+m+b,\ q\in\mathbf Z}}
  \frac{(-1)^{i+q}9\cdot3^{m+b} V_m P_b}{q}
      \sum_{l=0}^{\lfloor(g-1-k+b)/2\rfloor}
             (-1)^l\binom ql\binom{k-b-\delta+3l}{q-1}
                                      \pmod {27}.                     \tag{1}
$$
Indeed each block has valuation at least $2+m+b-v_3(q)$. For $q\le15$ the loss is at most two, so $m+b\ge3$ contributes zero. For $q\ge16$ use $m+b\ge2q-29$ and $2q-29>\lfloor\log_3q\rfloor$, true at 16 and preserved thereafter. Thus $P_1\bmod9$ and $P_2\bmod3$ suffice. Write $Q_j=[z^j]Q(z)$ for the upper-parameter polynomial. The identity
$$
        (1+x)^\delta P(x/(1+x))=x^d Q(1/x)P(x)
$$
in degrees two and three gives
$$
 P_1=\binom\delta2-Q_{d-2},\qquad
 P_2=\frac{\binom\delta3-Q_{d-3}
              +P_1\big(\binom{\delta-1}2-Q_{d-2}\big)}2 .
$$
The residue data determine these two coefficients modulo three. We test all three lifts of $P_1$ modulo nine.

## 2. Keeping the higher digits of the projector

Suppose the projection $\mathcal P$ is nonintegral and $u\ge1$ is the smallest power exponent such that
$$
 X=3^u\mathcal P=\begin{pmatrix}L&T\\0&V'\end{pmatrix}
$$
is integral. Write $N=\bar X$ and $\pi_i=\mathcal P_{ii}$. In the new basis the proof of bands.md (1) applies unchanged, with the low-by-low block of the inverse pairing now zero. In particular there exists $Z\ne0$ over $\mathbf F_3$ satisfying
$$
    Z^t=\eta Z,\qquad U_i^t Z U_j=0\quad(i+j\le D),\qquad
    N_{ij}=\eta U_{D-i}^t Z U_j \quad(i<g).                           \tag{2}
$$
Self-adjointness gives $V'_{ih}=L_{D-h,D-i}$ exactly.

Set $x_j=3^{u-1}\pi_j$ for $j<g$, so $L_{jj}=3x_j$. The lower left block of bands.md (2) gives
$$
 3^{k-i-1}(V'R-RL-RTR)_{ik}\equiv Z_{D-i,k}\pmod3 .
$$
Multiplying by nine and substituting $S$ gives the linear system
$$
\begin{aligned}
0\equiv{}&(x_{D-i}-x_k) S_{ik}-9 Z_{D-i,k}\\
 &+\sum_{h=1}^3 3^{h-1}
     \big(L_{D-i-h,D-i} S_{i+h,k}-S_{i,k-h} L_{k-h,k}\big)\\
 &-9\sum_{\substack{g-3\le j<g\\e\le h\le g+2}}
              \xi_{ij}N_{jh}\zeta_{hk}\pmod {27},                     \tag{3}\\
 \xi_{ij}={}&3^{g-1-j}S_{ij}/9,\qquad
 \zeta_{hk}=3^{h-g}S_{hk}/9.
\end{aligned}
$$
Each term with an absent index is omitted. In the first sum a displacement $h\ge4$ contributes zero by integrality of $S$. In the second sum $\xi_{ij}=3^{g-1-i}R_{ij}$ and $\zeta_{hk}=3^{k-g}R_{hk}$ are integral by skew.md (2), and their product has precisely the scaling $3^{k-i-1}$ on $R_{ij}R_{hk}$. Only their residues are required. The displayed ranges follow since $S$ is integral, and knowing $S$ modulo 27 suffices even after division by nine.

Take a basis $Z^{(t)}$ of the first two conditions in (2), and let $N^{(t)}$ denote the corresponding low rows in the last condition. Use integer representatives and write
$$
 Z=\sum_t z_t Z^{(t)}\bmod3,\qquad
 L_{j,j+h}=\sum_t z_t N^{(t)}_{j,j+h}+3y_{j,j+h}
                    \quad(1\le h\le3).
$$
There is no constraint on the lifts $z_t$ beyond their residues. The variables $y$ may be arbitrary, and those with $h=3$ drop out of (3). For the mixed term only the reduction of the same $N$ is used. Hence (3) is a homogeneous system modulo 27 in $z,x,y$. Every actual nonintegral projection supplies such a solution with $\bar z\ne0$.

To compute the reductions of the solutions, choose a unit pivot and eliminate it from every remaining row, all at the current modulus. Save the reduction of each pivot equation modulo three. Once all remaining rows are divisible by three, divide them and the modulus by three and continue. The saved equations give exactly the reduced solution space. Indeed a vector satisfying them lifts by freely lifting the unpivoted variables and solving the pivot equations in reverse order at their respective moduli. In particular the computation never divides a row by three while retaining its old modulus.

## 3. Exhaustion and application

All complementary residue multisets have the form
$$
       (0,1)^a,\quad 2^{\,d-2a},\qquad 0\le a\le\lfloor d/2\rfloor,
$$
where exponents indicate multiplicity and $a=m_0$. The ordinary condition fails exactly when $a=0$ and $d$ is odd, since $F(3)\equiv1$ for $a>0$ and $F(3)\equiv1+(-1)^d$ otherwise.

Run python -B three.py with [three.py](three.py) and [bands.py](bands.py) together, using Python 3.10 or newer. The [output](three.txt) counts each residue pattern once for $5\le d\le31$. There are 360 systems modulo 27, three per ordinary pattern for which (2) allows nonzero $Z$.

| First applicable conclusion | Count |
| --- | ---: |
| Nonordinary | 14 |
| Equation (2) forces $Z=0$ | 129 |
| Equations (2) and (3) force $Z=0$ | 114 |
| $a>0$ and $3\mathcal P$ integral suffices | 4 |
| $a=0$ and the column of index two suffices | 2 |
| Total | 263 |

In every ordinary case every solution with $\bar x=0$ has $\bar z=0$. Thus $u\ge2$ is impossible. For $a>0$, bands.md §4 now gives sharp precision. For $a=0$ only $d=24,26$ still admit $\bar z\ne0$ in the linear test. In both cases the program verifies on the entire reduced solution space that
$$
        \bar x_0=\bar x_2,\qquad N_{0,2}=N_{1,2}=0 .
$$
If $u=1$ and the extreme factor has $r\ge2$, then $\pi_0=1$ implies $\pi_2=1$ and hence $r=2$. Since $N$ is strictly upper triangular, its entire column of index two vanishes, so $\mathcal P b_2$ is integral. Again bands.md §4 gives sharp precision. Integral projections already suffice. This argument treats factors of dimension at least four. The earlier two-dimensional theorem covers $3<d-1$.

## 4. Small orders

At $d=3$ use the large-prime theorem. At $d=4$ the pure part is two-dimensional. Apply the endpoint argument of bands.md §6 with $p=3$, $w=3$. The tail $R_0 1$ has valuation at least three because $v_3(4+2j)\le j$ for every $j\ge0$, by inspection at $j=0,1$ and $4+2j<3^{j+1}$ thereafter. The paired vector has unit leading coefficient, so $v_3(\beta)\ge2$. It suffices that $C(i,j)$ vanish modulo three for $0\le i,j\le b_*$, where $b_*=\min_v[-v]_3$. If $a>0$ then $b_*=0$ and alternation suffices. Otherwise $b_*=1$ and $Q(z)\equiv(z+2)^4$. Thus
$$
             C(0,1)=1-\frac{Q(1)-Q(0)}2\equiv1+\frac12=0\bmod3 .
$$
This establishes the endpoint as well.
