# Exact nullity of the three-adic Bockstein matrix

We use the matrix from (4) of the Bockstein calculation. The following statement is a matrix identity for all sizes. Its application to the arithmetic family requires the hypotheses of that calculation.

**Proposition.** Let $K_b$ be the leading submatrix of order $b$ of the infinite matrix over $\mathbf F_3$ with entries
$$
            [i+j\text{ even}]\,(i+j+2)\binom{i+j}i
                       \qquad (i,j\ge0).
$$
The nullity $\nu(b)$ is given by $\nu(0)=\nu(1)=\nu(2)=\nu(3)=0$ and, for every $A=3^k$ with $k\ge1$ and $0\le r\le A$, by
$$
       \nu(A+r)=\min\{r,A-r,(A-3)/2\},\qquad
       \nu(3A-r)=\nu(r).                                                \tag{1}
$$
In particular every power of three and twice every power of three have nullity zero. The first singular size is ten. The third entry in the minimum matters at the two central values $r=(A\pm1)/2$, even for $A=3$.

## 1. Two identities for the parity parts

For each power of three $a$, including one, define
$$
  C_a(i,j)=[i+j\text{ even}]\binom{i+j}i,\qquad
  S_a(i,j)=[i+j\text{ odd}]\binom{i+j}i,\qquad 0\le i,j<a .
$$
Let $R_a$ denote the signed reversal with entries $(R_a)_{i,a-1-i}=(-1)^i$. It is an involution since $a$ is odd. Suppress the subscript and write $Q=RC$, $D=RS$, $T_{ij}=\binom ij$. Then
$$
          Q=\frac{T+T^2}2,\qquad D=\frac{T^2-T}2 .                       \tag{2}
$$
Indeed
$$
   \binom{a-1-i+j}{j}=[X^j]\,(1+X)^a(1+X)^{-1-i+j}
                     =(-1)^j\binom ij
$$
in the field, since $j<a$ and $(1+X)^a=1+X^a$. This includes vanishing for $j>i$. After multiplication by the row sign the even entries give $\binom ij$ and the odd entries give $-\binom ij$. Binomial convolution gives $(T^2)_{ij}=2^{i-j}\binom ij$ for $j\le i$ and $T^3=I$, proving (2).

In particular $Q,D$ commute, $Q^2+Q+I=0$ and $D^2=Q^2-I$. Thus $C$ is invertible and
$$
  R C^{-1}R= RQ^{-1}=-C-R,\qquad
  2C-S C^{-1}S=R(2Q-DQ^{-1}D)=R(Q+Q^{-1})=-R.                          \tag{3}
$$

## 2. Cutting at the first third

The one-digit decomposition of the matrix in the proposition is
$$
      K_{3A}=C_A\otimes K_3,\qquad
      K_3=\begin{pmatrix}2&0&1\\0&2&0\\1&0&0\end{pmatrix}.              \tag{4}
$$
Indeed for indices $3i+u,3j+v$ with $0\le u,v\le2$, a carry in $u+v$ makes the binomial zero. For $u+v=1$ the factor $u+v+2$ is zero in the field. For the remaining pairs the parity is that of $i+j$, giving (4). These binomial rules follow by expanding $(1+X)^{3m+l}=(1+X^3)^m(1+X)^l$.

Write $B=A/3$. Splitting the top digit of $C_A$ uses the oddness of $B$ and $(1+X)^B=1+X^B$. The leading two by two blocks of (4), each of order $A$, are
$$
             \begin{pmatrix}K_A&W\\W&2K_A\end{pmatrix},\qquad
                 K_A=C_B\otimes K_3,\quad W=S_B\otimes K_3.
$$
The leading block is invertible. Its Schur complement is
$$
                 2K_A-WK_A^{-1}W=-R_B\otimes K_3
$$
by (3). When only the first $A+r$ rows and columns are retained the corresponding Schur complement is just the leading part of order $r$ of this last matrix.

Put $m=3(B-1)/2=(A-3)/2$. The first $m$ positions pair with the last $m$ by a reversed sequence of invertible blocks of size three. The three central positions have block $\pm K_3$, with every leading principal minor nonzero. Thus the rank of the retained complement is zero for $r\le m$, and is $r-m$ for $m\le r\le m+3$. For $r\ge m+3$ the $r-m-3$ retained final positions give independent rows against the complete first $m$ positions and independent columns against the same positions. Their two contributions are disjoint from each other and from the central block. The rank is therefore $3+2(r-m-3)=2r-A$. This proves the first identity in (1).

## 3. Cutting at the last third

The leading submatrix of order $3A-r$ in the invertible matrix $K_{3A}$ has the same nullity as the trailing block of order $r$ in its inverse. Indeed multiplication by $K_{3A}$ identifies the first kernel embedded in the first coordinates with the second embedded in the last coordinates.

Reverse the order in the latter block. By (4) and (3), its first tensor factor is the leading part of $-C_A-R_A$ up to signs on rows and columns. Only positions among the first $A/3$ can occur since $r\le A$, so the $R_A$ term is absent. The reversed $K_3^{-1}$ is
$$
          \begin{pmatrix}1&0&1\\0&2&0\\1&0&0\end{pmatrix}
                 =\operatorname{diag}(2,1,1)K_3\operatorname{diag}(1,1,2).
$$
Thus the reversed block is $K_r$ up to invertible diagonal scalings, even if $r$ is not a multiple of three. This proves the second identity in (1). The initial values follow from $K_3$ itself.

## 4. Number of invertible sizes and checks

Let $N_t$ count the positive $b\le3^t$ with $K_b$ invertible. Then
$$
                  N_t=10\cdot 2^{t-2}-1 \qquad(t\ge2).
$$
Indeed $N_2=9$. For $A=3^{t-1}\ge9$ no size strictly between $A$ and $2A$ contributes. The sizes from $2A$ through $3A$ contribute $N_{t-1}+1$ by reflection including the empty size. This gives $N_t=2N_{t-1}+1$.

The [direct check](check_nullity.py) generates the entries from Pascal's rule and performs elimination over $\mathbf F_3$ without using the decomposition (4). At step $b$ it has reduced the first $b$ full rows to a basis with distinct leading positions. Restricting to the first $b$ coordinates preserves exactly the basis elements with leading position before $b$, so one elimination tests all leading sizes. The [output](check_nullity.txt) agrees with (1) for every size through $2187$, with $319$ invertible positive sizes. Run `python -B check_nullity.py` with Python 3.10 or later.
