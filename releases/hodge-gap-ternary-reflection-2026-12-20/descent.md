# Integral projection in every even order at three

Use the setting and the self-dual lattice of the [introduction](README.md). Use the ordinary degree flag, including its skip in even order. Graded integrality means that the scalars on this flag belong to $\mathbf Z_3$.

**Theorem.** At $p=3$ and argument $+1$, for every allowed list of even order $d$, each filtered self-adjoint endomorphism of the pure part commuting with the actual transfer and integral on the graded pieces preserves the lattice. There is no restriction on the number of deleted complementary pairs. In particular the orthogonal projector onto any actual stable subspace with symmetric induced degrees is integral.

## 1. All assumptions needed for descent

Delete the pairs of residues $0,1$, leaving even order $h$. For $h\le50$ use center.md in the projection notes. Its commutant conclusion in the finite range has no even-order exception. Suppose $h>50$. For any auxiliary even order $r=2e$ write
$$
                 G_r=e-1,\qquad E_r=\mathbf F_3^{G_r}.
$$
In this space take the first $G_r$ rows of the normalized digit operator with all residues $2$, on the first $G_r$ monomials. Write $H_r$ for the image of this square and $H_{r,<i}$ for the span of the columns of degree strictly below $i$. Let $\partial_r$ be the Bockstein from its kernel to its cokernel, obtained by applying the lifted square and dividing by three. Put
$$
      W_r=H_r^\perp,\qquad
      \mathcal R_r=\{\lambda\in W_r:\lambda^t\partial_r=0\}.
$$
Perpendicular denotes the annihilator in the dual. The lifts in [the reflection theorem](lift.md) compute this Bockstein for the retained data. Each complementary pair of residues $2,2$ has parameter polynomial $(X+1/2)^2$ modulo nine. The choice of common unit lift is immaterial on the kernel, by second.md of the second-digit notes.

Suppose the theorem fails. As in center.md, clear a denominator minimally. The central reduction and second.md supply a **nonzero** alternating form $Z_h$ on $E_h$, a strictly upper triangular reduction $N$ on the full retained space, and a low matrix $D_1$. In this proof maps such as $Z_h:E_h\to E_h^*$ are identified with their matrices in the indicated bases. Write $U$ for the full reduced low rows and $U_j$ for one column. They satisfy
$$
       N=C_* U^t Z_h U,\qquad UN=0,\qquad
       D_1=\operatorname{diag}(\tau_i)+B,\qquad B_{i,i+1}=N_{i,i+1},
$$
where $U$ has full row rank, $C_*$ is the invertible inverse pairing matrix and $B$ here denotes just the superdiagonal. These statements concern the actual transfer at the original order followed by deletion. Auxiliary orders below will use no geometric realization.

Write $\mu_r$ for the nullity of the square at order $r$. At $h$ a low column $N_j$ is a low kernel vector of degree $<j$. Thus if $\mu_h=0$ then $Z_h H_h=0$ by injectivity of $C_*U^t$, and $H_h=E_h$, impossible. For any $r=2e$ with $\mu_r>0$ put
$$
                         a_r=e-3\mu_r .
$$
This is the first missing degree by filtered-reflection.md of the short-interval notes. In particular $Z_h H_{h,<a_h}=0$. We use two conditions at an auxiliary order:
$$
          Z_r H_{r,<a_r}=0,\qquad Z_r H_r\subset\mathcal R_r .           \tag{1}
$$
Only the second condition remains to be verified at $h$.

## 2. The only use of the full commutator

Take the unique power $P$ of three with $2P\le h<6P$. If $h=2P$ the Hankel recursion gives $\mu_h=0$. For $2P<h<3P$ use the theorem of the short-interval notes. The equality $h=3P$ is impossible by parity. If $h=4P$, reflection to $2P$ also gives nullity zero. This leaves two possibilities.

* For $3P<h<4P$, write $h=4P-2b$, $1\le b<P/2$. Here $P\ge27$. Use §1 of the [pole calculation](reflected-poles.md), the [reflected flag](reflected-flag.md) and §1 of the [superdiagonal proof](superdiagonal.md).
* For $4P<h<6P$, write $h=6P-2b$, $1\le b<P$. Here $P\ge9$. By the rank recursion $\mu_h=\nu_0(b)>0$, so $b\ge4$. Thus $2P\le G_h\le3P-4$, allowing the further comparison in §1 of the pole calculation. Use the [upper flag](upper-flag.md) and §2 of the superdiagonal proof.

In either case $D_1$ is diagonal and constant on each parity on all $G_h$ low rows. This includes the last row. Since the shifted columns $U((z+1)^j)$ have parity $j$, the image $H_h$ is preserved. Therefore second.md (3) modulo $H_h$ gives $\partial_h(N_j)=0$ on each low column. As explained in singular.md §1 of the second-digit notes, $w\mapsto C_*U^t w$ identifies $W_h$ with the low kernel and $(w,v)\mapsto w^t\partial_h(C_*U^t v)$ is symmetric, also after deletion. Since $ZU_j$ maps to $N_j$ it lies in $W_h$ and by symmetry in $\mathcal R_h$, proving (1) at $h$. Here $Z=Z_h$.

## 3. Iteration without a smaller commuting endomorphism

Suppose (1) holds at $r$ and $3Q<r<6Q$ for a power of three $Q$. Put $r'=6Q-r$ and $s=r-3Q$. The nullities agree and $G_r=G_{r'}+s$, $a_r=a_{r'}+s$. Positivity of the nullity excludes $r'=2,4,6$, so all steps are within the range of the reflection theorem. Write $I:E_{r'}\to E_r$ for multiplication by $(-x)^s$ in coefficient coordinates. This map is zero padding with a common sign.

By the reflection theorem we have, for $0\le l\le G_{r'}$,
$$
 \begin{aligned}
        E_r&=H_{r,<s}\oplus I E_{r'},\\
        H_{r,<s+l}&=H_{r,<s}\oplus I H_{r',<l},\\
        I^t\mathcal R_r&=\mathcal R_{r'}.
 \end{aligned}                                                         \tag{2}
$$
Indeed the first $s$ columns restrict bijectively to the first $s$ rows, and the remaining transformed input columns are triangular with leading coefficient one. Thus $I$ induces an isomorphism on cokernels. The kernel isomorphism and (3) of the reflection theorem, divided by three, identify the Bockstein images under this isomorphism. Taking annihilators proves the last assertion.

Define $Z_{r'}=I^t Z_r I$. The two signs cancel, so in argument coordinates $x=G_r-i$ this just keeps $1\le x\le G_{r'}$. Both conditions (1) descend by (2). Moreover, $Z_{r'}=0$ would imply $Z_r=0$, since $Z_r$ already kills $H_{r,<s}$ and is alternating. Hence every restriction is nonzero. This deduction requires no commutation equation at the smaller order. In particular we never assume that its triangular multipliers, high input vectors or exterior correction come from a new geometric realization.

## 4. Returning to the original correction

Each step decreases the positive even order, so iteration ends at
$$
         r_0=2P_0+2b_0,\qquad P_0=3^{t_0},\qquad
                       1\le b_0<P_0/2,\quad t_0\ge1 .
$$
Here again the endpoints $2P_0$ are excluded by the positive nullity. At this order, with $g_0=P_0+b_0-1$, the interpolation of the second-digit notes and (2) of reduction.md in the short-interval notes give the coordinates of $W_{r_0}$ and $\mathcal R_{r_0}$ used in §5 of the pole calculation. Explicitly at argument $P_0-\delta$, $1\le\delta<P_0$, the value up to a common unit is
$$
       (-1)^{l-P_0}\left(a_l+
          \sum_{\substack{0\le j<b_0\\j\equiv l\ (2)}}\binom lj a_j\right),
                         \quad l=\delta-1,\quad a_j=0\ (j\ge b_0).
$$
The radical is given by $a\in\ker K_{b_0}$. These interpolation formulas only use $2b_0<P_0$, and for $P_0=3$ the single coordinate suffices.

At least one reflection has occurred. The last step into $r_0$ was from $6Q-r_0$ for some $Q\ge P_0$. Consequently
$$
       G_h\ \ge\ 3Q-P_0-b_0-1\ \ge\ 2P_0-b_0-1 .
$$
For $P_0\ge9$ this is at least $P_0+P_0/3$. For $P_0=3$ the same required bound follows from $h>50$. The actual correction at $h$ thus has every row and column required in the embedded square assertion in [§5](reflected-poles.md) of the pole calculation. Its parity and superdiagonal were proved in §2. Apply that assertion using $Z_{r_0} H_{r_0}\subset\mathcal R_{r_0}$ from (1). It yields $Z_{r_0}=0$, the desired contradiction.
