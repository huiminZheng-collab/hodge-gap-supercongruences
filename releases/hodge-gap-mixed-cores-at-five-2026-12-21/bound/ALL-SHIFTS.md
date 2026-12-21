# Leading determinants when all five shifts are retained

Use the residue counts and notation of [the small determinant lemma](MIXED-LOW.md). We record how to remove its lower bound on $W$ in the determinant calculation. Assume $a\ge2$, $W\ge1$ and let $q=5^{\min(v_5(X),v_5(W))}$, $x=X/q$, $w=W/q$.

For a series $f$ denote by $Hf$ the full normalized shifted sum at five. Write $D_0=D_2^XD_4^W$ and let $H_0$ use that polynomial and its corresponding output factor $(1-T^4)^{-X/2-W}$. The identity
$$
     (T+b)\bigl(1-(T+b)^4\bigr)=T-T^5\qquad(b\in\mathbf F_5)
$$
implies $H(T^a f)=T^a H_0(f)$ exactly. The first $a$ rows on the first $a$ columns are lower triangular with diagonal one, and the upper right block is zero. Hence the leading determinant of size $a+n$ equals the leading determinant for $H_0$ of size $n$. At $n=kq$ the latter equals the $q$-th power of the leading determinant of size $k$ for $(x,w)$. This follows by grouping input and output degrees modulo $q$ after dropping the unit output factor. Each shifted input $(T+b)^j f(T^q+b)$ involves only residue indices at most $j$ and the diagonal coefficient of $(T+b)^j$ is one. For a block of size $a+kq$ the flag condition for the actual list is $2k<x+2w$.

Row $a$ in the first two columns still has entries $(f_a+\Gamma,f_{a-1}+\Gamma)$ from the small determinant lemma since all shifts $b\ge2$ vanish through that row by $W\ge1$. If $\Gamma\ne-1$ the leading square of size $a+1$ has determinant $1+\Gamma$, provided it is in range. Assume henceforth $\Gamma=3^{x+w}=-1$.

## Direct small blocks

When $w\ge3$ the two-shift calculation gives $k=2$ if $5\nmid x$ and $k=3$ otherwise. In the second case $w=3,x=0$ cannot have $\Gamma=-1$. Thus $2k<x+2w$ holds. For $w=1$ or $2$ the additional shifts are needed. Work after multiplying the output by the reciprocal of the shift-zero coefficient. The shifted factors at 1 and 2 are
$$
 R(T)=\frac{D(T+1)}{D(T)},\qquad S(T)=\frac{D(T+2)}{D(T)}=R(T)R(T+1),
 \qquad D=D_2^xD_4^w .
$$

* If $w=2$ and $x\ge4$, $x\equiv0\bmod4$. For $5\nmid x$, the size-two determinant is $-x$. For $5\mid x$ the coefficients satisfy $R=-1-2T^2\bmod T^3$ and $S=T^2\bmod T^3$. Indeed $D_2(2)=1$ and $D_4'(2)=1$. The shifts at 3 and 4 vanish through degree two. The first column of the size-three square is $(0,0,-1)$ and its determinant is $-2=3$ in $\mathbf F_5$.
* If $w=1$ and $x\ge5$, $x\equiv1\bmod4$. The size-two determinant is $1-x$. If $x\equiv1\bmod5$, then $x\ge21$. Now $R=-1-T$ and $S=T+3T^2$ modulo $T^4$. The shifts at 3 and 4 vanish through this range. The size-four matrix after the left multiplication is
$$
 \begin{pmatrix}
 0&-1&-1&-1\\
 0&1&1&4\\
 3&1&4&0\\
 0&3&2&4
 \end{pmatrix}
$$
and its determinant is 1 modulo five.

The two exceptional pairs are $(x,w)=(0,2),(1,1)$. In either case $G-a<2q$. For any $1\le n\le G-a$, grouping the stripped matrix by residues modulo $q$ gives a triangular block matrix. Each nonempty diagonal block is a leading square of the reduced pair, and at least one has size one since $n<2q$. Its sole entry is $1+\Gamma=0$. Thus all the allowed enlarged leading squares are singular. This identifies a limitation of this determinant test alone.

In the two exceptional families a fixed core with $n_3(C)=c_3$, $n_2(C)=c_2$ leaves only one free variable after fixing $q$. For the free multiplicities on $O_2,O_3,O_4$ one can substitute $x_{\rm free}=qx-c_3$ and $z_{\rm free}=qw-c_2-y_{\rm free}$. The simultaneous congruences through modulus $5^a$ then require only the powers $q=5^e$ for $e<a$ and one common residue $q=0\bmod5^a$ for all $e\ge a$. The phase is already fixed. This reduction does not assert that any of these congruence systems has a geometric solution.
