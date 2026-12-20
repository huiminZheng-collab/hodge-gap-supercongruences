# The diagonal on an initial interval at three

Use the setting and notation of [the low kernel calculation](single-entry.md), with $P=3^t$, $h=2P+2b$, $b\ge2$. Delete all pairs of residues $(0,1)$. Put
$$
          n=P-2b,\qquad g=P+b-1,\qquad
          \eta=\min\{3^k:k\ge0,\ 3^k\ge b\}.
$$
In this note $\eta$ denotes the indicated power of three. Assume $n\ge6\eta$. We write $\tau_i$ for the central diagonal entries of the scaled commutation equation after division by $3$, reduced modulo $3$.

**Lemma.** There are $\theta_0,\theta_1\in\mathbf F_3$ such that
$$
                  \tau_i=\theta_{i\bmod 2}\qquad(0\le i<n).             \tag{1}
$$
No restriction to binary diagonal entries is needed.

## 1. From the actual commutation equation to a finite flag

By (9) of the low kernel calculation, no nonzero polynomial of degree below $n$ is killed by $U$. Since $N$ is strictly upper triangular and $UN=0$, its columns $N_j$ vanish for $0\le j\le n$. Thus every first-superdiagonal entry $s_i=N_{i,i+1}$ vanishes for $i<n$.

Use the second-digit condition (2) of the earlier central reduction, which follows from the full commutation equation for the original data. The condition is valid on the retained interval even when the shorter list is not a union of rational orbits. For clarity, in original low column $s+j$ after $s$ deletions, the reduction of the scaled endomorphism is zero for $j\le n$, by the vanishing of the first $s$ rows of its low block and the central formula for $N$. Thus one may take the zero polynomial as a lift there. In rows $s,\ldots,s+n-1$ all superdiagonal terms drop out, and in rows below $s$ the right side also vanishes. The first $s$ columns of the transfer cannot help represent a vector with those initial rows zero, by their initial unit triangle. Removing the shift gives for $0\le j<n$
$$
          (D_\tau-\tau_j)U_j\in\operatorname{span}(U_0,\ldots,U_{j-1})
                         \quad\text{on rows }0,\ldots,n-1,             \tag{2}
$$
where $D_\tau=\operatorname{diag}(\tau_0,\ldots,\tau_{n-1})$. The last row in use is at most $g-2$. In particular no precision in the final normalized low row is being assumed.

Change the input basis to $(z+1)^j$, a unitriangular change which preserves (2) and its diagonal. Let $S f(X)=f(X+1)$, $T=S+S^{-1}$ and $M=T/2$. Define the rational functions
$$
        V(f)=\frac{T(X^{2b}f(X))}{(1-X^2)^b},\qquad u_j=V(X^j).
$$
Their truncations modulo $X^n$ are exactly the new columns by (10) of the low kernel calculation. Each $u_j$ has parity $j$, meaning $u_j(-X)=(-1)^j u_j(X)$. Thus
$$
         (D_\tau-\tau_j)u_j\in\operatorname{span}(u_0,\ldots,u_{j-1})
                             \pmod{X^n}.                               \tag{3}
$$
We use $D_\tau$ on vectors of the first $n$ coefficients only. In characteristic three, $S^3=1$, $M^3=1$, $M^2=2M-1$ and $T^{-1}=(T-1)/2$. In particular $T$ preserves the degree of a nonzero polynomial.

## 2. Connecting the coefficients from index $b$ onward

Put $R=n-2b$. For a polynomial $v$ of degree $<R$ define
$$
                  A(v)=(T-1)((1-X^2)^b v)\bmod X^{2b}.
$$
Then $A(v)=0$ if and only if $v\bmod X^n$ lies in the span of $u_0,\ldots,u_{R-1}$. Indeed the numerator on either side has degree below $n$, so equality after multiplying by $(1-X^2)^b$ holds as polynomials. Applying $T^{-1}$ gives precisely divisibility by $X^{2b}$, with quotient of degree below $R$. Thus by (3), $D_\tau$ preserves all relations among the columns $A(X^j)$ for $0\le j<R$.

For $b\le j<R$ these columns are divisible by $X^b$. Divide by $X^b(1-X^2)^b$ and reduce modulo $X^b$. Writing $j=b+i$ the resulting polynomial is
$$
                 (X+1)^i+(X-1)^i-X^i=T(X^i)-X^i\bmod X^b .              \tag{4}
$$
This follows from $1-(X+1)^2=X(1-X)$ and $1-(X-1)^2=-X(1+X)$ in characteristic three. The columns for $0\le i<b$ form the basis $M^2 X^i$ of the polynomials of degree below $b$. In particular each nonzero coordinate of another column in this basis forces equality of its $\tau$ with the corresponding basis index's $\tau$. This is just invariance of the unique linear relation expressing that column in the basis.

For $0\le k<b$ take $i=2\eta+k$ in (4). Its polynomial is $T X^k$, so in the indicated basis its coordinate polynomial is $M T X^k=2M^2 X^k$. The term at $k$ is nonzero, and so is the term at every $l<k$ of the same parity with $\binom kl\ne0\bmod3$. This connects every even $k$ to $0$, and every odd $k$ prime to three to $1$, always after adding $b$ to obtain the row indices.

For odd $k<b$ divisible by three take $i=\eta+k+1$. Its polynomial is $(S-S^{-1})X^{k+1}$ by Frobenius. This has degree at most $k$, even if $k+1=b$, so no terms are truncated. Its coordinate polynomial is again $(S-S^{-1})X^{k+1}$ since $M(S-S^{-1})=S-S^{-1}$. The terms at $1$ and $k$ are both nonzero since $3\nmid k+1$. Thus the diagonal entries in the full basis interval $b,\ldots,2b-1$ are constant on each parity. All auxiliary indices used here are at most $2b+2\eta-1\le4\eta-1<R$, since $n\ge6\eta$.

For $i\ge b$ the column in (4) vanishes exactly when $i$ is odd and divisible by $\eta$. Indeed for even $i$ the constant coefficient is two. For odd $i$ the first nonzero odd binomial coefficient occurs in degree $3^{v_3(i)}$, by Frobenius in $(1+X)^i$. Every nonzero column only uses basis indices of its own parity. We have therefore proved (1) on $b\le j<R$ except possibly
$$
                              j\equiv b+\eta \pmod{2\eta}.               \tag{5}
$$

## 3. The exceptional residue when $b=\eta$

Suppose first $b=\eta$, so the exceptional indices in (5) are multiples of $2\eta$. For $\deg f\le\eta+1$, Frobenius gives
$$
       V(f)=\frac{(1+X^{2\eta})T f-X^\eta(S-S^{-1})f}{1-X^{2\eta}}.      \tag{6}
$$
For every $j<\eta$ the coefficients of $u_j$ at indices $0,2\eta$ have the form $(c,2c)$. This also holds for $j=\eta$ by parity. The constant column $u_0$ has nonzero coefficients at both positions, so (3) implies $\tau_{2\eta}=\tau_0$. In contrast, at $j=\eta+1$ the two coefficients are $(2,2)$, since the coefficient of $X^\eta$ in $(S-S^{-1})X^{\eta+1}$ is two. Using (3) on these two rows gives
$$
                  \tau_0=\tau_{2\eta}=\tau_{\eta+1}=\theta_0 .
$$
Here $\eta+1$ is in the basis interval since $b=\eta\ge3$. All positive multiples of $2\eta$ below $n$ have nonzero coefficient in $u_0$ by (6), so they all have diagonal entry $\theta_0$.

## 4. Filling in the low and high ends of the interval

For $0\le j<2b$, (3) gives a polynomial $f_j$ of degree at most $j$ such that
$$
         V(f_j)\equiv(D_\tau-\theta_{j\bmod 2})u_j\bmod X^n,\qquad
                  [X^j]f_j=\tau_j-\theta_{j\bmod2}.
$$
The right side vanishes on $2b\le i<R$ except possibly the single residue (5), by the parity of $u_j$. When $b=\eta$ it vanishes on this entire interval by §3.

The coefficients of $V(f_j)$ from index $2b$ on are periodic with period $2\eta$. Indeed after changing its denominator to $1-X^{2\eta}=(1-X^2)^\eta$ the numerator has degree at most $2\eta+j$. The interval $2b\le i<R$ has length $n-4b\ge2\eta$, so it includes a full period. If $b<\eta$ and the tail is supported in just one residue with nonzero value, it equals a nonzero multiple of $X^l/(1-X^{2\eta})$ for some $l\ge2b$. Adding a polynomial does not change its pole of order $\eta$ at $X=1$. This contradicts the defining denominator of $V(f_j)$, whose order there is at most $b$. Hence in both cases $V(f_j)$ is a polynomial.

But if $V(f)$ is polynomial with $\deg f<2b$, its numerator vanishes to order at least $b$ at both $1$ and $-1$. At $1$ the summand $(X-1)^{2b}f(X-1)$ already vanishes to order at least $2b$, so $f(X+1)$ vanishes to order at least $b$, forcing this multiplicity at $-1$ in $f$. At $-1$ the other summand likewise forces multiplicity at least $b$ at $1$ in $f$. This gives $f=0$. Consequently
$$
           \tau_j=\theta_{j\bmod2},\qquad
           D_\tau u_j=\theta_{j\bmod2}u_j \pmod{X^n}
                         \qquad(0\le j<2b).                             \tag{7}
$$

Finally take $f=(X^2-1)^{b-1}$ and $f=X(X^2-1)^{b-1}$. Both have degree below $2b$, and their images have simple poles at $1,-1$ by the same order calculation. Each image is a polynomial of degree at most $\deg f$ plus a nonzero multiple of $1/(1-X^2)$ or $X/(1-X^2)$ according to parity. Thus every row $2b\le i<n$ occurs with a nonzero coefficient of the corresponding parity in one of these two images. Equation (7) now gives (1) throughout.

A useful strengthening of (7) is that any run of $2b$ consecutive rows starting at $2b$ or later and ending below $n$ gives full column rank on $u_0,\ldots,u_{2b-1}$. Indeed a linear combination vanishing on such a run has all its subsequent coefficients zero by the recurrence with denominator $(1-X^2)^b$ and numerator of degree $\le4b-1$. It is then a polynomial, which forces the combination to be trivial as above.

## 5. Finite checks

The [script](check_parity.py) uses the monomial columns of [the digit calculation](check_single_entry.py) before the change to $(z+1)^j$. For each column $j$ it maintains a basis of the row vectors $w$ annihilating the earlier columns in the first $n$ positions. It imposes
$$
                \sum_{i<n} w_i U_{ij}(\tau_i-\tau_j)=0
$$
and then takes the kernel of pairing with column $j$ in that basis. The script checks the parity solution, counts independent equations and separately verifies the first run of $2b$ middle rows. The [output](check_parity.txt) has rank $n-2$ on nine examples, including $b=\eta=3,9,27$. Run `python -B check_parity.py` with Python 3.10 or later. No part of the proof relies on these examples.
