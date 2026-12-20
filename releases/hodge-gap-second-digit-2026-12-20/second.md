# All low rows of the second digit, including after deletion

Use the pairing, central reduction and notation of center.md in the preceding projection notes. We strengthen its equation (2) to include the last low row and give a dual test on high columns. All formulas are necessary conditions. They apply to any filtered self-adjoint commuting endomorphism with integral diagonal after minimal clearing of a putative denominator.

## 1. On the original list

Fix an allowed odd prime, $d\ge5$, $g=\lfloor(d-1)/2\rfloor$, $e=\lfloor d/2\rfloor$, $D=d-2$, $\eta=(-1)^{d-1}$. Work in the exactly paired basis of the [introduction](README.md). Use the letters $X$ for the integral numerator of the endomorphism and $x$ for a series variable. Write $N=X\bmod p$, $\tau_j=X_{jj}/p\bmod p$ and $s_i=N_{i,i+1}$ when both indices are present. The inverse form is $C_*=\left(\begin{smallmatrix}0&\eta J\\J&0\end{smallmatrix}\right)$ for the reversal $J$ of size $g$. In the preceding notation
$$
 \begin{gathered}
    T=\operatorname{diag}(p^i),\qquad
    T^{-1}B=\begin{pmatrix}1&0\\ JF&p\end{pmatrix}M_0,\qquad
    p^{-1}T^{-1}XT=\begin{pmatrix}L_1&C_1J\\0&JL_1^tJ\end{pmatrix},\\
    Z_* = L_1^t F-F L_1-FC_1F,\qquad Z=\bar Z_*,\qquad
    D_1=\overline{L_1+C_1 F}.
 \end{gathered}                                                       \tag{1}
$$
The powers in $T$ use actual indices, skipping $g$ in even order. Write $U^0$ for the low rows of $M_0$, $U=\bar U^0$. Recall that $M_0$ preserves $C_*$, both reduced expressions in (1) are integral before reduction, and
$$
       U C_* U^t=0,\qquad N=C_*U^t ZU,\qquad U N=0 .
$$
In particular $N$ is strictly upper triangular and $Z\ne0$. The matrix $\bar L_1$ has diagonal $\tau_i$ and first superdiagonal $s_i$, with the other entries zero.

For $x_i=D/2-i$ and low $i,k$, write
$$
           F_{ik}=(-1)^{D-i}\sum_{m,l\ge0}(-p)^m p^l P_m P_l
                                          H(x_i+m,x_k+l).
$$
Here $P_m$ are the Laurent coefficients and $H$ the logarithmic kernel. Its coefficient satisfies $v_p(H(y,x))\ge-\min(v_p(2y),v_p(2x))$. Thus $p^{g-1-i}F_{ik}$ is integral, using $v_p(2r+1)\le r$ for $r=g-1-i+m$ in odd order and $v_p(2r+2)\le r$ in even order. The same estimate holds on columns. In odd order only $i=g-1$ and, at three, possibly $i=g-2$ contribute to the reduction. Indeed for $r\ge2$ the inequality $2r+1<3^r$ is strict. Write $v^t=\bar F_{g-1,:}$ and $w^t=\overline{p F_{g-2,:}}$ in odd order. The bound on $(C_1)_{ik}=p^{D-1-i-k}X_{i,D-k}$ now shows
$$
  \overline{C_1F}=
   \begin{cases}
     0& d\text{ even},\\
     e_{g-1}\big(N_{g-1,g}v^t+N_{g-1,g+1}w^t\big)&d\text{ odd}.
   \end{cases}                                                       \tag{2}
$$
Here $e_{g-1}$ is the last coordinate vector. In the first row of the kernel formula used for $v^t$, the only possible positive shift contributing is $m=1,l=0,p=3$. For $w^t$ only zero shifts can contribute. This also follows directly from the same bound with $r=g-1-i+m$.

On monomials use the first $g$ coefficients of
$$
  \mathcal Q(f)=\phi_0(x)\sum_{a=0}^{p-1}
          \prod_{\nu\in\alpha}\frac{(x+\nu)_a}{(x+1)_a}\, f(x+a),
 \qquad
  \bar\phi_0(x)=(1-x^{p-1})^{-d/2}
       \prod_{\nu\in\alpha}\prod_{j=1}^{[\nu-1]_p}(1+x/j).
$$
Call this lift $U^+$, taking any unit lift of $\bar\phi_0$ modulo $p^2$. In particular its reduction on the low space is the low square of $U$.

**Lemma.** For $0\le j<g$ let $\hat N_j$ be any polynomial of degree $<j$ lifting the column $N_j$. On **all** $g$ rows,
$$
          (D_1-\tau_j)U_j-U^+\hat N_j/p
                  \ \in\operatorname{span}(U_l:l<j)\pmod p .           \tag{3}
$$

Indeed the low block of $M_0 X M_0^{-1}$ in overlap.md (1) gives
$$
                      U^0 X=p(L_1+C_1F)U^0\bmod p^2.
$$
Reading column $j$ proves (3) with $U^0$ in place of $U^+$. In order to change the lift, consider any integral polynomial $f$ of degree below $g$ killed by $U$ modulo $p$. In the true digit series the division tail is in $p^{g+1}\mathbf Z_p\langle z\rangle$ by the earlier bound $d-1-\lfloor\log_p d\rfloor\ge g+1$ for $d\ge5$. All high coordinates of $Bf$ are divisible by $p^{g+1}$ as well. Indeed the high row of index $D-k$ equals $p^{D-k}$ times row $k$ of $FU^0$ plus $p^{D-k+1}$ times an integral row. Use $U^0 f\in p\mathbf Z_p^g$ and $p^{g-1-k}F_{k,:}$ integral. Hence rewriting in monomials changes no low coefficient after dividing row $i$ by $p^i$ modulo $p^2$, even for $i=g-1$. Changing the unit lift multiplies the series by $1\bmod p$ and leaves the quotient on this kernel unchanged modulo $p$. This proves the lemma.

## 2. Transposition on a pair of kernel vectors

For a vector $w$ of length $g$ put $f(w)=C_* U^t w$. This parametrizes $\ker U$ bijectively. Use the original degree flag on the $2g$ coordinates. For $w,v$ such that $f(w),f(v)$ have leading indices of sum $<D$, set
$$
                 \mathcal B(w,v)=w^t U^0\widehat{f(v)}/p\bmod p,
$$
where the lift respects the leading index. A zero vector gives zero. Since $w^t U$ vanishes at all positions below the opposite of the leading index of $f(w)$, the expression is independent of the lift. Moreover
$$
                         \mathcal B(w,v)=-\eta\,\mathcal B(v,w).         \tag{4}
$$
To see this, lift $w,v$ and write $C_*(U^0)^t\hat v=\widehat{f(v)}+p z_v$, and similarly with $w$. The two full lifts on the left pair to zero by $U^0 C_*(U^0)^t=0$. So do the two flag-respecting lifts by their degrees. Subtract the two identities, divide by $p$ and reduce. Since $(U^0)^t$ followed by $C_*$ has image killed by $U^0$, we have $w^t U z_v=-\mathcal B(w,v)$, giving (4).

The same low block of the commutator used in (3) gives, for every input index $j$ and $w^tU_l=0$ for $l<j$,
$$
                  w^t(D_1-\tau_j)U_j=\mathcal B(w,ZU_j).               \tag{5}
$$
In fact $f(ZU_j)=N_j$ has degree $<j$, and $f(w)$ has degree at most $D-j$. For $j\ge e$ we may compute the right side as
$$
                  -\eta\,(ZU_j)^t U^+\widehat{f(w)}/p                 \tag{6}
$$
by (4) and the proof of the lemma. Thus no second-digit lift of a high basis polynomial is needed.

## 3. Descent through arbitrarily many pairs

Delete $s$ pairs $(\nu_l,1-\nu_l)$ with $\nu_l\equiv0\bmod p$, retaining $c=d-2s\ge5$. Use subscripts $d,c$ for the two sets of indices and $\chi=(-1)^s$. Let $E$ insert $s$ initial zero rows, and let $D_\chi=\operatorname{diag}(1_{g_c},\chi 1_{g_c})$. Recall from the central reduction that
$$
 U_{d,\mathrm{mid}}=E U_c D_\chi + U_{d,<s} B_0,\quad
 Z_c=\chi E^t Z_d E\ne0,\quad N_c=C_{*,c}U_c^t Z_c U_c
               =D_\chi N_{d,\mathrm{mid,mid}}D_\chi .
$$
Here $B_0$ has zero low columns. The first $s$ rows of the low block of $N_d$ are zero, and $Z_d U_{d,<s}=0$. These identities imply $U_c C_{*,c} U_c^t=0$ by pairing rows annihilating the first $s$ columns in the original isotropy identity. Those columns pair only with the final $s$ columns.

Put $\tau_{c,j}=\tau_{d,s+j}$ and $D_{1,c}=E^tD_{1,d} E$. Then $D_{1,d} E=E D_{1,c}$ by the vanishing of $s_{s-1}$ for $s>0$. The formulas for $D_1$ in (1)–(2) still hold, using the central $N_c$ and the signed central submatrix $\chi E^t F_d E$ for the correction. Indeed the two cross entries of $N$ and the two rows of the correction both acquire $\chi$. Also $D_{1,d}$ preserves the span of $U_{d,<s}$ by (3), since $N_d$ kills the first $s$ input columns.

We claim (3) and the equality of the left side of (5) with (6) hold for the retained list. These claims use just its digit formula and kernel basis. They assume no geometric realization of this list.

For a retained low polynomial $f$ in $\ker U_c$, $\mathcal Q_c(f)$ vanishes modulo $p$ as a full series. Indeed the translation sum is a polynomial in $x^p-x$ of degree below $g_c$ in that variable. This follows from $\deg D_0=c(p-1)/2$, $\deg f\le g_c-1$ and the degree drop of at least $p-1$ in a sum of translates. Thus its first $g_c$ coefficients suffice. For $s>0$ put $b_0=\sum_l\nu_l/p$. By the product identity (5) of the preceding central reduction,
$$
      \mathcal Q_d(z^s\hat f)/p\equiv
             x^s\mathcal Q_c(\hat f)/p
                   -b_0\mathcal Q_d(z^{s-1}\hat f)\pmod{p,x^{g_d}}.      \tag{7}
$$
Here division uses the indicated truncated coefficients. For completeness, the extra digit weights times $\prod_l(x+a+\nu_l)$ equal $\prod_l(x+\nu_l)$ times a product of $1-\nu_l^2/(x+j)^2$ for $1\le j\le a$. The latter is one modulo $p^2$. The two prefactors agree modulo $p$ because each deleted pair contributes $1-x^{p-1}$ to the numerator. Expanding the product polynomial through its first correction gives (7). Full-series vanishing removes the potentially missing last coefficient.

For a low column $j$ use $\hat f=\widehat{N_{c,j}}$. Formula (7) in (3) at column $s+j$ has an error in earlier columns. All other terms start with $s$ zero rows. The triangular initial square of $U_{d,<s}$ then removes those $s$ columns and proves (3) at order $c$.

For a high column $j$, lift $w$ in (5) to the unique $w_d$ over the residue field with $E^t w_d=w$ and $w_d^t U_{d,<s}=0$. It kills the original columns below $s+j$. Its kernel vector $f_d(w_d)$ equals $\chi z^s f_c(w)$, since it is low, its middle part has that value by reversal and the first $s$ coordinates vanish by low-column injectivity on the initial triangle. Apply (6) with the lift $\chi z^s\widehat{f_c(w)}$. The error in (7) dies after applying $(Z_d U_{d,s+j})^t$, since $N_{d,s+j}$ has degree $<s+j$ and the error uses only columns of indices at most $s-1+D_c-j$. Moreover $E^t Z_d U_{d,s+j}=Z_c U_{c,j}$. The left side of (5) gains the factor $\chi$ because $D_{1,d}$ preserves the initial column span. Cancel $\chi$ to prove the high-column assertion.

In particular the Bockstein on the retained low kernel is available on all rows in (3), even if the original order has no upper bound.
