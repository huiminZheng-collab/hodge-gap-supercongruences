# Gap two at seven when all six leading minors vanish

Assume the same local geometric input and notation as [mixed.md](mixed.md), with no deletions, \(d>50\), and a nonhalf orbit present. **For the four cases left in [the joint rank test](bridge.md), if \(m_i=0\) for \(1\le i\le6\), the gap must be \(r=1\).** Section 1 gives a criterion valid at any odd prime.

## 1. A return criterion for rank one

In the notation of mixed.md §1 put \(\mathcal W=\Psi^{-1}W,\ \mathcal A=\Psi^{-1}A\). Suppose \(r\ge2,\ g>1\). These closed rational spaces are invariant under \(T\), and \(z\in\mathcal W,\ v\in\mathcal A\) by the projection and \( \Psi v=B(B-\gamma)1\). For any compact \(R=T^m/p^b\) preserving a lattice commensurable with \(Z\) and satisfying \(b<md\), the stable-image argument of [shared-line.md](../hodge-gap-all-orders-at-five-2026-12-21/shared-line.md) applies to \(R\). Indeed if \(\Psi f=0\), then \(UJf=\mathcal D a\) and
\[
       JR^n f=p^{d(mn-1)-bn}\mathcal D S_0^{mn-1} a\longrightarrow0
\]
for the integral zeroth digit operator \(S_0\) without the factor \(p^d\). Thus \(\Psi\) is injective on the stable summand, the image of \(\lim_{n\to\infty}R^{n!}\). The rank of this summand equals the dimension of the eventual image of \(\bar R\), since the power limit lifts the stable idempotent and a basis lifts by completeness. The rational dimensions of the two projected preimages add to at most this rank.

Let \(S=T/p^h\) preserve such a lattice, \(h+1\le d\). Suppose
\[
          S=N+pB_0,\qquad N=e\ell,\qquad \ell(e)=0
\]
with \(e\) primitive, \(B_0,\ell\) integral, and suppose each of \(\mathcal W,\mathcal A\) contains a lattice vector reducing to a nonzero multiple of \(e\). Then
\[
                    \ell B_0^j e\equiv0\bmod p \quad(j\ge1).          \tag{1}
\]
Indeed if the first nonzero return occurs at \(j=m-1\ge1\), put \(R=S^m/p^{m-1}\). In the noncommutative expansion of \(S^m\), a word containing \(k\ge1\) copies of \(N\) has \(k-1\) internal factors \(\ell B_0^a e\) with \(a\le m-2\) (if \(k\ge2\)). These gain at least \(k-1\) digits on top of the \(m-k\) explicit digits. The word with no \(N\) vanishes after division and reduction. Thus \(R\) is integral and its reduced image is in the span of \(e,B_0e,\ldots,B_0^{m-1}e\). Applied to \(e\), all terms with \(k\ge2\) gain yet another digit from the rightmost factor, and among the terms with \(k=1\) only \(NB_0^{m-1}\) contributes. Hence \(\bar R e=(\ell B_0^{m-1}e)e\ne0\).

Both rational projected spaces are now nonzero. Each is \(S\)-stable since the idempotent commutes with \(S\), and \(R\) has unit determinant on each, by invertibility on its stable lattice and saturation of the rational subspace. In dimension \(a\) this gives \(m v_p(\det S)=(m-1)a\), so each dimension is a positive multiple of \(m\). Their sum is at least \(2m\), exceeding the available rank \(m\). This proves (1). It also explains why a rank-one reduced map that is nilpotent can still give a contradiction at a fractional slope.

## 2. The four residue classes

Using the full representative set in mixed.md §2, the [check](singular.py) finds exactly
\[
               (44,2,1),\quad (45,0,1),\quad (45,0,3),\quad (47,0,1)
\]
with all six minors zero under ordinarity. Assume \(r\ge2\). The first class has \(C_{21}=6\). The row rank lemma through \(n=2\) therefore raises the positive-slope bound to three. The third-layer check in mixed.md §3 for these same five splits applies, giving a contradiction.

For the other classes \(k=k_0+42t,\ t\ge0\), \(x=0\), and only denominators two and three occur. Put \(D_{ij}=7^{-i}[z^i]Tz^j\) and \(S=T/49\). The entries below use \(D_{ij}\bmod7^a\) with \(a\le3\), all row indices at most six, and \(i+a\le8\). Digits above three can be omitted since \(k\ge45\). In the unscaled argument, the half weights at the first four digits are units through all these degrees. Modulo \((7^a,X^7)\) their \(6\cdot7^a\)-th power is one, by factoring off the constant term and using the binomial theorem with indices less than seven. The same periods suffice for \(\lambda(z^j)\bmod7^a\) by contraction for \(a\) steps, starting with evaluation at zero and ignoring scaled output rows of degree at least \(a\). This proves the periods \(42,294,2058\) for the table precisions. The [program](singular.py) interpolates the actual digit weights as in mixed.md §3, uses three normalized iterations, and checks the first digit against the translation formula.

For \(k_0=45\) take
\[
          L=\langle z,7z^2,7z^3,7z^4,49z^5,49z^6,\ldots\rangle .
\]
For either \(y\), \(S\) preserves \(L\) and \(\bar S\) has image in its first two coordinates. This follows from \(C_{11}=C_{21}=C_{31}=0\) and the row bounds. On these coordinates the matrices and the reductions of the two seeds \(z,v/7\) are
\[
\begin{array}{c|c|c|c}
y & \bar S & z & v/7\\\hline
1 & \begin{pmatrix}0&2\\3-t&0\end{pmatrix} & (1,0)^t &(1,0)^t\\[2pt]
3 & \begin{pmatrix}1&6\\6-3t&1\end{pmatrix} & (1,0)^t &(2,1)^t .
\end{array}
\]
For \(y=3\) write \(b=6-3t\). If \(b\ne0,6\), the matrix is invertible and \(z\) gives two cyclic dimensions while \(v/7\) gives at least one. At \(b=0\) the second seed is cyclic. At \(b=6\) there is one stable dimension since the rank is one with nonzero trace, and neither seed is killed. All give a contradiction. For \(y=1,\ t\ne3\bmod7\), both seeds are cyclic on an invertible plane, again impossible.

It remains to consider \(y=1,\ k=171+294j\). On the same lattice
\[
         \bar S=e_1\ell,\qquad \ell=(0,2,3,4,0,\ldots),
\]
where \(e_1=z\). Use these exact integer coefficients to lift \(\ell\) and put \(B_0=(S-e_1\ell)/7\). The first return is
\[
  \ell B_0e_1 \equiv 2D_{21}/49+3D_{31}/7+4D_{41}
                \equiv2(6-j)+3\cdot6+4\cdot2\equiv3-2j\bmod7 .
\]
Thus (1) leaves only \(j\equiv5\bmod7\), namely \(k\equiv1641\bmod2058\). Here
\[
 B_0e_1\equiv(2,1,6,2,3,0,\ldots)^t,\qquad
 (B_0)_{\{2,3,4\},\{2,3,4,5\}}\equiv
       \begin{pmatrix}0&6&0&6\\0&0&0&0\\0&0&0&0\end{pmatrix}\pmod7 .
\]
Higher entries of the first column vanish by the row bounds. This gives \(\ell B_0^2e_1\equiv3\bmod7\), contradicting (1).

For \(k_0=47,\ y=1\) take \(L'=\langle z,z^2,7z^3,7z^4,\ldots\rangle\). The first two unscaled columns satisfy \(C_{i1}=C_{i2}=0\) for \(1\le i\le3\). The only possibly nonzero row of the integral map \(S\) after reduction is the first, with diagonal entry \(D_{11}/7\equiv6-t\bmod7\). The reductions of \(z,v/7\) are \(e_1,4e_1\). Unless \(t=6\bmod7\) the stable line already contradicts the dimension bound. At \(t=6\bmod7\) the reduced first row \(\ell\) begins with \((0,0,5,3)\), since \(D_{12}/7\equiv0\bmod7\). With any lift having \(\ell(e_1)=0\), the return is
\[
              \ell B_0 e_1\equiv5D_{31}/7+3D_{41}\equiv5\cdot5=4\bmod7 .
\]
Rows beyond four make no contribution by their scalings. This contradicts (1) and exhausts all four classes.

Run “python -B singular.py” beside [mixed_scan.py](mixed_scan.py) and [mixed_digits.py](mixed_digits.py) with Python 3.9 or later and assertions enabled. See [the output](singular.txt).
