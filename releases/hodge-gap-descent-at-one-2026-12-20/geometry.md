# A Kummer realization of digit transfer on the fiber at one

This argument takes place on the special fiber itself. It uses the multiplicative convolution model for hypergeometric cohomology. The key computation splits each of the $d$ factors into digits **before** imposing the product relation. Tangential derivatives then discard every tuple of digits except the $p$ diagonal tuples. The calculation avoids evaluating a matrix having poles at the singular parameter.

## 1. The comparison to be proved

Let $d\ge3$, $w=d-1$, $e=\lfloor d/2\rfloor$. Let $\alpha=(a_1,\ldots,a_d)$ have entries in $(0,1)\cap\mathbf Q$ of common denominator $m$, closed as a multiset under the units modulo $m$. Thus $\sum a_i=d/2$. At a prime $p\nmid m$ the tuple $\alpha'$ with $a_i'=(a_i+[-a_i]_p)/p$ is a permutation of $\alpha$. Brackets denote least nonnegative representatives. Our formulas use the sign $+1$.

Use the smooth open variety
$$
 X=\{x_1\cdots x_d=1,\ x_i\ne1\}\subset\mathbf G_m^d,\qquad
 \widetilde X:\ y_i^m=1-x_i\quad(1\le i\le d)
$$
over $X$. In this note $H^w$ means ordinary cohomology and $H_c^w$ compactly supported cohomology. Take the character with exponents $-ma_i$ on the $d$ copies of $\mu_m$ in $\widetilde X$. The cohomology of this character is equivalently that on $X$ of the corresponding rank-one Kummer system, denoted by $\mathcal L_\alpha$. The multiplicative notation
$$
 g_\alpha=\prod_i y_i^{-ma_i}=\prod_i (1-x_i)^{-a_i},\qquad
 \nu=d\log x_1\wedge\cdots\wedge d\log x_w
$$
fixes the character convention. The factors on the right are formal local generators, with their indicated connections. Differential operators $\theta_i=x_i\partial/\partial x_i$ on $g_\alpha$ are applied on the ambient product before restriction. On the rational coefficient of $g_\alpha$ they are
$$
 \Theta_i=\theta_i+a_i x_i/(1-x_i).
$$
On $X$ the differences $\theta_i-\theta_j$ are tangent, even though individual $\theta_i$ are not. Define the class map
$$
 \mathcal P_\alpha h=[h(\theta_1)g_\alpha\,\nu]\in H^w(X,\mathcal L_\alpha).
$$
For polynomials this is algebraic de Rham cohomology. At the rigid place one may also use overconvergent series in the variable of $h$. In particular the $j$th basis vector will be $u_j=\mathcal P_\alpha(z^j)$.

Set
$$
 Q(z)=\prod_i(z+a_i),\quad \mathcal D f=z^d f(z)-Q(z)f(z+1),\qquad
 c_\alpha(n)=\prod_i\frac{(a_i)_n}{n!}.
$$
For $0\le b<p$ define the digit weights by
$$
 \phi_b(pn)=c_\alpha(pn+b)/c_{\alpha'}(n),\qquad
 U h(z)=\sum_{b=0}^{p-1}\phi_b(pz)\,h(pz+b).
$$
Section 3 constructs the analytic weights and proves the transfer identity.

**Proposition.** The algebraic map induces a vector space isomorphism
$$
 \mathbf Q[z]/\mathcal D\mathbf Q[z]\ \xrightarrow{\ \sim\ }\ H^w_{\rm dR}(X,\mathcal L_\alpha),\qquad
 1,z,\ldots,z^{d-2}\longmapsto u_0,u_1,\ldots,u_{d-2}.                 \tag{1}
$$
At $p\nmid m$ let $\Phi$ be Frobenius pullback on rigid cohomology, from the $\alpha'$ component to the $\alpha$ component. For every overconvergent $h$,
$$
 \boxed{\quad \Phi\,\mathcal P_{\alpha'}(U h)=p^w\,\mathcal P_\alpha h.\quad}   \tag{2}
$$
The class map annihilates $\mathcal D f$ also for overconvergent $f$. With the permutation identifications in §4, (2) realizes digit transfer as $p^w\Phi^{-1}$. Thus the direction and the scalar are fixed without an independent identification by traces.

The weight-$w$ subspace $V$ of the ordinary group is the image of $H_c^w\to H^w$. For odd $d$ it is the entire group. For even $d$ its cokernel is a line of weight $w+1$ and type $(e,e)$. The filtration calculation in the companion flag lemma gives
$$
 \operatorname{Fil}^k H^w_{\rm dR}
 =\langle u_j:\ 0\le j\le d-2,\quad w-j-\mathbf 1_{j\ge e}\ge k\rangle.        \tag{3}
$$
In particular $u_0\in V$ spans the highest line. The arithmetic consequence concerns **actual** extreme factors or filtered subspaces. A factorization of one local Euler polynomial does not supply them.

## 2. An algebraic calculation of the whole de Rham group

All rings in this section are over a field $K$ of characteristic zero. On the ambient product put
$$
 R_i=K[x_i,x_i^{-1},(1-x_i)^{-1}],\quad R=\bigotimes_K R_i,\qquad M=\prod_i x_i.
$$
Multiplication by $M-1$ is injective on $R$ and commutes with the differences $\Theta_i-\Theta_d$. The Koszul cochain complex of these $w$ differences on $R/(M-1)$ is the de Rham complex on $X$ for our character, in the logarithmic frame $d\log x_i$ for $i\le w$. Its last cohomology is the cokernel of the differences.

Regard $R_i$ as a $K[z]$-module via $z=\Theta_i$. It embeds in $K(z)$ by sending $1$ to $1$ and $x_i^n$ to $r_{i,n}$, where
$$
 r_{i,0}=1,\qquad (z-n-1+a_i)r_{i,n+1}=(z-n)r_{i,n}\quad(n\in\mathbf Z).
$$
Indeed $1$, the nonconstant Laurent monomials, and $\Theta_i^j1$ for $j\ge1$ form a vector space basis by partial fractions at $0,1,\infty$. The principal coefficient of $\Theta_i^j1$ as a polynomial of degree $j$ in $(1-x_i)^{-1}$ is $(a_i)_j\ne0$. Send $\Theta_i^j1$ to $z^j$. The identity
$$
 (\Theta_i-n-1+a_i)x_i^{n+1}=(\Theta_i-n)x_i^n
$$
determines the action on all Laurent monomials by induction in both directions from $1$ and proves linearity over $K[z]$. For $n>0$ the new simple pole of $r_{i,n}$ is $n-a_i$, for $n<0$ it is $n$, with nonzero residues. This proves injectivity and identifies the image with rational functions having at most simple poles at these listed finite points and arbitrary polynomial part.

Each module is torsion free and hence flat over the polynomial ring in its own variable. On $R$ the differences therefore have cohomology only in degree $w$, equal to
$$
 \mathcal R= R_1\otimes_{K[z]}\cdots\otimes_{K[z]}R_d .
$$
Indeed this is the flat tensor extension of the Koszul complex for $z_i-z_d$ on $K[z_1,\ldots,z_d]$. The module $\mathcal R$ is flat over $K[z]$, and its localization at $K(z)$ is $K(z)$. Hence multiplication of the displayed rational functions embeds $\mathcal R$ into $K(z)$. Its elements have poles of order at most $d$ at negative integers, and of order at most the multiplicity of $a$ at each $n-a$ with $n\ge1$. Conversely all such functions occur, by partial fractions and the single-factor description.

Multiplication by $M$ induces the bijection
$$
 \mathcal X v(z)=\frac{z^d}{Q(z-1)}v(z-1)
$$
on this vector space, as follows from $x_i\Theta_i=(\Theta_i-1)x_i$. If $(1-\mathcal X)v$ is polynomial, the furthest positive pole of $v$ would be shifted one step further, with no cancellation. The leftmost negative pole could not be canceled by the shifted term. Thus $v$ is polynomial. Coprimality of $z^d$ and $Q(z-1)$ forces $v$ divisible by $Q(z)$, say $v=Q(z)f(z+1)$. Now $(1-\mathcal X)v=-\mathcal D f$. The coefficient at degree $k+d-1$ of $\mathcal D z^k$ is $-(k+d/2)$, nonzero. In particular $1-\mathcal X$ is injective.

Every element is equivalent modulo $(1-\mathcal X)\mathcal R$ to a polynomial. For positive poles use $\mathcal X^{-1}v=Q(z)v(z+1)/(z+1)^d$ until all have disappeared, allowing negative poles. For a sum $v$ of negative principal parts add a polynomial $P$ so that $v+P$ vanishes at $-a$ to the multiplicity of $a$ for every $a$. This is polynomial interpolation since these points are not negative integers. Replace $v$ by $\mathcal X(v+P)-P$. The interpolation prevents new positive poles and $z^d$ kills the pole arriving at zero. Repetition removes the other negative poles.

Taking the long exact sequence of the multiplication-by-$(M-1)$ sequence now gives (1) and vanishing outside degree $w$. Under this identification polynomials are represented by any one of the ambient Euler derivatives, because all their differences are tangent. The denominator in (1) is a linear image, without any claim that it is an ideal.

## 3. Frobenius on the special open torus

Work over $\mathbf Q_p$ with the smooth affine lifts above over $\mathbf Z_p$. Compute rigid cohomology by the Monsky–Washnitzer dagger de Rham complex of the finite étale cover. Section 5 explains the comparison with (1). The coordinate Frobenius $x_i\mapsto x_i^p$ is compatible with $M=1$. Its lift on the cover is
$$
 y_i\longmapsto y_i^p V_i^{1/m},\qquad
 V_i=(1-x_i^p)/(1-x_i)^p\in1+p R_i^\dagger
$$
in the integral weak completion. The root is obtained by binomial expansion, since $p\nmid m$. For $b_i^0=[-a_i]_p$ one obtains
$$
 F^*g_{\alpha'}=g_\alpha\,\rho,\qquad
 \rho=\prod_i(1-x_i)^{-b_i^0} V_i^{-a_i'},\qquad F^*\nu=p^w\nu.       \tag{4}
$$
Thus $F^*$ maps the primed character to the original one. We use the letter $F$ for this lift and $\Phi$ for its map on cohomology.

For a single parameter $a$ let $c_a(k)=(a)_k/k!$ and let
$$
 \phi_{a,b}(pn)=c_a(pn+b)/c_{a'}(n),\qquad \phi_b(X)=\prod_i\phi_{a_i,b}(X).
$$
There are $\phi_{a,b}(X)\in\mathbf Z_p[[X]]$. For $b=0$ take a coefficientwise convergent subsequence of
$$
 \prod_{\substack{1\le j\le[a-1]_{p^L}\\p\nmid j}}(1+X/j).
$$
At $X=pn$ shifting the numerator products by $pn$ leaves the quotient of unit factors from $(a)_{pn}$ and $(pn)!$ in the limit. Their omitted multiples of $p$ give $c_{a'}(n)$ since $pa'=a+[-a]_p$. For other $b$ multiply by $(X+a)_b/(1+X)_b$ with unit constant term in the denominator. This proves the claim. The convergent functions $\phi_{a,b}(pz)$ are unique by their values at nonnegative integers.

Here are details ensuring that the operator identities are valid on the dagger algebra. Allow the generators $x_i,x_i^{-1},(1-x_i)^{-1}$ to have norm at most $R>1$, with $R$ sufficiently close to 1. Each $\Theta_i$ is bounded by $R^C$ for a fixed $C$, by differentiating the generators in this presentation. For $R$ close to 1, $V_i-1$ has norm less than one and the binomial series in (4) converge. Given an overconvergent $h$, shrink the strict neighborhood as needed so that $h(\Theta_i)$ converges and $p^{-1}R^C<1$. The same estimates hold for primed parameters, products, and differences of commuting operators. Pullback by $x_i\mapsto x_i^p$ may require another shrink of the strict neighborhood. All computations therefore use actual overconvergent sections.

For $b=(b_1,\ldots,b_d)$ with $0\le b_i<p$, let $x^b=\prod_i x_i^{b_i}$. Write $\Theta'_i$ for the primed operator in the target variables. We have the identity of coefficients on the ambient product
$$
 h(\theta_1)g_\alpha
  =(F^*g_{\alpha'})\sum_b x^b\,F^* H_b,\qquad
 H_b=\left(h(p\Theta'_1+b_1)\prod_i\phi_{a_i,b_i}(p\Theta'_i)\right)1 .         \tag{5}
$$
In a power series at the origin it is the digit decomposition of the $d$ binomial series, by taking the formal branches with value one. Dividing out $g_\alpha$, the ratio on the right is the actual $\rho$ of (4). Both sides then belong to the ambient dagger algebra using only $x_i,(1-x_i)^{-1}$, with no $x_i^{-1}$ required. Taylor expansion at zero is injective here. For instance after setting $t_i=1-x_i$ this algebra embeds in the ring of analytic functions on the connected closed polyannulus $|t_i|=1$, where vanishing on an open polydisk forces vanishing by the identity theorem. Thus (5) holds before restricting to $M=1$ even though simultaneous expansion at $x_i=0$ on that fiber would be invalid.

On the fiber, for any coefficient $v$ the derivative $\theta_i-\theta_j$ on $(F^*g_{\alpha'})x^b F^*v$ acts on $v$ as
$$
                         (b_i-b_j)+p(\Theta'_i-\Theta'_j).                 \tag{6}
$$
The derivative times $\nu$ is exact, by contraction with the tangent vector field of zero divergence in logarithmic coordinates. If $b_i\ne b_j$, (6) is invertible by the Neumann series on a sufficiently small strict neighborhood. Hence that summand of (5) times $\nu$ is exact. When all digits are equal to $b_0$, $x^b=1$. In cohomology on the primed fiber one may replace all $\Theta'_i$ in $H_b$ by $\Theta'_1$. Indeed the difference is a sum of the operators $\Theta'_i-\Theta'_1$ applied to overconvergent coefficients, by the difference-of-powers identity with the same norm bounds, before restricting. The sum of surviving terms is therefore represented by $(Uh)(\Theta'_1)1$. Formula (4) proves (2).

For completeness the relation $\mathcal P_\alpha\mathcal D f=0$ survives for any overconvergent $f$. In the ambient product $\Theta_i1=x_i(\Theta_i+a_i)1$ since both sides equal $a_ix_i/(1-x_i)$. Thus
$$
 f(\Theta_1)\prod_i\Theta_i1
   =f(\Theta_1) M\prod_i(\Theta_i+a_i)1
   =M f(\Theta_1+1)\prod_i(\Theta_i+a_i)1 .
$$
Restrict to $M=1$ and replace the remaining $\Theta_i$ by $\Theta_1$ in cohomology as above. This gives the asserted relation, with precisely the unit shift in $\mathcal D$.

## 4. Descent, weights and the extreme lines

Take the sum of the character components over all distinct permutations of the tuple and project onto its sign part under coordinate permutations. This construction uses rational projectors. For example the character sum on a geometric deck group is unchanged under simultaneous multiplication of its indices by a unit modulo $m$, and that sum of projectors has rational coefficients. The two projectors commute. The latter sign projection acts in characteristic zero, including when $p\le d$. No integral projector is asserted.

A permutation sends $\nu$ to its sign times $\nu$ since the tangent representation is the quotient by the constant direction. By §2 the substitution of any single derivative for another does not change the class. Hence on the bases in (1) the action is just the permutation of labels times the sign, including repeated entries. Projection of the sign component to any one label is an isomorphism by taking the same coefficients in each ordered basis. This also follows on comparison with Betti cohomology. In (2), permutation identifications therefore give no residual sign. The lifts and classes are rational over $\mathbf Q_p$, and $\Phi$ is linear in the basis on this rational sign part. Equivalently extend the constants unramifiedly to split the deck group, then use the Frobenius matrix in the descended basis with the semilinear action on constants understood.

We describe a compactification that also works for good reduction. The cocharacter lattice of $\prod x_i=1$ is $\sum n_i=0$ in $\mathbf Z^d$. Take the complete fan cutting by coordinate sign and then by the order of the successive partial sums of the positive coordinates and the absolute values of the negative ones, each list in increasing index order. On an individual cone subdivide an interval of length $\sum_{n_i>0}n_i$ at these two sets of partial sums. An elementary subinterval of length $c$ simultaneously belongs to a positive coordinate $i$ and a negative coordinate $k$, and contributes $c(e_i-e_k)$ to $n$. Coordinates $c$ are integral linear functions of $n$ on that cone. Equal partial sums delete the associated zero lengths and give the common faces. Thus this is a smooth complete fan with rays $e_i-e_k$.

It may be taken projective as given. Within each sign cone the subdivision is the optimal transport subdivision maximizing $\sum i k c_{ik}$ for the given two marginal lists of masses. Exchanging a pair of crossed positive masses strictly improves the objective, so the unique maximum is the ordered interval matching just described. Its value is concave as a function of the marginals, by mixing any two transport plans. On a maximal cone it is linear, and interchanging two adjacent partial sums of opposite lists gives different linear functions, by the strict exchange inequality. The negative of the optimum plus a sufficiently large integer multiple of $\sum |n_i|$ is therefore a strictly convex support function. Across walls changing signs the added term has a strictly positive bend. There are only finitely many walls.

At a boundary orbit only those $x_i$ of valuation zero on the whole cone can take value 1. These characters form a proper subset of the coordinates in $\mathbf Z^d/\mathbf Z(1,\ldots,1)$, hence are independent and generate a saturated sublattice, also inside the orbit character lattice. The closures of $x_i=1$ together with the toric boundary have relative simple normal crossings there. In the torus there is one exceptional common point $x_i=1$ for every $i$. Blow this point up, using the section over $\mathbf Z_p$ in the integral model. The $d$ linear parts have the single dependence given by their sum, any $w$ of them being independent in every residue characteristic. The exceptional component $E$ is projective space of dimension $w-1$, cut by $d$ hyperplanes in general position. The blowup gives relative simple normal crossings.

Along a toric ray $e_i-e_k$ the local monodromy comes from the single pole of $1-x_k$. It is nontrivial. Along every strict transform of $x_i=1$ the monodromy is also nontrivial. Along $E$ the exponent is $-\sum a_i=-d/2$. We calculate first over $\mathbf C$. At any boundary point with at least one nontrivial local character the local cohomology vanishes, by the cohomology of a product of punctured disks. Thus for odd $d$ extension by zero agrees with derived direct image on the complete compactification, so $H_c^w\to H^w$ is an isomorphism. Both sides are pure of weight $w$ by the opposite weight bounds on the two groups for a finite cover of a smooth variety.

For even $d$ the system extends over $E^\circ$, the complement of the $d$ hyperplanes in $E$. Write $Y=X\cup E^\circ$ for this partial compactification, with the extended system. It has the same equality $H_c^i(Y)\simeq H^i(Y)$ by the local argument at every remaining boundary point. This assertion also applies to $E^\circ$, where all local characters at the hyperplanes are nontrivial. On the affine variety $E^\circ$ the cohomology is therefore concentrated in degree $w-1$, using affine vanishing and duality. The Euler characteristic is $(-1)^{w-1}$ by inclusion-exclusion on $w+1$ hyperplanes in $\mathbf P^{w-1}$ with a rank-one coefficient. The middle group is one-dimensional and pure of weight $w-1$.

The Gysin sequence for $E^\circ\subset Y$ injects $H^{w-1}(Y)$ into $H^{w-1}(X)=0$ by §2, and likewise for the dual character. Hence $H^{w+1}(Y)=0$ by duality and the equality with compact supports. We obtain
$$
 0\longrightarrow H^w(Y)\longrightarrow H^w(X)
   \longrightarrow H^{w-1}(E^\circ)(-1)\longrightarrow0 .               \tag{7}
$$
The first term is pure of weight $w$, and is the image of $H_c^w(X)\to H^w(X)$ since $H_c^w(X)\to H_c^w(Y)$ is onto. The last term has weight $w+1$. These statements use the indicated Kummer coefficient throughout. Equivalently (7) describes the weight filtration on ordinary cohomology. The finite-monodromy statements are obtained on eigenspaces of finite covers. The local system on $Y$ can be constructed by extending the finite cyclic cover associated with the character over $E^\circ$, since the valuation of its defining rational function there is a multiple of its degree.

The conjugate tuple $(1-a_i)$ is a permutation of $\alpha$. Thus Hodge symmetry applies to the character via this permutation, also to the quotient in (7), of type $(e,e)$. The companion flag lemma now gives (3). In particular the nonzero class $u_0$ of (1) lies in the weight-$w$ subspace by strictness, because $w>e$ when $d$ is even. It spans $\operatorname{Fil}^w$ there. This argument uses the filtration on the special open variety.

Finally, on the rational sign component the pairing of $H_c^w$ with $H^w$ is perfect by duality. The projectors are self-adjoint since the character list is closed under negation and the sign is self-dual. The map between these groups is adjoint to itself up to the cohomological sign, so its image $V$ has a nondegenerate pairing. On $V$, Frobenius has multiplier $p^w$. In particular $p^w\Phi^{-1}$ and $\Phi$ have the same characteristic polynomial there.

## 5. Good reduction and the filtered Frobenius space

Here we specify the comparison used in (1)–(3). Only the weight-$w$ image will be needed as a filtered Galois realization.

**Good compactification.** The cover $\widetilde X$ has a smooth projective compactification over $\mathbf Z_p$ with relative simple normal crossings boundary. We include the toroidal argument to make clear the good primes. Begin with the compactification of $X$ in §4 over $\mathbf Z_p$. Its boundary components have global labels. Étale locally at the intersection of $s$ components with equations $z_1,\ldots,z_s$ the Kummer equations have the form
$$
 y_i^m=u_i\prod_{\ell=1}^s z_\ell^{b_{i\ell}}
$$
with $u_i$ units and $b_{i\ell}$ integers, allowing negative orders. All roots of the units and the roots of unity may be adjoined étale locally, since $p\nmid m$. The normalization is locally a disjoint union of the toric normalization for the orthant in the lattice
$$
 N'=\{n\in\mathbf Z^s:\ \sum_\ell b_{i\ell}n_\ell\equiv0\bmod m\;\text{for all }i\},
$$
times smooth coordinates. Indeed the enlarged character lattice adds the vectors $b_i/m$, and taking saturation gives the integral closure. The charts agree along faces by restricting this same lattice, since the $b_{i\ell}$ are the orders at the globally labeled boundary divisors.

For precision, choose compatible projective regular subdivisions in these lattices. The finite cone complex is simplicial and can be indexed by the intersecting subsets of labels, using the same subdivision for components having identical labels. If a cone has nonunit multiplicity, choose a nonzero lattice point in the half-open parallelepiped of its primitive generators and star subdivide at the primitive ray through that point, on the support face and all cones containing that face. The positive barycentric coefficients of the new primitive point with respect to the generators of the face are strictly less than one. Thus each affected cone is replaced by cones of strictly smaller multiplicity in its span, by the determinant formula. Multiplicity of a face divides that of its containing cone by extending a basis of its saturated span. Working on a cone of maximal multiplicity therefore terminates. These star subdivisions are projective over the original charts. They can be performed on the base before normalization. Locally, for a ray with positive coordinates $v_i$ in the rays of a simplicial face, the star subdivision is the normalized blowup of the ideal generated by the monomials with exponents the dual coordinates divided by $v_i$ and then multiplied by a common integer clearing denominators in the base lattice. The linearity regions of the minimum of their orders give exactly the subdivision. The coordinates here are dual to the current simplicial cone generators, with zeros prescribed on its remaining rays. Equivalently the monomials are equations of suitable Cartier multiples of the globally labeled ray divisors, so these ideals glue and are the unit ideal away from the face. Normalizing in the Kummer extension uses the same subdivision in the lattices $N'$. This gives regular toric charts relative to $\mathbf Z_p$ and smooth boundary intersections, with no extra vertical component. Finiteness of the normalizations and projectivity of the blowups give the asserted compactification. One can separate local components over the same ray by étale charts. Since all ray labels are preserved under the chart identifications, components with the same label do not meet. No resolution of a general mixed characteristic singularity is used.

**Comparison on the lift.** By [Cisinski–Déglise, Theorem 3.2.6 and §3.2.8–9](https://arxiv.org/pdf/0712.3291#page=59), specialization from algebraic de Rham cohomology of the generic fiber to Monsky–Washnitzer cohomology is an isomorphism for the complement of such a relative normal crossings divisor, with the latter cohomology identified with rigid cohomology. See also [Asakura II, Theorem 4.4(2)](https://arxiv.org/pdf/2102.07946v3#page=13) over a point. Here the lift is affine and smooth, so the specialization on ordinary forms is the map to the weak completion, and the lift (4) computes Frobenius. This checks that the classes in (1) are the same as in (2).

Write $\overline X$ for the smooth projective compactification of the cover just constructed and $D_i$ for its boundary components. On the full cover $W_w H^w$, the restriction image from $H^w(\overline X)$, is canonically
$$
 \operatorname{coker}\left(\bigoplus_i H^{w-2}(D_i)(-1)
             \xrightarrow{\ \sum{\rm Gys}\ } H^w(\overline X)\right).       \tag{8}
$$
For Betti and algebraic de Rham cohomology this follows from the weight spectral sequence for a smooth complement, with its first differential the Gysin map. In the situation of §4 it can also be seen from the inclusions
$\operatorname{im}(H_c^w\to H^w)\subseteq\operatorname{im}(H^w(\overline X)\to H^w)\subseteq W_w H^w$
and the equality of the outer terms on our components. The same presentations for the $p$-adic étale groups in characteristic zero follow by comparison with Betti cohomology, using maps defined over the base. The de Rham filtration on the cokernel is the induced one by strictness. In rigid cohomology, specialization from the lift is compatible with the restriction map from the compactification. In particular the kernel of this restriction from the proper term is the specialization of the Gysin image in (8).

All the proper terms in (8) have good reduction. The smooth proper crystalline comparison theorem is compatible with pullback, duality, hence Gysin. Crystalline representations are closed under subquotients, and their comparison functor is exact and strict for the filtrations. Applied to (8) it identifies the weight-$w$ image in the open group with the corresponding filtered Frobenius quotient, using crystalline-to-rigid comparison on the proper terms. This argument needs the proper comparison theorem and the comparison on the lift only. For an alternative via comparison for open varieties see [Nizioł, §4.3, (4.27) and Remark 4.28](https://arxiv.org/pdf/1804.03873#page=33). The character and sign projectors are compatible with this identification. A deck transformation or permutation acts on the open group. If a chosen compactification does not extend it, the closure of its graph in the product of the proper generic fibers defines a correspondence with the same action on the open image. This follows by restricting the first coordinate to the open, where the graph is already closed. The correspondence is compatible with étale and de Rham comparison. For individual deck transformations one may base change to contain the roots of unity and then sum the rational projector. Frobenius on the resulting de Rham subspace is already the one computed by (2) on the open variety.

The Frobenius roots of $V$ have complex absolute value $p^{w/2}$, by (8) and the Weil theorem on the proper crystalline term (Katz–Messing). On $V$ the same holds for $p^w\Phi^{-1}$ by the pairing of §4. When the parameter count $d=2e$ is even the ordinary group has one extra line as in (7). A nonzero left eigenfunctional on (1) of eigenvalue $\pm p^{e-1}$ for (2) annihilates $V$ by the distinct complex absolute values, since $w/2=e-1/2$. Its kernel must equal $V$. On the quotient line $\Phi$ then has eigenvalue $\pm p^e$, of weight $w+1$, while $p^w\Phi^{-1}$ has the indicated eigenvalue of weight $w-1$. Thus a residue functional of the indicated eigenvalue singles out the correct filtered pure subspace, without concluding a motivic decomposition from a characteristic polynomial.

**Compatibility of the local polynomial.** For clarity we compare with the $\ell$-adic realization for every $\ell\ne p$. On the cover, compactly supported étale cohomology specializes isomorphically and is unramified, by the relative normal crossings model above. Indeed use the alternating complex of the proper compactification and its closed boundary intersections, then smooth proper base change on each term. The specialization is natural on the open variety, so it commutes with the projectors after the unramified extension splitting the deck group. On the selected part, compactly supported cohomology is therefore concentrated in degree $w$ in both theories, by §2, comparison on the lift and duality.

For every $f\ge1$, the trace of Frobenius to the power $f$ on this compactly supported part equals $(-1)^w$ times the same rational linear combination of point counts in both theories. Indeed the projector of §4 is a rational linear combination of geometric automorphisms in the finite group generated by the deck group and permutations. For each automorphism $g$, count the fixed points of $g\circ\operatorname{Frob}_{p^f}$ on geometric points. This is the ordinary point count of a twist over $\mathbf F_{p^f}$. The descent datum is effective since the cover is affine and the cocycle factors through a finite extension, by finiteness of the group and its Frobenius action. Apply the [étale trace formula](https://kskedlaya.org/weil-cohom/chapter-9.html) and the [Lefschetz–Monsky formula for smooth affine varieties](https://kskedlaya.org/weil-cohom/chapter-14.html), equivalently the rigid compact-support formula of Étesse and Le Stum (Math. Ann. 296, 1993, Theorem I), to these twists. By duality the resulting common compactly supported polynomial is exactly $\det(1-Tp^w\Phi^{-1}\mid H^w)$, since the projector is self-adjoint. It is rational by the power traces. Its weight-$w$ factor is intrinsic in both realizations: on the ordinary side the restriction image (8) has weight $w$ by the proper terms, and its dual twisted by $-w$ has the same weight on the compactly supported side. The remaining line, when present, has weight $w-1$ on the latter side by the preceding computation. Hence the polynomial on $V$ is common to all the realizations and belongs to $\mathbf Z[T]$, by rationality and integrality of the proper Frobenius eigenvalues. This comparison uses no compatibility assumption on putative smaller factors.

## 6. A separate comparison with inertia of the family

We give the argument for the family on the same cover, to distinguish it from comparison with an arbitrary normalization. In characteristic zero vary $\prod x_i=t$ with $t\in\mathbf G_m$. Compactify the relative torus by the fan of §4, now over $\mathbf G_m$, using $x_d=t/(x_1\cdots x_w)$. Do **not** blow up the special point in the total family. Let $j$ be the open immersion removing the toric boundary and all $x_i=1$, and $f$ the proper projection from the compactification to the $t$-line in $\mathbf G_m$. The removed divisors form an absolute normal crossings divisor: at the common point the $d$ functions $x_i$ are independent in the total space. The crossings are relative except at that unique point over $1$. The rank-one coefficient $\mathcal L_\alpha$ is again defined by the same Kummer character.

Let $I_1$ be geometric inertia at $t=1$, with the parameter trait in characteristic zero; the coefficient prime is arbitrary, including $p$. There is a natural Galois-compatible injection
$$
 H_c^w(X_1,\mathcal L_\alpha)\ \lhook\joinrel\longrightarrow\
 H_c^w(X_{\bar\eta},\mathcal L_\alpha)^{I_1}.                             \tag{9}
$$
Indeed the open immersion is affine since its complement is a divisor in a smooth variety. Thus $j_!\mathcal L_\alpha[d]$ is perverse by affine open exactness. The relative normal crossings outside the common point imply local acyclicity there: locally the family and its stratification are a product in the parameter and the Kummer units split étale locally. The shifted vanishing cycles $R\Phi_{t-1}[-1]$ preserve perversity, see [Illusie §6.1 on Gabber's theorem](https://www.imo.universite-paris-saclay.fr/~luc.illusie/vanishing1b.pdf#page=15). They are therefore a punctual perverse sheaf. In unshifted notation $R\Phi_{t-1}(j_!\mathcal L_\alpha)$ is concentrated in degree $d-1=w$. The vanishing cycle triangle with proper base change gives injectivity of specialization in degree $w$, and inertia acts trivially on its source. This proves (9). The entire construction may be made after adjoining the character values and then applying the rational projectors.

For the generic fiber the nonzero character group agrees with the corresponding group on the family $\prod_i(1-y_i^m)=t$. Restoring loci $y_i=0$ adds no such character because that deck factor acts trivially on the stratum. Compact and ordinary cohomology agree there by the nontrivial local monodromies along the boundary in §4. By [Asakura II, Theorems 3.2–3.3](https://arxiv.org/pdf/2102.07946v3#page=6) the rank is $d$ and the period equation is hypergeometric, with no integral upper/lower difference. Its complex monodromy is irreducible by the hypergeometric irreducibility criterion, e.g. [Kedlaya, Proposition 3.1.11](https://arxiv.org/pdf/1912.13073v3#page=9). Inertia at $1$ cannot be trivial: the remaining two punctures have cyclic topological fundamental group and admit no irreducible complex representation of rank $d>1$. The same nontriviality holds for geometric étale inertia by comparison of local systems and local monodromy in characteristic zero. Consequently the right side of (9) has dimension at most $d-1$. The left side has dimension $d-1$ by (1) and duality. This proves equality.

The sign component is preserved in (9) by naturality of specialization. One can also work directly with $Rf_!$ of the open family, so the compactification need not be permutation equivariant. The map $H_c^w(X_1)\to H^w(X_1)$ gives the weight-$w$ quotient of the invariants, as follows by (7) and duality. Thus using the pure part of the inertia invariants of this family gives exactly $V$. An isomorphism of entire lisse families transports their inertia invariants, with their Galois action. Only a characteristic polynomial at the special point would not suffice for that transport.

These arguments identify the realization and its filtration. To use a specified motivic factor one still needs its realization as a subobject of the pure part (or the relevant filtered subspace with the requisite determinant equality). No implication from a local polynomial factorization to a global projector is made.
