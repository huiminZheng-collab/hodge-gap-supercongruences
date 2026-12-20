# The odd terminal interval

Let $P=3^t$, $t\ge0$, and take
$$
        1\le b\le (P+1)/2,\qquad m=P+b-1,\qquad
        h=2m+1,\qquad n=3P-h=P+1-2b .
$$
Thus $2P<h\le3P$. Use the retained list at three from [the odd lifting theorem](odd-lift.md). In the shifted input variable $X=z+1$, write $\mathcal Q$ for the low digit operator of size $m$. Its raw form is
$$
 (1-x^2)^{h/2}\mathcal Q F
     =(x+1)^h F(x+1)+(x+1/2)^h F(x+2)\pmod{9,x^m}.               \tag{1}
$$
Write $Y(X)=X^3-X$. Use $Y=Y(x)$ in the output and $J=\sum_{r}Y^r$ over powers of three $r=1,3,9,\ldots$, so $x=-J$ in characteristic three. Unless otherwise specified the computations below are in $\mathbb F_3$.

## 1. Kernel and annihilator

Put $j_a=b-1-a$ for $0\le a<b$, and write
$$
 F_a=X^n Y(X)^{j_a},\qquad
 B(v)=\big[(1-x^2)^{h/2}v(x)\big]_{x=-J}\bmod Y^m .
$$
The truncated series $B(v)$ is represented by its polynomial of degree below $m$. Define
$$
 \lambda_a(v)=[Y^{2m-j_a}]J^2 B(v)
    =\sum_{a<r\le P}(2-[r=P])[Y^{m+a-r}] B(v),                    \tag{2}
$$
where $r$ is a power of three and brackets around a condition denote its indicator. Indeed only exponents strictly above $P+a$ and below $3P$ in $J^2$ can contribute, and they require a summand $P$.

**Claim.** The $F_a$ form a kernel basis. The $\lambda_a$ form a basis of $W$, the annihilator of the reduced low image.

**Proof.** Decompose $X^h F=C(Y)+XD(Y)+X^2 E(Y)$ for $\deg F<m$, using $\deg C\le m$, $\deg D,\deg E<m$. These degree bounds describe all polynomials of degree at most $3m$ in $X$. Divisibility by $X^h$ says
$$
          C-JD+J^2E=0\bmod Y^h .
$$
The sum of the three translates in $X$ is $-E(Y)$, and the translate at $x$ vanishes modulo $x^m$. Thus $B(\overline{\mathcal Q}F)=-E(Y)$. Coefficients of degrees $2m-j_a=m+P+a$ in $C-JD$ vanish, since the next power of three above $P$ is $3P>2m$. This proves annihilation.

For the dimension assertion, the map $(C,D,E)\mapsto C-JD+J^2E\bmod Y^h$ is onto by taking polynomials of degree below $h$ in $X$. The map $(C,D)\mapsto C-JD\bmod Y^h$ fills all degrees $0,\ldots,m+P-1$. Indeed $C$ fills degrees through $m$, and $JD$ for $D=Y^{m+1-P},\ldots,Y^{m-1}$ adds successive leading degrees $m+1,\ldots,m+P-1$. Hence (2) consists of $b$ independent functionals and gives all the constraints on $E$. Finally $X^h F_a=X^{3P}Y^{j_a}$ has $E=0$ by $X^{3P}=X+\sum_{r\le P}Y^r$. The degrees $n+3j_a=m-1-3a$ are distinct. This proves the claim.

A version of (2) in the original output coordinates is
$$
 \lambda_a(x^{m-\delta})
   =(-1)^{m-\delta}
      \sum_{a<r\le\min(P,a+\delta)}(2-[r=P])
       [u^{\delta+a-r}]\,(1-u^2)^{r-a-1/2},\qquad 1\le\delta\le m.    \tag{3}
$$
Indeed $B(x^{m-\delta})=(-1)^{m-\delta}Y^{m-\delta}(Y/J)^{\delta+1/2}$ modulo $Y^m$. To extract coefficient $k=\delta+a-r$ in the final factor, substitute $Y=u-u^3$ in the formal residue, so $u=J$. The Jacobian is $1$ modulo three and the exponent becomes $\delta-k-1/2$. This change of variable can also be made over $\mathbb Z_3$ first using the inverse of $u-u^3$, then reduced.

## 2. The paired basis

The high pairing of [the odd lifting theorem, §3](odd-lift.md) gives
$$
                        f(\lambda_a)=(-1)^{b-a}F_a .                \tag{4}
$$
To prove this, put $j=j_a$, $T=t^3-t$, $L(T)=\sum_{r\le P}T^r$, and
$$
 S(T)=\sum_{a<r\le P}(2-[r=P])T^{P+r}.
$$
On the raw output the polar part for (2) is that of $-S(Y)Y^{-h+j}$ since $dY=-dx$. This has pole order at most $m$ by $r>a$. At $x=-t$ and $-t-1$, one has $Y=-T$. The principal parts for the rational function $A(t)$ of §3 are consequently those of
$$
                      \frac{(-1)^j T^j S(T)}{(t(t+1))^h}.
$$
Subtract $(-1)^j T^j(t(t+1))^{3P}$ in the numerator, which preserves both principal parts since $3P\ge h$. The resulting numerator $D_*(t)$ has degree at most $3m+1$. In fact $\deg_T(L^2-S)\le P+a$, and
$$
                L(T)^2-(t(t+1))^{3P}=t^2+(t-1)t^{3P}.
$$
Thus the new fraction is proper and equals $A(t)$. The difference $D_*(t)-D_*(t+1)$ is $(-1)^{j+1}T^j(t+1)^{3P}$, so division by $(t+1)^h$ in the pairing formula proves (4), with $X=t+1$.

## 3. The second digit

For $F$ in the reduced kernel, let $\beta(F)$ be the low output of a lift divided by three, modulo three and the reduced low image. Set $M_{a\ell}=\lambda_a(\beta(F_\ell))$. Then
$$
 M_{a\ell}
    = 2[\ell>0][a+\ell\text{ is a power of three}]
      -(1-\ell)\sum_{s+t=1+a+\ell}(1+[s>a]),                        \tag{5}
$$
where the sum is over ordered pairs of powers of three. These matrices depend only on $b$. In the paired basis the entries are $(-1)^{b-\ell}M_{a\ell}$.

**Proof.** Use the integral polynomial $F_\ell=X^n Y(X)^k$ with $k=b-1-\ell$. In the second branch of (1),
$$
 (x+1/2)^h (x+2)^n
    \equiv (x-1)^{3P}+3(2h+n)(x-1)^{3P-1}\pmod 9 .
$$
Here $2h+n\equiv h\bmod3$. Also
$$
 (x+1)^{3P}+(x-1)^{3P}\equiv 6x^P\pmod{9,x^m}
$$
by cubing the Frobenius expansions modulo three and using $m<2P$. Both $Y(x+1)$ and $Y(x+2)$ reduce to $Y$ and their difference is $3(1-x^2)$ modulo nine. In the terms already multiplied by three the two weights $(x\pm1)^{3P}$ reduce to $\pm1$ modulo $(3,x^m)$. Thus the raw output divided by three reduces to
$$
      2x^P Y^k+\frac{hY^k}{1-x}-\frac{kY^k}{x}
$$
with the last term omitted at $k=0$. Using $x=-J$ and $m<3P$ yields the representative
$$
          B(\beta(F_\ell))=
            Y^{P+k}+Y^{k-1}\big(hJ-(h+k)J^2+k\big)\bmod Y^m.          \tag{6}
$$
The apparent pole at $k=0$ is removable.

Set $u=1+a+\ell$, so $1\le u\le P$. In (2) the first term of (6) contributes the first term of (5) because it requires $r=a+\ell>a$. The constant $k$ in parentheses would require $r=P+u$ and contributes nothing. The $J$ term requires $r+s=P+u$. For $u<P$ the only possibilities are $(P,u)$ and $(u,P)$ when $u$ is a power of three, and their weights sum to zero. When $u=P$ one has $h=3P$, killing this term. The $J^2$ term requires $r+s+t=P+u$ with exactly one of $r,s,t$ equal to $P$. Indeed the sum exceeds $P$ and is at most $2P$. Taking $r=P$ gives weight one for each ordered pair summing to $u$. Taking $s=P$ or $t=P$ gives total weight $2+2\equiv1$ for each ordered pair whose first entry exceeds $a$. For $P>1$ we have $h+k\equiv1-\ell$. When $P=1$, one has $u=1$ and both contributions vanish. This proves (5).


## 4. Symmetry and examples

The matrix $M$ is symmetric and is supported on odd $a+\ell$. Thus the paired form is alternating, since the two signs in (4) are opposite at every nonzero entry.

For a direct verification, put $u=1+a+\ell$. Both terms in (5) require $u=s+t$ for powers $s\le t$ of three. The unordered pair is unique by base three and $u$ is even. For $s<t$ and $s\le a<t$ one has $s\le\ell<t$ as well. The sum in (5) equals three in both orders and neither index is zero. Otherwise, after interchanging the indices if needed, take $a<s$ and $\ell\ge t$. For $s<t$ the two sums in (5) equal four and two, respectively. The difference of the first terms is $2[s=1]$. Thus $M_{a\ell}-M_{\ell a}=2[s=1]+u=0$ in the field. For $s=t$ the two sums equal two and one. The difference is $2[s=1]+2u=0$.

As $b$ runs from $1$ to $14$ the nullities are
$$
            1,0,1,2,3,2,1,0,1,2,3,4,5,6.
$$
In particular the second digit alone need not be injective. These nullities do not by themselves give counterexamples to integral projection. The [independent coefficient checks](check_odd_bockstein.py) use (1) on ordinary monomials and compute the high pairing directly. See the [output](check_odd_bockstein.txt).
