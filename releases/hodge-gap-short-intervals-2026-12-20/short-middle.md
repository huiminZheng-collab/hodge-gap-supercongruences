# Vanishing on the middle interval at the shorter length

Use the archived second-digit notes. We refer to periodic.md as the periodic argument and general-pole.md as the pole argument. Put
$$
      \eta=3^k,\quad k\ge2,\quad \eta/3<b\le\eta,\quad
      P=9\eta,\quad g=P+b-1,\quad n=P-2b,\quad I=[b,n-1].
$$
All residue calculations are at three. We allow any number of deleted parameter pairs. We use the consequences of a putative denominator from the periodic argument, with $Z$ the resulting alternating $g$-by-$g$ matrix. Write $x_j=g-j$.

**Theorem.** The middle square $Z_{I,I}$ vanishes.

## 1. Representatives and precision

The initial reduction and complement of §1 of the periodic argument apply without change. Indeed $n\ge7\eta$, $P\ge9\eta$ and $2b<P$. In particular $N_j=0$ for $0\le j\le n$, the first superdiagonal of the low block of $N$ vanishes, and
$$
                J=\{b+2\eta+j:0\le j<b\}
$$
gives a complement to the low image. We need only prove $Z_{J,J}=0$ since $E_I\subset H_0+E_J$ and $ZH_0=0$ in the notation there. For either index $i$ of an entry of $Z$ in $[2b,n-1]$, we may replace $i$ by any other index in this interval congruent to it modulo $2\eta$. Equivalently the argument $x_i$ may be replaced anywhere in $[3b,P-b-1]$ with the same parity and residue modulo $\eta$.

We recall the equations that require no middle vanishing. For $y=g-i$ and $x=g-j$ use the notation
$$
                 G(y,x)=F^\circ_{g-y,g-x}.
$$
It vanishes for arguments of different parities. Always
$$
           v_3 G(y,x)\ge-\min(v_3(y),v_3(x)).
$$
For $1\le y,x<P$ of the same parity, with $q=v_3(y)$, the pole test of general-pole.md (5) gives
$$
        v_3 G(y,x)=-q
           \quad\Longleftrightarrow\quad
        \binom{P-y}x\not\equiv0\bmod3 .                                \tag{1}
$$
This means that the ternary digits of $x$ are bounded by those of $P-y$. The same valuation test is valid with $x,y$ interchanged by symmetry at equal parity.

For $3\eta\le y<7\eta$, $0\le j<g$, equation (3) of the pole argument gives the following **integral** expression with reduction $Z_{ij}$:
$$
       \sum_{l\ge0} B_l(L_{ii},j) G(y,x+l)
       +\sum_{a>0,\ l\ge0}\Lambda_{ia}3^l P_l G(y+a,x+l).               \tag{2}
$$
The only size condition in the row convolution is $y+s<3^s$ for $s>i$. Here $i\ge2\eta+b$ suffices. All columns appearing in the row convolution have index at most $n$ as $y\ge3\eta\ge3b$, so the multiplier bounds there give
$$
 \begin{gathered}
  B_0(L_{ii},j)=L_{ii}-L_{jj},\qquad v_3(\Lambda_{ia})\ge a,\\
  v_3(B_l(L_{ii},j))\ge\max(1,l-1)\quad(l>0),
      \qquad v_3(B_l(L_{ii},j))\ge l\quad(l>0,\ j\in I).
 \end{gathered}
$$
Only positive shifts $a$ with $m_a=v_3(y+a)\ge a$ can contribute in the second sum. Call these shifts exceptional. They satisfy
$$
           3^q\le a\le m_a\le k+1,\qquad q=v_3(y).
$$
For $a<3^q$ one has $v_3(y+a)=v_3(a)<a$. For $a\ge k+2$ we have $y+a<3^a$, first at $k+2$ and then by induction. For the remaining $a$ one has $y+a<8\eta$. The $m_a$ are distinct. If $m_{a'}\ge m_a$ and $a'\ne a$, then $a'-a$ is a nonzero multiple of $3^{m_a}$ and hence $a'\ge a+3^{m_a}>m_a$.

## 2. Calibrating diagonals, including at small columns

Let $5\eta<y<7\eta$ with $\eta\nmid y$, and set $q=v_3(y)<k$. At any argument $z$ write $D(z)=L_{g-z,g-z}$. We will use the following test columns:
$$
   x=3^m,\quad \eta+3^m,\quad 3\eta+3^m\quad(0\le m<k),
             \qquad x=\eta,\ 2\eta,\ 4\eta,\ 5\eta .                  \tag{3}
$$
Each satisfies $v_3(x+l)<l$ for $1\le l\le k+1$. Indeed $3^m+l<\eta$ for $m<k$ and $l\le k+1$. For $l<3^m$ use $v_3(l)<l$, and otherwise use $3^m+l\le2l<3^l$. Multiples of $\eta$ use just $l<\eta$. In (2) at these columns all positive $l$ in the first sum give integral terms, even **outside** the middle. Those in the second sum disappear modulo three. For $l>k+1$ these assertions follow from the pole and multiplier bounds. We only require integrality at the test columns.

For $q>0$ take an anchor of the same parity as $y$:
$$
       y_*=3\eta+3^q \quad(y\text{ even}),\qquad
       y_*=3\eta+2\cdot3^q \quad(y\text{ odd}).
$$
This anchor has no exceptional shifts. For $a<3^q$ this was shown above. For $3^q\le a\le k+1$ use $2\cdot3^q+a\le3a<3^a$ and $2\cdot3^q+a<3\eta$. Its negative residue $P-y_*$ has leading part $5\eta$ and lower part $\eta-3^q$ or $\eta-2\cdot3^q$. The lower digits from $q$ through $k-1$ are two except possibly a one at $q$. It follows from (1) and integrality of (2) at the anchor that
$$
                 D(x)\equiv D(y_*)\pmod{3^q}                           \tag{4}
$$
at every column (3) with $3^q\mid x$ and the parity of the anchor. Indeed all these arguments are supported by $P-y_*$, and all terms except the unshifted term in (2) are integral.

For the original row $y$ use the test column of the same parity
$$
       x=3^q\quad(y\text{ odd}),\qquad
       x=
       \begin{cases}
          3\eta+3^q& y<6\eta,\\
          \eta+3^q& y>6\eta
       \end{cases}
                   \quad(y\text{ even}).
$$
Then $v_3(x)=q$ and $P-y$ dominates its digits since the leading part of $P-y$ is $3\eta$ or $2\eta$, respectively. Each exceptional $a$ satisfies $a>q$, so the terms at $l=0$ with $a>0$ are integral as well. Thus $D(y)\equiv D(x)\bmod 3^q$. Combining this with (4) gives
$$
                   D(y)\equiv D(x')\pmod{3^q}                          \tag{5}
$$
for every $x'$ from (3) of that parity divisible by $3^q$. It also gives (5) for every $5\eta<x'<7\eta$ with that parity and $3^q\mid x'$, $\eta\nmid x'$. Indeed apply the same argument to $x'$ at depth $q'=v_3(x')\ge q$. Its chosen column in (3) is also covered by (4) at depth $q$. At $q=0$ the conclusion (5) is automatic.

## 3. Calibrating the exceptional shifts

We claim that for $5\eta<y<7\eta$ with $\eta\nmid y$,
$$
 v_3(\Lambda_{ia})\ge
 \begin{cases}
       m_a& y+a\ne6\eta,\\
       k  & y+a=6\eta
 \end{cases}
                              \qquad(a\text{ exceptional}).             \tag{6}
$$
Process the shifts in increasing order of $m_a$. The second case is the only possible $m_a=k+1$, hence occurs last.

For $m_a<k$ take a column from (3) with valuation $m_a$ using the same rule as for $y$ in §2, with $y+a$ in its place. If $7\eta<y+a<8\eta$ the leading part of $P-y-a$ is $\eta$, so the rule using $\eta+3^{m_a}$ for even $y+a$ still works. Then $G(y+a,x)$ has valuation $-m_a$ by (1). For $m_a=k$ one has $y+a=7\eta$, and $x=\eta$ attains $-k$. For $m_a=k+1$ one has $y+a=6\eta$, and $x=2\eta$ attains $-k$ by (1) with arguments interchanged, since $P-2\eta=7\eta$ dominates $6\eta$.

In each case the unshifted term of (2) is integral by (5) or vanishes by parity. Terms with $l>0$ are integral by §2. Earlier exceptional shifts give integral terms by induction, as all have been dealt with to precision $m_{a'}$. Later exceptional shifts have $a'>m_a\ge v_3(x)$, so are harmless as well. Thus integrality of (2) proves (6).

## 4. The representative pair

Take distinct coordinates of $J$. Their arguments $P-1-2\eta-j$ for $0\le j<b$ have distinct residues modulo $\eta$. The smaller of their valuations is $q<k$. By alternation put that argument first. Replace the first argument by $y$ in $(5\eta,7\eta)$, using the choice of the two representatives with the required parity. Replace the second by $x$ in the same way if its residue is nonzero. If its residue is zero, take $x=4\eta$ or $5\eta$ according to parity. All these choices lie between $3b$ and $P-b-1$. Thus the entry is unchanged. We have $3^q\mid x$ and $x+y>P$.

In the first sum of (2), all positive column shifts disappear modulo three. For $1\le l\le q$ use $v_3(x+l)=v_3(l)<l$, and for $l>q$ use the pole bound at $y$ and the full weight $l$ in the middle. For the unshifted term, (5) applies at equal parity and (1) gives valuation strictly greater than $-q$ since $x>P-y$. At opposite parity this term is zero.

In the second sum, each nonexceptional $a$ disappears. For $m_a\le k$ the entire positive $l$ part disappears by (6), and the $l=0$ term also disappears by (1) because $x>P-y-a$. Finally suppose $y+a=6\eta$. In this case the multiplier is divisible by $3^k$. Positive $l$ vanish for $l\ge2$ by the pole bound $k+1$. For $l=1$ use $v_3(x+1)<k+1$ unless $x+1=6\eta$ in the available interval. In the exceptional equality case, (1) gives valuation strictly greater than $-k-1$ since $6\eta>P-6\eta$. At $l=0$ use $v_3(x)<k$ for $x$ of nonzero residue. At $x=5\eta$ the parities differ, and at $x=4\eta$ the entry has valuation strictly greater than $-k$ by (1) with arguments interchanged since $6\eta>P-4\eta$. All terms vanish. This proves $Z_{J,J}=0$, and hence the theorem.

## 5. Reproducibility

Run `python -B check_middle.py` to obtain [the table](check_middle.txt). The [check](check_middle.py) uses factorial valuations of the integer binomials in the logarithmic formula and tests the predicted pole orders independently of the digit test (1). It checks every indicated row with nonzero residue for $2\le k\le8$, and all the representative pairs at $k\le5$. For larger $k$ it checks boundary samples in the second argument. The proof does not use this computation.
