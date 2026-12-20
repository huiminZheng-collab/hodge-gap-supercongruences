# Failure of the one-degree shift from odd to even order

This note addresses a possible shortcut from the first kernel in odd order to the even-order theorem. Both orders in the counterexample are already covered for integral projection by earlier small-order results. The obstruction here concerns only a proposed transport of kernel lifts.

Take the complete list of $h$ copies of $1/2$ at three. These are allowed upper parameters, with $g_h=\lfloor(h-1)/2\rfloor$ low columns. Use $X=z+1$ and write a low input as $F(X)$, $\deg F<g_h$. Take the unit lift $(1-x^2)^{-h/2}(1+x)^h$ in second.md of the second-digit notes, and multiply the output by $(1-x^2)^{h/2}$. This preserves vanishing at each precision. The resulting low digit operator is
$$
        M_h F=(1+x)^h F(x+1)+(x+1/2)^h F(x+2)
                                  \pmod{9,x^{g_h}} .                  \tag{1}
$$
Indeed the third summand contains $(x+3/2)^h$ times a series integral at zero and thus vanishes to this precision.

For $h=2e+1$, take $\deg F\le e-3$ so that $XF$ is a valid input in order $2e$. By (1) we have
$$
    M_{2e}(XF)-M_{2e+1}F
       \equiv \tfrac32 (x+1/2)^{2e} F(x+2)
                                       \pmod{9,x^{e-1}} .             \tag{2}
$$
Thus multiplication by $X$ takes these first kernel vectors to the first kernel one order lower. In particular this applies to the odd kernel with its highest basis element omitted, since the leading degrees end at $e-1$ and decrease by threes by filtered-reflection.md of the short-interval notes.

**Counterexample in orders 25 and 24.** Set
$$
    F=X^2+X^4+X^6+X^8,\qquad
    T=X-X^3+X^4+X^6+X^7-X^{10}.
$$
Here $g_{25}=12$, $g_{24}=11$. The vector $F$ has a lift in the kernel modulo nine on all twelve rows, with
$$
              M_{25}(F+3T)\equiv0\pmod{9,x^{12}} .
$$
This assertion concerns the full square. The lift has degree ten, higher than the degree of $F$. For an explicit verification the following coefficient vectors are in increasing order:
$$
 \begin{aligned}
 M_{25}F/3\bmod3&=(1,1,2,2,0,1,1,1,1,0,1,0),\\
 M_{25}T\bmod3&=(2,2,1,1,0,2,2,2,2,0,2,0).
 \end{aligned}
$$
These follow from (1) by the binomial theorem, using $1/2\equiv5\bmod9$.

In order 24 the degree-nine input $XF$ is valid. However,
$$
             M_{24}(XF)\equiv3x^5+6x^9\pmod{9,x^{11}}.
$$
No change of lift of $XF$ can remove the term at $x^5$. In fact the coefficient of $x^5$ in $M_{24}X^j$ modulo three is zero for every $0\le j\le10$. At even $j$ this is parity. At odd $j$ it equals $2\binom{24+j}5$, which vanishes modulo three for $24+j=25,27,29,31,33$ by the lower two ternary digits. Thus adding three times any polynomial of degree below eleven does not change that coefficient modulo nine.

The first-kernel vector in order 25 therefore admits a full lift modulo nine and its image in order 24 does not. In particular the shift fails to carry the kernel of the Bockstein into the kernel of the lower Bockstein. It makes no difference which unit lifts are used, since the changes multiply the outputs by units.

**A truncated comparison.** For $h=9$ and $F=1$ the first three coefficients of $M_9 F$ vanish modulo nine, whereas those of $M_8 X$ are $(6,6,6)$ and row one of $M_8$ vanishes modulo three. This illustrates the same shift error on three rows. The fourth coefficient of $M_9 F$ is $6$ modulo nine, so this particular calculation does not give the full assertion above.

The all-half odd lists used here are nonordinary at three. The calculation concerns only the proposed shift between low digit squares. It gives no counterexample to integral projection or to a supercongruence. See the [direct verification](check_odd_shift.py) and [output](check_odd_shift.txt).
