# Local ramification, descent and the degree-sixteen test

Anonymous research drafts of 15 December 2026. **The existence of a prime with $c_p=2p$ remains open.** All three papers concern the weight-three level-256 newform controlling the unweighted alternating fifth power in the [original calculation](../d5-unweighted-2026-12-15/paper/d5_unweighted.pdf).

| Question | Result | Paper |
| --- | --- | --- |
| How much of the trace can be recovered locally? | Joint image, upper ramification, equality of local fields and finite intersections of infinite towers | [PDF](paper/d5_ramification.pdf) · [TeX](paper/d5_ramification.tex) |
| What would the equality force on the elliptic surface? | Two primary parts of the Tate–Shafarevich group, with restriction and corestriction over extensions of constants | [PDF](paper/d5_sha.pdf) · [TeX](paper/d5_sha.tex) |
| What can complete splitting in auxiliary fields of bounded degree detect? | Exact intersection for bounds 16 through 31, certified by two binary linear systems | [PDF](paper/d5_sixteen.pdf) · [TeX](paper/d5_sixteen.tex) |

## Reading the conclusions

The [residue calculation](../d5-residues-2026-12-15/paper/d5_residues.pdf), [dyadic tower](../d5-extremal-2026-12-15/paper/d5_extremal.pdf) and [surface paper](../d5-surface-2026-12-15/paper/d5_surface.pdf) restrict any equality to primes $p\equiv1\bmod32$. The earlier numerical exclusion below $2^{32}$ is unchanged.

**Local fields.** In crystalline weights zero and two, remove one cyclotomic twist. At every nonzero trace of valuation one, the same images occur on the local Galois group, on inertia and on every positive upper ramification group, up to choice of basis. Nevertheless the fields of $t=2p$ and $t=p$ in a fixed algebraic closure agree through level $p^2$ and differ at level $p^3$. The two infinite towers intersect in degree $2(p+1)p^5$. These traces are local parameters. No claim that they both occur in the given global form is needed. For antecedents to the pointwise image calculation see [Abrashkin](https://doi.org/10.1070/IM1999v063n01ABEH000226). The paper treats the family and its filtration for $2\le h\le p-2$, $p\ge5$, with the tower comparison stated for $h=2$.

**The surface.** For $p\equiv1\bmod16$ consider the elliptic curve over the function field of $v^2=u(1-4u^2)$ given by
$$W^2=2(1-2u)(uZ^2-1)(uZ+v).$$
Equality would force its Tate–Shafarevich group over the prime field of constants to have primary parts $(\mathbb Q_2/\mathbb Z_2)^4$ and $(\mathbb Q_p/\mathbb Z_p)^2$. In the complementary case the group is finite and its characteristic-primary part vanishes at every finite extension of constants. The paper computes the groups and transition maps, without assuming equality occurs or assuming the Tate conjecture.

**Auxiliary fields.** The [earlier bounds](../d5-surface-2026-12-15/paper/d5_intersections.pdf) left the third row of the table open. Here $m$ bounds base degrees for abelian extensions and dimensions of odd-residue-characteristic representations over finite commutative local rings. The compositum uses both classes together. For $16\le m\le31$ its intersection with the dyadic tower has degree $2^{28}$. A finite choice of tests forces $v_2(2p-c_p)\ge21$. Every such finite family still admits infinitely many completely split primes of depth exactly 21. The smallest tower layer containing the intersection is 24. The bound applies to complete splitting in these classes of fields.

## Reproduction

Use Python 3.10 or later. Both calculation scripts use only the standard library and retain their checks under optimization. Run from this directory and compare the printed lines in order with [replay.txt](checks/replay.txt).

~~~sh
python -B -O checks/signed_pairs.py
python -B -O checks/layers.py
~~~

The [signed count program](checks/signed_pairs.py) is part of the proof of Theorem 2.1 of the degree-sixteen note. It constructs actions, tests a central element, generates 49,582 signed rows, verifies both systems and reduces all three projected rows for every allowed parameter pair modulo 128. Primitive integral rows are formed before reduction modulo powers of two. The [supplementary checks](checks/layers.py) test the break inequalities, finite Cayley evaluation kernels, cyclic Smith calculations, dyadic recurrences and the high commutators using two complex coordinates modulo 8192. These finite examples do not prove the comparison theorems.

The PDFs were each built in two directories, with three passes of pdfLaTeX per source in TeX Live 2024. The outputs matched byte for byte. Use an existing scratch directory and repeat each command three times.

~~~sh
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode -output-directory=/tmp paper/d5_ramification.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode -output-directory=/tmp paper/d5_sha.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode -output-directory=/tmp paper/d5_sixteen.tex
~~~

## Review and provenance

These are AI-assisted drafts for independent review. Internal adversarial checks covered the first break including the case $2h=p+1$, the second norm step, torsion and descent over finite fields, and the pro-2 presentation and commutator projections. A second implementation starting from the same signed probes also reproduced the two ranks with different pivots and basis corrections. The included scripts suffice to reproduce the reported proof calculations. No external peer review or claim of priority is implied.

[Signed release manifest](RELEASE-MANIFEST.sha256) · [External RFC 3161 evidence](timestamp/VERIFICATION.md) · [Authorship and unblinding](AUTHORSHIP-PROTOCOL.md) · [Rights](RIGHTS.md)

The public content omits the author identity. The hosting account remains visible. The external timestamp records the existence of a digest. The encrypted declaration and its local recovery material are described in the authorship protocol.
