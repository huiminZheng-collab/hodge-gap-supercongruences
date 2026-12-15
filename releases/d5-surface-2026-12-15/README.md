# The positive extremal trace at level 256

Anonymous research drafts of 15 December 2026. This release contains two separate mathematical arguments and one set of verification materials. **Existence of a prime with $c_p=2p$ remains open.** No counterexample to Tate or BSD is asserted.

| Paper | Result | Files |
| --- | --- | --- |
| An elliptic surface for the positive extremal trace at level 256 | A geometric and function-field criterion, a short binomial sum and the search below $2^{32}$ | [PDF](paper/d5_surface.pdf) · [TeX](paper/d5_surface.tex) |
| Exact intersections in the dyadic extremal-trace tower | Exact intersections for auxiliary bounds $4$ through $15$, and a transfer calculation at $16$ | [PDF](paper/d5_intersections.pdf) · [TeX](paper/d5_intersections.tex) |

## What to test

For the weight-three level-256 newform from the [alternating fifth power paper](../d5-unweighted-2026-12-15/paper/d5_unweighted.pdf), the [residue calculation](../d5-residues-2026-12-15/paper/d5_residues.pdf) and the [dyadic tower](../d5-extremal-2026-12-15/paper/d5_extremal.pdf) restrict possible equality to primes $p\equiv1\bmod32$.

For any prime $p\equiv1\bmod16$, take the relatively minimal elliptic surface with generic fiber

$$W^2=2(1-2u)(uZ^2-1)(uZ+v),\qquad v^2=u(1-4u^2).$$

Its geometric Picard number stays 22. In the hypothetical equality case there would be four extra fixed classes in normalized dyadic cohomology. The crystalline fixed space on the complement would be totally isotropic, ruling out new divisors. The same prime would give analytic rank four with geometric rank zero for the generic elliptic curve. Otherwise its Tate–Shafarevich group over the function field has order $((2p-c_p)/2)^2$.

The surface paper proves the equivalence via an explicit level-16 correspondence. Section 8 reduces the individual test to a sum with $(p-1)/8+1$ terms. Section 9 uses an independent convolution for the large search. Both modular runs exclude equality separately for all 12,704,305 primes in the required class below $2^{32}$. Three primes attain valuation 21. Integer summation checks the four cases with valuation at least 20.

The supplement continues the [bounded-degree note](../d5-bounded-2026-12-15/paper/d5_bounded.pdf). Allowing arbitrary ramification, the maximal intersections have degrees $2^{16}$ and $2^{22}$ for the quartic and octic bounds. The rank 256 at bound sixteen concerns only the subgroups pulled back from the stated order-1024 quotient. The complete intersection at that bound remains undetermined.

## Reproduction

Use Python 3.10 or later. Only the signature verifier requires the Python cryptography package. From this directory run

~~~sh
python -B verify_release.py
python -B -O checks/surface.py
python -B -O checks/check_intersections.py
python -B -O checks/check_sixteen.py
python -B -O checks/characters.py
~~~

Compare the point counts and character sums with [surface.csv](checks/surface.csv) and the next three outputs in order with [groups.txt](checks/groups.txt). The rank check projects coset sums onto the 64 characters of an abelian subgroup and checks 32 zero spaces and 32 full spaces. It is independent of the case analysis in Section 6 of the supplement.

Build the two search programs and the integer cross-check in a **scratch copy** of [checks](checks). These commands use a C++17 compiler with 64-bit support. The full run processes the two moduli sequentially and needs about 1.3 GB of memory.

~~~sh
c++ -O3 -std=c++17 extend.cpp -o extend
c++ -O3 -std=c++17 -DSECOND extend.cpp -o recheck
c++ -O3 -std=c++17 deep.cpp -o deep
python -B verify.py --full32 --direct
~~~

Omit both flags for the small checks. The full verifier compares the exact output lines with [first run](checks/extend-32.csv), [second run](checks/recheck-32.csv) and [integer sums](checks/direct-32.csv). See [recorded verifier output](checks/replay.txt). In each PREFIX line the last value counts raw zero residues before any lift. The preceding rolling checksum is a diagnostic statistic. SHA-256 digests in the signed manifests authenticate the actual files.

The PDFs were built in two separate directories with three passes per source of pdfLaTeX from TeX Live 2024 using shell escape disabled. Matching bytes were checked in that environment. Direct all output to an existing scratch directory, for example

~~~sh
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode -output-directory=/tmp paper/d5_surface.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode -output-directory=/tmp paper/d5_intersections.tex
~~~

## Review and provenance

Internal adversarial review checked the sign of the quotient involution, field of definition, good reduction, crystalline versus dyadic Frobenius, height and local factors, graph classes, transfer and the range of the finite tests. The eigenvalues of the order-four automorphism on the two displayed holomorphic forms are $-i,+i$ in that order. This order was corrected during review. Two full runs from separate builds agree. These are AI-assisted manuscripts for independent review.

[Signed release manifest](RELEASE-MANIFEST.sha256) · [External RFC 3161 evidence](timestamp/VERIFICATION.md) · [Authorship and unblinding](AUTHORSHIP-PROTOCOL.md) · [Rights](RIGHTS.md)

The public content omits the author identity. The hosting account remains visible. The external timestamp concerns the manifest digest. It does not certify authorship, novelty, mathematical validity or peer review.
