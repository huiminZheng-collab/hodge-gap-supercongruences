# Double covers, correspondence actions and the level-256 trace

Anonymous research drafts · 16 December 2026

These two papers concern primes p congruent to 1 modulo 16 and the elliptic surface in [the earlier geometric model](../d5-surface-2026-12-15/paper/d5_surface.pdf). They address the search for a fifth independent action on the four-dimensional orthogonal complement of the trivial lattice. The extremal possibility c_p = 2p remains open. No fifth independent action valid uniformly in p has been constructed.

## What the two papers prove

**[Double covers of an elliptic square and descent at starred fibers](paper/d5_descent.pdf)** · [LaTeX source](paper/d5_descent.tex)

- Theorem 1 treats arbitrary geometric translates, arbitrary extra branch fibers in both directions and all unramified twists. For a nonempty collection of translated automorphism graphs, the two required maps cannot coexist. With at most four moving automorphism graphs even one direction is impossible. With arbitrary nonzero endomorphism graphs, a first-direction map forces the two vertical branch fibers at precisely O and P.
- Section 9 constructs a degree-two map in one direction when a slope of degree two is allowed. Taking its compositum with the transposed cover gives two dominant maps. A deck transformation forces their joint correspondence to act by zero on the indicated complement.
- Theorem 4 classifies the case of exactly four sections in total, counting any constant sections among them, plus arbitrary vertical fibers. After translation, shear, rotation and Frobenius base change, the four values have slopes 0, 1, −ρ and 1−ρ. The vertical set must be {O,P}. For these data a unique quadratic extension admits the first map. The paper determines all its maps in that direction and proves that none exist in the other direction.
- Theorem 5 excludes simultaneous maps for arbitrary finite nonempty collections of smooth elliptic branch curves with both projection degrees odd, allowing extra horizontal and vertical branch fibers, inseparability and tangencies.

**[Quaternionic actions on an elliptic surface of height two](paper/d5_actions.pdf)** · [LaTeX source](paper/d5_actions.tex)

Two explicit maps give four independent rational actions. Section 5 gives a test using five intersection numbers for a proposed additional action. At a repeated Hecke root the dimensions of the spans in dyadic and crystalline cohomology would be four and eight. At distinct roots both dimensions are eight. The Frobenius graph itself gives D(F) = 4(4p² − c_p²), so using this control to obtain strict positivity would require the original bound. The paper also studies dominant maps and the characteristic-zero image.

The geometric input on the model and the separate identification of its trace with the modular coefficient are specified in the manuscripts. The obstructions concern the stated projections and classes of branch divisors. More general mixed even-degree projections, higher-genus branch curves and higher-degree covers remain possible sources of correspondences.

## Reproduce the computations

Run from this directory with Python 3.9 or newer. No external package is required for the two arithmetic checks.

```sh
python -B checks/geometry.py
python -B checks/incidences.py
```

Compare their combined output with [the recorded run](checks/replay.txt). The same output was obtained with the Python optimization flag `-O`.

- [Geometry](checks/geometry.py) enumerates good fibers for all ten primes in the stated progression up to 433. It checks the elliptic quotient, the two graph maps and their relations on points where the tested affine formulas apply. It recomputes the traces and the two dyadic discriminant classes used in the characteristic-zero argument. The eta coefficient is an independent congruence control.
- [Incidences](checks/incidences.py) checks the necessary local tests for four translated automorphism graphs on the finite grid of shifts in E[4]. With both types present twice and with simultaneous reversal of the labels identified, 492,032 labeled cases remain to inspect. All are excluded. The proof for arbitrary translations uses geometric arguments.

The numerical tests are finite consistency checks. The mathematical arguments received internal adversarial review with AI assistance. No formal proof verification or external peer review is claimed.

For typesetting, copy the two TeX files to a clean directory and run pdfLaTeX three times on each with `-no-shell-escape`. The release build used TeX Live 2024, `SOURCE_DATE_EPOCH=1797379200` and `FORCE_SOURCE_DATE=1`. Two clean local builds agreed byte for byte.

## Integrity and attribution

With Python and the `cryptography` package installed, run `python -B verify_release.py` on the extracted tree to check the manifests, public signature and commitment. See the [anonymous release protocol](AUTHORSHIP-PROTOCOL.md), [RFC 3161 verification](timestamp/VERIFICATION.md) and [rights notice](RIGHTS.md). The external timestamp covers the release manifest. The verification notes, timestamp files, transport archive and Git commit are separate. The hosting account is visible.
