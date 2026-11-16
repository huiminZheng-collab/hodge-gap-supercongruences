# Verification record for the anonymous version 2 draft

Preparation date: 16 November 2026. This is an internal technical review record, not external peer review or a mathematical certification by a third party.

## Manuscript review

The review followed the integral interpolation lemma, carry-free reflection, new carry-tail reflection, centered parity expansion, exact telescoping endpoints, and finite-dimensional induction. In particular, the integer index is `M_L - r - 1`; the endpoint includes layer zero; and at precision `N = 2s_0 + 2`, the surviving invariant polynomials have degree at most `s_0`. No blocking error in this chain was found in this review.

Publication edits removed author/contact placeholders, fixed a malformed divisibility phrase in the abstract, made the `s=1` highest-moment case explicit, and disclosed the appendix's dependencies. Literature wording now separates Swisher's half-length (H.3) from the full-length congruence in Guo's equation (1.10), removes an unsubstantiated exhaustive priority claim, and correctly allows the distinguished RRV submotive to have degree greater than two. AI assistance is disclosed.

The sources checked include [Beukers--Delaygue](https://arxiv.org/pdf/1805.02467v2), [Guo](https://arxiv.org/pdf/2310.15207), [Guo--Zudilin](https://arxiv.org/pdf/2001.02311), and [Roberts--Rodriguez-Villegas](https://arxiv.org/pdf/1803.10834). This targeted check is not an exhaustive novelty search.

The dimension-one boundary value is `F_5^1(-1) = 107/128`, with `E_2 = 20 mod 25`; the manuscript uses this exact value. A preceding internal review's `19/64` was a transcription error, not a different truncation convention.

## Build and content anonymity

Both sources were built twice with pdfLaTeX (TeX Live 2024). The main paper has 15 pages and the supplement 2 pages. Final logs contain no LaTeX warnings, overfull or underfull boxes, or unresolved references. All 17 pages were rendered with Poppler and visually inspected. PDF author metadata is `Anonymous`; no form, JavaScript or embedded attachment is included. Text, metadata and public companion files were scanned for the supplied identity, contact information, placeholder text and local home-directory paths.

These statements concern the frozen PDF bytes, not a claim of deterministic rebuilding. The GitHub owner and commit identity remain visible; content anonymity is not account unlinkability.

## Exact computations rerun from the public copies

Python 3.12.4 and PARI/GP 2.15.5 were used. The public Python copies differ from the working versions only by an early refusal to run with optimized Python, plus normalized line endings. No mathematical test was removed or weakened.

| Suite | Coverage | Result |
|---|---|---|
| `work/brainstorm_20261116_telescoping.py` | 125 rational tail reflections; 99 polynomial decompositions; 693 endpoints; 43 ordinary towers with 185 E, 555 invariant moments, 504 centered moments and 134 old-base highest-moment checks | All passed |
| `work/brainstorm_20261116_d2.gp` | 74 rational-function reflections; 50 adjacent quotients; 110 decompositions; 770 endpoints | All passed |
| `work/independent_audit_full_layer.py` | 6 truncated-series reflections, 216 parity coefficients, 180 block recurrences; 77 ordinary towers with 142 E, 284 invariant-moment and 104 highest-moment checks | All passed |
| `work/pari-gp/independent_audit_full_layer.gp` | 11 truncated-series reflections, 270 parity coefficients; 21 ordinary towers with 69 E, 138 invariant-moment and 57 highest-moment checks | All passed |

Finite-series coefficients are checked only to their controlled finite precision. These checks do not prove a formal identity at all orders. The suites have different coverage and overlapping examples; the counts are not counts of distinct globally independent theorems or samples. Full observed output is in `checks/brainstorm_python.txt`, `checks/brainstorm_gp.txt`, `checks/independent_python.txt`, and `checks/independent_gp.txt`.

All four processes exited successfully; GP combined output contained no `***`, `syntax error`, or `user error`. Both Python suites rejected `-O` mode before executing the assertions. The standalone signature/manifest verifier uses explicit checks, so verification remains active under `-O`.

## Cryptographic evidence

The manifest, signature and author commitment cover exact bytes. They do not certify the mathematics. See [AUTHORSHIP-PROTOCOL.md](AUTHORSHIP-PROTOCOL.md) and the generated timestamp verification record for the precise evidence and trust assumptions. The anonymous Ed25519 key is not a human identity credential; no claim is made that the Git commit itself was signed by the author.
