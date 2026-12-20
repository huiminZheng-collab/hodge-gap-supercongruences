# Five congruences for a Legendrian sequence

[Combined paper, 17 pages](paper/sun_five.pdf) · [LaTeX](paper/sun_five.tex) · [Corrections to the earlier 2.4 proof](CORRECTIONS.md) · [Standalone replacement, 9 pages](paper/sun24_revised.pdf) · [LaTeX](paper/sun24_revised.tex)

Research drafts for independent review, 20 December 2026. The numbering refers to [Z.-H. Sun, Section 2](https://arxiv.org/pdf/2004.07172v2#page=9). The two PDFs share the proof of 2.4. They should be read as a single contribution. AI assistants were used for research, writing, computation and internal review. Neither draft has undergone independent refereeing or complete formal verification. The bibliography identifies earlier work on all five problems. We make no priority claim.

## Reading guide

| Target | Combined paper | Main ingredient |
| --- | --- | --- |
| 2.3 | Theorem 2.1 | A finite correction to three Legendre periods and the Chowla–Dwork–Evans congruence |
| 2.4 | Theorem 3.1 and Section 4 | Projection of the complete symmetric polynomial, special values and a quadratic identity at the center |
| Prime powers | Theorem 5.1 | Compression of the truncation weights, lattice estimates and an alternating bilinear map |
| 2.5 | Theorem 6.1 and Proposition 6.2 | Two carries in exponent arrays for signed Laurent polynomials |
| 2.6 and 2.7 | Theorem 7.1 | A common displaced Dixon argument, with a Jacobi sum on the split side |

The weighted identities use several external evaluations. In particular the third pair relies on [Pineda Montoya, Theorem D](https://hexagonmath.org/pdf/2612.00906v1#page=4) for primes above seven. Section 4 uses the pairing in Section 5.2 of the same preprint, with the shifted boundary term kept to higher precision at the center. For earlier nonordinary center evaluations see [Mao, Theorem 1.2](https://doi.org/10.4171/PRIMS/61-4-1). The prime-power statements for the truncation error have their own proofs in Sections 3–5.

For the varying parameter $u$, write $u'$ for the next parameter. The difference $D_s=L_s-B_s$ compares a triangular truncation of a square with a single truncated sum at $p^s$. For $s\ge2$ the cross product $L_s(u)B_{s-1}(u')-B_s(u)L_{s-1}(u')$ is divisible by $p^{\min(s+3+n,2s+1)}$, where $n$ counts nonordinary digits in positions 1 through $s-1$. This formulation permits changes of digit type. The theorem also gives the leading residue in the wholly nonordinary case. For $u=1/4$ and $p=5,7$ the valuation bound for $D_s$ is attained at every odd level.

## Reproduction

The numerical programs require only Python 3.10 or later and the standard library. Run the following from the release directory. Each program raises an exception on failure. The commands below compare output to the saved transcripts, normalizing line endings.

```python
from pathlib import Path
import subprocess, sys
for path in sorted(Path("checks").glob("*.py")):
    for flags in (["-B"], ["-O", "-B"]):
        out = subprocess.check_output([sys.executable, *flags, str(path)])
        if out.replace(b"\r\n", b"\n") != path.with_suffix(".txt").read_bytes():
            raise RuntimeError(path.name)
    print(path.name, "OK")
```

| Program | Coverage |
| --- | --- |
| [sun_checks](checks/sun_checks.py) | Original convolution through 250, three evaluations at 53 odd primes, 155 weighted pairs and 53 centers, 259 dilations, 92 inert and 59 split half-index cases |
| [check_sections](checks/check_sections.py) | Period transfers and mixed Laurent powers |
| [direct](checks/direct.py) | Exact recurrence for the original center and weighted pairs |
| [square_convolution](checks/square_convolution.py) | Independent triangular convolution and 143 layers |
| [weights](checks/weights.py) | Definition checks and 16,926 weight comparisons |
| [quadratic](checks/quadratic.py) | 451 first- and second-level tests, including parameters that change under the digit map |
| [moving](checks/moving.py) | 1,294 propagation checks, 512 mixed determinants, 247 ordinary quotients and 178 nonordinary determinant residues |

Counts overlap. The checks can detect numerical errors and do not prove the infinite statements. To typeset the papers copy each source to a separate build directory and run `pdflatex -no-shell-escape -halt-on-error` on that source three times. The files contain their own bibliographies.

## Provenance

The [release manifest](RELEASE-MANIFEST.sha256) binds the payload, the encrypted attribution and an anonymous verification key. With the Python package `cryptography` installed, run `python -B verify_release.py`. Check the independent timestamp separately using [the RFC 3161 commands](timestamp/VERIFICATION.md). See the [opening protocol](AUTHORSHIP-PROTOCOL.md) and [rights notice](RIGHTS.md). The public account and earlier citations may identify contributors even though the PDFs carry no byline beyond “Anonymous”.
