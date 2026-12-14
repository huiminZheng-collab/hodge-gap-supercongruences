# Checks and dependencies

The [main manuscript](../d5-unweighted-2026-12-15/paper/d5_unweighted.pdf) supplies the comparison theorem, the transfer identities and the coefficient estimates. The supplement's eta congruences are independent of that comparison. Applying them to the alternating sums uses it.

## Mathematical audit

* Projection preserves the character because odd units are self-inverse modulo 8 and the conjugated bottom right entry is fixed modulo 4. In the weight-three Eisenstein comparison the second pair of characters has conductors 16 and 16. See [Stein, Theorem 5.8](https://wstein.org/books/modform/stein-modform.pdf#page=102).
* For the power-of-two Sturm test, remove the common power of two from the entire difference and square it. This yields a weight-six form of trivial character. Vanishing through 96 before squaring suffices for the bound 192 after squaring. The argument uses [Sturm's congruence theorem](https://doi.org/10.1007/BFb0072985).
* In reducing the prime coefficient modulo 32 one must retain the factor $1+p^2$. An early simplification replaced it by 2 on the entire class $1\bmod8$. For $p\equiv9\bmod16$ it is 18 modulo 32. The corrected calculation excludes this class.
* A separate internal review checked the transfer matrix in the conditional branch, including its nontrivial nilpotent part and the discriminant factor $3/64$. No claim is made that a prime in this branch exists or that the local Frobenius is automatically semisimple.
* At 13, nine nodes recover a polynomial of degree at most eight. From degree nine onward the coefficients after normalization are divisible by $13^8$. Review corrected the cutoff in the prose. The calculation and the root residue are unchanged.

## Finite certificates

| Program | Calculation |
| --- | --- |
| [check_residues.py](checks/check_residues.py) | Direct expansion and divisor sums through index 96, including the 12 refined rows. Euler and Jacobi expansions on the zero branch. Interpolation of digit blocks at the five primes in range. |
| [check_eta.gp](checks/check_eta.gp) | All four eta series, all odd primes below 200000, both modular congruences at the applicable primes and the complete divisibility test. This also checks the possibility of a nonzero coefficient divisible by the prime. |
| [check_boundary.py](checks/check_boundary.py) | Direct rational terms by unit recurrence, a separate exact integer central-binomial check through $4\cdot13^3$ terms, interpolation, lifting and 86 full or half samples. In the POINT output the fourth field is $Z(x)/13^{11}$ modulo $13^5$ and the fifth field is $v_{13}(Z(x))$. |
| [check_large.py](checks/check_large.py) | The two individually tested larger primes. A common denominator and five running moments per block avoid an array proportional to the larger prime. The first sample checks nonordinarity before invoking the two-step law. |

In the zero-branch logs the numeric columns are the prime, the normalized first term, and the normalized endpoint constant, in the order of the manuscript. The large-prime computations were also checked internally with a separate method working with truncated polynomials over the prime field. The scripts above are sufficient to reproduce the published data. No exhaustive range beyond the stated one is asserted.

This is an AI-assisted internal audit. No external peer review, priority determination or formal verification is claimed.
