# Internal review of the seven-adic proof

**Scope.** The assembled proof was reviewed by branch, including a new adversarial pass and a replay from a clean directory. The checks below combine mathematical arguments, independent implementations and computational reproduction. They rely on the geometric and comparison hypotheses in the [statement](septenary-theorem.md). There has been no external peer review or formal proof check.

## Branches and checks

| Case | Main proof and program | What the additional checks cover |
|---|---|---|
| All halves | [Reflection](half.md), [rows](half_rows.py) | Two methods for 147 even representatives through the second digit. The proof of the basic twice-layer estimate uses the symmetry with its parity sign. |
| No deletions, mixed | [Flag and high gaps](mixed.md), [screen](mixed_scan.py), [logarithms](mixed_digits.py) | The projection argument distinguishes the residue line from the pure part. When $x=7$, a higher digit can affect row seven. The seventh column in rows one through six vanishes, which suffices. |
| Mixed gap two | [Joint rank](bridge.md), [singular returns](singular.md) | Independent recomputation of the 77 remaining classes, two dimension counts, 11 further exclusions, and the inverse difference in the two remaining large classes. The singular return calculation is in [singular.py](singular.py). |
| Five- and six-dimensional compatibility | [Subspaces](spaces.py), [lifts](lift.py) | [Separate review](AUDIT-BRIDGE.md) and [program](audit_bridge.py) use digit difference equations, all seven digits, matrix powers and a split linear search. A missing factor $p$ before (4) was corrected in the exposition. The equations and program already used that normalization. |
| One deletion | [Proof](seven-one.md), [program](seven_one.py) | Review of precision and the generalized left-eigenspace argument. A [second implementation](many/independent.cpp) covers every lift in the small-$t$ search. See the [counts](many/independent.txt). |
| Two deletions | [Proof](seven-two.md), [small counts](seven_small_t.py), [large counts](seven_two.py) | [Alternative digit calculation](crosscheck.py) with [first.py](first.py) and [transfer.py](transfer.py). In row eight the problematic first column has cofactor divisible by seven because the second column vanishes modulo seven through row seven. |
| Three to five | [Proof](middle.md), [residues](screen.py), [moments](middle.py), [last class](last.py) | [Independent sieve](audit_middle.py) checks the full first reduction and recovers all the lifts with the untransformed counts. [Actual weights](audit_raw.py) verify all 49 choices of the last two free digits in the surviving class, with the phase restored. |
| Six or more | [Proof](many/README.md), [record](many/expected.txt) | The replay regenerates 554 orbit types and 57 intermediate rows. The last coefficient at six is also compared with actual weights by [audit_raw.py](audit_raw.py). |
| Odd primes | [Two columns](two-columns.md), [moment matrix](paired.py), [earlier tests](odd-residues.md) | The matrix test checks primes 5 through 127. The polynomial identity proves the general assertion under the stated hypotheses. A failure of an earlier linear test at 59 is unrelated to a counterexample satisfying the geometric assumptions. |

## Adversarial checks on the assembled proof

The dimension inequality adds ranks in rational complementary spaces. No disjointness of their reductions is required. In the last small extension searches in [the joint test](bridge.md), relaxing the componentwise inequalities and the additional lower bounds from the Hodge polygon still gives the eleven exclusions and the same final choices of the extra direction in the two five-dimensional cases. The determinant inequalities on the sums and the total slope sum suffice for those searches.

The four exceptional residue classes use three arguments. Only two use the rank-one return as a final step. The other two use a row test with the third iterate, or the stable image. We checked the all-half calculation, the mixed screen and its small multiplicities, including representatives where an extra digit can affect the last row.

### Independent lift with one deletion

The additional program in the replay uses normalized unit products through the representative of $\alpha-1$ modulo $7^5$, retaining degree ten and four digits. For the product $F_l$ of $1+X/j$ over the units of a complete block of length $7^l$, reduction of the units gives $F_l\equiv F_{l-1}^7\bmod 7^{l-1}$. Since $F_1\equiv1-X^6\bmod7$, this gives $F_l\equiv1\bmod(7^{l-1},X^{11})$ for $l\ge2$ by induction. Thus the higher blocks do not affect these digits. The calculation then uses all seven digit weights, the unit eigenvalue Schur complement, signed permutation sums for determinants, and a search for the required left row when needed. It compares two nonnegative representatives at each lift. The proof of independence of the omitted digits is in [the one-deletion argument](seven-one.md).

The first lift retains 28 children of the 408 starting classes. The next lift of those 28 retains none. The separate code covers this branch. For the large multiplicities and for two deletions the main replay uses the Python programs and cross-checks linked above.

### Larger deletion counts

The final path with three deletions already gives $7b_2\equiv196\bmod343$, sufficient to recover the nonzero third-iterate obstruction. A separate enumeration by denominator confirmed the large-count sieve and the last two cases. At six deletions the normalized eighth coefficient in the last case is $28\bmod49$. The replay uses the published sieve and final checks. Additional audit calculations described in this section are internal checks, unless linked above.
