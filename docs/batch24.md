# Batch 24: a third proof for the certificate

State: **completed.** Built and verified at safety 1 and safety 0 on 2026-11-30,
Windows/x86-64, SBCL 2.6.10 and the pinned Coalton compiler.

## What was measured

The consumer of [Batch 23](batch23.md) ran `certify!` on its next matrix, again 164 rows
and 161 columns with 743 entries: largest singular value 1.023, the 161st 9.89e-8, the
next above it 1.30e-6, three rows dependent on the others. Searched at a threshold of
2.05e-8 the handle keeps 161 rows, and the certificate returned `CertificateUnresolved`
at that floor.

Two things are true of that matrix, and only the first was known when the work was
asked for.

- **Neither proof could resolve those rows at any floor.** The first resolves a floor of
  about a ten-millionth of the rows' size. The second factors the rows' Gram matrix,
  and forming it rounds each entry by about 1e-16 of the rows' size squared; a singular
  value whose square is below that is not in the matrix it factors.
- **The rows kept have a smallest singular value of 2.70e-9**, 37 times below the
  matrix's 161st. The search leaves out rows 109, 9 and 37, and it takes rows in order:
  a row is left out when it is near the span of the rows before it, and nothing bounds
  the smallest singular value of what is kept against the matrix's, as
  [dependent rows](dependent-rows.md) says. The vector of row 37 has an entry of 24,437
  at kept row 163. So the floor asked for, 2.05e-8, is *above* a singular value of the
  kept rows, and no proof can certify them there.

## What was built

A third proof, tried where the first two return without resolving. For any square X,
the smallest singular value of the kept rows J_S is at least that of `J_Sᵀ X` over the
norm of X, and a matrix whose Gram matrix is within δ of the identity has every singular
value at least the root of 1 − δ. X is the inverse of the triangle of a pivoted QR of
J_Sᵀ, from [the library's own](orthogonal.md); the product and its Gram matrix are
formed, and δ is what they show plus the rounding of forming them.
[The contract](rank-deficient.md#what-is-proved) states it with its allowances, and
[the design](design-rank-deficient-step.md) says why it needs no theorem about the QR.

`certificate-proof` is new, and says which proof made the standing bound.

**On the consumer's matrix.**

| Asked | Outcome | Bound proved |
| --- | --- | --- |
| A floor of 1e-9, or any below 2.704e-9 | `Certified`, by the third proof | 2.70426e-9, where the truth is 2.70440e-9 |
| A floor of 2.8e-9 | `CertificateUnresolved` | |
| The consumer's floor, 2.05e-8 | `CertificateUnresolved` | |

A step on the certificate at 1e-9 is taken: its bound is 0.0167 on a step of length
0.099, from the norms and not measured, and its solve bound 1.1e-5. That is what rows
with a condition number of 4e8 give. **The consumer's own floor and its step's gate are
not met by this batch, and cannot be by a proof**: they need other rows kept. Exchanging
row 37 for 163 gives kept rows with a smallest singular value of 6.6e-8, and exchanging
109 for 36 after it gives 9.81e-8, with no vector entry above 1. That is a change to
what is kept, not to what is proved, and is not in this batch.

**Time**, on the consumer's matrix, a certificate by the third proof: 7.1 milliseconds
the first time, which makes the storage, and 6.5 after, a mean of 50 with a reproof
before each. A ladder has nothing to remember here: the first two proofs are tried and
return, about 0.3 milliseconds, and the third does the same work each call.

## What holds it

In `tests/rank-deficient.lisp`, with the consumer's matrix as
`tests/kept-inverse-case.sexp`:

- **The consumer's matrix is certified at 1e-9 by the third proof**, with a bound
  between 2.7017e-9 and 2.7045e-9, and is not certified at 2.8e-9, at the consumer's
  floor, or at 1e-7.
- **Every bound the third proof makes is replayed in exact arithmetic**, from the inverse
  the library used: the product, its Gram matrix and the inverse's norm are formed in
  integers, and the three comparisons that make the bound true are made exactly. The two
  inequalities hold for any X, so the replay shows the bound true whatever the library's
  arithmetic did. This is the exact check on the consumer's matrix: the check of
  Batch 23 factors the Gram matrix in doubles first and cannot see this singular value
  either, and elimination in rationals takes minutes at this order.
- **Each allowance is held to what the contract says it is**, in rationals: δ against the
  measured norm, both roundings and the product's against the spread; the product's
  rounding against γ of the longest column, counted by the test, times the magnitudes;
  the magnitudes' norm and the product's squared norm against their exact values; the
  Gram matrix's rounding against γ of the column count times the product's squared norm.
- **A family of chains**, 35 matrices of order 12 to 46, each row 1 on the diagonal and
  2.1 to 2.6 before it, whose smallest singular value falls by about 2.4 a row to 1e-17.
  The first proof makes the bound in 8, the third in 21, and 6 are beyond it and
  unresolved. In 4 of the 21 the allowances are over a twentieth of the whole. Every
  bound is held by exact inertia of the Gram matrix less its square, independently of the
  replay; four times the bound is shown, exactly, to be above a singular value, and is
  never certified.
- A reproof and a certificate by the third proof allocate nothing in steady state.
- Every earlier test of the certificate, the matrix of Batch 23 among them, with **one
  changed, as it had to be**: two rows 4e-8 apart, asked at floors from 1e-8 to 1e-12,
  were the tests' example of `CertificateUnresolved`. Those floors are below the rows'
  smallest singular value, and the third proof certifies them, with a bound held
  exactly. The chains beyond the third proof are the example now.

**Watched red at the release before.** With the source of 0.23.1 the consumer's matrix
is `CertificateUnresolved` at floors of 1e-9, 1e-10 and 1e-12.

**Planted defects**, each watched to fail, in a run that plants nothing unless the
unplanted tests pass, and the source restored by its bytes:

| Planted | Caught by |
| --- | --- |
| The third proof never tried | The consumer's matrix: `CertificateUnresolved` |
| The inverse read without the pivot order | The consumer's matrix: `CertificateUnresolved` |
| The inverse's norm taken from its diagonal alone | A bound of 2.70503e-9, above the smallest kept singular value |
| A bound below the floor taken | Certified at 2.8e-9, above the smallest kept singular value |
| The residual measured on its diagonal alone | The replay: δ is below the exact norm of `I − WᵀW` |
| The measured norm left out of δ | The replay: δ is below the exact norm of `I − WᵀW` |
| The root of 1 − δ left out | The replay: the bound against the root of 1 − δ over the inverse's norm |
| The product's rounding left out | Its figure against γ of the longest column times the magnitudes |
| The longest column taken as none | Its figure against γ of the longest column times the magnitudes |
| The Gram matrix's rounding left out | Its figure against γ of the column count times the product's squared norm |
| The product's rounding not carried against the spread | δ against its four terms |
| The square of the product's rounding left out | δ against its four terms |

**What the controls do and do not show.** A bound that is false is caught by the replay
or by exact inertia. An allowance left out leaves a bound that is still true of these
matrices, an allowance being a worst case; it is caught because the figure the proof
holds for it is no longer what the contract says, compared exactly. **That differs from
Batch 23**, where a dropped allowance was seen by the bound moving off its rung: this
proof has no rung, and its allowances are too small beside 1 on these matrices to move
the bound visibly, so the tests read the proof's figures through three functions the
package does not export. The upward roundings of the sums of squares are not held
separately.
