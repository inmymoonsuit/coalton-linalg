# Batch 25: exchanging rows

State: **completed.** Built and verified at safety 1 and safety 0 on 2026-11-30,
Windows/x86-64, SBCL 2.6.10 and the pinned Coalton compiler.

## What was measured

[Batch 24](batch24.md) found that the consumer's matrix could not be certified at the
consumer's floor by any proof: the 161 rows a search keeps have a smallest singular
value of 2.70e-9, where the matrix's 161st is 9.89e-8 and the floor 2.05e-8. The search
takes rows in order and had left out rows 109, 9 and 37; the vector of row 37 has an
entry of 24,437 at kept row 163. Row 163 is the short one of a nearly dependent pair,
and it came first.

## What was built

`exchange-kept-rows!(kept, factor)`, a call a caller makes after a search and that no
search makes. While an entry of a kept vector exceeds the factor, at least 2, the kept
row it stands at is exchanged for the row left out whose vector holds it; the vectors
are updated by one elimination; and at the end every bound is proved again, by the
routine a search uses, and what the certificate factors is analyzed again.
[The contract](rank-deficient.md#exchanging-rows) says why an entry is a ratio of
volumes, why it ends, and what it bounds. `exchange-count` reports the exchanges, and
`exchange-limit` the most one call makes.

The handle now holds its own copy of the rows left out, which an exchange changes; the
search's own list is never written.

**On the consumer's matrix**, searched at the consumer's threshold, with a factor of 2:

| | Before | After two exchanges |
| --- | --- | --- |
| Rows left out | 109, 9, 37 | 36, 9, 163 |
| Largest entry of a vector | 24,437 | at most 2 |
| Smallest singular value of the kept rows | 2.70e-9 | 9.81e-8 |
| `certify!` at the consumer's floor, 2.05e-8 | `CertificateUnresolved` | `Certified`, by the third proof, bound 9.78e-8 |
| `step!` | | `StepTaken`: bound 4.92e-11, solve bound 2.34e-11, from the norms |
| The consumer's gate, 7.8e-11 against the upper bound on the largest singular value times the step's bound | | 5.05e-11 |

**Cost** on that matrix: 0.29 milliseconds for the call that makes two exchanges, with
its reproof and analysis, beside 0.41 for the search; a call that finds nothing to
exchange takes under a microsecond.

## What holds it

In `tests/rank-deficient.lisp`:

- **The consumer's matrix is refused at the consumer's floor before the exchange and
  certified after it**, with the rows left out, the count of exchanges and the bound
  each asserted; the bound is replayed in exact arithmetic as in Batch 24; the step is
  taken within the consumer's gate; and a search afterwards gives the search's own rows
  again.
- **One exchange and two vectors, by hand**: a row a thousand times a kept one, and two
  rows left out that share the kept row that leaves. The vectors after are asserted
  entry by entry.
- **Every bound after an exchange is held against exact arithmetic**, the product of the
  matrix with the vector as stored, as a search's bounds are.
- **40 matrices of dependent rows with their rows scaled apart by sixteens**: 34 have
  rows exchanged, 55 exchanges in all. After each: the kept count is the exact rank, the
  kept rows are independent in exact arithmetic, no vector holds a row left out, no
  entry exceeds the factor, and every bound holds exactly.
- An entry that is the factor exactly is not exchanged. A factor below 2, negative,
  infinite or not a number is refused and changes nothing. A factor nothing exceeds
  changes nothing: not the vectors' arrays, not the standing certificate or its bound.
- **Scaled by powers of two from 2^-800 to 2^1020**, in the package's scale sweep, the
  exchange makes the same exchange and leaves the same vector, exactly: the factor is a
  ratio and is not scaled.
- A reproof, a certificate, a step, a refresh and a classing of supports run on an
  exchanged set; a reproof and a certificate on one allocate nothing in steady state.

**The search is unchanged, bit for bit.** A digest of two consumer matrices at two
thresholds and one small matrix was taken at 0.24.0 and with this source: the rows left
out, every vector's rows, every value and bound as bits, the gap bound, the
certificate's outcome and bound, the step's outcome, bound and result, and a reproof, a
refresh and a classing after them. The 35 lines are identical. Every earlier test of the
package passes unchanged.

**Planted defects**, each watched to fail, in a run that plants nothing unless the
unplanted tests pass, and the source restored by its bytes:

| Planted | Caught by |
| --- | --- |
| The vector not divided by its entry | The vectors by hand: an entry of −1 where 5e-4 belongs |
| The reciprocal at the row that comes in left out | The vector by hand: it has no entry |
| The other vectors left as they were | The vectors by hand: a vector with no entries and a bound of 1 |
| The row that comes in left out of the other vectors | The vectors by hand: one entry where there are two |
| The row that leaves still marked kept | No certificate at a floor the exchanged rows clear |
| The row that comes in still marked left out | No certificate at a floor the exchanged rows clear |
| The list of rows left out not changed | The rows left out after the exchange |
| An exchange not counted | The count after the exchange |
| The bounds not proved again | A bound looser than the product bound over the whole matrix |
| An entry at the factor exchanged | An entry of 2 at a factor of 2: one exchange |
| The certificate left standing | A certificate standing after the exchange |
| What the certificate factors not analyzed again | No certificate at a floor the exchanged rows clear |
| A factor below 2 taken | A factor of 1.99 accepted |

**What is not shown.** `ExchangeLimit` and `ExchangeNonFinite` are not reached by any
test: no matrix here makes the exchanges run on, and none makes a vector overflow. The
statement that the kept rows' smallest singular value is within `(1 + f² r d)^½` of the
matrix's r-th, less the gap bound, is derived on the contract page and is not held by a
test of its own; on the consumer's matrix it allows a factor of 44 and the measured one
is 1.008.
