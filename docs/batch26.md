# Batch 26: the rows a search takes out

State: **completed.** Built and verified at safety 1 and safety 0 on 2026-11-30,
Windows/x86-64, SBCL 2.6.10 and the pinned Coalton compiler.

## What was measured

A consumer replayed a whole sequence of its matrices and listed every one the library
did not serve: five of 164 rows by 161 columns and one of 162 by 161. Its floor is 2e-8
of the largest singular value, its search is made at that floor, and its step is gated
at 7.8125e-11 against the step's bound times the upper bound on the largest singular
value. The last matrix is searched and certified at 1e-6 of the largest.

| Matrix | Singular values against the floor | What 0.25.0 did |
| --- | --- | --- |
| 11 | the 161st 6.1 times the floor | kept **162 rows of 161 columns**; `CertificateUnresolved` |
| 12 | the 161st 1.5 times | kept **162**; `CertificateUnresolved` |
| 14 | the 161st 0.78 times, the 160th 6.9 times | kept 161; `CertificateUnresolved` |
| 16 | the 161st 0.45 times, the 160th 1.7 times | kept 160, certified; step bound 5.7e-4 |
| 17 | the 161st 0.84 times, the 160th 1.7 times | kept 161; `CertificateUnresolved` |
| The last | the 158th 9.0 times, the 159th 0.039 times | kept **159**; `CertificateKeptNotAboveFloor` |

**Two causes, and neither is the certificate.** The search keeps a row that is far
enough from the rows kept before it, by a distance it squares.

- In 11 and 12 a row that depends on the others is kept: at a threshold of 2e-8 of the
  rows' size the square of a distance is rounding, as
  [dependent rows](dependent-rows.md#the-floor-of-the-method) says of any threshold that
  fine.
- In 14, 17 and the last, every kept row clears the threshold against the rows before it
  and the kept set as a whole has a singular value below it.

## What was built

**A search that takes out the rows it can show to be beyond the rank.** After its own
pass `find-kept-rows!` asks whether the kept rows are proved above the threshold, by the
certificate's first proof and then its third. Where they are not, the kept row nearest
the span of the others is taken out if the gap bound with it out is still at most the
threshold, which proves the matrix has no more singular values above the threshold than
the rows that remain; and it is always taken out where kept rows outnumber columns.
[The contract](rank-deficient.md#the-rows-a-search-takes-out) has the argument.
`reduction-count` reports the rows.

**A certificate that says how far the kept rows are from its floor.** The third proof
now bounds the smallest singular value from above as well, by a quotient on a vector it
already has the means to make. Where that upper bound is at or below the floor the
outcome is `CertificateKeptNotAboveFloor`, and `least-singular-lower-bound` and
`least-singular-upper-bound` return both numbers after a certificate or a refusal.

## The six matrices now

Searched at the floor, exchanged with a factor of 2 except the last, certified at the
floor.

| Matrix | Kept | Certificate | Step |
| --- | --- | --- | --- |
| 11 | **161**, one row taken out | `Certified`, bound 4.04 times the floor | taken; gate product 2.90e-11 |
| 12 | **161**, one row taken out | `Certified`, bound 1.48 times the floor after one exchange | taken; gate product 4.99e-11 |
| 14 | 161, none taken out | **`CertificateKeptNotAboveFloor`**: smallest kept singular value between 0.7685 and 0.7739 of the floor | none |
| 16 | 160 | `Certified`, bound 1.62 times the floor; gap bound 0.96 of it | taken; bound 5.7e-4, gate product 3.6e-3 |
| 17 | 161, none taken out | **`CertificateKeptNotAboveFloor`**: between 0.741 and 0.841 of the floor | none |
| The last | **158**, one row taken out | `Certified` by the first proof, bound 2.29 times the floor; gap bound 0.055 of it | |

Without the exchange, 12 is certified at 1.0001 times the floor and its step's gate
product is 1.02e-10, over the gate.

**14 and 17 are refused, by name, and no kept set would do better at that floor.** The
matrix has a singular value just under the floor. Kept with it, the rows have it too:
that is the refusal. Kept without it, the rows left out are that far from the kept
rows, and the certificate needs the gap bound *below* the floor. Measured outside the
library, on the best 160 rows: for 14 the gap is 1.52 times the floor and the kept rows'
smallest singular value 3.34 times; for 17, 1.19 and 1.57. So each is certifiable at a
floor between those two numbers and at no floor nearer the singular value. The search
does not take the row out because doing so would prove nothing: the gap bound would be
above the threshold.

**16 is certified and its step's bound is true.** With the gap bound at 0.96 of the
floor and the kept rows at 1.62, the step on the kept rows and the step of the matrix
truncated at the floor are different vectors: measured outside the library, 1.5e-5
apart on a step of length 2.0e-4. The bound of 5.7e-4 is a bound on that distance and
cannot be 1.25e-11; `step-norm-term` and `step-outside-term` say which part of it is
which. A caller that needs the two steps to agree needs a floor that the matrix's
singular values are not within a factor of two of.

## What changed in what a search returns

- Where a search kept a row that is taken out now, it returns one row fewer, that row's
  vector, and other bounds. On the consumer's matrices: 11, 12 and the last.
- **Where the kept rows already had every singular value above the threshold, nothing
  differs, bit for bit**: the digest of Batch 25, 35 lines of rows, vectors, bounds,
  certificates and steps as bits, is identical at 0.25.0 and here. So is the matrix of
  Batch 24, whose count was right and whose rows were poorly conditioned: nothing is
  taken out of it.
- **Two earlier tests changed, as they had to.** The chains of Batch 24 were searched at
  1e-3 and all their rows kept, though a chain of 12 has a singular value of 7e-5; the
  search takes that row out now, and the test searches at zero, which takes nothing out.
  And the matrix of Batch 24 before its exchange, asked at a floor above its kept rows'
  smallest singular value, was `CertificateUnresolved` and is
  `CertificateKeptNotAboveFloor`, with both bounds within 2.70e-9 and 2.71e-9.

## What holds it

In `tests/rank-deficient.lisp`, with the six matrices as `tests/kept-stop-11.sexp` to
`-17.sexp` and `tests/kept-reading-case.sexp`:

- **Each of the six, as the table has it**: the kept count, the rows taken out, the
  certificate's outcome, both measured bounds where it refuses, and the gate where a step
  is taken.
- **Chains whose rank at a threshold is counted exactly**, 26 searches: the kept count
  is never below the exact count of singular values above the threshold, and equals it
  wherever the certificate is issued; the gap bound is at most the threshold; every bound
  holds against exact arithmetic; no vector holds a row left out. Two and three chains
  side by side have two and three rows taken out, one at a time.
- **Both measured bounds are held exactly**: the lower as every certificate's is, the
  upper by its quotient formed in rationals from the vector the library used, and on the
  chains by exact inertia: not every kept singular value exceeds it.
- A threshold of zero takes nothing out. A reproof and a certificate on a reduced set
  allocate nothing in steady state. The scale sweep holds the two measured bounds from
  2^-800 to 2^1020.

**Watched red at the release before.** With the source of 0.25.0, searched and exchanged
as above:

| Matrix | Kept | Certificate |
| --- | --- | --- |
| 11 | 162 of 161 columns | `CertificateUnresolved` |
| 12 | 162 of 161 columns | `CertificateUnresolved` |
| 14 | 161 | `CertificateUnresolved`, where it now names the refusal and measures it |
| 16 | 160 | `Certified`, as now: nothing about it was wrong |
| 17 | 161 | `CertificateUnresolved`, likewise |
| The last | 159 | `CertificateKeptNotAboveFloor` |

**Planted defects**, each watched to fail, in a run that plants nothing unless the
unplanted tests pass, and the source restored by its bytes:

| Planted | Caught by |
| --- | --- |
| The search's own set never looked at again | No chain has a row taken out |
| A row taken out whatever the gap bound would be | A chain's gap bound above its threshold |
| The candidate's distance taken as nothing | A chain's gap bound above its threshold |
| The vectors that hold the row left as they were | A vector that holds a row left out |
| The row's own entry left in its vector | The search refused: a bound that is not finite |
| A row taken out not counted | The count beside the rows kept |
| The row taken out still marked kept | A refusal by name of rows that exceed the threshold, exactly |
| The row taken out not listed | Two chains: one row taken out where there are two |
| The bounds not proved again after a row is out | A bound that is not one, against the exact product |
| The kept rows not analyzed again after a row is out | A refusal by name of rows that exceed the threshold, exactly |
| The upper bound without the vector's length | The consumer's fourteenth: no refusal by name |
| The upper bound from half the quotient | The replay: the bound is below the exact quotient |
| The refusal by name given without its bound | A chain beyond the third proof named as refused |
| The upper bound reported in the divided units | The replay: the bound in the caller's units |
| **The upper bound without the product's rounding** | **Not caught** |

**What is not shown.** The rounding allowance of the upper bound's product is not held: on these matrices it is smaller than the upward rounding of the bound's own sums, so a bound without it still passes every exact comparison, and the plant that removes it is not caught. That it is there and large enough rests on the analysis the contract states. `FindVectorRefused` for kept rows that outnumber the columns
under a budget too small is not reached by a test. The candidate is the row nearest the
others, and no test shows that another choice would have been worse. The search does
not put back a row it left out below what the squares resolve.
