# Batch 27: a contribution reviewed

State: **completed.** Reviewed and verified at safety 1 and safety 0 on 2026-12-02,
Windows/x86-64, SBCL 2.6.10 and the pinned Coalton compiler.

## What came in

Pull request 3, by Robert Smith: two commits on 0.26.0. The first corrects seven things,
six in `sparse/rank-deficient` and one in `dense/indefinite-ldlt`; the second makes the
certificate's proofs, the null vectors of skipped pivots and `csc:permute` faster. It
was merged as it stood. This batch is the review, two tests the review found missing,
and the release.

## What the review measured

**Each correction, on 0.26.0 and on the contribution.** Its six new test blocks fail on
0.26.0 and pass on it.

| Correction | On 0.26.0 | Tested |
| --- | --- | --- |
| The gap bound proved after a row is taken out decides, not the one expected | A chain of 12 at 1e-3 and a drop of 0.5: 11 rows kept, gap bound 0.43 | Yes |
| The candidate row where an inverse entry's square overflows | The row's vector has no entries | Yes |
| The upper bound where the inverse has entries above 2^256 | Infinite, and `CertificateUnresolved` | Yes |
| A kept set after an exchange raises a budget error | `kept-found?` true, 3 rows kept | Yes |
| `undecided-vector` on a new handle and after a reproof | 0 | Yes; the reproof's half was not watched to fail on its own |
| `FindNonFinite` where the third proof's factorization does not run | The search's set stood | No: no finite input reaches it |
| `dense/indefinite-ldlt`: a multiplier checked and stored in one pass | The same results | No, and none is owed: it is the same arithmetic, each quotient formed once |

**Whether the proofs are still proofs.**

- *The bound kept for the next certificate.* `certify!` skips the third proof's work
  where a flag says the proof object holds it for these kept rows and values. The values
  held have one writer, which clears the flag, and it is what a search, a reproof and a
  refresh call. The kept rows change in one place, which lets the proof object go. No
  other path was found.
- *The Gram proof before the dense one, in a search.* It proves the same statement, so a
  search stops where it stopped.
- *Cells for the running sums.* The operations and their order are the same, the
  results are the same bits, and the steady-state allocation checks read 0 bytes.

**Whether anything a caller relies on moved.** The digest of Batch 25, 35 lines of rows,
vectors, bounds, certificates and steps as bits, and the six matrices of Batch 26 with
and without an exchange, are identical on 0.26.0 and on the contribution. Where a row is
put back, the rows, vectors, bounds, certificate and step are those of the search of
0.25.0, which took no row out, bit for bit.

**Planted defects**, 46 on the contribution: the 40 of Batches 24 to 26 placed again in
its rewritten code, and 6 aimed at what it changed. 40 are caught. Of the 6 that are
not:

- two of Batch 26's, an expected gap bound taken as nothing and a row taken out whatever
  it is, are caught by nothing because they change nothing now: the bound proved
  afterwards puts the row back;
- one, the rounding allowance in the upper bound's product, was not caught in
  [Batch 26](batch26.md) either, for the reason given there;
- a factorization that did not run taken as one that resolved: the correction with no
  test, above;
- two in the path that puts a row back, which the second test below was written for.

## What was added

In `tests/rank-deficient.lisp`:

- **A bound the third proof made is not carried to other values.** A certificate, the
  same again, a reproof for a matrix whose smallest singular value is far smaller, and a
  certificate: the bound is the same number the second time and true of the second
  matrix, exactly, the third. With the flag left standing through a reproof, the first
  matrix's bound is claimed for the second and the test fails.
- **A row put back is a kept row in what follows.** After the search that puts it back:
  every bound against exact arithmetic, a certificate whose bound is true of all twelve
  rows exactly, and a step that is the rows' own solution. With the row's flag not
  restored the step that follows has a bound of 2e8, and the test fails.

**What is not shown.** Restoring the vectors' extents when a row is put back is not
reached by a test: it matters only where another vector held the row, and no case here
both takes such a row out and puts it back. It reads correct. `FindNonFinite` from a
factorization that does not run is not reached.
