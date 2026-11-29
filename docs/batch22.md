# Batch 22: what a consumer measured

State: **in progress.** Two of three items are built and verified at safety 1 and
safety 0 on 2026-11-29, Windows/x86-64, SBCL 2.6.10 and the pinned Coalton compiler.

## What this is

A consumer of the library measured three things it needs, and this batch takes them one at
a time, each released on its own:

1. the lower bound of `largest-singular-bounds!`, which was 0 for a class of matrices;
2. a sharper bound on the distance of a step from the truncated one, from what the step
   itself shows; not built yet;
3. a list of the public packages as data, held to the sources by a test.

## The lower bound on the largest singular value

**The defect.** The lower bound is `‖J v‖ / ‖v‖` for a vector the power method reaches,
and the method started from the vector of ones. A row whose entries sum to zero sends that
vector to zero, and a matrix all of whose rows do sends it to zero entirely: the bound was
0. The consumer's case is the matrix of two equal rows `(−1e-3, 0, 1e-3, 0)`, zeros
stored, whose largest singular value is 2e-3 and whose bounds came back as `[0, 2e-3]`.
Rows of that kind are what a constraint between two points that depends only on their
difference gives. [The contract](rank-deficient.md#bounds-on-the-largest-singular-value)
has what replaces it.

**The change.** The method starts from the longest row, and the bound returned is the
larger of the quotient and the length of the longest row or column, each lowered by its
rounding. One more pass over the entries, into the row work vector, and nothing new is
allocated.

**What holds it.** In `tests/rank-deficient.lisp`:

- the consumer's matrix at 0, 1 and 30 steps: the lower bound is within 1e-12 of `2a`
  and its square is at most the exact `4a²`;
- a matrix whose first column is longer than the quotient from its longest row with no
  step: the bound is at least the column's length, and exact inertia holds it below the
  largest singular value;
- a single row, whose length is the largest singular value;
- the 36 seeded matrices already there, whose bounds are held by exact inertia on both
  sides; the widest pair is a factor 2.176 apart, as it was.

**Planted defects**, each watched to fail the tests and the source restored by its bytes:

| Planted | Caught by |
| --- | --- |
| The start set back to the vector of ones | The consumer's matrix with no step: 0.001414 against 0.002 |
| The longest row and column left out of the bound | The long column: 1.5630 against 1.6186 |
| The squared length taken for the length | The seeded matrices: a lower bound above the upper |

## The public packages as data

**What was asked.** A consumer that keeps to the public packages wants to check that by
machine, at whatever commit it pins, without reading a README.

**What is there.** [`public-packages.sexp`](../public-packages.sexp) at the root: one
form naming the library, its version, the seventeen public packages and the four internal
ones. It is read with the reader and nothing is evaluated.

**Why it is data and not derived.** In the sister library a package is public when it
exports a name and is not under `internal/`. Here that rule would make three more
packages public: `sparse/limits`, `dense/limits` and `sparse/ordering` export names to
their siblings and are not for a caller. Which packages are public is a decision, so it
is written down, and the test holds the writing to everything that can be checked.

**What holds it**, in `tests/packages.lisp`, run with the suite:

- every package the sources define is in exactly one of the two lists, and no listed name
  is missing from the sources;
- nothing under `internal/` is public, and every public package exports a name, by its
  source and again once loaded;
- the version is the system's;
- the README's table and the sections of [the interface reference](api.md) name the
  public packages and no other.

**Planted faults**, each watched to fail the test and the file restored by its bytes:

| Planted | Caught by |
| --- | --- |
| A public package left out of the list | The comparison with the sources |
| An internal package listed as public too | The comparison with the sources: listed twice |
| A version behind the system's | The version |
| A README row for an internal package | The README's table |
| A section of the interface reference removed | The interface reference |

The comparison itself carries four controls of its own, run every time: a package left
out, one listed twice, an internal path listed public, and a name the sources lack.
