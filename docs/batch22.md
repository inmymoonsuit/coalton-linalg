# Batch 22: what a consumer measured

State: **completed.** All three items are built and verified at safety 1 and
safety 0 on 2026-11-29, Windows/x86-64, SBCL 2.6.10 and the pinned Coalton compiler.

## What this is

A consumer of the library measured three things it needs, and this batch takes them one at
a time, each released on its own:

1. the lower bound of `largest-singular-bounds!`, which was 0 for a class of matrices;
2. a sharper bound on the distance of a step from the truncated one, from what the step
   itself shows;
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

**The start, changed again in 0.23.0.** The longest row alone was released in 0.22.4 and
was wrong in its own way, found on the consumer's matrix of order six while the second
item was measured: its longest row is a right singular vector of the second singular
value, the method never left it, and the bound was 0.905 of the largest singular value
where the vector of ones had reached it. The start is now the longest row, divided by its
largest entry, plus the vector `(1/2, 1/3, 1/4, …)`. Half the vector of ones was tried in
between and fails where the longest row is a multiple of the ones, which a test written
for the purpose showed before it was released. On the consumer's matrix the bound is
0.99998 of the largest singular value.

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
| The start set back to the vector of ones | The consumer's matrix after one step: 0.001414 against 0.002 |
| The start set to the longest row alone | A longest row that is the smaller singular vector: 4.637 against 5 |
| Half the vector of ones added in place of `(1/2, 1/3, …)` | The same matrix, the same figure |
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

## The bound measured from the step

**What was measured.** On a consumer's matrix of order six, whose singular values run
from 1.9e-3 down to 8.2e-6 and then 1.6e-13, with a residual 2.0e-5 outside the range,
the step agreed with a singular value decomposition's to 8e-17 and `step-bound` said
1.1e-7. What the consumer could accept was 3.1e-8, so it refused steps that were right.
Nearly all of the 1.1e-7 is the term `2γρ/τ²`, which supposes that the residual outside
the range lies where the two ranges differ most.

**The bound.** For the step x as computed, with `t = r − J x`, q the kept rows'
multipliers, V the kept vectors and C the identity on the kept rows over the multipliers
of the rows left out,

    ‖x − x*‖  ≤  γ ‖q‖ + ‖x − J_Sᵀ q‖  +  ( ‖Cᵀ t‖ + ( ‖J_S Jᵀ V‖_F + γ² ) ‖t‖ / τ² ) / τ .

[The design](design-rank-deficient-step.md#the-bound-measured-from-the-step) derives it,
and [the contract](rank-deficient.md) says what a caller reads. `step-bound` is the
smaller of this and the bound there was, and `step-bound-measured?` says which.

**On the consumer's matrix**, by the library: gap bound 1.61e-13, bound proved 7.63e-6,
`step-bound` 2.25e-10, of which 2.20e-10 is `γ ‖q‖` and 5.5e-12 the rest, and the step is
5.6e-17 from the truncated matrix's step in exact arithmetic. That is 500 times below
what it was and 140 times below what the consumer can accept.

**It is not always the smaller, which is why both are kept.** Of nine steps on matrices
whose rows were moved every way, the bound from the norms stands in all nine: the moved
rows' images lie partly in the kept rows' row space, and the measured bound carries that
at one more power of 1/τ. Of nine on matrices whose rows were moved out of that row
space, the measured bound stands in all nine. Where γ is only the rounding of a product
it is again the bound from the norms.

**It is a bound and not an estimate.** The widest it stands above the true distance in
the tests is a factor 1.2e14, on a step that happens to have nothing along the direction
cut: the distance there is 1e-17 and the bound 1.4e-3. Where a term of it is what covers
the distance it is within a factor 8 and a factor 20, in the two cases built for that.

**What changed for a caller**, all in [the changelog](../CHANGELOG.md): `step-bound` can
be below `step-solve-bound`; a step is no longer refused because `4γ/τ ≥ 1`; one new
accessor.

**What it costs.** At each proof of the vectors' bounds, one more pass for each vector
over the columns its image reaches, into five new arrays of a row's length. In a step,
one more pass over the rows and one over the vectors. Nothing is allocated in a step, as
before; the complete check measures it.

**What holds it**, in `tests/rank-deficient.lisp`, against a reference in exact rational
arithmetic. The truncated matrix's step is `(I − P) G⁻¹ Jᵀ r`, with G the Gram matrix, P
the projector onto the eigenvector of its smallest eigenvalue, the characteristic
polynomial and the adjugate from the Faddeev-LeVerrier recurrence, and the eigenvalue
found by bisection to 2^-400 of its bracket:

- 18 steps on matrices of three columns truncated to two, with one, two and three rows
  left out, moved every way and moved out of the row space, three residuals each: the
  step is within `step-bound` of the truncated step, whichever bound stands;
- the consumer's matrix and residual: the same, the measured bound stands, and it is at
  most 1e-9;
- two cases built so that one part of the outside term is what covers the distance: the
  range tipped by a move inside the kept rows' row space, under a residual the range does
  not reach; and a residual in the range of C;
- the eight cases there were of a matrix of two columns truncated to one, and every other
  test of a step, whose bounds are held exactly as they were.

Three assertions that were there changed, each because the bound's meaning did: that
`step-solve-bound ≤ step-bound`; that the bound is the solve's plus two terms; and that
`4γ/τ ≥ 1` refuses, where the step is now taken and held against the exact step, 0.145
away within a bound of 3.9.

**Planted defects**, each watched to fail and the source restored by its bytes. The run
refuses to plant anything unless the unplanted tests pass first: an earlier run reported
every plant caught while the tests were failing on their own.

| Planted | Caught by |
| --- | --- |
| The vectors' images in the kept rows left out of the angle | A step 4.95e-3 from the exact one within a bound of 3.30e-3 |
| The gap times the multipliers left out | A row moved out of the row space: 8.85e-5 within 5.10e-5 |
| The residual's part in the range of C left out | The case built for it: 5.62e-6 within 2.50e-6 |
| The angle carried at one power of 1/τ too few | The range tipped: 3.71e-5 within 2.08e-5 |
| The outside term multiplied by τ in place of divided | The range tipped: 3.71e-5 within 2.60e-6 |
| A row left out's multipliers added with the wrong sign | The measured bound no longer the smaller where it should be |
| The larger of the two bounds taken | A step refused that was taken |
| The measured mark never set | The two bounds' order, where the measured one stands |

**Not reached by a test:** `StepBoundNotReached` for want of either bound. It needs the
measured bound to be infinite, and no matrix in the tests makes it so.
