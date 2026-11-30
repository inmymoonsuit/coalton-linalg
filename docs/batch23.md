# Batch 23: the certificate's reach

State: **completed.** Built and verified at safety 1 and safety 0 on 2026-11-30,
Windows/x86-64, SBCL 2.6.10 and the pinned Coalton compiler.

## What was measured

A consumer ran `certify!` on a matrix of 164 rows and 161 columns: largest singular value
0.537, smallest 3.38e-7, which is 6.3e-7 of the largest. The search kept 161 rows, rightly,
and their smallest singular value is 3.37e-7. Asked for an upper floor of 1.08e-8, 31
times below that, the certificate returned `CertificateUnresolved`, and the same at 3e-8,
1e-7 and 2e-7. So no step could be taken on a matrix whose rank the library had found
correctly.

## Why

The certificate's proof factors `[[τ I, J_Sᵀ], [J_S, −τ I]]` and reads its pivot counts,
with room for the factorization's measured backward bound. The pivots of the first block
are τ, the multipliers are the rows over τ, and the backward bound is about a rounding of
the matrix's size squared over τ. The proof needs that to be below τ. So τ cannot be much
below the root of `(n + r) u` times the matrix's size, **whatever the rows are**: the
limit is on the bound asked about, not on the rows' distance above it. Every rung of the
ladder below the smallest singular value was already under that limit here.

## What was built

A second proof, tried where the first returns without resolving: Cholesky on the kept
rows' Gram matrix `G = J_S J_Sᵀ` less a shift, in
[the arithmetic the library states for it](cholesky-form.md). Where the factorization
runs to completion, G less the shift, plus a matrix no larger than the factorization's
rounding, is a product `L Lᵀ`, and so G has no eigenvalue below the shift less three
allowances; the bound proved is the root of that. [The contract](rank-deficient.md#what-is-proved)
names the three and [the design](design-rank-deficient-step.md) says why both proofs are
kept. The second's limit is on the singular value and not on the floor: it proves any
bound below a singular value that clears about the root of `(t + c) u` times the matrix's
size.

**On the consumer's matrix**: certified at the floor asked for, with a bound of 1.20e-7
proved where the smallest kept singular value is 3.37e-7; and the step the certificate
was wanted for is taken, with a bound of 2.5e-11 on a step of length 0.076. The Gram
matrix has 2,487 entries of 25,921.

**What it costs.** Nothing where the first proof resolves. Where it does not: at the
first such certificate for a kept set, the analysis of the Gram matrix and of its factor,
which allocates, under the handle's entry budget; then one Cholesky factorization a rung,
ten on the consumer's matrix from the top of the ladder and one where the ladder starts
from the bound that served last time. Rows that share a column with many others make the
Gram matrix dense, which is why it is second.

## What holds it

In `tests/rank-deficient.lisp`, with the consumer's matrix as `tests/kept-floor-case.sexp`:

- **The consumer's matrix is certified at its floor**, the bound proved is at least the
  floor, and every kept singular value exceeds the bound, exactly. Elimination in
  rationals takes four minutes at this order, so the exact check is another: for any
  square X, the Gram matrix less the bound's square is positive definite when its
  congruence by X is, and that is shown by each diagonal entry exceeding the others in its
  row. X is an inverse Cholesky factor computed in doubles and rounded to integers, and
  the congruence is formed in integers. The same check is held to refuse a bound of
  3.4e-7, just above the smallest kept singular value.
- **The bound is the rung plus what the estimate overshoots**, under one part in 160
  here. This is what holds the allowances: each one left out raises the bound beyond that.
- A floor above the smallest kept singular value is not certified.
- **A family between the two proofs' reaches**: unit rows and a block of three whose
  singular values are s, 2s and 4s exactly, 18 cases, 10 of them decided by the second
  proof. Each bound certified is held by exact inertia, and twice s is never certified.
- Every earlier test of the certificate, unchanged: among them the two rows 4e-8 apart,
  which neither proof resolves at a floor of 1e-10.

**Watched red at the release before.** With the source of 0.23.0 the first assertion
fails: the consumer's matrix, outcome `CertificateUnresolved`.

**Planted defects**, each watched to fail, in a run that plants nothing unless the
unplanted tests pass, and the source restored by its bytes:

| Planted | Caught by |
| --- | --- |
| A factorization that failed taken for one that ran | The exact check: a bound of 0.031 claimed |
| The Gram matrix factored with no shift | The exact check: a bound of 0.031 claimed |
| Nothing subtracted from the shift | The bound 1.132 of its rung |
| The factorization's allowance left out | The bound 1.111 of its rung |
| The factor's longest row taken as none | The bound 1.107 of its rung |
| The allowance for forming the Gram matrix left out | The bound 1.027 of its rung |
| The square of the bound returned for the bound | The consumer's matrix not certified |
| The shift made from the bound and not its square | The consumer's matrix not certified |

**What the controls do and do not show.** The first two are over-claims and are caught
by exact arithmetic. The four in the middle each leave a certificate that is still true
of these matrices: an allowance is a worst case, and no matrix here has rounding that
reaches it. They are caught because the bound moves, which shows that each allowance is
taken off; that each is *large enough* rests on the analysis the contract states, and
is not shown by a matrix that breaks without it. The rounding of the shifted diagonal is
smaller than the others and is not held separately.
