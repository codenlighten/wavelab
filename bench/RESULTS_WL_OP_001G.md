# WL-OP-001G — second-order structural factorization

**Question.** 001C–001F certified reachable dimensions in the stacked state
`x_t = [u^t ; u^{t-1}]`, of size 2N. Is that twice the dimension actually
needed? For this undamped, additively driven second-order system the claim
under test is

```
u_{t+1} = (2I + K) u_t − u_{t−1},   A = [[2I+K, −I], [I, 0]],   B = [b ; 0]
R(A,B) = K(K,b) ⊕ K(K,b),          dim R(A,B) = 2 · dim K(K,b)
```

**Answer.** The identity holds exactly on every system certified in 001C–001E,
and certifying in the spatial dimension instead of the temporal one is **two to
three orders of magnitude cheaper**. The case that defeated a three-hour budget
in 001E now certifies in 38 seconds, which **closes 001E's outstanding gap**.
But halving the dimension did *not* halve the round-off: the floating-point
over-statement 001E found survives the factorization intact.

Test file: `tests/unit/test_operator_spatial.cpp` (8 cases, 100 assertions,
passing in both builds).
Scripts: `bench/op_pin_temporal.py`, with `bench/op_compose_certify.py`.

Predictions P1–P6 frozen before running. **P1, P2, P4 held. P3 held in its
claim and failed in its hope. P5 held but its first version was vacuous. P6 was
refuted as first written for the same reason** — see §6.

---

## 1. What is measured and what is definitional

`K` is obtained by probing the real stepper with the previous field set to
zero, so **A's top-left block agrees with `2I + K` by construction** and that
agreement is not evidence of anything. It is reported (worst deviation `0.0`)
so a reader can see it is definitional.

What is measured, and could have failed:

| exact check on the 25-cell system | worst deviation |
|---|---:|
| previous-field block vs `−I` on interior rows | **0.0** |
| lower-left block vs `I` | **0.0** |
| lower-right block vs `0` | **0.0** |
| pinned rows of `A` | **0.0** |
| `K` beyond the first off-diagonal | **0.0** (46 nonzero off-diagonals) |

Every comparison is against an exact integer, not a tolerance. The dependence
on the previous field is exactly `−1`, which is what the factorization rests
on, and `K` really is a spatial (tridiagonal) operator rather than whatever an
arbitrary probe might have produced.

## 2. The identity reproduces every certified dimension

| system | temporal | spatial | 2 × spatial | previously certified |
|---|---:|---:|---:|---|
| 001C offset 12 | 24 | 12 | 24 | 24 |
| 001C offset 8 | 32 | 16 | 32 | 32 |
| 001C offset 6 | 36 | 18 | 36 | 36 |
| 001C offset 4 | 40 | 20 | 40 | 40 |
| 001C offset 5 | 46 | 23 | 46 | 46 |
| 001E shared spectrum | 46 | 23 | 46 | 46 (over ℚ) |
| 001E separated spectra | 92 | 46 | 92 | measured only |
| 001F leak 1e-1 | 84 | 42 | 84 | 84 (over ℚ) |
| 001F leak 1e-2 | 94 | 47 | 94 | — |
| 001F leak 1e-4 | 94 | 47 | 94 | **84 (over ℚ)** |

`temporal = 2 × spatial` at **every** point, including the two rows where both
numbers are wrong. The identity is about the relation, and the relation never
failed.

## 3. The cost, which is the point

Exact rational certification of the spatial operator, against 001E's temporal
certificates for the same systems:

| system | spatial dim | **spatial time** | temporal dim | temporal time | speed-up |
|---|---:|---:|---:|---:|---:|
| barrier, δ = 0 | 23 | **0.1 s** | 46 | 110.8 s | ~1000× |
| leaking, δ = 1e-2 | 42 | **3.0 s** | 84 | 2050.2 s (δ = 1e-4) | ~680× |
| separated spectra | 46 | **37.9 s** | 92 | **timed out at 3 h** | — |

## 4. Pinning the temporal dimension exactly, and closing 001E's gap

A spatial certificate alone bounds the *spatial* dimension. `op_pin_temporal.py`
turns it into an exact certificate for the temporal one, bounded from both
sides and with no rational Krylov basis ever built in 98 dimensions:

- **Upper bound, proved rather than measured.** Given the block equalities of
  §1 as exact equalities over ℚ, and `V = K(K,b)` exactly `K`-invariant with
  every basis vector exactly zero on the pinned cells, the step
  `A[x;y] = [2x + Kx − y ; x]` lies in `V ⊕ V` for `x, y ∈ V`. Hence
  `R(A,B) ⊆ V ⊕ V` and `dim R(A,B) ≤ 2 dim V`. All of these are checked as
  exact equalities before the bound is claimed.
- **Lower bound, independent of it.** The rank of `[B, AB, A²B, …]` over
  `GF(p)` is a lower bound on its rank over ℚ.
- If the bounds meet, the dimension is pinned.

| system | upper (2 × spatial) | mod-p lower | **pinned** | total time | 001E |
|---|---:|---:|---:|---:|---|
| barrier, δ = 0 | 46 | 46, 46, 46 | **46** | **2.1 s** | 110.8 s |
| **separated spectra** | 92 | 92, 92, 92 | **92** | **34.4 s** | **timed out** |
| leaking, δ = 1e-2 | 84 | 84, 84, 84 | **84** | **5.3 s** | never attempted |

**001E's 92 is now certified.** It had been the one number in that experiment
resting on floating-point Arnoldi alone, which §5 shows was the right thing to
worry about. The δ = 1e-2 case had never been certified at all.

The script **refuses** rather than reporting a bound when the block checks
fail, which is what makes it safe to use where the factorization does not hold.

## 5. P3's hope, refuted

The attached hope was that halving the dimension would halve the round-off that
produced 001E's over-statement. It does not.

| leak | spatial | 2 × spatial | exact (over ℚ) |
|---:|---:|---:|---|
| 1e-4 | **47** | **94** | **84** |
| 1e-2 | **47** | **94** | **84** |
| 1e-1 | 42 | 84 | 84 |

At the two smaller leaks the *spatial* computation over-states by exactly the
five directions of §6, so both routes report 94 against a certificate of 84.
**The factorization is a dimension saving, not a conditioning fix**, and the
exact certificate remains the only arbiter — which is an argument for the
cheap exact certification of §4, not against it.

## 6. Why the dimension is 84 — explained, not observed

The leaking chain has 47 interior cells, so 47 spatial directions, of which 42
are reachable. The five that are not are now identified.

Writing the overlap of spatial mode `m` with `b = e₇ + e₂₉`:

```
sin(7mπ/48) + sin(29mπ/48) = 2 · sin(18mπ/48) · cos(11mπ/48)
```

**18 is the midpoint of the two driven cells, and 11 is their half-separation.**
The overlap vanishes when `48 | 18m`, that is when `8 | m`:

| | |
|---|---|
| unexcited modes | **8, 16, 24, 32, 40** — exactly five of 47 |
| worst dead overlap | 6.66e-16 |
| smallest live overlap | 0.0501 |
| 47 − 5 | **42**, the measured spatial dimension |

The split is clean by thirteen orders of magnitude, not marginal. And each dead
mode has `sin(24mπ/48) = 0`, a node *at the barrier*, so it remains an exact
eigenvector of the **perturbed** operator — verified to a worst relative
eigen-residual of **1.85e-14** — and the leak cannot couple it back in.

This is the review's "cancellation between shared excitation directions", made
specific: **the inaccessible modes are those with a node at both the barrier and
the midpoint of the two driven cells.** It also explains why the deficit is
five and not some other number, and it is a property of where the inputs are,
not of the perturbation.

## 7. Damping, and a vacuity I shipped first

The factorization needs the previous-field block to be a **scalar** multiple of
the identity, since a scalar preserves `K(K,b)` and a general diagonal does not.

| medium | previous-field block | temporal | spatial | 2 × spatial | identity |
|---|---|---:|---:|---:|---|
| uniform damping α = 0.02 | exactly `−0.992 I` | 24 | 12 | 24 | **holds** |
| damping on one half only | diagonal, `−1 … −0.992` | **46** | 12 | 24 | **fails** |

The negative control is decisive: with half-domain damping the temporal
dimension is 46 against a predicted 24.

**But the first version of both cases used source offset 5, and was vacuous.**
With `gcd(24,5) = 1` the spatial Krylov space is the *entire* 23-cell interior
— and an operator that preserves everything preserves that too, so neither the
positive case nor the negative control could fail. The run duly reported
"identity holds" for spatially varying damping. Offset 12 gives a proper
12-dimensional subspace and the control does its job.

This is the **second** time in this programme that a reachable space which
happened to be the whole available space made a test unable to fail;
`RESULTS_WL_OP_001F.md` §6 records the first, in the exact-closure test. Both
now carry an explicit guard asserting the space is a *proper* subspace. The
pattern is worth naming: *whenever a test asks whether something preserves a
subspace, check first that the subspace is proper.*

## 8. What this does not show

- **The lower bound of the identity is not proved here.** §4 proves
  `R(A,B) ⊆ V ⊕ V` from exactly-checked block equalities, which is all the
  certification scheme needs. That `V ⊕ V ⊆ R(A,B)` — the reverse inclusion —
  is *measured* to hold on every system in §2 and is not established. Where the
  two bounds meet, as in §4, the dimension is pinned regardless.
- **Undamped or uniformly damped, additive input, time-invariant.** §7 shows
  spatially varying damping breaking it, which also means **PML breaks it**,
  since a PML is a spatially varying `alpha`. Every production wavelab run with
  absorbing boundaries is outside this factorization.
- **Nothing is claimed about nonlinear or time-varying systems.**
- **1D only.** The block structure should carry to 2D and 3D unchanged, since
  it concerns the time stepping rather than the stencil, but that is untested.
- **The spatial route inherits the conditioning problem** (§5). It reduces what
  exact certification costs; it does not reduce how often exact certification
  is needed.
- **Observability is still untouched**, in this and every earlier 001
  experiment.
