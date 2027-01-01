# WL-OP-002E4B — Wiedemann-style certificate discovery (frozen protocol)

Frozen before any measurement. 002E4 certified all seven 13x13 configurations,
but spent 6,843 s of which **discovery was essentially all of it** (the largest
case: 3,045 s discovery against 25 s exact verification). The discovery routine
`modular_krylov` builds a dense RREF basis of the Krylov space: for each of r
steps it reduces a length-`dim` vector against up to r stored basis vectors, so
the cost is `O(r^2 · dim)` word operations per prime — 242^3 ~ 1.4e7 at full
size, times 19-43 primes.

The reachable dimension does not require a basis. It is the degree of the
input-dependent minimal polynomial `p_b`, and that degree can be obtained from
a **scalar** sequence.

## The method

For a random projection `u`, form

    s_j = u^T M^j b,    j = 0 .. 2·dim - 1

by `2·dim` sparse matrix-vector products. The minimal polynomial `L_u(x)` of
this linearly recurrent sequence is computed by Berlekamp-Massey in `O(r^2)`.

`L_u` divides `p_b`: if `p_b(M)b = 0` then the sequence satisfies that
recurrence, so the minimal recurrence divides it. Taking `lcm` over several
independent projections still gives a divisor of `p_b`. The candidate is then
**verified over F_p** by `p(M)b == 0` (r sparse matvecs, Horner). A polynomial
that both divides `p_b` and annihilates `b` *is* `p_b`. So the modular degree
stays an exact statement about F_p — no probabilistic claim survives into the
output; an unlucky projection costs another projection, never a wrong answer.

Everything downstream of discovery (CRT, witness prime, symmetric lift, exact
integer Horner) is 002E4's, unchanged. Only the discovery routine is replaced,
in the same file and the same process, so the comparison is matched.

## Frozen tests

| id | test | what would refute it |
|---|---|---|
| W1 | Berlekamp-Massey on synthetic sequences of known minimal polynomial, including one where a single projection yields a proper divisor | a returned polynomial that is not the minimal recurrence |
| W2 | over F_p, all 7 configurations: Wiedemann degree == dense-Krylov degree **and** coefficient vectors identical | any mismatch; `p_b` is unique, so equality is required, not hoped for |
| W3 | number of projections needed to reach `p_b` | more than one needed anywhere |
| W4 | matched per-prime discovery timing, same process, same primes | Wiedemann slower |
| W5 | full certification of all 7 at 13x13 | any degree differing from 102 / 128 / 168 / 146 / 234 / 178 / 182 |
| W6 | peak RSS | above 002E4's 16.7 MiB |
| W7 | deliberately corrupted certificates still rejected | any corrupted certificate accepted |

## Frozen predictions

- **P1** Per-prime discovery is at least **5x** faster at dim 242. Dense
  elimination is `O(r^2 · dim)`; Wiedemann is `2·dim` sparse matvecs plus
  `O(r^2)` scalar work.
- **P2** **One** projection suffices in all 7 configurations on every prime. A
  random `u` misses only on a proper subvariety; the failure probability is at
  most `deg p_b / p` ~ 242/2^31.
- **P3** Every certified degree is unchanged, and every coefficient vector is
  identical to 002E4's.
- **P4** Peak RSS is **below** 16.7 MiB: no dense basis is stored, so the
  r x dim array (up to 59k integers) disappears.
- **P5** Total certification of all 7 comes in under **1,400 s**, against 6,843 s.

## What this experiment will not do

- It will not make a claim about the rational dimension that 002E4 did not
  already certify; it changes how the candidate is *found*, not how it is
  *proved*. The exact integer Horner verification is unchanged and remains the
  only thing that certifies anything.
- It will not test multiple inputs. `p_b` for a single `b` is what is computed.
- It will not establish asymptotic scaling. Two grid sizes and one dimension
  are not a scaling law.
