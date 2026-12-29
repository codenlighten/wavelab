"""Self-check for bench/info001_analysis.py on data with known answers.

Run before trusting a WL-INFO-001 number:

    python3 bench/stat_selfcheck.py

It builds y from two of six controls, then feeds three features through the
same partial-correlation path the real analysis uses:

  1. a pure function of the controls -- no independent information at all;
  2. a feature carrying y's own noise, orthogonal to the controls;
  3. pure noise.

Expected (n = 130, seed 7):

    function of controls     raw +0.487   partial -0.132   dVar +0.017
    tracks y independently   raw +0.931   partial +0.499   dVar +0.249
    pure noise               raw +0.009   partial -0.058   dVar +0.003

Case 1 is the reason this file exists. A feature with NO information still
shows |partial rho| ~ 0.13 at this sample size, so that is the noise floor
any WL-INFO-001 result must clear -- it is what zero looks like, not zero.
Case 2 confirms the statistic is not merely insensitive: real independent
information survives at ~0.50.

Also checks Holm step-down, average ranks under ties, and that Spearman is
invariant under a monotone transform.
"""
import random, sys, math
sys.path.insert(0, "bench")
import info001_analysis as A

rng = random.Random(7)
n = 130

# controls c1..c6; y depends on c1 and c2 strongly
c = [[rng.gauss(0, 1) for _ in range(n)] for _ in range(6)]
y = [2.0 * c[0][i] + 1.0 * c[1][i] + 0.3 * rng.gauss(0, 1) for i in range(n)]

# CASE 1: w is a pure function of the controls -> NO independent information.
w1 = [1.4 * c[0][i] - 0.7 * c[1][i] + 0.5 * c[3][i] for i in range(n)]
# CASE 2: w carries y's own noise, orthogonal to controls -> REAL information.
w2 = [y[i] + 0.0 for i in range(n)]
e = [rng.gauss(0, 1) for _ in range(n)]
w2 = [y[i] + 0.8 * e[i] for i in range(n)]
# CASE 3: w is pure noise -> nothing.
w3 = [rng.gauss(0, 1) for _ in range(n)]

for name, w, expect in (("function of controls", w1, "~0"),
                        ("tracks y independently", w2, "large"),
                        ("pure noise", w3, "~0")):
    rho, ey, ew = A.partial(y, w, c)
    raw = A.spearman(y, w)
    ry = A.ranks(y); rc = [A.ranks(x) for x in c]
    bv = A.var(A.residuals(ry, rc))
    fv = A.var(A.residuals(ry, rc + [A.ranks(w)]))
    print("  %-24s raw rho %+.3f   partial rho %+.3f   dVar %+.3f   expect %s"
          % (name, raw, rho, (bv - fv) / bv, expect))

print()
# Holm: three p-values, check the step-down
h = A.holm([("a", 0.001), ("b", 0.02), ("c", 0.3)])
print("  Holm {a:0.001, b:0.02, c:0.3} ->",
      {k: round(v, 4) for k, v in h.items()}, " expect a=0.003 b=0.04 c=0.3")
# ties in ranks
print("  ranks([5,5,1,9]) =", A.ranks([5, 5, 1, 9]), " expect [2.5, 2.5, 1, 4]")
# perfect monotone but nonlinear -> spearman 1
print("  spearman(x, x^3) =", round(A.spearman([1,2,3,4,5],[1,8,27,64,125]), 6),
      " expect 1.0")
