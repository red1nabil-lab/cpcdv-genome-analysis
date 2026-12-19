#!/usr/bin/env python
"""Step 43b: pool the recombination-free null over the rate-heterogeneity nuisance.

Step 43 fits the amount of among-site rate variation by matching two summary statistics
of the real alignment.  That fit is not sharp: the chosen gamma shape sits at the edge
of the search grid, and the per-column state variance cannot be matched by the model at
all, staying about 18% above the observed value whatever is tried.  Worse, the quantity
that matters - the 99th percentile of the null MaxChi distribution - moves by about as
much between two runs at the SAME setting as it does between settings, so a single
fitted value gives a threshold with unquantified Monte Carlo error on top of unquantified
model error.

Rather than pretend to a single best setting, the null is pooled across the plausible
range of rate heterogeneity.  Each setting contributes an equal number of simulated
candidate searches, so the pooled distribution is a mixture that marginalises over the
nuisance parameter instead of conditioning on one value of it; pooling also multiplies
the number of null values, which is what tightens the quantile.  The threshold reported
here is the one step 29 uses.

Run 43_null_simulation.py once per setting first, with CPCDV_NULL_ALPHA,
CPCDV_NULL_PINV, CPCDV_NULL_REPS and CPCDV_NULL_TAG set, then run this.
"""
import os, sys, csv, json, glob
import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os as _os, sys as _sys  # noqa: E402
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))  # noqa: E402
from cpcdv_paths import DATA_DIR  # noqa: E402
AN = DATA_DIR

# (tag, label) for each setting; the empty tag is the fitted run of step 43
SETTINGS = [("", "fitted (alpha 8.0, pinv 0.4)"),
            ("_a03full", "alpha 0.30, pinv 0.0"),
            ("_a05full", "alpha 0.50, pinv 0.2"),
            ("_a12full", "alpha 1.20, pinv 0.3"),
            ("_a25full", "alpha 2.50, pinv 0.4")]

pool, per_setting = [], []
for tag, label in SETTINGS:
    f = os.path.join(AN, "43_null%s_maxchi.csv" % tag)
    if not os.path.exists(f):
        print("MISSING, skipped: %s" % os.path.basename(f))
        continue
    v = np.array([float(r["maxchi"]) for r in
                  csv.DictReader(open(f, encoding="utf-8-sig"))])
    pool.append(v)
    per_setting.append({"setting": label, "file": os.path.basename(f), "n": int(v.size),
                        "median": round(float(np.median(v)), 2),
                        "q99": round(float(np.quantile(v, 0.99)), 2),
                        "max": round(float(v.max()), 2)})
    print("  %-28s n=%6d  median %5.1f  99th %6.2f  max %6.1f"
          % (label, v.size, np.median(v), np.quantile(v, 0.99), v.max()))

if len(pool) < 2:
    sys.exit("need at least two settings to pool; run 43_null_simulation.py first")

n_min = min(v.size for v in pool)
if len({v.size for v in pool}) > 1:
    print("\nsettings contribute unequal numbers; truncating each to %d so the mixture "
          "is balanced" % n_min)
    rs = np.random.default_rng(20261219)
    pool = [rs.permutation(v)[:n_min] for v in pool]
null = np.concatenate(pool)
print("\npooled null: n=%d from %d settings" % (null.size, len(pool)))
print("  median %.1f  95th %.2f  99th %.2f  99.5th %.2f  max %.1f"
      % (np.median(null), np.quantile(null, .95), np.quantile(null, .99),
         np.quantile(null, .995), null.max()))

# a bootstrap interval on the threshold, so its Monte Carlo error is stated not hidden
rs = np.random.default_rng(7)
boot = np.array([np.quantile(rs.choice(null, null.size, replace=True), 0.99)
                 for _ in range(2000)])
print("  99th percentile bootstrap 95%% interval: %.2f to %.2f"
      % (np.quantile(boot, .025), np.quantile(boot, .975)))

obs = np.array([float(r["maxchi"]) for r in
                csv.DictReader(open(os.path.join(AN, "29_recombination_maxchi.csv"),
                                    encoding="utf-8-sig"))])
print("\nobserved 267 candidates: median %.1f  max %.1f" % (np.median(obs), obs.max()))

rows = []
for fpr in (0.10, 0.05, 0.01, 0.005, 0.001):
    t = float(np.quantile(null, 1 - fpr))
    called = int((obs >= t).sum())
    rows.append(dict(target_fpr=fpr, maxchi_threshold=round(t, 3),
                     null_exceeding=int((null >= t).sum()), null_n=int(null.size),
                     genomes_called=called,
                     pct_called=round(100.0 * called / obs.size, 1)))
    print("  FPR %5.2f%% -> maxchi >= %7.2f  ->  %3d/267 genomes (%.1f%%)"
          % (100 * fpr, t, called, 100.0 * called / obs.size))

# the bootstrap interval expressed as a range of call counts, for the 1% rule
lo_t, hi_t = float(np.quantile(boot, .025)), float(np.quantile(boot, .975))
lo_n, hi_n = int((obs >= hi_t).sum()), int((obs >= lo_t).sum())
print("\nat the 1%% rule the bootstrap interval on the threshold corresponds to "
      "%d-%d genomes called" % (lo_n, hi_n))

with open(os.path.join(AN, "43b_null_thresholds_pooled.csv"), "w", newline="",
          encoding="utf-8-sig") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
json.dump({"pooled_from": per_setting, "balanced_n_per_setting": int(n_min),
           "pooled_n": int(null.size),
           "q99": float(np.quantile(null, .99)),
           "q99_boot_lo": lo_t, "q99_boot_hi": hi_t,
           "genomes_called_range_at_1pct": [lo_n, hi_n],
           "thresholds": rows},
          open(os.path.join(AN, "43b_pooled_null_summary.json"), "w"), indent=1)
print("\nwrote 43b_null_thresholds_pooled.csv and 43b_pooled_null_summary.json")
