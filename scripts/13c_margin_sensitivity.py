#!/usr/bin/env python
"""Step 13c: sensitivity of the one-percentage-point separation criterion.

A strain call from a partial sequence is treated as confident only where the
best-matching strain reference exceeds the second-best by at least one percentage
point, with the best match itself at or above 94%. One point is a reasonable
choice but an arbitrary one, so this step reports how many calls survive at
other cutoffs. It reads step 13b's output and recomputes nothing.
"""
import csv, os, sys

import os as _os, sys as _sys  # noqa: E402
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))  # noqa: E402
from cpcdv_paths import DATA_DIR  # noqa: E402
OUT = DATA_DIR

src = os.path.join(OUT, "13b_partial_assignment.csv")
if not os.path.exists(src):
    sys.exit("run 13b_partial.py first: missing " + src)

rows = list(csv.DictReader(open(src, encoding="utf-8-sig")))
for r in rows:
    r["identity_to_nearest"] = float(r["identity_to_nearest"])
    r["margin"] = float(r["margin"])

CUTOFFS = (0.0, 0.5, 1.0, 2.0, 3.0, 5.0)
print("sensitivity of the separation criterion "
      "(nearest >= 94%% and margin >= cutoff), %d fragments" % len(rows))
sens = []
for cut in CUTOFFS:
    n = sum(1 for r in rows if r["identity_to_nearest"] >= 94 and r["margin"] >= cut)
    sens.append(dict(margin_cutoff_pp=cut, confident_calls=n, fragments=len(rows),
                     percent=round(100.0 * n / len(rows), 1)))
    flag = "   <- as published" if cut == 1.0 else ""
    print("  cutoff %4.1f pp : %3d / %d (%.1f%%)%s"
          % (cut, n, len(rows), 100.0 * n / len(rows), flag))

mg = sorted(r["margin"] for r in rows)
print("  margin across all fragments: min %.2f  median %.2f  max %.2f"
      % (mg[0], mg[len(mg) // 2], mg[-1]))

dst = os.path.join(OUT, "13c_margin_sensitivity.csv")
with open(dst, "w", newline="", encoding="utf-8-sig") as fh:
    w = csv.DictWriter(fh, fieldnames=list(sens[0].keys()))
    w.writeheader(); w.writerows(sens)
print("wrote", dst)
