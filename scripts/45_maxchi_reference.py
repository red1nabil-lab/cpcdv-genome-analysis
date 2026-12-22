#!/usr/bin/env python
"""
45. An independent reference implementation of Maynard Smith's (1992) sliding-window
    maximum chi-square, and a head-to-head comparison against the estimator used by
    step 29.

Why this script exists
----------------------
Reviewer 2, comment 5, asks for evidence that the recombination analysis "reproduces
standard MAXCHI behaviour", given that it uses a custom implementation rather than
RDP5, and asks for "validation against known examples or a small RDP5 comparison".

The RDP5 cross-check in steps 37-38 does not answer that question.  It compares two
PROGRAMS: step 29's candidate search against RDP5's arbitrated consensus over nine
detection methods.  A disagreement there cannot distinguish a coding error in step 29
from a difference between the two MaxChi variants, because the two variants genuinely
differ:

  * RDP5 (manual sections 8.4 and 3.5) computes the 2 x 2 chi-square INSIDE a sliding
    window holding a fixed number of variable sites, with a partition at the window
    centre, moved one variable site at a time.  The manual is explicit that "the
    chi-square statistic is only calculated within individual windows", and that "the
    window size refers to the number of variable sites and not the number of
    nucleotide positions".
  * Step 29 splits the informative-site series GLOBALLY: every split point is tried
    and all sites on each side contribute, subject to MIN_SIDE sites per side.

This script implements the first of those directly from that specification, in code
that shares nothing with step 29, and runs both estimators over identical inputs.
Because both consume the same 0/1 informative-site series, the comparison isolates the
one thing that differs - windowed versus global maximisation - instead of confounding
it with triplet choice, parent inference or significance calibration.

Step 29's estimator is lifted out of 29_recombination.py by AST, so the comparison
provably exercises the published code and not a copy of it.

What is tested, in order
------------------------
  Part 1  The reference implementation.
  Part 2  Validation of the reference implementation against things with known
          answers: its chi-square arithmetic against scipy, its value on a perfect
          step function (analytically equal to the window size), its behaviour on
          signal-free input, and agreement between a literal transcription of the
          specification and the vectorised form actually used.
  Part 3  Known examples: the simulated chimeras of step 40, whose breakpoints are
          known by construction.  Both estimators are scored on how far their
          inferred breakpoint falls from the true one.
  Part 4  Head-to-head on the real data: all 267 candidate triplets reported in
          29_recombination_maxchi.csv, at five window sizes.

Outputs
-------
  45_maxchi_reference_validation.json
  45_maxchi_known_breakpoints.csv
  45_maxchi_headtohead.csv
  45_maxchi_reference_summary.json
"""
import os, sys, ast, json, csv, io
import numpy as np
from scipy import stats

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cpcdv_paths import DATA_DIR  # noqa: E402

AN = DATA_DIR
rng = np.random.default_rng(20261222)

WINDOWS = (20, 40, 60, 80, 100)   # variable sites per window
RDP5_WINDOW = 40                  # manual 3.5: optimal for 20-variable-site regions
GAP = ord("-")

# ----------------------------------------------------------- step 29's estimator
SRC = os.path.join(os.path.dirname(os.path.abspath(__file__)), "29_recombination.py")
_tree = ast.parse(open(SRC, encoding="utf-8").read())
_ns, _want, _got = {"np": np}, {"maxchi"}, set()
for _node in _tree.body:
    if (isinstance(_node, ast.Assign) and isinstance(_node.targets[0], ast.Name)
            and _node.targets[0].id in {"MIN_SIDE", "GAP"}):
        exec(compile(ast.Module([_node], []), SRC, "exec"), _ns)
    if isinstance(_node, ast.FunctionDef) and _node.name in _want:
        exec(compile(ast.Module([_node], []), SRC, "exec"), _ns)
        _got.add(_node.name)
assert _got == _want, f"could not lift {_want - _got} from step 29"
maxchi_global = _ns["maxchi"]
MIN_SIDE = _ns["MIN_SIDE"]
print(f"lifted maxchi() from {os.path.basename(SRC)} (MIN_SIDE={MIN_SIDE})")


# ============================================================ PART 1: reference
def maxchi_window_loop(x, window):
    """Maynard Smith (1992), transcribed literally from RDP5 manual 8.4 / 3.5.

    x       0/1 series over variable (informative) sites: 1 where the query matches
            the first parent, 0 where it matches the second.  For sites at which the
            two parents differ and the query matches one of them, this is exactly the
            match/mismatch indicator for the query against the first parent, which is
            the series Maynard Smith's pairwise scan consumes.
    window  number of variable sites in the scanning window.  The partition sits at
            its centre, so each half holds window/2 sites.

    At each partition the 2 x 2 table is

                     matches   mismatches
        left half       a          b
        right half      c          d

    and chi-square = N(ad - bc)^2 / ((a+b)(c+d)(a+c)(b+d)) with N = a+b+c+d = window:
    computed from the window alone, not from the whole series.

    Returns (max chi-square, index of the best partition in x, positions scanned).
    """
    n = int(x.size)
    half = window // 2
    if half < 1 or n < 2 * half:
        return 0.0, -1, 0
    best, best_k = 0.0, -1
    for k in range(half, n - half + 1):
        a = int(x[k - half:k].sum()); b = half - a
        c = int(x[k:k + half].sum()); d = half - c
        col1, col2 = a + c, b + d
        if col1 == 0 or col2 == 0:      # window has no variation to split
            continue
        chi = (2 * half) * (a * d - b * c) ** 2 / float(half * half * col1 * col2)
        if chi > best:
            best, best_k = chi, k
    return best, best_k, n - 2 * half + 1


def maxchi_window(x, window):
    """Vectorised form of maxchi_window_loop; Part 2 asserts the two agree."""
    n = int(x.size)
    half = window // 2
    if half < 1 or n < 2 * half:
        return 0.0, -1, 0
    cs = np.concatenate(([0], np.cumsum(x.astype(np.int64))))
    k = np.arange(half, n - half + 1)
    a = cs[k] - cs[k - half]            # matches, left half
    c = cs[k + half] - cs[k]            # matches, right half
    b, d = half - a, half - c
    col1, col2 = a + c, b + d
    num = (2 * half) * (a * d - b * c) ** 2
    den = (half * half) * col1 * col2
    with np.errstate(divide="ignore", invalid="ignore"):
        chi = np.where((col1 > 0) & (col2 > 0), num / den.astype(float), 0.0)
    j = int(np.argmax(chi))
    return float(chi[j]), int(k[j]), int(k.size)


# ========================================================== PART 2: validation
print("\n" + "=" * 70 + "\nPART 2  validating the reference implementation\n" + "=" * 70)
val = {}

# 2a  chi-square arithmetic against scipy's, on random 2 x 2 tables
worst, ntab = 0.0, 0
for _ in range(5000):
    t = rng.integers(0, 40, size=(2, 2))
    if t.sum(0).min() == 0 or t.sum(1).min() == 0:
        continue
    a, b, c, d = (int(t[0, 0]), int(t[0, 1]), int(t[1, 0]), int(t[1, 1]))
    N = a + b + c + d
    mine = N * (a * d - b * c) ** 2 / float((a + b) * (c + d) * (a + c) * (b + d))
    ref = float(stats.chi2_contingency(t, correction=False)[0])
    worst = max(worst, abs(mine - ref) / max(ref, 1e-12))
    ntab += 1
val["chi2_arithmetic"] = {"tables": ntab, "max_relative_error_vs_scipy": worst}
print(f"2a chi-square formula vs scipy.chi2_contingency(correction=False): "
      f"{ntab} tables, max relative error {worst:.3e}")
assert worst < 1e-9

# 2b  a perfect step must give chi-square exactly equal to the window size
step_ok = {}
for W in WINDOWS:
    x = np.r_[np.ones(W // 2, dtype=np.int64), np.zeros(W // 2, dtype=np.int64)]
    chi, k, _ = maxchi_window(x, W)
    step_ok[W] = {"chi2": chi, "expected": float(W), "partition": k}
    assert abs(chi - W) < 1e-9 and k == W // 2, (W, chi, k)
val["perfect_step"] = step_ok
print("2b perfect step function returns chi-square == window size, partition at "
      "the true breakpoint, for every window: PASS")

# 2c  literal transcription vs vectorised form
mism = 0
for _ in range(400):
    n = int(rng.integers(60, 400))
    p = float(rng.uniform(0.15, 0.85))
    bp = int(rng.integers(20, n - 20))
    x = np.r_[rng.random(bp) < p, rng.random(n - bp) < (1 - p)].astype(np.int64)
    for W in (20, 40):
        if n < W:
            continue
        c1, k1, s1 = maxchi_window_loop(x, W)
        c2, k2, s2 = maxchi_window(x, W)
        if abs(c1 - c2) > 1e-9 or k1 != k2 or s1 != s2:
            mism += 1
val["loop_vs_vectorised_mismatches"] = mism
print(f"2c literal transcription vs vectorised form, 400 random series x 2 windows: "
      f"{mism} mismatches")
assert mism == 0

# 2d  signal-free input must give a small statistic
null_vals = []
for _ in range(2000):
    x = (rng.random(511) < 0.5).astype(np.int64)
    null_vals.append(maxchi_window(x, RDP5_WINDOW)[0])
null_vals = np.array(null_vals)
val["signal_free"] = {"n": int(null_vals.size), "window": RDP5_WINDOW,
                      "median": float(np.median(null_vals)),
                      "p95": float(np.percentile(null_vals, 95)),
                      "max": float(null_vals.max())}
print(f"2d signal-free series (iid, n=511, window {RDP5_WINDOW}): median "
      f"{np.median(null_vals):.2f}, 95th {np.percentile(null_vals, 95):.2f}, "
      f"max {null_vals.max():.2f}")

json.dump(val, open(os.path.join(AN, "45_maxchi_reference_validation.json"), "w"),
          indent=2)


# ---------------------------------------------------------------- shared helpers
def read_fasta(p):
    d, k, buf = {}, None, []
    for line in open(p, encoding="utf8"):
        line = line.strip()
        if line.startswith(">"):
            if k:
                d[k] = "".join(buf)
            k, buf = line[1:].split()[0], []
        elif line:
            buf.append(line)
    if k:
        d[k] = "".join(buf)
    return d


def triplet_series(seqs, q, p1, p2):
    """Rebuild step 29's informative-site mask and 0/1 series for one triplet."""
    iq = np.frombuffer(seqs[q].upper().encode(), dtype=np.uint8)
    a1 = np.frombuffer(seqs[p1].upper().encode(), dtype=np.uint8)
    a2 = np.frombuffer(seqs[p2].upper().encode(), dtype=np.uint8)
    inf = ((a1 != a2) & (a1 != GAP) & (a2 != GAP) & (iq != GAP)
           & ((iq == a1) | (iq == a2)))
    cols = np.flatnonzero(inf)
    x = (iq[inf] == a1[inf]).astype(np.int64)
    return x, cols


def to_column(cols, k):
    """Map a partition index in the informative-site series to an alignment column."""
    if k < 0 or cols.size == 0:
        return -1
    return int(cols[min(k, cols.size - 1)])


# ================================================== PART 3: known breakpoints
print("\n" + "=" * 70 + "\nPART 3  known examples: simulated chimeras of step 40\n"
      + "=" * 70)

pc = read_fasta(os.path.join(AN, "40_poscontrol_aln.fas"))
pc_by_acc = {}
for name in pc:
    pc_by_acc.setdefault(name.split("_")[0], name)

truth = [r for r in csv.DictReader(
            io.open(os.path.join(AN, "40_poscontrol_results.csv"),
                    encoding="utf-8-sig"))
         if r["kind"] == "recombinant" and r["design"] == "one_breakpoint"]
print(f"one-breakpoint chimeras with a known breakpoint: {len(truth)}")

kb_rows = []
for r in truth:
    q = pc_by_acc.get(r["name"])
    p1 = pc_by_acc.get(r["parent1"])
    p2 = pc_by_acc.get(r["parent2"])
    if not (q and p1 and p2):
        continue
    x, cols = triplet_series(pc, q, p1, p2)
    n = int(x.size)
    if n < 2 * MIN_SIDE or x.sum() in (0, n):
        continue
    true_bp = int(float(r["true_bp1"]))
    g_chi, g_k = maxchi_global(x)
    g_col = to_column(cols, g_k)
    row = {"name": r["name"], "parent1": r["parent1"], "parent2": r["parent2"],
           "parent_pid": r["parent_pid"], "informative_sites": n,
           "true_bp": true_bp,
           "global_maxchi": round(g_chi, 3), "global_bp": g_col,
           "global_bp_error": abs(g_col - true_bp)}
    for W in WINDOWS:
        w_chi, w_k, _ = maxchi_window(x, W)
        w_col = to_column(cols, w_k)
        row[f"win{W}_maxchi"] = round(w_chi, 3)
        row[f"win{W}_bp"] = w_col
        row[f"win{W}_bp_error"] = abs(w_col - true_bp) if w_col >= 0 else -1
    kb_rows.append(row)

with io.open(os.path.join(AN, "45_maxchi_known_breakpoints.csv"), "w",
             encoding="utf-8", newline="") as fh:
    wtr = csv.DictWriter(fh, fieldnames=list(kb_rows[0].keys()))
    wtr.writeheader()
    wtr.writerows(kb_rows)

print(f"\nbreakpoint error against the known truth, {len(kb_rows)} chimeras "
      f"(alignment columns):")
print(f"  {'estimator':<22}{'median':>8}{'mean':>9}{'<=25':>7}{'<=50':>7}"
      f"{'<=100':>7}{'max':>8}")
kb_summary = {}
_ests = [("global split (step 29)", "global_bp_error")] + \
        [(f"window {W} (Maynard Smith)", f"win{W}_bp_error") for W in WINDOWS]
for label, key in _ests:
    e = np.array([r[key] for r in kb_rows if r[key] >= 0], dtype=float)
    kb_summary[label] = {"n": int(e.size), "median": float(np.median(e)),
                         "mean": float(e.mean()),
                         "within_25": int((e <= 25).sum()),
                         "within_50": int((e <= 50).sum()),
                         "within_100": int((e <= 100).sum()),
                         "max": float(e.max())}
    print(f"  {label:<22}{np.median(e):>8.1f}{e.mean():>9.1f}"
          f"{(e <= 25).sum():>7}{(e <= 50).sum():>7}{(e <= 100).sum():>7}"
          f"{e.max():>8.0f}")

# agreement between the two estimators on where the breakpoint is
d40 = np.array([abs(r["global_bp"] - r[f"win{RDP5_WINDOW}_bp"]) for r in kb_rows
                if r[f"win{RDP5_WINDOW}_bp"] >= 0], dtype=float)
print(f"\n  global vs window {RDP5_WINDOW}, distance between the two inferred "
      f"breakpoints: median {np.median(d40):.0f} cols, "
      f"{(d40 <= 25).sum()}/{d40.size} within 25, {(d40 <= 50).sum()} within 50")


# ============================================ PART 4: head-to-head, real data
print("\n" + "=" * 70 + "\nPART 4  head-to-head on the 267 real candidate triplets\n"
      + "=" * 70)

aln = read_fasta(os.path.join(AN, "05_full_aln.fasta"))
pub = list(csv.DictReader(io.open(os.path.join(AN, "29_recombination_maxchi.csv"),
                                  encoding="utf-8-sig")))
print(f"published candidates: {len(pub)}")

hh_rows, recon_bad = [], []
for r in pub:
    q, p1, p2 = r["accession"], r["parent1"], r["parent2"]
    if not all(s in aln for s in (q, p1, p2)):
        recon_bad.append((q, "missing from alignment"))
        continue
    x, cols = triplet_series(aln, q, p1, p2)
    n = int(x.size)
    g_chi, g_k = maxchi_global(x)
    g_col = to_column(cols, g_k)

    # faithfulness of the reconstruction: it must reproduce the published numbers
    if n != int(r["informative_sites"]):
        recon_bad.append((q, f"informative sites {n} vs published "
                             f"{r['informative_sites']}"))
    if abs(g_chi - float(r["maxchi"])) > 5e-3:
        recon_bad.append((q, f"maxchi {g_chi:.3f} vs published {r['maxchi']}"))
    if g_col != int(r["breakpoint_aln_col"]):
        recon_bad.append((q, f"breakpoint {g_col} vs published "
                             f"{r['breakpoint_aln_col']}"))

    row = {"accession": q, "strain": r["strain"], "parent1": p1, "parent2": p2,
           "informative_sites": n,
           "global_maxchi": round(g_chi, 3), "global_bp": g_col,
           "global_significant": r["significant"]}
    for W in WINDOWS:
        w_chi, w_k, w_pos = maxchi_window(x, W)
        row[f"win{W}_maxchi"] = round(w_chi, 3)
        row[f"win{W}_bp"] = to_column(cols, w_k)
        row[f"win{W}_positions"] = w_pos
    hh_rows.append(row)

if recon_bad:
    print(f"\n*** reconstruction did NOT reproduce the published values in "
          f"{len(recon_bad)} case(s):")
    for a, why in recon_bad[:20]:
        print(f"      {a}: {why}")
else:
    print(f"reconstruction reproduces the published informative-site count, MaxChi "
          f"score and breakpoint column for all {len(hh_rows)} candidates")

with io.open(os.path.join(AN, "45_maxchi_headtohead.csv"), "w",
             encoding="utf-8", newline="") as fh:
    wtr = csv.DictWriter(fh, fieldnames=list(hh_rows[0].keys()))
    wtr.writeheader()
    wtr.writerows(hh_rows)

g_scores = np.array([r["global_maxchi"] for r in hh_rows])
n_sig = sum(1 for r in hh_rows if r["global_significant"] == "True")
g_top = set(np.argsort(-g_scores)[:n_sig].tolist())

print(f"\nagreement between the two estimators across {len(hh_rows)} candidates "
      f"(top set = {n_sig}, matching the number step 29 calls):")
print(f"  {'window':>7}{'spearman':>10}{'pearson':>9}{'top-set':>9}"
      f"{'bp med':>8}{'bp<=25':>8}{'bp<=50':>8}{'zeros':>7}")
hh_summary = {}
for W in WINDOWS:
    w_scores = np.array([r[f"win{W}_maxchi"] for r in hh_rows])
    rho = float(stats.spearmanr(g_scores, w_scores).statistic)
    pear = float(stats.pearsonr(g_scores, w_scores).statistic)
    w_top = set(np.argsort(-w_scores)[:n_sig].tolist())
    overlap = len(g_top & w_top)
    bpd = np.array([abs(r["global_bp"] - r[f"win{W}_bp"]) for r in hh_rows
                    if r[f"win{W}_bp"] >= 0], dtype=float)
    zeros = int((w_scores == 0).sum())
    hh_summary[f"window_{W}"] = {
        "spearman_rho": rho, "pearson_r": pear,
        "top_set_overlap": overlap, "top_set_size": n_sig,
        "bp_distance_median": float(np.median(bpd)),
        "bp_identical": int((bpd == 0).sum()),
        "bp_within_25": int((bpd <= 25).sum()),
        "bp_within_50": int((bpd <= 50).sum()),
        "bp_n": int(bpd.size), "zero_scores": zeros}
    print(f"  {W:>7}{rho:>10.3f}{pear:>9.3f}{overlap:>6}/{n_sig:<3}"
          f"{np.median(bpd):>8.0f}{(bpd <= 25).sum():>8}{(bpd <= 50).sum():>8}"
          f"{zeros:>7}")

# does the reference estimator also separate the real data from a signal-free null?
print(f"\nat the RDP5 default window ({RDP5_WINDOW} variable sites):")
w_ref = np.array([r[f"win{RDP5_WINDOW}_maxchi"] for r in hh_rows])
print(f"  real candidates : median {np.median(w_ref):.2f}, 95th "
      f"{np.percentile(w_ref, 95):.2f}, max {w_ref.max():.2f}")
print(f"  signal-free null: median {val['signal_free']['median']:.2f}, 95th "
      f"{val['signal_free']['p95']:.2f}, max {val['signal_free']['max']:.2f}")
print(f"  candidates above the null maximum: "
      f"{int((w_ref > val['signal_free']['max']).sum())} of {w_ref.size}")

json.dump({"reference_window_default": RDP5_WINDOW,
           "windows_tested": list(WINDOWS),
           "min_side_step29": MIN_SIDE,
           "reconstruction_mismatches": len(recon_bad),
           "n_candidates": len(hh_rows),
           "n_called_by_step29": n_sig,
           "known_breakpoints": kb_summary,
           "known_breakpoint_n": len(kb_rows),
           "head_to_head": hh_summary,
           "real_at_default_window": {
               "median": float(np.median(w_ref)),
               "p95": float(np.percentile(w_ref, 95)),
               "max": float(w_ref.max()),
               "above_null_max": int((w_ref > val["signal_free"]["max"]).sum())},
           "validation": val},
          open(os.path.join(AN, "45_maxchi_reference_summary.json"), "w"), indent=2)

print("\nwrote 45_maxchi_reference_validation.json, 45_maxchi_known_breakpoints.csv, "
      "45_maxchi_headtohead.csv, 45_maxchi_reference_summary.json")
