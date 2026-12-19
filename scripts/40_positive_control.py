#!/usr/bin/env python
"""Step 40: positive control for the MaxChi implementation used in step 29.

SUPERSEDED - READ THIS FIRST.  The negative controls built here are not negatives,
and the false-positive rate and decision threshold this script reports are artefacts.
They are not used anywhere in the paper and should not be quoted.  A "matched
non-recombinant" below is a real CpCDV genome carrying extra point mutations, and a
real genome already carries whatever mosaic structure its own history gave it; the
substitutions barely perturb it.  Across the 120 negatives produced here the rank
correlation between a negative's MaxChi score and the score of the genome it was
copied from is 0.92, so the negative distribution is contaminated with genuine
recombination signal and any threshold calibrated on it is inflated.  Step 43
replaces this with sequences evolved down the maximum-likelihood tree, which are
recombination-free by construction.  What remains valid here is the power side -
detection of breakpoints this script itself inserted, which have known truth - and
the demonstration that drove the rest of the work: that the published p-value
discards the strongest evidence.  The script is kept, unchanged apart from this
notice, so the error stays on the record.

Reviewer 2 (comment 5) asked for validation against known examples.  The RDP5
cross-check of steps 37-39 compares our implementation against a different
program running a different estimator (RDP5's MaxChi is a Maynard Smith sliding
window; ours is a global informative-site split), so a disagreement there cannot
distinguish a coding error from a method difference.  This script removes that
ambiguity by testing the step 29 code against ground truth we construct.

Simulated recombinants are built from the real alignment, so base composition,
divergence and gap structure are those of actual CpCDV genomes:

    one-breakpoint :  P1[:b] + P2[b:]
    two-breakpoint :  P1[:b1] + P2[b1:b2] + P1[b2:]      (an inserted fragment)

Matched non-recombinants are built from one parent alone and mutated at exactly
the number of differences the matching chimera carries, so they are equally
diverged from their source but hold no mosaic structure.  All three sets go
through the step 29 detection unchanged: the maxchi() and maxchi_perm_dist()
functions are lifted out of 29_recombination.py by source extraction, not
reimplemented, and MIN_SIDE, N_PERM, GPD_EXC and the Bonferroni rule are the
published ones.

Reports detection rate on true recombinants (power), false positive rate on the
matched non-recombinants, breakpoint error against the true breakpoint, and
recovery of the true parents - stratified by parent divergence and by the length
of the fragment donated by the minor parent.

Also writes 40_poscontrol_aln.fas, so the identical simulated data can be put
through RDP5 (RDP5CL.exe -f40_poscontrol_aln.fas) and scored the same way,
making the two implementations comparable on data where the answer is known.
"""
import os, sys, ast, json, csv, time
from collections import defaultdict
import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cpcdv_paths import DATA_DIR            # noqa: E402
AN = DATA_DIR

SEED = 20261218
N_ONE = 60          # one-breakpoint recombinants
N_TWO = 60          # two-breakpoint recombinants
MARGIN = 300        # keep true breakpoints this far from the alignment ends
FRAG_RANGE = (200, 1200)   # length of the inserted fragment, two-breakpoint set
rng = np.random.default_rng(SEED)

# ---------------------------------------------------------------- step 29 code
# Lift the estimator out of the published script rather than restating it, so
# this control provably exercises the same code.  29_recombination.py runs its
# whole analysis at import time, so take the function sources via the AST.
SRC = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                   "29_recombination.py")
_tree = ast.parse(open(SRC, encoding="utf-8").read())
_ns = {"np": np}
_want = {"maxchi", "maxchi_perm_dist"}
_got = set()
for _node in _tree.body:
    if isinstance(_node, ast.Assign) and len(_node.targets) == 1 \
            and isinstance(_node.targets[0], ast.Name) \
            and _node.targets[0].id in {"MIN_SIDE", "N_PERM", "GPD_EXC", "GAP"}:
        exec(compile(ast.Module([_node], []), SRC, "exec"), _ns)
    if isinstance(_node, ast.FunctionDef) and _node.name in _want:
        exec(compile(ast.Module([_node], []), SRC, "exec"), _ns)
        _got.add(_node.name)
assert _got == _want, f"could not lift {_want - _got} out of 29_recombination.py"
maxchi, maxchi_perm_dist = _ns["maxchi"], _ns["maxchi_perm_dist"]
MIN_SIDE, N_PERM, GPD_EXC, GAP = (_ns["MIN_SIDE"], _ns["N_PERM"],
                                  _ns["GPD_EXC"], _ns["GAP"])
# maxchi_perm_dist closes over the module-level `rng` of step 29; give it ours
_ns["rng"] = rng
print(f"lifted from 29_recombination.py: MIN_SIDE={MIN_SIDE} N_PERM={N_PERM} "
      f"GPD_EXC={GPD_EXC}")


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


# ---------------------------------------------------------------- real data
aln = read_fasta(os.path.join(AN, "05_full_aln.fasta"))
KEEP = [a for a in json.load(open(os.path.join(AN, "10_analysis_set.json")))["keep"]
        if a in aln]
A = np.frombuffer(b"".join(aln[a].upper().encode() for a in KEEP),
                  dtype=np.uint8).reshape(len(KEEP), -1)
idx = {a: i for i, a in enumerate(KEEP)}
NC = A.shape[1]
sass = {r["accession"]: r["strain_final"] for r in
        csv.DictReader(open(os.path.join(AN, "06_strain_assignment.csv"),
                            encoding="utf-8-sig"))}
print(f"real alignment: {len(KEEP)} genomes x {NC} columns")

by_strain = defaultdict(list)
for a in KEEP:
    by_strain[sass.get(a, "unassigned")].append(a)
reps = [sorted(v)[0] for s, v in sorted(by_strain.items()) if s != "unassigned"]
print(f"strain representatives in the parent panel: {len(reps)}")


def pid(i, j):
    """percent identity over columns where neither sequence is gapped"""
    a, b = A[i], A[j]
    ok = (a != GAP) & (b != GAP)
    n = int(ok.sum())
    return 100.0 * float((a[ok] == b[ok]).sum()) / n if n else float("nan")


# ------------------------------------------------------------ simulate
def pick_pair():
    """a parent pair with enough informative sites to be detectable at all"""
    while True:
        p1, p2 = (KEEP[k] for k in rng.choice(len(KEEP), 2, replace=False))
        a1, a2 = A[idx[p1]], A[idx[p2]]
        if int(((a1 != a2) & (a1 != GAP) & (a2 != GAP)).sum()) >= 4 * MIN_SIDE:
            return p1, p2


sims, truth = {}, []
t0 = time.time()
for s in range(N_ONE + N_TWO):
    two = s >= N_ONE
    p1, p2 = pick_pair()
    a1, a2 = A[idx[p1]], A[idx[p2]]
    if two:
        L = int(rng.integers(*FRAG_RANGE))
        b1 = int(rng.integers(MARGIN, NC - MARGIN - L))
        b2 = b1 + L
        seq = np.concatenate([a1[:b1], a2[b1:b2], a1[b2:]])
        bps, minor = [b1, b2], L
    else:
        b1 = int(rng.integers(MARGIN, NC - MARGIN))
        b2 = None
        seq = np.concatenate([a1[:b1], a2[b1:]])
        bps, minor = [b1], NC - b1
    name = f"SIM{s + 1:04d}"
    sims[name] = seq
    truth.append(dict(name=name, kind="recombinant",
                      design="two_breakpoint" if two else "one_breakpoint",
                      parent1=p1, parent2=p2,
                      parent_pid=round(pid(idx[p1], idx[p2]), 3),
                      true_bp1=b1, true_bp2=(b2 if b2 is not None else ""),
                      minor_fragment_len=minor))

# matched non-recombinants: same source, same number of differences, no mosaic
for t in list(truth):
    p1 = t["parent1"]
    a1 = A[idx[p1]].copy()
    chim = sims[t["name"]]
    ok = (a1 != GAP) & (chim != GAP)
    d = int((a1[ok] != chim[ok]).sum())
    pos = np.flatnonzero(a1 != GAP)
    hit = rng.choice(pos, size=min(d, pos.size), replace=False)
    for p in hit:
        alt = [c for c in b"ACGT" if c != a1[p]]
        a1[p] = alt[int(rng.integers(3))]
    name = "NEG" + t["name"][3:]
    sims[name] = a1
    truth.append(dict(name=name, kind="non_recombinant", design=t["design"],
                      parent1=p1, parent2="",
                      parent_pid=t["parent_pid"], true_bp1="", true_bp2="",
                      minor_fragment_len=0, n_substitutions=d))
print(f"simulated {len(sims)} sequences "
      f"({N_ONE + N_TWO} recombinant, {N_ONE + N_TWO} matched non-recombinant) "
      f"in {time.time() - t0:.1f}s")

# ------------------------------------------------------------ detection
# Exactly the step 29 procedure: candidate parents are the ten nearest real
# neighbours plus the strain representatives; every pair is scored; the best
# triplet goes to the permutation test with the GPD tail fit.
NTRIP_PAPER = json.load(open(os.path.join(AN, "29_recombination_summary.json")))[
    "n_triplets"]
print(f"\nBonferroni factor from the published run: {NTRIP_PAPER} triplets")

try:
    from scipy import stats
except Exception:
    stats = None

def logp_fixed(obs, null):
    """p-value in log space, with the bounded-tail case handled.

    The step 29 fallback treats a genpareto.sf() underflow as a failed fit and
    substitutes the permutation floor 1/(N_PERM+1), which after Bonferroni
    correction can never be significant - so the strongest signals are the ones
    most likely to be discarded.  The underflow happens when the fitted shape is
    <= 0, giving a tail bounded below the observation.  Here the tail is refitted
    with the shape pinned to 0 (an exponential tail, which is unbounded) and the
    result is kept as log(p) so that it cannot underflow at all.
    """
    n_ge = int(np.sum(null >= obs))
    if n_ge > 0:
        return float(np.log((1.0 + n_ge) / (N_PERM + 1.0))), "empirical"
    if stats is None:
        return float(np.log(1.0 / (N_PERM + 1.0))), "floor (no scipy)"
    tail = np.sort(null)[-GPD_EXC:]
    u = tail[0]
    exc = tail - u
    exc = exc[exc > 0]
    if exc.size < 10:
        return float(np.log(1.0 / (N_PERM + 1.0))), "floor (tail too short)"
    base = float(np.log(GPD_EXC / N_PERM))
    try:
        shp, loc, scl = stats.genpareto.fit(exc, floc=0.0)
        lsf = float(stats.genpareto.logsf(obs - u, shp, loc=0.0, scale=scl))
        meth = "GPD tail fit"
        if not np.isfinite(lsf):
            shp, loc, scl = stats.genpareto.fit(exc, floc=0.0, f0=0.0)
            lsf = float(stats.genpareto.logsf(obs - u, 0.0, loc=0.0, scale=scl))
            meth = "GPD, shape pinned to 0"
        if not np.isfinite(lsf):
            return float(np.log(1.0 / (N_PERM + 1.0))), "floor (refit failed)"
        return base + lsf, meth
    except Exception:
        return float(np.log(1.0 / (N_PERM + 1.0))), "floor (fit raised)"


LOG_ALPHA = float(np.log(0.05))
res = {}
t0, ntrip = time.time(), 0
for n_done, (name, q) in enumerate(sims.items(), 1):
    ok_q = q != GAP
    sim = []
    for b in KEEP:
        ab = A[idx[b]]
        ok = ok_q & (ab != GAP)
        m = int(ok.sum())
        sim.append((100.0 * float((q[ok] == ab[ok]).sum()) / m if m else 0.0, b))
    nn = [b for _, b in sorted(sim, reverse=True)[:10]]
    parents = sorted(set(nn) | set(reps))
    best = None
    for i1 in range(len(parents)):
        for i2 in range(i1 + 1, len(parents)):
            p1, p2 = parents[i1], parents[i2]
            a1, a2 = A[idx[p1]], A[idx[p2]]
            inf = (a1 != a2) & (a1 != GAP) & (a2 != GAP) & ok_q \
                  & ((q == a1) | (q == a2))
            n = int(inf.sum())
            if n < 2 * MIN_SIDE:
                continue
            ntrip += 1
            x = (q[inf] == a1[inf]).astype(np.int64)
            if x.sum() == 0 or x.sum() == n:
                continue
            chi, kk = maxchi(x)
            if best is None or chi > best[0]:
                cols = np.flatnonzero(inf)
                best = (chi, p1, p2, n, int(cols[min(kk, n - 1)]), x)
    if best is None:
        res[name] = dict(detected=False, reason="no scorable triplet")
        continue
    chi, p1, p2, n, bp, x = best
    null = maxchi_perm_dist(x, N_PERM)
    n_ge = int(np.sum(null >= chi))
    if n_ge > 0:
        p, meth = (1.0 + n_ge) / (N_PERM + 1.0), "empirical"
    elif stats is not None:
        tail = np.sort(null)[-GPD_EXC:]
        u = tail[0]
        exc = tail - u
        try:
            shp, loc, scl = stats.genpareto.fit(exc[exc > 0], floc=0.0)
            p = (GPD_EXC / N_PERM) * float(
                stats.genpareto.sf(chi - u, shp, loc=loc, scale=scl))
            meth = "GPD tail fit"
            if not np.isfinite(p) or p <= 0:
                p, meth = 1.0 / (N_PERM + 1.0), "floor (GPD failed)"
        except Exception:
            p, meth = 1.0 / (N_PERM + 1.0), "floor (GPD failed)"
    else:
        p, meth = 1.0 / (N_PERM + 1.0), "floor (no scipy)"
    lp, lmeth = logp_fixed(chi, null)
    res[name] = dict(detected=True, maxchi=chi, parent1=p1, parent2=p2,
                     logp_fixed=lp, p_method_fixed=lmeth,
                     significant_fixed=bool(lp + np.log(NTRIP_PAPER) < LOG_ALPHA),
                     informative_sites=n, breakpoint_aln_col=bp,
                     p_perm=p, p_method=meth,
                     p_bonferroni=min(1.0, p * NTRIP_PAPER),
                     significant=bool(p * NTRIP_PAPER < 0.05))
    if n_done % 40 == 0:
        print(f"  {n_done}/{len(sims)} scored ({time.time() - t0:.0f}s)")
print(f"detection finished: {ntrip} triplets in {time.time() - t0:.0f}s")


def circdist(a, b):
    d = abs(a - b) % NC
    return min(d, NC - d)


# ------------------------------------------------------------ score
rows = []
for t in truth:
    r = dict(t)
    d = res.get(t["name"], {})
    r["called_significant"] = bool(d.get("significant"))
    r["maxchi"] = round(d.get("maxchi", float("nan")), 3) if d.get("detected") else ""
    r["p_bonferroni"] = d.get("p_bonferroni", "")
    r["p_method"] = d.get("p_method", "")
    r["called_significant_fixed"] = bool(d.get("significant_fixed"))
    r["log10_p_fixed"] = (round(d["logp_fixed"] / 2.302585092994046, 2)
                          if d.get("detected") else "")
    r["p_method_fixed"] = d.get("p_method_fixed", "")
    r["inferred_bp"] = d.get("breakpoint_aln_col", "")
    r["inferred_parent1"] = d.get("parent1", "")
    r["inferred_parent2"] = d.get("parent2", "")
    if t["kind"] == "recombinant" and d.get("detected"):
        tb = [t["true_bp1"]] + ([t["true_bp2"]] if t["true_bp2"] != "" else [])
        r["bp_error"] = min(circdist(int(d["breakpoint_aln_col"]), int(b)) for b in tb)
        got = {d["parent1"], d["parent2"]}
        want = {t["parent1"], t["parent2"]}
        r["parents_recovered"] = len(got & want)
    else:
        r["bp_error"], r["parents_recovered"] = "", ""
    rows.append(r)

FLDS = ["name", "kind", "design", "parent1", "parent2", "parent_pid",
        "true_bp1", "true_bp2", "minor_fragment_len", "n_substitutions",
        "called_significant", "maxchi", "p_bonferroni", "p_method",
        "inferred_bp", "bp_error", "inferred_parent1", "inferred_parent2",
        "parents_recovered", "called_significant_fixed", "log10_p_fixed",
        "p_method_fixed"]
out = os.path.join(AN, "40_poscontrol_results.csv")
with open(out, "w", newline="", encoding="utf-8-sig") as fh:
    w = csv.DictWriter(fh, fieldnames=FLDS, extrasaction="ignore")
    w.writeheader()
    for r in rows:
        w.writerow({k: r.get(k, "") for k in FLDS})

# the same simulated data, for RDP5
fa = os.path.join(AN, "40_poscontrol_aln.fas")
with open(fa, "w", encoding="utf-8") as fh:
    for a in KEEP:
        fh.write(f">{a}_{sass.get(a, 'NA')}\n")
        s = aln[a].upper()
        for i in range(0, len(s), 60):
            fh.write(s[i:i + 60] + "\n")
    for name, q in sims.items():
        fh.write(f">{name}\n")
        s = q.tobytes().decode()
        for i in range(0, len(s), 60):
            fh.write(s[i:i + 60] + "\n")

# ------------------------------------------------------------ report
def med(v):
    v = sorted(v)
    if not v:
        return float("nan")
    return v[len(v) // 2] if len(v) % 2 else (v[len(v) // 2 - 1] + v[len(v) // 2]) / 2


rec = [r for r in rows if r["kind"] == "recombinant"]
neg = [r for r in rows if r["kind"] == "non_recombinant"]
tp = [r for r in rec if r["called_significant"]]
fp = [r for r in neg if r["called_significant"]]

print("\n=== positive control: does step 29 recover known recombinants? ===")
print(f"  true recombinants detected (power)      : {len(tp)}/{len(rec)} "
      f"({100 * len(tp) / len(rec):.0f}%)")
print(f"  matched non-recombinants called (false +): {len(fp)}/{len(neg)} "
      f"({100 * len(fp) / len(neg):.0f}%)")
print(f"  significance bar: Bonferroni over {NTRIP_PAPER} triplets, p < 0.05")

tpf = [r for r in rec if r["called_significant_fixed"]]
fpf = [r for r in neg if r["called_significant_fixed"]]
print("\n  with the bounded-tail case handled (log-space p-value):")
print(f"  true recombinants detected (power)      : {len(tpf)}/{len(rec)} "
      f"({100 * len(tpf) / len(rec):.0f}%)")
print(f"  matched non-recombinants called (false +): {len(fpf)}/{len(neg)} "
      f"({100 * len(fpf) / len(neg):.0f}%)")

for design in ("one_breakpoint", "two_breakpoint"):
    d = [r for r in rec if r["design"] == design]
    dt = [r for r in d if r["called_significant"]]
    print(f"\n  -- {design}: {len(dt)}/{len(d)} detected")
    errs = [r["bp_error"] for r in dt if r["bp_error"] != ""]
    if errs:
        print(f"     breakpoint error (columns): median {med(errs):.0f}  "
              f"min {min(errs)}  max {max(errs)}")
        for thr in (10, 25, 50, 100, 200):
            print(f"       within {thr:4d} columns: "
                  f"{sum(1 for e in errs if e <= thr)}/{len(errs)}")
    pr = [r["parents_recovered"] for r in dt if r["parents_recovered"] != ""]
    if pr:
        print(f"     true parents recovered: both {pr.count(2)}, one {pr.count(1)}, "
              f"neither {pr.count(0)} (of {len(pr)})")

print("\n  -- power by parent divergence")
BINS = [(0, 85), (85, 90), (90, 94), (94, 97), (97, 99.5), (99.5, 100.01)]
for lo, hi in BINS:
    d = [r for r in rec if lo <= r["parent_pid"] < hi]
    if not d:
        continue
    dt = [r for r in d if r["called_significant"]]
    errs = [r["bp_error"] for r in dt if r["bp_error"] != ""]
    print(f"     parents {lo:5.1f}-{hi:5.1f}% identical: "
          f"{len(dt):3d}/{len(d):3d} detected"
          + (f"   median bp error {med(errs):5.0f}" if errs else ""))

print("\n  -- power by length of the minor parent's fragment")
for lo, hi in [(0, 300), (300, 600), (600, 1000), (1000, 1500), (1500, 3000)]:
    d = [r for r in rec if lo <= r["minor_fragment_len"] < hi]
    if not d:
        continue
    dt = [r for r in d if r["called_significant"]]
    errs = [r["bp_error"] for r in dt if r["bp_error"] != ""]
    print(f"     fragment {lo:5d}-{hi:5d} nt: {len(dt):3d}/{len(d):3d} detected"
          + (f"   median bp error {med(errs):5.0f}" if errs else ""))

print(f"\nwrote {out}")
print(f"wrote {fa}  ({len(KEEP)} real + {len(sims)} simulated sequences)")
print("   to score RDP5 on the same data:  RDP5CL.exe -f40_poscontrol_aln.fas")
