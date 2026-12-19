#!/usr/bin/env python
"""Step 29: formal recombination detection by MaxChi, with breakpoints and p-values.

Reviewer criticism 4: the manuscript inferred mosaicism from capsid-vs-Rep nearest
neighbour discordance, which identifies candidates but establishes nothing - no
breakpoints, no parents, no statistical support.  RDP5 is the standard tool but is an
interactive Windows application and is not available here, so we implement the maximum
chi-square method (Maynard Smith 1992), which is one of the methods RDP5 itself runs and
which is fully specified and testable.

For each candidate genome Q and each pair of potential parents (P1, P2):
  * take the informative sites, where P1 != P2 and Q matches one of them
  * code each site +1 if Q matches P1, 0 if it matches P2
  * scan every breakpoint, computing the 2x2 chi-square comparing the proportion of
    P1-matching sites left and right of it; keep the maximum
  * assess significance by permuting the order of the informative sites, which destroys
    any spatial clustering while preserving the overall match proportions

Two stages, as is standard: stage 1 scores every triplet and keeps the best-scoring
parent pair for each candidate genome; stage 2 decides which of those scores count as
evidence of recombination.

How significance is decided, and why it changed
-----------------------------------------------
The first version of this step assessed significance with a permutation test on the
order of the informative sites, extrapolated below the permutation floor with a
Generalized Pareto fit to the null tail, and corrected by Bonferroni over every triplet
examined.  That procedure was wrong in two separate ways.

  1. A coding defect.  scipy.stats.genpareto.sf returns exactly 0.0, not a small
     number, when the fitted shape parameter is <= 0 and the observation lies beyond
     the resulting bounded tail.  This code read a return value of 0 as a failed fit
     and substituted the permutation floor, which after Bonferroni correction over
     ~1e5 triplets can never reach significance.  Because a fitted shape <= 0 is most
     likely precisely when the observation is far out in the tail, the effect was
     inverted: the stronger the evidence, the more likely the candidate was discarded.
     In the first published run this silently removed 92 of 267 candidates, every one
     of them called non-significant, with a higher median MaxChi (126.1) than the
     candidates that were retained (97.1).  Two genomes with identical scores of
     266.0, the highest in the study, received opposite calls.

  2. A mis-specified null.  Permuting the order of the informative sites preserves the
     overall match proportions, but it destroys more than spatial clustering: it also
     destroys the phylogenetic autocorrelation that unrelated, non-recombinant genomes
     possess anyway.  The permutation null is therefore far too narrow, and almost
     every candidate exceeds all of it whether or not it is recombinant.  No choice of
     multiple-testing correction repairs that, because the p-values themselves are not
     calibrated.

Significance is therefore decided against a simulated null instead.  Step 43 evolves
sequences down the maximum-likelihood tree of step 12 under the model step 12 selected
by BIC, GTR+G(4)+I, and runs this same candidate search over them.  A tree has no
reticulation, so those sequences are recombination-free by construction, and the
resulting MaxChi distribution is what this procedure yields when there is nothing to
find.  The decision threshold is the quantile of that null at the target false-positive
rate, read from 43_null_thresholds.csv so that it is never hard-coded here.

The permutation p-value is still computed, with the tail defect repaired and the
arithmetic kept in log space, and is still written to the output.  It is supporting
information only.  It is not the decision rule.
"""
import os, sys, json, csv, time
from collections import defaultdict
import numpy as np

sys.stdout.reconfigure(encoding="utf-8")
import os as _os, sys as _sys  # noqa: E402
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))  # noqa: E402
from cpcdv_paths import DATA_DIR, FIG_DIR, MUSCLE_BIN  # noqa: E402
AN = DATA_DIR
rng = np.random.default_rng(20261120)

MIN_SIDE = 10          # minimum informative sites either side of a breakpoint
N_PERM = 10000
TOP_FOR_PERM = 600     # triplets taken forward to the permutation stage
GAP = ord("-")
# The permutation p-value is retained for reporting only (see the module docstring).
# Its tail is still fitted with a Generalized Pareto distribution (Knijnenburg et al.
# 2009, Bioinformatics 25, i161-i168), but the fit is now done in log space and a
# bounded-tail fit is refitted with the shape pinned to zero instead of being silently
# discarded as a failure.
GPD_EXC = 250          # number of largest permutation values used for the tail fit
# Target false-positive rate for the decision rule, as a per-candidate rate against the
# recombination-free null of step 43.  With 267 candidates, 0.01 means about 2.7
# candidates are expected to be called by chance.
TARGET_FPR = 0.01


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


aln = read_fasta(os.path.join(AN, "05_full_aln.fasta"))
KEEP = list(json.load(open(os.path.join(AN, "10_analysis_set.json")))["keep"])
KEEP = [a for a in KEEP if a in aln]
A = np.frombuffer(b"".join(aln[a].upper().encode() for a in KEEP),
                  dtype=np.uint8).reshape(len(KEEP), -1)
idx = {a: i for i, a in enumerate(KEEP)}
NC = A.shape[1]
print(f"alignment: {len(KEEP)} genomes x {NC} columns")

md = {r["accession"]: r for r in
      csv.DictReader(open(os.path.join(AN, "03_curated_metadata.csv"),
                          encoding="utf-8-sig"))}
sass = {r["accession"]: r["strain_final"] for r in
        csv.DictReader(open(os.path.join(AN, "06_strain_assignment.csv"),
                            encoding="utf-8-sig"))}

# potential parents: one representative per strain, plus each candidate's nearest
# neighbours (so that a true parent outside the representative panel is still reachable)
PW = np.load(os.path.join(AN, "06_pid_pw.npy")).astype(float)
msa_accs = json.load(open(os.path.join(AN, "06_accession_order.json")))
mi = {a: i for i, a in enumerate(msa_accs)}
if np.nanmax(PW) <= 1.5:
    PW = PW * 100.0

by_strain = defaultdict(list)
for a in KEEP:
    by_strain[sass.get(a, "unassigned")].append(a)
reps = []
for s, v in sorted(by_strain.items()):
    if s == "unassigned":
        continue
    reps.append(sorted(v)[0])
print(f"strain representatives used as candidate parents: {len(reps)}")


def maxchi(x):
    """max 2x2 chi-square over all breakpoints of a 0/1 site series."""
    n = x.size
    if n < 2 * MIN_SIDE:
        return 0.0, -1
    c = np.cumsum(x)
    tot = c[-1]
    k = np.arange(MIN_SIDE, n - MIN_SIDE + 1)
    a = c[k - 1]                      # P1-matches left of breakpoint
    b = tot - a                       # P1-matches right
    left, right = k, n - k
    num = n * (a * (right - b) - (left - a) * b) ** 2
    den = left * right * tot * (n - tot)
    with np.errstate(divide="ignore", invalid="ignore"):
        chi = np.where(den > 0, num / den, 0.0)
    j = int(np.nanargmax(chi))
    return float(chi[j]), int(k[j])


def maxchi_perm_dist(x, nperm):
    """null distribution of max chi-square under random site order."""
    n = x.size
    # vectorised permutation: argsort of a random matrix gives nperm independent orders
    order = rng.random((nperm, n)).argsort(axis=1)
    P = x[order]
    C = np.cumsum(P, axis=1)
    tot = C[:, -1]
    k = np.arange(MIN_SIDE, n - MIN_SIDE + 1)
    a = C[:, k - 1]
    b = tot[:, None] - a
    left, right = k[None, :], (n - k)[None, :]
    num = n * (a * (right - b) - (left - a) * b) ** 2
    den = left * right * tot[:, None] * (n - tot)[:, None]
    with np.errstate(divide="ignore", invalid="ignore"):
        chi = np.where(den > 0, num / den, 0.0)
    out = np.nanmax(chi, axis=1)
    return out


LN10 = float(np.log(10.0))


def perm_logp(obs, null):
    """log of the permutation p-value, kept in log space throughout.

    Returns (log p, method).  When the observation exceeds every permutation the tail
    of the null is fitted with a Generalized Pareto distribution.  A fitted shape <= 0
    gives a bounded tail, for which scipy's sf returns exactly 0 and logsf -inf; rather
    than treat that as a failed fit -- which was the defect in the first version of this
    step, and which discarded the strongest evidence -- the tail is refitted with the
    shape pinned to zero, giving an unbounded exponential tail.
    """
    from scipy import stats
    n_ge = int(np.sum(null >= obs))
    if n_ge > 0:
        return float(np.log((1.0 + n_ge) / (N_PERM + 1.0))), "empirical"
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


def load_null_threshold(target_fpr):
    """decision threshold from the recombination-free null of step 43"""
    # Prefer the pooled null of step 43b, which marginalises over the amount of
    # among-site rate variation rather than conditioning on one fitted value.  Fall
    # back to the single-setting null of step 43 if 43b has not been run.
    pooled = os.path.join(AN, "43b_null_thresholds_pooled.csv")
    single = os.path.join(AN, "43_null_thresholds.csv")
    f = pooled if os.path.exists(pooled) else single
    if not os.path.exists(f):
        sys.exit("no null threshold file: run 43_null_simulation.py (and ideally "
                 "43b_pool_null.py) first, which build the recombination-free null "
                 "this step calibrates on.")
    print("decision threshold read from %s" % os.path.basename(f))
    rows = list(csv.DictReader(open(f, encoding="utf-8-sig")))
    for r in rows:
        if abs(float(r["target_fpr"]) - target_fpr) < 1e-12:
            return (float(r["maxchi_threshold"]),
                    "%s simulated candidate searches, %s at or above this score"
                    % (r["null_n"], r["null_exceeding"]))
    sys.exit("no row for target_fpr=%g in 43_null_thresholds.csv; available: %s"
             % (target_fpr, [r["target_fpr"] for r in rows]))


# ------------------------------------------------------------------ stage 1
t0 = time.time()
cand_rows = []
ntrip = 0
for q in KEEP:
    iq = A[idx[q]]
    nn = sorted(((PW[mi[q], mi[b]], b) for b in KEEP if b != q and b in mi),
                reverse=True)[:10]
    parents = sorted({b for _, b in nn} | set(reps) - {q})
    best = None
    for i1 in range(len(parents)):
        for i2 in range(i1 + 1, len(parents)):
            p1, p2 = parents[i1], parents[i2]
            a1, a2 = A[idx[p1]], A[idx[p2]]
            inf = (a1 != a2) & (a1 != GAP) & (a2 != GAP) & (iq != GAP) \
                  & ((iq == a1) | (iq == a2))
            n = int(inf.sum())
            if n < 2 * MIN_SIDE:
                continue
            ntrip += 1
            x = (iq[inf] == a1[inf]).astype(np.int64)
            if x.sum() == 0 or x.sum() == n:
                continue
            chi, kk = maxchi(x)
            if best is None or chi > best[0]:
                cols = np.flatnonzero(inf)
                bp = int(cols[min(kk, n - 1)])
                best = (chi, p1, p2, n, bp, kk)
    if best:
        chi, p1, p2, n, bp, kk = best
        cand_rows.append(dict(accession=q, strain=sass.get(q, "unassigned"),
                              country=md.get(q, {}).get("country", ""),
                              parent1=p1, parent2=p2,
                              parent1_strain=sass.get(p1, "?"),
                              parent2_strain=sass.get(p2, "?"),
                              informative_sites=n, maxchi=round(chi, 3),
                              breakpoint_aln_col=bp))
print(f"stage 1: {ntrip} triplets scored for {len(cand_rows)} candidates "
      f"in {time.time()-t0:.0f}s")

# ------------------------------------------------------------------ stage 2
NULL_THR, NULL_DESC = load_null_threshold(TARGET_FPR)
cand_rows.sort(key=lambda r: -r["maxchi"])
take = cand_rows[:TOP_FOR_PERM]
print(f"stage 2: permutation test ({N_PERM} permutations) on top {len(take)} candidates")
for r in take:
    q, p1, p2 = r["accession"], r["parent1"], r["parent2"]
    iq, a1, a2 = A[idx[q]], A[idx[p1]], A[idx[p2]]
    inf = (a1 != a2) & (a1 != GAP) & (a2 != GAP) & (iq != GAP) \
          & ((iq == a1) | (iq == a2))
    x = (iq[inf] == a1[inf]).astype(np.int64)
    null = maxchi_perm_dist(x, N_PERM)
    obs = r["maxchi"]
    logp, meth = perm_logp(obs, null)
    r["p_perm"] = float(np.exp(logp)) if logp > -700 else 0.0
    r["log10_p_perm"] = round(logp / LN10, 4)
    r["p_method"] = meth
    r["p_bonferroni"] = min(1.0, float(np.exp(min(0.0, logp + np.log(ntrip)))))
    r["p_bonf_candidates"] = min(1.0, float(np.exp(min(0.0, logp + np.log(len(KEEP))))))

# ------------------------------------------------------- the decision rule
# MaxChi is compared with the recombination-free null of step 43.  Note that every
# candidate is scored in stage 1, so the rule applies to all of them, not only to the
# TOP_FOR_PERM taken through the permutation test.
for r in cand_rows:
    r["maxchi_threshold"] = round(NULL_THR, 3)
    r["null_fpr"] = TARGET_FPR
    r["significant"] = bool(r["maxchi"] >= NULL_THR)

sig = [r for r in cand_rows if r["significant"]]
print(f"\ndecision rule: MaxChi >= {NULL_THR:.2f}, the {100*(1-TARGET_FPR):.1f}th "
      f"percentile of the recombination-free null of step 43")
print(f"  null: {NULL_DESC}")
print(f"candidates called recombinant: {len(sig)} of {len(KEEP)} "
      f"({100*len(sig)/len(KEEP):.1f}%); "
      f"expected false calls at this threshold {TARGET_FPR*len(KEEP):.1f}")
old_rule = [r for r in take if r.get("p_bonferroni", 1.0) < 0.05]
print(f"for comparison, the superseded permutation/Bonferroni rule would now call "
      f"{len(old_rule)} (it called 136 before the tail defect was repaired)")

disc = {r["accession"] for r in
        csv.DictReader(open(os.path.join(AN, "11_strain_assignment_discordance.csv"),
                            encoding="utf-8-sig"))}
hit = {r["accession"] for r in sig}
print(f"previously reported capsid/Rep discordant genomes: {len(disc)}")
print(f"  of those, MaxChi-significant: {len(disc & hit)}/{len(disc)} "
      f"{sorted(disc & hit)}")
print(f"  discordant but NOT MaxChi-significant: {sorted(disc - hit)}")
print(f"  MaxChi-significant but not previously flagged: {len(hit - disc)}")

print("\ntop 20 supported recombinants:")
for r in sig[:20]:
    print(f"  {r['accession']} ({r['strain']:>10s}, {r['country'][:12]:12s}) "
          f"parents {r['parent1']}[{r['parent1_strain']}] x "
          f"{r['parent2']}[{r['parent2_strain']}]  "
          f"maxchi={r['maxchi']:7.1f}  bp~col {r['breakpoint_aln_col']:4d}  "
          f"log10 p_perm={r.get('log10_p_perm', float('nan'))} "
          f"[{r.get('p_method', 'not permuted')}]")

out = os.path.join(AN, "29_recombination_maxchi.csv")
flds = ["accession", "strain", "country", "parent1", "parent1_strain", "parent2",
        "parent2_strain", "informative_sites", "maxchi", "breakpoint_aln_col",
        "maxchi_threshold", "null_fpr", "significant",
        "p_perm", "log10_p_perm", "p_method", "p_bonferroni", "p_bonf_candidates"]
with open(out, "w", newline="", encoding="utf-8-sig") as fh:
    w = csv.DictWriter(fh, fieldnames=flds, extrasaction="ignore")
    w.writeheader()
    for r in cand_rows:
        w.writerow({k: r.get(k, "") for k in flds})
print(f"\nwrote {out}")
json.dump({"n_triplets": ntrip, "n_significant": len(sig),
           "significant_accessions": sorted(hit), "n_perm": N_PERM,
           "min_side": MIN_SIDE,
           "decision_rule": "MaxChi >= simulated-null quantile (step 43)",
           "maxchi_threshold": NULL_THR, "target_fpr": TARGET_FPR,
           "null_description": NULL_DESC,
           "expected_false_calls": TARGET_FPR * len(KEEP)},
          open(os.path.join(AN, "29_recombination_summary.json"), "w"), indent=1)
