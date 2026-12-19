#!/usr/bin/env python
"""Step 43: a genuinely recombination-free null for the MaxChi statistic.

Why this step exists
--------------------
Step 40 built a positive control whose "non-recombinant" sequences were real genomes
carrying extra random substitutions.  That was wrong.  A real CpCDV genome already
carries whatever mosaic structure its own history gave it, and a scatter of point
mutations does not remove it: across the 120 step-40 negatives the rank correlation
between a negative's MaxChi score and the score of the genome it was copied from is
rho = 0.92.  Those sequences are therefore not negatives at all, and the false-positive
rate and decision threshold derived from them in step 40 are artefacts.  They are
reported here only so the error is on the record; they are not used.

What this step does instead
---------------------------
Sequences are simulated down the maximum-likelihood tree of step 12 under the model
that step 12 selected by BIC, GTR+G(4)+I.  A tree has no reticulation, so sequences
evolved along it are recombination-free by construction while still carrying the real
phylogenetic structure, the real rate heterogeneity among sites and - because the
observed gap pattern is copied onto them taxon by taxon - the real pattern of indels
and missing data.  Running the step 29 candidate search unchanged over a simulated
alignment therefore yields the distribution of MaxChi that the published procedure
produces when there is no recombination to find.

Model parameters are estimated from the data, not assumed:
  * base frequencies: empirical, over all ungapped cells
  * GTR exchangeabilities: from pooled substitution counts between sister tips, which
    are the pairs separated by the least evolution and so come closest to counting
    single events
  * gamma shape and the invariant fraction: chosen on a grid so that the simulated
    alignment reproduces two summary statistics of the real one - the proportion of
    constant columns and the standard deviation of the per-column number of distinct
    observed bases

The MaxChi estimator itself is not reimplemented.  It is lifted out of
29_recombination.py by parsing that file, so the null provably exercises the published
code and cannot silently drift from it.

Outputs
-------
  43_null_maxchi.csv        one row per simulated candidate: the null MaxChi scores
  43_null_thresholds.csv    MaxChi thresholds at a range of false-positive rates
  43_null_summary.json      model parameters, calibration, and the recalled numbers
"""
import os, sys, json, csv, ast, time
from collections import defaultdict
import numpy as np
from scipy.linalg import expm
from scipy.stats import gamma as gamma_dist

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os as _os, sys as _sys  # noqa: E402
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))  # noqa: E402
from cpcdv_paths import DATA_DIR  # noqa: E402
AN = DATA_DIR

SEED = int(os.environ.get("CPCDV_NULL_SEED", 20261219))
N_REPLICATES = int(os.environ.get("CPCDV_NULL_REPS", 40))
# Set CPCDV_NULL_ALPHA / CPCDV_NULL_PINV to bypass the calibration grid.  Used by the
# sensitivity check in 43b, which asks how far the threshold moves when the amount of
# among-site rate variation is varied over the plausible range instead of being fitted.
FORCE_ALPHA = os.environ.get("CPCDV_NULL_ALPHA")
FORCE_PINV = os.environ.get("CPCDV_NULL_PINV")
OUT_TAG = os.environ.get("CPCDV_NULL_TAG", "")
rng = np.random.default_rng(SEED)
BASES = np.frombuffer(b"ACGT", dtype=np.uint8)
GAP = ord("-")

# ---------------------------------------------------------------- step 29 estimator
SRC = os.path.join(os.path.dirname(os.path.abspath(__file__)), "29_recombination.py")
_tree_ast = ast.parse(open(SRC, encoding="utf-8").read())
_ns = {"np": np}
_want = {"maxchi"}
_got = set()
for _node in _tree_ast.body:
    if (isinstance(_node, ast.Assign) and isinstance(_node.targets[0], ast.Name)
            and _node.targets[0].id in {"MIN_SIDE", "GAP"}):
        exec(compile(ast.Module([_node], []), SRC, "exec"), _ns)
    if isinstance(_node, ast.FunctionDef) and _node.name in _want:
        exec(compile(ast.Module([_node], []), SRC, "exec"), _ns)
        _got.add(_node.name)
assert _got == _want, f"could not lift {_want - _got} from step 29"
maxchi = _ns["maxchi"]
MIN_SIDE = _ns["MIN_SIDE"]
print(f"lifted maxchi() from {os.path.basename(SRC)} (MIN_SIDE={MIN_SIDE})")


# ---------------------------------------------------------------- inputs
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
KEEP = [a for a in json.load(open(os.path.join(AN, "10_analysis_set.json")))["keep"]
        if a in aln]
A = np.frombuffer(b"".join(aln[a].upper().encode() for a in KEEP),
                  dtype=np.uint8).reshape(len(KEEP), -1)
NT, NC = A.shape
idx = {a: i for i, a in enumerate(KEEP)}
print(f"real alignment: {NT} genomes x {NC} columns")

sass = {r["accession"]: r["strain_final"] for r in
        csv.DictReader(open(os.path.join(AN, "06_strain_assignment.csv"),
                            encoding="utf-8-sig"))}
by_strain = defaultdict(list)
for a in KEEP:
    by_strain[sass.get(a, "unassigned")].append(a)
REPS = [sorted(v)[0] for s, v in sorted(by_strain.items()) if s != "unassigned"]
print(f"strain representatives (same accessions as step 29): {len(REPS)}")


# ---------------------------------------------------------------- newick
class Node:
    __slots__ = ("name", "length", "children")

    def __init__(self):
        self.name, self.length, self.children = None, 0.0, []


def parse_newick(s):
    s = s.strip().rstrip(";")
    pos = [0]

    def node():
        nd = Node()
        if s[pos[0]] == "(":
            pos[0] += 1
            while True:
                nd.children.append(node())
                if s[pos[0]] == ",":
                    pos[0] += 1
                    continue
                if s[pos[0]] == ")":
                    pos[0] += 1
                    break
        start = pos[0]
        while pos[0] < len(s) and s[pos[0]] not in "(),:":
            pos[0] += 1
        label = s[start:pos[0]].strip().strip("'\"")
        if label and not nd.children:
            nd.name = label
        if pos[0] < len(s) and s[pos[0]] == ":":
            pos[0] += 1
            st = pos[0]
            while pos[0] < len(s) and (s[pos[0]].isdigit() or s[pos[0]] in ".eE+-"):
                pos[0] += 1
            nd.length = float(s[st:pos[0]])
        return nd

    return node()


root = parse_newick(open(os.path.join(AN, "12_ml_tree.newick")).read())
tips = []


def walk(nd):
    if not nd.children:
        tips.append(nd.name)
    for c in nd.children:
        walk(c)


walk(root)
missing = [t for t in tips if t not in idx]
print(f"tree tips: {len(tips)}; tips absent from the alignment: {len(missing)}")
assert not missing, missing[:5]
TREE_TIPS = tips

# sister tips, for the exchangeability counts
sisters = []


def find_sisters(nd):
    leaves = [c for c in nd.children if not c.children]
    if len(leaves) >= 2:
        sisters.append((leaves[0].name, leaves[1].name))
    for c in nd.children:
        find_sisters(c)


find_sisters(root)
print(f"sister tip pairs used for substitution counts: {len(sisters)}")

# ---------------------------------------------------------------- model estimation
code = np.full(256, -1, dtype=np.int8)
for i, b in enumerate(b"ACGT"):
    code[b] = i
Acode = code[A]

pi = np.array([(Acode == i).sum() for i in range(4)], dtype=float)
pi /= pi.sum()
print("empirical base frequencies  A %.4f  C %.4f  G %.4f  T %.4f" % tuple(pi))

cnt = np.zeros((4, 4))
for a, b in sisters:
    x, y = Acode[idx[a]], Acode[idx[b]]
    ok = (x >= 0) & (y >= 0) & (x != y)
    np.add.at(cnt, (x[ok], y[ok]), 1.0)
cnt = cnt + cnt.T
# GTR exchangeability r_ij ~ c_ij / (pi_i pi_j)
R = np.zeros((4, 4))
for i in range(4):
    for j in range(4):
        if i != j:
            R[i, j] = cnt[i, j] / (pi[i] * pi[j])
R /= R[1, 3]            # scale so C<->T = 1
print("GTR exchangeabilities (AC AG AT CG CT GT): "
      + " ".join("%.3f" % R[i, j] for i, j in
                 [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]))


def build_Q(R, pi):
    Q = R * pi[None, :]
    np.fill_diagonal(Q, 0.0)
    np.fill_diagonal(Q, -Q.sum(axis=1))
    mu = -float((pi * np.diag(Q)).sum())
    return Q / mu


Q = build_Q(R, pi)

# real-alignment summary statistics that the rate model must reproduce
GAPMASK = (A == GAP) | (Acode < 0)


def col_stats(codes, gapmask):
    nstates = np.zeros(codes.shape[1], dtype=np.int32)
    for i in range(4):
        nstates += ((codes == i) & ~gapmask).any(axis=0)
    const = float((nstates <= 1).mean())
    return const, float(nstates.std())


REAL_CONST, REAL_SD = col_stats(Acode, GAPMASK)
print("real alignment: constant columns %.4f, sd of states per column %.4f"
      % (REAL_CONST, REAL_SD))

# branch list in post-order, with a parent index
edges, order, nodeid = [], [], {}


def index_tree(nd, parent):
    me = len(nodeid)
    nodeid[id(nd)] = me
    order.append(nd)
    edges.append((me, parent, nd.length))
    for c in nd.children:
        index_tree(c, me)


index_tree(root, -1)
NNODES = len(order)
TIPROW = {nd.name: nodeid[id(nd)] for nd in order if not nd.children}


def simulate(alpha, pinv, gen):
    """simulate one alignment of NC columns down the tree; returns code matrix"""
    ncat = 4
    q = (np.arange(ncat) + 0.5) / ncat
    rates = gamma_dist.ppf(q, alpha, scale=1.0 / alpha)
    rates = rates / rates.mean()
    cat = gen.integers(0, ncat, size=NC)
    inv = gen.random(NC) < pinv
    cat[inv] = -1
    P = {}
    for ci in range(ncat):
        for (me, par, bl) in edges:
            if par < 0:
                continue
            P[(ci, me)] = expm(Q * bl * rates[ci])
    states = np.zeros((NNODES, NC), dtype=np.int8)
    states[0] = gen.choice(4, size=NC, p=pi)
    for (me, par, bl) in edges:
        if par < 0:
            continue
        up = states[par]
        new = up.copy()
        for ci in range(ncat):
            sel = np.flatnonzero(cat == ci)
            if sel.size == 0:
                continue
            Pm = P[(ci, me)]
            u = gen.random(sel.size)
            cum = np.cumsum(Pm[up[sel]], axis=1)
            new[sel] = (u[:, None] > cum).sum(axis=1).clip(0, 3)
        states[me] = new          # invariant sites (cat == -1) stay as the parent's
    out = np.zeros((NT, NC), dtype=np.int8)
    for a in KEEP:
        out[idx[a]] = states[TIPROW[a]]
    return out


# grid search on (alpha, pinv)
if FORCE_ALPHA is not None:
    ALPHA, PINV = float(FORCE_ALPHA), float(FORCE_PINV)
    g = np.random.default_rng(SEED + 7)
    GOT_CONST, GOT_SD = col_stats(simulate(ALPHA, PINV, g), GAPMASK)
    print("\nrate heterogeneity forced: alpha %.2f, pinv %.2f "
          "(constant %.4f vs %.4f, sd %.4f vs %.4f)"
          % (ALPHA, PINV, GOT_CONST, REAL_CONST, GOT_SD, REAL_SD))
    best = "forced"
print("\ncalibrating rate heterogeneity against the real alignment ...")
best = None if best is None else best
for alpha in (() if FORCE_ALPHA is not None else
              (0.30, 0.50, 0.80, 1.20, 1.80, 2.50, 4.00, 8.00)):
    for pinv in (0.1, 0.2, 0.3, 0.4, 0.5, 0.6):
        g = np.random.default_rng(SEED + 7)
        sim = simulate(alpha, pinv, g)
        c, sd = col_stats(sim, GAPMASK)
        loss = ((c - REAL_CONST) / REAL_CONST) ** 2 + ((sd - REAL_SD) / REAL_SD) ** 2
        if best is None or loss < best[0]:
            best = (loss, alpha, pinv, c, sd)
        print("   alpha %.2f pinv %.1f -> const %.4f sd %.4f  loss %.5f"
              % (alpha, pinv, c, sd, loss))
if best is not None and best != "forced":
    _, ALPHA, PINV, GOT_CONST, GOT_SD = best
print("chosen: alpha %.2f, pinv %.1f (constant %.4f vs %.4f, sd %.4f vs %.4f)"
      % (ALPHA, PINV, GOT_CONST, REAL_CONST, GOT_SD, REAL_SD))


# ---------------------------------------------------------------- null search
def pid_matrix(codes, gapmask):
    """pairwise identity, pairwise deletion, as a percentage"""
    valid = (~gapmask).astype(np.float32)
    same = np.zeros((NT, NT), dtype=np.float32)
    nval = valid @ valid.T
    for i in range(4):
        m = ((codes == i) & ~gapmask).astype(np.float32)
        same += m @ m.T
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(nval > 0, 100.0 * same / nval, 0.0)


def null_scores(sim, gapmask, tag):
    """run the step 29 candidate search over a simulated alignment"""
    S = np.where(gapmask, GAP, BASES[np.clip(sim, 0, 3)]).astype(np.uint8)
    PWs = pid_matrix(sim, gapmask)
    rows, ntrip = [], 0
    for q in KEEP:
        iq = S[idx[q]]
        nn = sorted(((PWs[idx[q], idx[b]], b) for b in KEEP if b != q),
                    reverse=True)[:10]
        parents = sorted({b for _, b in nn} | set(REPS) - {q})
        bestq = None
        for i1 in range(len(parents)):
            for i2 in range(i1 + 1, len(parents)):
                a1, a2 = S[idx[parents[i1]]], S[idx[parents[i2]]]
                inf = ((a1 != a2) & (a1 != GAP) & (a2 != GAP) & (iq != GAP)
                       & ((iq == a1) | (iq == a2)))
                n = int(inf.sum())
                if n < 2 * MIN_SIDE:
                    continue
                ntrip += 1
                x = (iq[inf] == a1[inf]).astype(np.int64)
                if x.sum() == 0 or x.sum() == n:
                    continue
                chi, kk = maxchi(x)
                if bestq is None or chi > bestq[0]:
                    bestq = (chi, parents[i1], parents[i2], n)
        if bestq:
            rows.append(dict(replicate=tag, accession=q, maxchi=round(bestq[0], 3),
                             parent1=bestq[1], parent2=bestq[2],
                             informative_sites=bestq[3]))
    return rows, ntrip


all_rows, trip_counts = [], []
for rep in range(N_REPLICATES):
    t0 = time.time()
    g = np.random.default_rng(SEED + 1000 * (rep + 1))
    sim = simulate(ALPHA, PINV, g)
    rows, ntrip = null_scores(sim, GAPMASK, rep + 1)
    all_rows += rows
    trip_counts.append(ntrip)
    v = np.array([r["maxchi"] for r in rows])
    print("replicate %d: %d candidates, %d triplets, median maxchi %.1f, max %.1f "
          "(%.0fs)" % (rep + 1, len(rows), ntrip, np.median(v), v.max(),
                       time.time() - t0))

null = np.array([r["maxchi"] for r in all_rows])
print("\nnull distribution: n=%d  median %.1f  95th %.1f  99th %.1f  max %.1f"
      % (null.size, np.median(null), np.quantile(null, .95),
         np.quantile(null, .99), null.max()))

pub = list(csv.DictReader(open(os.path.join(AN, "29_recombination_maxchi.csv"),
                               encoding="utf-8-sig")))
obs = np.array([float(r["maxchi"]) for r in pub])
print("observed 267 candidates: median %.1f  95th %.1f  max %.1f"
      % (np.median(obs), np.quantile(obs, .95), obs.max()))

thr_rows = []
for fpr in (0.10, 0.05, 0.01, 0.005, 0.001):
    t = float(np.quantile(null, 1 - fpr))
    called = int((obs >= t).sum())
    thr_rows.append(dict(target_fpr=fpr, maxchi_threshold=round(t, 3),
                         null_exceeding=int((null >= t).sum()),
                         null_n=int(null.size),
                         genomes_called=called,
                         pct_called=round(100.0 * called / obs.size, 1)))
    print("  FPR %5.2f%% -> maxchi >= %7.2f  ->  %3d/267 genomes (%.1f%%)"
          % (100 * fpr, t, called, 100.0 * called / obs.size))

with open(os.path.join(AN, "43_null%s_maxchi.csv"%OUT_TAG), "w", newline="",
          encoding="utf-8-sig") as fh:
    w = csv.DictWriter(fh, fieldnames=["replicate", "accession", "maxchi",
                                       "parent1", "parent2", "informative_sites"])
    w.writeheader()
    w.writerows(all_rows)
with open(os.path.join(AN, "43_null%s_thresholds.csv"%OUT_TAG), "w", newline="",
          encoding="utf-8-sig") as fh:
    w = csv.DictWriter(fh, fieldnames=list(thr_rows[0]))
    w.writeheader()
    w.writerows(thr_rows)
json.dump({"seed": SEED, "replicates": N_REPLICATES,
           "model": "GTR+G(4)+I, selected by BIC in step 12",
           "pi": pi.tolist(),
           "exchangeabilities_ACAGATCGCTGT":
               [float(R[i, j]) for i, j in
                [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]],
           "gamma_alpha": ALPHA, "p_invariant": PINV,
           "real_constant_fraction": REAL_CONST, "sim_constant_fraction": GOT_CONST,
           "real_sd_states": REAL_SD, "sim_sd_states": GOT_SD,
           "triplets_per_replicate": trip_counts,
           "null_n": int(null.size),
           "null_median": float(np.median(null)),
           "null_q95": float(np.quantile(null, .95)),
           "null_q99": float(np.quantile(null, .99)),
           "null_max": float(null.max()),
           "thresholds": thr_rows},
          open(os.path.join(AN, "43_null%s_summary.json"%OUT_TAG), "w"), indent=1)
print("\nwrote 43_null_maxchi.csv, 43_null_thresholds.csv, 43_null_summary.json")
