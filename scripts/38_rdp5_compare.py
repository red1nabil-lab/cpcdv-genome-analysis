#!/usr/bin/env python
"""Step 38: compare the step 29 maximum chi-square calls with an RDP5 run.

    python 38_rdp5_compare.py full      the 267-genome alignment (primary)
    python 38_rdp5_compare.py subset    the 47-genome subset from step 37

Reads the event table exported from RDP5, and compares it with step 29's calls on the
same alignment.  Reports three things separately, because they are three different
questions:

  detection  - does RDP5 flag the same genomes as carrying recombination signal
  breakpoint - how far apart are the inferred breakpoints, in alignment columns
  parents    - does RDP5 pick the same donor pair

Maximum chi-square tests a triplet for mosaic structure and does not establish which of
the three sequences acquired it, so a genome step 29 nominates as a candidate may be
named by RDP5 as a parent of the same event.  Those cases are counted separately from
genuine absences.

Breakpoint distances are circular: the alignment is an origin-normalised circular
genome, so column 1 and column 2829 are adjacent.
"""
import os, sys, csv, re, json

sys.stdout.reconfigure(encoding="utf-8")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cpcdv_paths import DATA_DIR  # noqa: E402
AN = DATA_DIR

ALN_LEN = 2829
METHODS = ["RDP", "GENECONV", "Bootscan", "Maxchi", "Chimaera", "SiSscan",
           "PhylPro", "LARD", "3Seq"]
MODE = (sys.argv[1] if len(sys.argv) > 1 else "full").lower()
CFG = {
    "full":   ("39_rdp5_full267_events.csv", "39_rdp5_full267_comparison.csv",
               "all 267 genomes", "39_rdp5_full267_recidtests.csv"),
    "subset": ("38_rdp5_subset_events.csv", "38_rdp5_comparison.csv",
               "the 47-genome subset", "38_rdp5_subset_recidtests.csv"),
}
assert MODE in CFG, "mode must be 'full' or 'subset'"
EVENTS_FILE, OUT_FILE, LABEL, RECID_FILE = CFG[MODE]


def acc(cell):
    """Accession from an RDP5 sequence cell, with its annotation stripped."""
    s = (cell or "").strip()
    if not s:
        return None, False
    unknown = s.lower().startswith("unknown")
    m = re.search(r"\(([^)]*)\)", s)
    if m:
        s = m.group(1)
    s = s.lstrip("^~*$").strip()
    s = re.sub(r"\[[A-Z]\]$", "", s).strip()
    return (s.split("_")[0] or None), unknown


def col(cell):
    d = re.sub(r"[^0-9]", "", cell or "")
    return int(d) if d else None


def circdist(a, b):
    d = abs(a - b) % ALN_LEN
    return min(d, ALN_LEN - d)


def median(v):
    v = sorted(v)
    if not v:
        return float("nan")
    return v[len(v) // 2] if len(v) % 2 else (v[len(v) // 2 - 1] + v[len(v) // 2]) / 2


# ---- parse the RDP5 event table -------------------------------------------
path = os.path.join(AN, EVENTS_FILE)
lines = open(path, encoding="utf-8-sig").read().splitlines()
start = next(i for i, l in enumerate(lines)
             if l.lstrip().startswith("Recombination Event Number"))
events, caret, tilde = {}, {}, {}
for row in csv.reader(lines[start + 1:]):
    if not row or not row[0].strip().isdigit():
        continue
    n = int(row[0].strip())
    e = events.setdefault(n, {"begin": None, "end": None, "rec": set(),
                              "minor": set(), "major": set(), "unknown": set(),
                              "p": {}})
    if e["begin"] is None and len(row) > 3:
        e["begin"], e["end"] = col(row[2]), col(row[3])
    if len(row) > 8 and row[1].strip():
        caret[n] = "^" in row[8]
        # the ~ flag is attached to the "Number In .RDP File" column, not to
        # the sequential event number, and the two numberings differ.
        tilde[n] = "~" in row[1]
    for idx, key in ((8, "rec"), (9, "minor"), (10, "major")):
        if len(row) > idx:
            a, unk = acc(row[idx])
            if a:
                (e["unknown"] if unk else e[key]).add(a)
    for j, m in enumerate(METHODS):
        k = 11 + j
        if len(row) > k and row[k].strip() and m not in e["p"]:
            v = row[k].strip()
            e["p"][m] = None if v.upper() == "NS" else float(v)

print("=== RDP5 run on %s ===" % LABEL)
print("  events                        : %d" % len(events))
print("  distinct recombinant genomes  : %d"
      % len({a for e in events.values() for a in e["rec"]}))
print("  events with MaxChi support    : %d"
      % sum(1 for e in events.values() if e["p"].get("Maxchi")))
print("  events flagged ^ (recombinant may be misidentified): %d"
      % sum(1 for v in caret.values() if v))
print("  events flagged ~ (may not be recombination)        : %d"
      % sum(1 for v in tilde.values() if v))
print()

# ---- step 29 calls ---------------------------------------------------------
mine = {r["accession"]: r for r in csv.DictReader(
    open(os.path.join(AN, "37_rdp5_expected_calls.csv"), encoding="utf-8-sig"))}
if MODE == "full":
    scope = list(mine)
else:
    scope = [a for a, r in mine.items() if r["role"] != "not_in_subset"]

rows = []
for a in scope:
    r = mine[a]
    ev = [n for n, e in events.items() if a in e["rec"]]
    ev_mc = [n for n in ev if events[n]["p"].get("Maxchi")]
    pev = [n for n, e in events.items()
           if a in (e["minor"] | e["major"] | e["unknown"])]
    bp = col(r["breakpoint_aln_col"])
    dists = sorted((circdist(bp, b), n, b) for n in ev
                   for b in (events[n]["begin"], events[n]["end"])
                   if b is not None and bp is not None)
    par = {r["parent1"], r["parent2"]}
    shared = set()
    for n in ev:
        e = events[n]
        shared |= par & (e["minor"] | e["major"] | e["unknown"])
    rows.append({
        "accession": a, "role": r["role"], "strain": r["strain"],
        "mine_significant": r["significant"], "mine_maxchi": r["mine_maxchi"]
        if "mine_maxchi" in r else r["maxchi"],
        "mine_breakpoint_col": r["breakpoint_aln_col"],
        "mine_parent1": r["parent1"], "mine_parent2": r["parent2"],
        "rdp5_recombinant_in_events": ";".join(str(n) for n in sorted(ev)),
        "rdp5_parent_in_events": ";".join(str(n) for n in sorted(pev)),
        "rdp5_recombinant": bool(ev),
        "rdp5_maxchi_support": bool(ev_mc),
        "rdp5_any_role": bool(ev or pev),
        "rdp5_nearest_breakpoint_col": dists[0][2] if dists else "",
        "breakpoint_distance_cols": dists[0][0] if dists else "",
        "parents_shared_with_rdp5": len(shared),
        "shared_parent_accessions": ";".join(sorted(shared)),
    })

with open(os.path.join(AN, OUT_FILE), "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    for x in sorted(rows, key=lambda x: -float(x["mine_maxchi"])):
        w.writerow(x)

sig = [x for x in rows if x["mine_significant"] == "True"]
non = [x for x in rows if x["mine_significant"] != "True"]
A = sum(1 for x in sig if x["rdp5_recombinant"])
C = len(sig) - A
D = sum(1 for x in non if x["rdp5_recombinant"])
E = len(non) - D


def fisher(a, b, c, d):
    from math import comb
    tot, r1, r2, c1 = a + b + c + d, a + b, c + d, a + c

    def pt(x):
        return comb(r1, x) * comb(r2, c1 - x) / comb(tot, c1)
    p0 = pt(a)
    return sum(pt(x) for x in range(max(0, c1 - r2), min(r1, c1) + 1)
               if pt(x) <= p0 + 1e-12)


print("=== detection agreement ===")
print("                          RDP5 recombinant   not")
print("  step 29 significant  %10d %9d   (n=%d)" % (A, C, len(sig)))
print("  step 29 not signif.  %10d %9d   (n=%d)" % (D, E, len(non)))
print("  Fisher exact, two-sided: p = %.4g" % fisher(A, C, D, E))
print("  with MaxChi support specifically: %d/%d significant, %d/%d not"
      % (sum(1 for x in sig if x["rdp5_maxchi_support"]), len(sig),
         sum(1 for x in non if x["rdp5_maxchi_support"]), len(non)))

print("\n=== the step 29 calls RDP5 does not call recombinant ===")
miss = [x for x in sig if not x["rdp5_recombinant"]]
aspar = [x for x in miss if x["rdp5_parent_in_events"]]
print("  %d of %d significant calls are not RDP5 recombinants" % (len(miss), len(sig)))
print("    named by RDP5 as a PARENT of an event instead: %d" % len(aspar))
print("    absent from the RDP5 table entirely          : %d" % (len(miss) - len(aspar)))
print("  subset/scope members absent from the table altogether: %d"
      % sum(1 for x in rows if not x["rdp5_any_role"]))

print("\n=== breakpoint agreement (genomes called by both) ===")
d = [x["breakpoint_distance_cols"] for x in rows
     if x["mine_significant"] == "True" and x["breakpoint_distance_cols"] != ""]
if d:
    print("  n = %d   median %.0f cols   min %d   max %d"
          % (len(d), median(d), min(d), max(d)))
    for thr in (10, 25, 50, 100, 200):
        print("    within %3d columns: %3d/%d (%.0f%%)"
              % (thr, sum(1 for x in d if x <= thr), len(d),
                 100.0 * sum(1 for x in d if x <= thr) / len(d)))

print("\n=== parent agreement (genomes called by both) ===")
sel = [x for x in rows if x["mine_significant"] == "True" and x["rdp5_recombinant"]]
for k in (2, 1, 0):
    print("  %d of 2 step 29 parents also named by RDP5: %3d/%d"
          % (k, sum(1 for x in sel if x["parents_shared_with_rdp5"] == k), len(sel)))

# ---- how firmly RDP5 holds the direction of each event -------------------
# RDP5's recombinant-identification suite scores every sequence of a tested triplet.
# The margin between the designated recombinant and the best-scoring parent says how
# confident RDP5 is that the event runs the way it reports.
rid_path = os.path.join(AN, RECID_FILE)
if os.path.exists(rid_path):
    rid = {}
    for r in csv.DictReader(open(rid_path, encoding="utf-8-sig")):
        rid.setdefault(int(r["Event#"].strip()), {})[r["Designation"].strip()] = \
            float(r[" ConsensusConsensus"])
    rdpnum = {}
    for row in csv.reader(lines[start + 1:]):
        if row and row[0].strip().isdigit() and len(row) > 8 and row[1].strip():
            rdpnum[int(row[0].strip())] = int(re.sub(r"[^0-9]", "", row[1]))
    flag = {rdpnum[n]: caret.get(n) for n in rdpnum if n in caret}
    marg = {}
    for n, e in rid.items():
        if "Recombinant" in e:
            par = [v for k, v in e.items() if "Parent" in k]
            if par:
                marg[n] = e["Recombinant"] - max(par)
    fl = [v for n, v in marg.items() if flag.get(n)]
    un = [v for n, v in marg.items() if flag.get(n) is False]
    print("\n=== how firmly RDP5 holds the direction of its own events ===")
    print("  consensus-score margin of the recombinant over the best parent")
    if fl:
        print("    events flagged ^  : n=%2d  median %5.1f  min %4.1f"
              % (len(fl), median(fl), min(fl)))
    if un:
        print("    events not flagged: n=%2d  median %5.1f  min %4.1f"
              % (len(un), median(un), min(un)))
    print("    events whose direction is near a coin flip (margin < 2.0): %d of %d"
          % (sum(1 for v in marg.values() if v < 2.0), len(marg)))

# ---- regional distribution of breakpoints --------------------------------
# This is the comparison that bears on the manuscript's breakpoint-density claim,
# which is an aggregate statement and does not depend on per-genome labelling.
REGIONS = [("LIR (5' portion)", 0, 181), ("V1 / movement protein", 181, 507),
           ("V1-V2 spacer", 507, 519), ("V2 / capsid protein", 519, 1264),
           ("SIR", 1264, 1437), ("Rep exon 1", 1437, 1859),
           ("Rep intron", 1859, 1945), ("Rep exon 2", 1945, 2632),
           ("LIR (3' portion)", 2632, 2829)]
bps, evbounds = [], []
for row in csv.reader(lines[start + 1:]):
    if (row and row[0].strip().isdigit() and len(row) > 3 and row[1].strip()):
        b, e = col(row[2]), col(row[3])
        evbounds.append((int(row[0].strip()), b, e))
        bps += [x for x in (b, e) if x is not None]

print("\n=== regional distribution of RDP5 breakpoints ===")
print("  %-22s %6s %7s %9s" % ("region", "width", "n", "per kb"))
for name, a, b in REGIONS:
    n = sum(1 for x in bps if a <= x < b)
    print("  %-22s %6d %7d %9.1f" % (name, b - a, n, 1000.0 * n / (b - a)))
print("  %-22s %6d %7d %9.1f" % ("TOTAL", ALN_LEN, len(bps),
                                 1000.0 * len(bps) / ALN_LEN))
lo, hi, wid = 1264, 1859, 595
nin = sum(1 for x in bps if lo <= x < hi)
one = sum(1 for _, b, e in evbounds
          if (b is not None and lo <= b < hi) or (e is not None and lo <= e < hi))
exp = 1 - (1 - wid / float(ALN_LEN)) ** 2
print("  SIR + Rep exon 1 is %d nt, %.0f%% of the alignment" % (wid, 100.0 * wid / ALN_LEN))
print("    RDP5 breakpoints falling there        : %d/%d = %.0f%%"
      % (nin, len(bps), 100.0 * nin / len(bps)))
print("    RDP5 events with >=1 boundary there   : %d/%d = %.0f%%"
      % (one, len(evbounds), 100.0 * one / len(evbounds)))
print("    expected if boundaries fell at random : %.0f%%" % (100 * exp))
# step 29's own regional counts, read from step 37 rather than written out by hand, so
# this comparison cannot drift from the table it is being compared with
_s37 = json.load(open(os.path.join(AN, "37_breakpoint_independence.json"),
                      encoding="utf-8"))
_HOT = ("SIR", "Rep exon 1")
S29_BP_IN = sum(_s37["per_genome_region"].get(k, 0) for k in _HOT)
S29_BP_TOT = sum(_s37["per_genome_region"].values())
S29_EV_IN = sum(_s37["per_event_region"].get(k, 0) for k in _HOT)
S29_EV_TOT = sum(_s37["per_event_region"].values())
print("    step 29, per-genome breakpoints (Table 5): %d/%d = %.0f%%"
      % (S29_BP_IN, S29_BP_TOT, 100.0 * S29_BP_IN / S29_BP_TOT))
print("    step 29, distinct events (Table 5)       : %d/%d = %.0f%%"
      % (S29_EV_IN, S29_EV_TOT, 100.0 * S29_EV_IN / S29_EV_TOT))

print("\nwrote %s" % OUT_FILE)
