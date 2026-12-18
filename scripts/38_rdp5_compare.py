#!/usr/bin/env python
"""Step 38: compare the step 29 maximum chi-square calls with an RDP5 run.

Reads the event table exported from RDP5 after running the 47-sequence subset written
by step 37, and compares it with step 29's own calls on the same alignment.  Reports
three things separately, because they are three different questions:

  detection  - does RDP5 flag the same genomes as recombinant
  breakpoint - how far apart are the inferred breakpoints, in alignment columns
  parents    - does RDP5 pick the same donor pair

Breakpoint distances are circular: the alignment is an origin-normalised circular
genome, so column 1 and column 2829 are adjacent.
"""
import os, sys, csv, re

sys.stdout.reconfigure(encoding="utf-8")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cpcdv_paths import DATA_DIR  # noqa: E402
AN = DATA_DIR

ALN_LEN = 2829
METHODS = ["RDP", "GENECONV", "Bootscan", "Maxchi", "Chimaera", "SiSscan",
           "PhylPro", "LARD", "3Seq"]


def acc(cell):
    """Accession from an RDP5 sequence cell, with its annotation stripped."""
    s = cell.strip()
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


# ---- parse the RDP5 event table -------------------------------------------
path = os.path.join(AN, "38_rdp5_subset_events.csv")
lines = open(path, encoding="utf-8-sig").read().splitlines()
start = next(i for i, l in enumerate(lines)
             if l.lstrip().startswith("Recombination Event Number"))
events = {}
for row in csv.reader(lines[start + 1:]):
    if not row or not row[0].strip().isdigit():
        continue
    n = int(row[0].strip())
    e = events.setdefault(n, {"begin": None, "end": None, "rec": set(),
                              "minor": set(), "major": set(), "unknown": set(),
                              "p": {}})
    if e["begin"] is None and len(row) > 3:
        e["begin"], e["end"] = col(row[2]), col(row[3])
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

print("RDP5 events parsed            : %d" % len(events))
print("distinct recombinant genomes  : %d"
      % len({a for e in events.values() for a in e["rec"]}))
print("events with MaxChi support    : %d"
      % sum(1 for e in events.values() if e["p"].get("Maxchi")))
print()

# ---- step 29 calls ---------------------------------------------------------
mine = {r["accession"]: r for r in csv.DictReader(
    open(os.path.join(AN, "37_rdp5_expected_calls.csv"), encoding="utf-8-sig"))}
seeds = [a for a, r in mine.items() if r["role"].startswith("seed")]
subset = [a for a, r in mine.items() if r["role"] != "not_in_subset"]

rows = []
for a in subset:
    r = mine[a]
    ev = [n for n, e in events.items() if a in e["rec"]]
    ev_mc = [n for n in ev if events[n]["p"].get("Maxchi")]
    bp = col(r["breakpoint_aln_col"])
    dists = []
    for n in ev:
        e = events[n]
        for b in (e["begin"], e["end"]):
            if b is not None and bp is not None:
                dists.append((circdist(bp, b), n, b))
    dists.sort()
    par = {r["parent1"], r["parent2"]}
    shared = set()
    for n in ev:
        e = events[n]
        shared |= par & (e["minor"] | e["major"] | e["unknown"])
    rows.append({
        "accession": a, "role": r["role"], "strain": r["strain"],
        "mine_significant": r["significant"],
        "mine_maxchi": r["maxchi"], "mine_breakpoint_col": r["breakpoint_aln_col"],
        "mine_parent1": r["parent1"], "mine_parent2": r["parent2"],
        "rdp5_events": ";".join(str(n) for n in sorted(ev)),
        "rdp5_recombinant": bool(ev),
        "rdp5_maxchi_support": bool(ev_mc),
        "rdp5_nearest_breakpoint_col": dists[0][2] if dists else "",
        "breakpoint_distance_cols": dists[0][0] if dists else "",
        "rdp5_parent_in_events": ";".join(
            str(n) for n, e in sorted(events.items())
            if a in (e["minor"] | e["major"] | e["unknown"])),
        "parents_shared_with_rdp5": len(shared),
        "shared_parent_accessions": ";".join(sorted(shared)),
    })

out = os.path.join(AN, "38_rdp5_comparison.csv")
with open(out, "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    for x in sorted(rows, key=lambda x: (x["role"], -float(x["mine_maxchi"]))):
        w.writerow(x)


def tally(role):
    sel = [x for x in rows if x["role"] == role]
    det = [x for x in sel if x["rdp5_recombinant"]]
    mc = [x for x in sel if x["rdp5_maxchi_support"]]
    return sel, det, mc


print("=== detection agreement (the 25 seed candidates) ===")
for role, label in (("seed_significant", "step 29 significant  (n=15)"),
                    ("seed_nonsignificant", "step 29 not significant (n=10)")):
    sel, det, mc = tally(role)
    print("  %-32s RDP5 recombinant %2d/%2d   with MaxChi support %2d/%2d"
          % (label, len(det), len(sel), len(mc), len(sel)))
sel, det, mc = tally("parent_only")
print("  %-32s RDP5 recombinant %2d/%2d   with MaxChi support %2d/%2d"
      % ("parent-only members (n=22)", len(det), len(sel), len(mc), len(sel)))

print("\n=== breakpoint agreement (seeds RDP5 also calls recombinant) ===")
d = sorted(x["breakpoint_distance_cols"] for x in rows
           if x["role"].startswith("seed") and x["breakpoint_distance_cols"] != "")
if d:
    med = d[len(d) // 2] if len(d) % 2 else (d[len(d) // 2 - 1] + d[len(d) // 2]) / 2
    print("  n = %d   median %.0f cols   min %d   max %d" % (len(d), med, d[0], d[-1]))
    for thr in (10, 25, 50, 100, 200):
        print("    within %3d columns: %2d/%2d" % (thr, sum(1 for x in d if x <= thr), len(d)))

print("\n=== where the four unmatched significant seeds do appear ===")
for x in rows:
    if x["role"] == "seed_significant" and not x["rdp5_recombinant"]:
        print("  %-10s strain %-4s MaxChi %8s   named by RDP5 as a PARENT in events %s"
              % (x["accession"], x["strain"], x["mine_maxchi"],
                 x["rdp5_parent_in_events"] or "none"))
nowhere = [x["accession"] for x in rows
           if not x["rdp5_recombinant"] and not x["rdp5_parent_in_events"]]
print("  subset members absent from the RDP5 table entirely: %d" % len(nowhere))
caret = sum(1 for l in open(path, encoding="utf-8-sig") if ",^" in l)
tilde = sum(1 for l in open(path, encoding="utf-8-sig")
            if re.search(r",\s*\d+~,", l))
print("  RDP5 events whose recombinant may be misidentified (^ flag): %d" % caret)
print("  RDP5 events flagged as possibly non-recombinant (~ flag)  : %d" % tilde)

# ---- RDP5's own confidence in the direction of each event ----------------
# RDP5's recombinant-identification suite scores each sequence of a tested triplet;
# the margin between the designated recombinant and the best-scoring parent is how
# firmly RDP5 holds that the event runs in the direction it reports.
rid_path = os.path.join(AN, "38_rdp5_subset_recidtests.csv")
if os.path.exists(rid_path):
    rid = {}
    for r in csv.DictReader(open(rid_path, encoding="utf-8-sig")):
        n = int(r["Event#"].strip())
        rid.setdefault(n, {})[r["Designation"].strip()] = (
            r["Sequence"].strip().split("_")[0], float(r[" ConsensusConsensus"]))
    # the table's event numbers differ from the .RDP file numbers RecIDTests uses
    rdpnum, caret = {}, {}
    for row in csv.reader(lines[start + 1:]):
        if row and row[0].strip().isdigit() and len(row) > 8 and row[1].strip():
            k = int(re.sub(r"[^0-9]", "", row[1]))
            rdpnum[int(row[0].strip())] = k
            caret[k] = "^" in row[8]
    margins = {}
    for n, e in rid.items():
        if "Recombinant" not in e:
            continue
        par = [v for k, v in e.items() if "Parent" in k]
        if par:
            margins[n] = e["Recombinant"][1] - max(p[1] for p in par)
    fl = sorted(m for n, m in margins.items() if caret.get(n))
    un = sorted(m for n, m in margins.items() if caret.get(n) is False)

    def med(v):
        return v[len(v) // 2] if len(v) % 2 else (v[len(v) // 2 - 1] + v[len(v) // 2]) / 2

    print("\n=== RDP5's confidence in the DIRECTION of each event ===")
    print("  consensus-score margin, recombinant over best parent:")
    print("    events flagged ^ : n=%d  median %.1f  min %.1f" % (len(fl), med(fl), fl[0]))
    print("    events not flagged: n=%d  median %.1f  min %.1f" % (len(un), med(un), un[0]))
    print("  direction of the events in which the four unmatched seeds are parents:")
    for x in rows:
        if x["role"] == "seed_significant" and not x["rdp5_recombinant"]:
            det = []
            for t in x["rdp5_parent_in_events"].split(";"):
                if t:
                    k = rdpnum.get(int(t))
                    det.append("ev%s margin %.1f%s" % (t, margins.get(k, float("nan")),
                                                      " (^)" if caret.get(k) else ""))
            print("    %-10s %s" % (x["accession"], "; ".join(det)))

print("\n=== parent agreement (seeds RDP5 also calls recombinant) ===")
sel = [x for x in rows if x["role"].startswith("seed") and x["rdp5_recombinant"]]
for k in (2, 1, 0):
    print("  %d of 2 step 29 parents also named by RDP5: %2d/%2d"
          % (k, sum(1 for x in sel if x["parents_shared_with_rdp5"] == k), len(sel)))

print("\nwrote %s" % os.path.basename(out))
