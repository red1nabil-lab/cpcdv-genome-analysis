#!/usr/bin/env python
"""Step 42: score RDP5 against the step 40/41 ground truth.

    python 42_rdp5_poscontrol_score.py <rdp5_event_table.csv>

Both programs are scored on the same 190-sequence alignment, against breakpoints
neither of them has seen, so for the first time the two implementations are
comparable on data where the answer is known.  Reports, for each program:
detection rate on the 40 simulated recombinants, false positive rate on the 40
matched non-recombinants, breakpoint error against the imposed breakpoint, and
recovery of the true parents.
"""
import os, sys, csv, re

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cpcdv_paths import DATA_DIR            # noqa: E402
AN = DATA_DIR
ALN_LEN = 2829

if len(sys.argv) < 2:
    sys.exit(__doc__)
EVENTS = sys.argv[1]

REC, MIN, MAJ = 8, 9, 10


def acc(s):
    """strip RDP5's flags and return the bare sequence name, plus Unknown status"""
    s = (s or "").strip()
    if not s:
        return None, False
    s = re.sub(r"^[\^~*$]+", "", s)
    m = re.match(r"Unknown\s*\((.*)\)\s*$", s)
    unk = bool(m)
    if m:
        s = m.group(1)
    s = re.sub(r"\[[A-Z]\]\s*$", "", s.strip())
    return (s.strip() or None), unk


def col(cell):
    d = re.sub(r"[^0-9]", "", cell or "")
    return int(d) if d else None


def circdist(a, b):
    d = abs(a - b) % ALN_LEN
    return min(d, ALN_LEN - d)


def med(v):
    v = sorted(v)
    if not v:
        return float("nan")
    return v[len(v) // 2] if len(v) % 2 else (v[len(v) // 2 - 1] + v[len(v) // 2]) / 2


# ---- parse the RDP5 event table -------------------------------------------
lines = open(EVENTS, encoding="utf-8-sig", errors="replace").read().splitlines()
start = next(i for i, l in enumerate(lines)
             if l.lstrip().startswith("Recombination Event Number"))
events, cur = {}, None
for row in csv.reader(lines[start + 1:]):
    if not row or not row[0].strip():
        continue
    if row[0].strip().startswith(("~", "*", "$", "^", "Minor", "Major",
                                  "Unknown", "NS")):
        break
    if not row[0].strip().isdigit():
        continue
    n = int(row[0].strip())
    e = events.setdefault(n, {"begin": None, "end": None, "rec": set(),
                              "par": set(), "flag_caret": False})
    if len(row) > 1 and row[1].strip():
        e["begin"], e["end"] = col(row[2]), col(row[3])
        if len(row) > REC:
            e["flag_caret"] = "^" in row[REC]
    for i, key in ((REC, "rec"), (MIN, "par"), (MAJ, "par")):
        if len(row) > i:
            a, unk = acc(row[i])
            if a:
                e[("par" if unk else key)].add(a)
print(f"RDP5 events parsed: {len(events)}")

rdp_rec = {}        # sequence -> list of events naming it the recombinant
rdp_par = set()
for n, e in events.items():
    for a in e["rec"]:
        rdp_rec.setdefault(a, []).append(n)
    rdp_par |= e["par"]
print(f"  sequences named recombinant: {len(rdp_rec)}")
print(f"  sequences named parent     : {len(rdp_par)}")

# ---- truth ----------------------------------------------------------------
truth = [r for r in csv.DictReader(
    open(os.path.join(AN, "41_rdp5_poscontrol_truth.csv"), encoding="utf-8-sig"))]
rec = [r for r in truth if r["kind"] == "recombinant"]
neg = [r for r in truth if r["kind"] == "non_recombinant"]
print(f"\nground truth: {len(rec)} recombinants, {len(neg)} non-recombinants")

# ---- score ----------------------------------------------------------------
rows = []
for r in truth:
    name = r["name"]
    evs = rdp_rec.get(name, [])
    d = dict(r)
    d["rdp5_called"] = bool(evs)
    d["rdp5_events"] = ";".join(map(str, evs))
    d["rdp5_as_parent"] = name in rdp_par
    if evs and r["kind"] == "recombinant":
        tb = [int(r["true_bp1"])]
        if r["true_bp2"]:
            tb.append(int(r["true_bp2"]))
        errs = []
        for n in evs:
            for b in (events[n]["begin"], events[n]["end"]):
                if b is not None:
                    errs.append(min(circdist(b, t) for t in tb))
        d["rdp5_bp_error"] = min(errs) if errs else ""
        want = {r["parent1"], r["parent2"]} - {""}
        got = set()
        for n in evs:
            got |= events[n]["par"] | events[n]["rec"]
        got = {g.split("_")[0] for g in got}
        d["rdp5_parents_recovered"] = len({w.split("_")[0] for w in want} & got)
    else:
        d["rdp5_bp_error"], d["rdp5_parents_recovered"] = "", ""
    rows.append(d)

# re-derive the groups from the enriched rows, so the RDP5 fields are present
rec = [r for r in rows if r["kind"] == "recombinant"]
neg = [r for r in rows if r["kind"] == "non_recombinant"]

out = os.path.join(AN, "42_rdp5_poscontrol_scored.csv")
flds = (list(truth[0].keys())
        + ["rdp5_called", "rdp5_events", "rdp5_as_parent", "rdp5_bp_error",
           "rdp5_parents_recovered"])
with open(out, "w", newline="", encoding="utf-8-sig") as fh:
    w = csv.DictWriter(fh, fieldnames=flds, extrasaction="ignore")
    w.writeheader()
    for d in rows:
        w.writerow(d)


def rate(sub, key):
    n = sum(1 for r in sub if str(r.get(key)).strip().lower() == "true")
    return n, len(sub), (100.0 * n / len(sub) if sub else float("nan"))


print("\n" + "=" * 62)
print("BOTH PROGRAMS ON THE SAME DATA, AGAINST BREAKPOINTS NEITHER HAS SEEN")
print("=" * 62)
print(f"\n{'rule':<34}{'power':>14}{'false +':>14}")
R = [("RDP5 (full default suite)", "rdp5_called"),
     ("step 29, published p-value", "called_significant"),
     ("step 29, tail-fixed p-value", "called_significant_fixed")]
for lab, key in R:
    a, an_, ap = rate(rec, key)
    b, bn, bp = rate(neg, key)
    print(f"{lab:<34}{a:>5}/{an_:<3}{ap:>5.0f}%{b:>6}/{bn:<3}{bp:>5.0f}%")

tp = [r for r in rec if r["rdp5_called"]]
print(f"\nRDP5 breakpoint accuracy on the {len(tp)} it detected:")
errs = [r["rdp5_bp_error"] for r in tp if r["rdp5_bp_error"] != ""]
if errs:
    print(f"  median {med(errs):.0f} columns   min {min(errs)}   max {max(errs)}")
    for t in (10, 25, 50, 100, 200):
        print(f"    within {t:4d} columns: {sum(1 for e in errs if e <= t)}/{len(errs)}")
mine = [r for r in rec if r["bp_error"] not in ("", None)]
if mine:
    me = [int(float(r["bp_error"])) for r in mine]
    print(f"\nstep 29 breakpoint accuracy on the {len(me)} it localised:")
    print(f"  median {med(me):.0f} columns   min {min(me)}   max {max(me)}")
    for t in (10, 25, 50, 100, 200):
        print(f"    within {t:4d} columns: {sum(1 for e in me if e <= t)}/{len(me)}")

pr = [r["rdp5_parents_recovered"] for r in tp if r["rdp5_parents_recovered"] != ""]
if pr:
    print(f"\nRDP5 true-parent recovery: both {pr.count(2)}, one {pr.count(1)}, "
          f"neither {pr.count(0)} (of {len(pr)})")

print("\nmissed recombinants that RDP5 instead named as a PARENT:")
miss = [r for r in rec if not r["rdp5_called"]]
print(f"  {sum(1 for r in miss if r['rdp5_as_parent'])} of {len(miss)} missed")
print("\nby design:")
for dz in ("one_breakpoint", "two_breakpoint"):
    g = [r for r in rec if r["design"] == dz]
    a, an_, ap = rate(g, "rdp5_called")
    print(f"  {dz:<16} RDP5 {a}/{an_} ({ap:.0f}%)")
print(f"\nwrote {out}")
