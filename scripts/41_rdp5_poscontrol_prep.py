#!/usr/bin/env python
"""Step 41: cut the step 40 positive control down to a size RDP5 can run.

The full control (40_poscontrol_aln.fas) holds 507 sequences, roughly seven
times the triplet count of the verified 267-genome run, which is too slow for
RDP5's full method suite.  This writes a ~150-sequence version.

How the subset is chosen matters, because step 37 got this wrong.  There, the
47-genome subset was drawn from step 29's own strongest and weakest calls plus
the parents step 29 had itself inferred, so RDP5 was handed exactly the
sequences needed to recover exactly those events and the favourable result was
an artefact of the selection.  Nothing like that can happen here:

  * the simulated recombinants are chosen at RANDOM (fixed seed), never by how
    strongly either program scored them - no detection result of any kind enters
    the selection;
  * the truth is the breakpoint we imposed in step 40, which is independent of
    both programs;
  * the true parents and the negative-control sources are included because
    without them detection is impossible in principle, and they are supplied
    equally to both programs;
  * the remaining slots are filled with real genomes drawn at random.

Writes 41_rdp5_poscontrol.fas and 41_rdp5_poscontrol_truth.csv.
"""
import os, sys, csv, random

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cpcdv_paths import DATA_DIR            # noqa: E402
AN = DATA_DIR

SEED = 20261218
N_REC = 40          # simulated recombinants to carry over
TARGET = 190        # approximate final size
WRAP = 60
rnd = random.Random(SEED)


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


aln = read_fasta(os.path.join(AN, "40_poscontrol_aln.fas"))
truth = list(csv.DictReader(open(os.path.join(AN, "40_poscontrol_results.csv"),
                                 encoding="utf-8-sig")))
print(f"full control: {len(aln)} sequences, {len(truth)} truth rows")

rec = [r for r in truth if r["kind"] == "recombinant"]
neg = {r["name"]: r for r in truth if r["kind"] == "non_recombinant"}

# random, stratified only by design so both kinds are represented - never by score
one = [r for r in rec if r["design"] == "one_breakpoint"]
two = [r for r in rec if r["design"] == "two_breakpoint"]
rnd.shuffle(one)
rnd.shuffle(two)
keep_rec = one[:N_REC // 2] + two[:N_REC // 2]
print(f"simulated recombinants kept: {len(keep_rec)} "
      f"({N_REC // 2} one-breakpoint, {N_REC // 2} two-breakpoint), chosen at random")

# their matched negatives
keep_neg = [neg["NEG" + r["name"][3:]] for r in keep_rec
            if "NEG" + r["name"][3:] in neg]
print(f"matched non-recombinants kept: {len(keep_neg)}")

# every parent and negative source these depend on
need = set()
for r in keep_rec:
    need.add(r["parent1"])
    need.add(r["parent2"])
for r in keep_neg:
    need.add(r["parent1"])
need.discard("")
real = [k for k in aln if not k.startswith(("SIM", "NEG"))]
real_acc = {k.split("_")[0]: k for k in real}
parents = sorted({real_acc[a] for a in need if a in real_acc})
print(f"true parents and negative sources required: {len(parents)}")

sim_names = [r["name"] for r in keep_rec] + [r["name"] for r in keep_neg]
slots = TARGET - len(sim_names) - len(parents)
pool = sorted(set(real) - set(parents))
rnd.shuffle(pool)
background = sorted(pool[:max(0, slots)])
print(f"random background genomes added: {len(background)}")

order = parents + background + sim_names
assert len(set(order)) == len(order)
out = os.path.join(AN, "41_rdp5_poscontrol.fas")
with open(out, "w", encoding="utf-8") as fh:
    for name in order:
        fh.write(">" + name + "\n")
        s = aln[name]
        for i in range(0, len(s), WRAP):
            fh.write(s[i:i + WRAP] + "\n")
print(f"\nwrote {out}: {len(order)} sequences "
      f"({len(parents)} parents + {len(background)} background + "
      f"{len(keep_rec)} recombinant + {len(keep_neg)} non-recombinant)")

FLDS = ["name", "kind", "design", "parent1", "parent2", "parent_pid",
        "true_bp1", "true_bp2", "minor_fragment_len",
        "called_significant", "called_significant_fixed", "maxchi",
        "inferred_bp", "bp_error"]
tout = os.path.join(AN, "41_rdp5_poscontrol_truth.csv")
with open(tout, "w", newline="", encoding="utf-8-sig") as fh:
    w = csv.DictWriter(fh, fieldnames=FLDS + ["in_rdp5_subset"],
                       extrasaction="ignore")
    w.writeheader()
    for r in truth:
        if r["name"] in set(sim_names):
            w.writerow({**{k: r.get(k, "") for k in FLDS}, "in_rdp5_subset": "yes"})
print(f"wrote {tout}")
print("\nto run:  RDP5CL.exe -f41_rdp5_poscontrol.fas")
