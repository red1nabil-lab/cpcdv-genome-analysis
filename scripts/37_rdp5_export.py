#!/usr/bin/env python
"""Step 37: export alignments and expected calls for an RDP5 cross-check.

Reviewer 2 (comment 5) asked for evidence that the maximum chi-square implementation
written for this analysis (step 29) reproduces standard MaxChi behaviour.  This step
writes the inputs needed to run the same alignment through RDP5 and compare:

  37_rdp5_full267.fas       all 267 CpCDV genomes, the alignment step 29 analysed,
                            with the three mastrevirus outgroups removed
  37_rdp5_subset.fas        a smaller set for a fast run, closed under the parent
                            relation: every candidate it contains has both of its
                            step 29 inferred parents present, so RDP5 has the
                            sequences it needs to recover the same events
  37_rdp5_expected_calls.csv   step 29's calls, for comparison after the RDP5 run

Nothing here recomputes recombination; it reformats existing outputs.
"""
import os, sys, csv

sys.stdout.reconfigure(encoding="utf-8")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cpcdv_paths import DATA_DIR  # noqa: E402
AN = DATA_DIR

N_SIG = 15          # strongest significant candidates to seed the subset
N_NONSIG = 10       # non-significant candidates, as negative controls
WRAP = 60


def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        elif name:
            seqs[name].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def write_fasta(path, names, seqs, labels):
    with open(path, "w", newline="\n") as fh:
        for n in names:
            fh.write(">%s\n" % labels[n])
            s = seqs[n]
            for i in range(0, len(s), WRAP):
                fh.write(s[i:i + WRAP] + "\n")


aln = read_fasta(os.path.join(AN, "05_full_aln.fasta"))
rows = list(csv.DictReader(
    open(os.path.join(AN, "29_recombination_maxchi.csv"), encoding="utf-8-sig")))
cand = {r["accession"]: r for r in rows}
keep = [a for a in aln if a in cand]          # drops the three outgroups
assert len(keep) == 267, len(keep)

strain = {a: cand[a]["strain"] for a in keep}
labels = {a: "%s_%s" % (a, strain[a] or "NA") for a in keep}

# ---- full set -------------------------------------------------------------
write_fasta(os.path.join(AN, "37_rdp5_full267.fas"), keep, aln, labels)

# ---- subset, closed under the parent relation -----------------------------
sig = [r for r in rows if r["significant"] == "True"]
nonsig = [r for r in rows if r["significant"] != "True"]
sig.sort(key=lambda r: -float(r["maxchi"]))
nonsig.sort(key=lambda r: float(r["maxchi"]))

picked, seen_strain = [], {}
for r in sig:                                  # spread the seeds across strains
    s = r["strain"]
    if seen_strain.get(s, 0) < 3:
        picked.append(r)
        seen_strain[s] = seen_strain.get(s, 0) + 1
    if len(picked) == N_SIG:
        break
picked += nonsig[:N_NONSIG]

seed_role = {}
for r in picked:
    seed_role[r["accession"]] = ("seed_significant" if r["significant"] == "True"
                                 else "seed_nonsignificant")

members = set()
for r in picked:
    for k in ("accession", "parent1", "parent2"):
        if r[k] in aln:
            members.add(r[k])
subset = [a for a in keep if a in members]     # keep alignment order
write_fasta(os.path.join(AN, "37_rdp5_subset.fas"), subset, aln, labels)

# ---- expected calls -------------------------------------------------------
cols = ["accession", "strain", "country", "parent1", "parent1_strain",
        "parent2", "parent2_strain", "informative_sites", "maxchi",
        "breakpoint_aln_col", "p_perm", "p_method", "significant"]
with open(os.path.join(AN, "37_rdp5_expected_calls.csv"), "w",
          newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=["role"] + cols, extrasaction="ignore")
    w.writeheader()
    for r in sorted(rows, key=lambda r: -float(r["maxchi"])):
        out = {k: r[k] for k in cols}
        a = r["accession"]
        out["role"] = seed_role.get(
            a, "parent_only" if a in members else "not_in_subset")
        w.writerow(out)

aln_len = len(next(iter(aln.values())))
print("alignment columns        : %d" % aln_len)
print("37_rdp5_full267.fas      : %d sequences" % len(keep))
print("37_rdp5_subset.fas       : %d sequences (%d seed candidates: %d significant, "
      "%d not)" % (len(subset), len(picked), N_SIG, N_NONSIG))
print("  seed candidates in subset with both parents present: %d"
      % sum(1 for r in picked if r["parent1"] in members and r["parent2"] in members))
print("37_rdp5_expected_calls.csv: %d rows (%d significant)" % (len(rows), len(sig)))
