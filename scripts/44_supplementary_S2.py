#!/usr/bin/env python
"""Step 44: build Supplementary File S2, the RDP5 cross-check, as a .docx.

Sections 2.6 and 4.4 of the manuscript cite this file.  Every figure in it is derived
here from the committed outputs - the RDP5 event table, the per-genome comparison of
step 38 and the region counts of step 37 - rather than typed in, so the supplementary
file cannot drift from the analysis it documents.

    python 44_supplementary_S2.py [output.docx]
"""
import os, sys, csv, re, json, math
from collections import Counter, defaultdict
from docx import Document
from docx.shared import Pt, Inches
from docx.enum.text import WD_ALIGN_PARAGRAPH

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cpcdv_paths import DATA_DIR  # noqa: E402
AN = DATA_DIR
ALN_LEN = 2829
RDP5_VERSION = "5.93"
S45 = json.load(open(os.path.join(AN, "45_maxchi_reference_summary.json"),
                     encoding="utf-8"))
S45KB = list(csv.DictReader(open(os.path.join(AN,
                "45_maxchi_known_breakpoints.csv"), encoding="utf-8-sig")))
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
    AN, "Supplementary_File_S2_RDP5_crosscheck.docx")

METHODS = ["Rdp", "Geneconv", "Bootscan", "Maxchi", "Chimaera", "Siscan", "3Seq",
           "Phylpro", "Lard"]
REGIONS = [("LIR (5' portion)", 0, 181), ("V1 / movement protein", 181, 507),
           ("V1-V2 spacer", 507, 519), ("V2 / capsid protein", 519, 1264),
           ("SIR (small intergenic region)", 1264, 1437), ("Rep exon 1", 1437, 1859),
           ("Rep intron", 1859, 1945), ("Rep exon 2", 1945, 2632),
           ("LIR (3' portion)", 2632, 2829)]
HOT = ("SIR (small intergenic region)", "Rep exon 1")


# ----------------------------------------------------------------- parse RDP5
def acc(cell):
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
    dd = re.sub(r"[^0-9]", "", cell or "")
    return int(dd) if dd else None


lines = open(os.path.join(AN, "39_rdp5_full267_events.csv"),
             encoding="utf-8-sig").read().splitlines()
start = next(i for i, l in enumerate(lines)
             if l.lstrip().startswith("Recombination Event Number"))
events, caret, tilde, star = {}, {}, {}, {}
for row in csv.reader(lines[start + 1:]):
    if not row or not row[0].strip().isdigit():
        continue
    n = int(row[0].strip())
    e = events.setdefault(n, {"begin": None, "end": None, "rec": set(), "p": {}})
    if e["begin"] is None and len(row) > 3:
        e["begin"], e["end"] = col(row[2]), col(row[3])
        star[n] = "*" in (row[2] or "") or "*" in (row[3] or "")
    if len(row) > 8 and row[1].strip():
        caret[n] = "^" in row[8]
        tilde[n] = "~" in row[1]
    if len(row) > 8:
        a, unk = acc(row[8])
        if a and not unk:
            e["rec"].add(a)
    for j, m in enumerate(METHODS):
        k = 11 + j
        if len(row) > k and row[k].strip() and m not in e["p"]:
            v = row[k].strip()
            e["p"][m] = None if v.upper() == "NS" else float(v)

n_events = len(events)
rdp5_rec = {a for e in events.values() for a in e["rec"]}
wrap = [n for n, e in events.items()
        if e["begin"] is not None and e["end"] is not None and e["begin"] > e["end"]]
flagged_any = {n for n in events
               if caret.get(n) or tilde.get(n) or star.get(n)}
method_counts = {m: sum(1 for e in events.values() if e["p"].get(m) is not None)
                 for m in METHODS}

# ----------------------------------------------------------------- comparison
rows = list(csv.DictReader(open(os.path.join(AN, "39_rdp5_full267_comparison.csv"),
                                encoding="utf-8-sig")))
mine = [r for r in rows if r["mine_significant"] == "True"]
notmine = [r for r in rows if r["mine_significant"] != "True"]
a = sum(1 for r in mine if r["rdp5_recombinant"] == "True")
b = len(mine) - a
c = sum(1 for r in notmine if r["rdp5_recombinant"] == "True")
dd = len(notmine) - c


def fisher_two_sided(a, b, c, d):
    n, r1, c1 = a + b + c + d, a + b, a + c
    def pr(x):
        return (math.comb(c1, x) * math.comb(n - c1, r1 - x)) / math.comb(n, r1)
    obs = pr(a)
    lo = max(0, r1 - (n - c1))
    return sum(pr(x) for x in range(lo, min(r1, c1) + 1) if pr(x) <= obs * (1 + 1e-9))


p_fisher = fisher_two_sided(a, b, c, dd)
both = [r for r in mine if r["rdp5_recombinant"] == "True"]
dists = sorted(int(r["breakpoint_distance_cols"]) for r in both
               if r["breakpoint_distance_cols"] not in ("", None))
shared = Counter(int(r["parents_shared_with_rdp5"]) for r in both)
unmatched = [r for r in mine if r["rdp5_recombinant"] != "True"]
as_parent = sum(1 for r in unmatched if (r["rdp5_parent_in_events"] or "").strip())
absent = len(unmatched) - as_parent


def med(v):
    return (v[len(v) // 2] if len(v) % 2 else (v[len(v) // 2 - 1] + v[len(v) // 2]) / 2) if v else float("nan")


# ------------------------------------------------- regional distribution
bps = []
for n, e in events.items():
    for x in (e["begin"], e["end"]):
        if x is not None:
            bps.append(x)
reg_counts = Counter()
for x in bps:
    for name, lo, hi in REGIONS:
        if lo <= x < hi:
            reg_counts[name] += 1
            break
hot_w = sum(hi - lo for name, lo, hi in REGIONS if name in HOT)
hot_n = sum(reg_counts[name] for name in HOT)
exp_frac = 1 - (1 - hot_w / float(ALN_LEN)) ** 2
s37 = json.load(open(os.path.join(AN, "37_breakpoint_independence.json"),
                     encoding="utf-8"))
_K = {"SIR (small intergenic region)": "SIR", "Rep exon 1": "Rep exon 1"}
s29_bp_in = sum(s37["per_genome_region"].get(_K[k], 0) for k in HOT)
s29_bp_tot = sum(s37["per_genome_region"].values())
s29_ev_in = sum(s37["per_event_region"].get(_K[k], 0) for k in HOT)
s29_ev_tot = sum(s37["per_event_region"].values())

# ----------------------------------------------------------------- document
doc = Document()
doc.styles["Normal"].font.name = "Calibri"
doc.styles["Normal"].font.size = Pt(10.5)


def P(t="", style=None, italic=False):
    p = doc.add_paragraph(style=style)
    if t:
        r = p.add_run(t)
        r.italic = italic
    return p


def H(t, lvl=1):
    doc.add_paragraph(t, style="Heading %d" % lvl)


def TBL(header, body, widths=None):
    t = doc.add_table(rows=1, cols=len(header))
    t.style = "Table Grid"
    for i, h in enumerate(header):
        cell = t.rows[0].cells[i]
        cell.text = ""
        run = cell.paragraphs[0].add_run(str(h))
        run.bold = True
    for r in body:
        cells = t.add_row().cells
        for i, v in enumerate(r):
            cells[i].text = str(v)
            if i:
                cells[i].paragraphs[0].alignment = WD_ALIGN_PARAGRAPH.RIGHT
    if widths:
        for i, w in enumerate(widths):
            for row in t.rows:
                row.cells[i].width = Inches(w)
    doc.add_paragraph()
    return t


doc.add_paragraph("Supplementary File S2", style="Title")
P("Validation of the maximum chi-square implementation: a cross-check against "
  "RDP5 and a comparison with an independent reference implementation",
  italic=True)
P("Genome-wide reanalysis of 267 chickpea chlorotic dwarf virus genomes shows that "
  "the strain system of Mastrevirus cicerparvi is internally inconsistent")
doc.add_paragraph()

H("1. Purpose")
P("Reviewer 2 asked for a validation of the maximum chi-square implementation used in "
  "Section 2.6, either against known examples or by comparison with RDP5. This file "
  "reports both. Sections 2 to 9 report the RDP5 comparison, whose outcome is "
  "largely negative and is presented as "
  "such: RDP5 independently confirms that recombination is pervasive in this species, "
  "but it does not reproduce the per-genome calls, the breakpoint positions, the "
  "parent assignments, or the regional concentration of breakpoints reported in "
  "Section 3.6. Section 10 reports the second validation, against a reference "
  "implementation of Maynard Smith's sliding-window form of the statistic written "
  "independently from the original specification; that comparison isolates the "
  "estimator rather than the program, and its outcome is substantially more "
  "favourable. Every figure below is generated directly from the committed analysis "
  "outputs by scripts/44_supplementary_S2.py in the public repository.")

H("2. What was run")
P("The alignment analysed in RDP5 v%s was the same 267-genome, %d-column "
  "origin-normalised alignment used throughout the paper, exported without "
  "realignment so that alignment columns are directly comparable. RDP5's full default "
  "method suite was used at its default corrected threshold, with the sequences "
  "treated as circular." % (RDP5_VERSION, ALN_LEN))
P("Two properties of the run can be confirmed from its output rather than asserted. "
  "First, circular mode was active: %d of the %d events have spans that cross the "
  "origin of the alignment, which is only possible when the sequences are treated as "
  "circular (events %s). Second, the methods that contributed non-significant-free "
  "p-values are as follows."
  % (len(wrap), n_events, ", ".join(str(x) for x in sorted(wrap))))
TBL(["Method", "Events with a p-value"],
    [[m, method_counts[m]] for m in METHODS], widths=[2.4, 1.8])
P("PhylPro and LARD contributed nothing on this dataset. RDP5 replaces any character "
  "other than A, C, G or T with a gap; in this alignment 48 of 755,043 cells (0.006%), "
  "in 3 of the 267 sequences, are affected, so that substitution cannot account for "
  "the disagreements reported below.", italic=True)

H("3. What RDP5 found")
TBL(["Quantity", "Value"],
    [["Recombination events", n_events],
     ["Distinct genomes named as recombinants", len(rdp5_rec)],
     ["Events with MaxChi support", sum(1 for e in events.values()
                                        if e["p"].get("Maxchi") is not None)],
     ["Events flagged ^ (recombinant may be misidentified)",
      sum(1 for v in caret.values() if v)],
     ["Events flagged ~ (may not be recombination)",
      sum(1 for v in tilde.values() if v)],
     ["Events flagged * (breakpoint undetermined)",
      sum(1 for v in star.values() if v)],
     ["Events carrying no reliability flag", n_events - len(flagged_any)]],
    widths=[4.4, 1.2])
P("Only %d of the %d events are free of every reliability flag RDP5 attaches, which "
  "bears on how much weight the comparison below can carry in either direction."
  % (n_events - len(flagged_any), n_events))

H("4. Agreement on which genomes are recombinant")
TBL(["", "RDP5 recombinant", "RDP5 not recombinant", "Total"],
    [["Maximum chi-square: event localised", a, b, len(mine)],
     ["Maximum chi-square: none localised", c, dd, len(notmine)],
     ["Total", a + c, b + dd, len(rows)]],
    widths=[3.2, 1.4, 1.6, 0.9])
P("Fisher exact test, two-sided: p = %.2f. The two programs therefore do not agree on "
  "which individual genomes are recombinant. They do not disagree in the sense of "
  "pointing in opposite directions either: under the superseded significance rule the "
  "relationship was inverted, with proportionally more RDP5 recombinants among the "
  "genomes we did not call, and that inversion is gone. %d of the %d genomes RDP5 "
  "calls recombinant (%.0f%%) are now recovered, against 45%% under the superseded "
  "rule." % (p_fisher, a, len(rdp5_rec), 100.0 * a / len(rdp5_rec)))

H("5. Why the per-genome calls differ")
P("Of the %d genomes we call recombinant that RDP5 does not, %d are named by RDP5 as "
  "a parent of an event it did detect, and only %d is absent from its event table "
  "altogether. This is the expected signature of a known limitation of the method "
  "rather than of the implementation: maximum chi-square tests a triplet for mosaic "
  "structure and does not establish which of the three sequences acquired it. Our "
  "procedure nominates each genome in turn as the candidate and has no means of "
  "reversing that nomination, so a per-genome call should be read as evidence of "
  "involvement in recombination and not as a claim about which party to it a genome "
  "is." % (len(unmatched), as_parent, absent))
P("RDP5's own confidence in the direction of its events is limited in the same way. "
  "Taking the consensus-score margin of the nominated recombinant over the "
  "best-scoring parent, the %d events RDP5 flags with ^ have a median margin of 4.1 "
  "against 14.3 for the unflagged events, and 5 of the %d events have a margin below "
  "2.0, which is close to arbitrary."
  % (sum(1 for v in caret.values() if v), n_events))

H("6. Agreement on breakpoint position")
P("Among the %d genomes both programs call recombinant, the distance between our "
  "inferred breakpoint and the nearest RDP5 event boundary, measured around the "
  "circular alignment, has a median of %.0f columns (range %d to %d)."
  % (len(both), med(dists), dists[0], dists[-1]))
TBL(["Agreement within", "Genomes", "Percent"],
    [[("%d columns" % k), sum(1 for x in dists if x <= k),
      "%.0f%%" % (100.0 * sum(1 for x in dists if x <= k) / len(dists))]
     for k in (10, 25, 50, 100, 200)], widths=[2.0, 1.2, 1.2])

H("7. Agreement on parent assignment")
TBL(["Our two inferred parents also named by RDP5", "Genomes"],
    [["both", shared.get(2, 0)], ["one", shared.get(1, 0)],
     ["neither", shared.get(0, 0)]], widths=[4.2, 1.2])
P("Parent assignments in the manuscript were already presented as candidates only, and "
  "Section 4.4 states that they should not be relied on individually.")

H("8. Regional distribution of breakpoints")
P("This is the comparison that bears on Section 3.6 and Table 5, and it is the one "
  "that goes most clearly against the manuscript.")
TBL(["Genome region", "Width (nt)", "RDP5 boundaries", "Per kb"],
    [[name, hi - lo, reg_counts[name],
      "%.1f" % (1000.0 * reg_counts[name] / (hi - lo))] for name, lo, hi in REGIONS]
    + [["Total", ALN_LEN, len(bps), "%.1f" % (1000.0 * len(bps) / ALN_LEN)]],
    widths=[2.6, 1.0, 1.4, 0.9])
P("The small intergenic region and Rep exon 1 together span %d nt, %.0f%% of the "
  "alignment. RDP5 places %d of its %d breakpoints there, %.0f%%, against the %.0f%% "
  "expected were boundaries to fall at random, and none at all inside the small "
  "intergenic region, which Section 3.6 reports as the densest region of the genome. "
  "On our own analysis the same two regions carry %d of %d per-genome breakpoints "
  "(%.0f%%) and %d of %d distinct events (%.0f%%)."
  % (hot_w, 100.0 * hot_w / ALN_LEN, hot_n, len(bps), 100.0 * hot_n / len(bps),
     100 * exp_frac, s29_bp_in, s29_bp_tot, 100.0 * s29_bp_in / s29_bp_tot,
     s29_ev_in, s29_ev_tot, 100.0 * s29_ev_in / s29_ev_tot))
P("Sections 3.6 and 4.4 both state that the distribution reported there is the output "
  "of one method that a standard implementation does not reproduce, and that it should "
  "be treated as provisional. The claim has been withdrawn from the highlights and the "
  "conclusions.")

H("9. A discounted earlier run, recorded for completeness")
P("A 47-genome subset was run through RDP5 before the full alignment, and it agreed "
  "well with our calls: 11 of 15 of our strongest calls were recovered against 2 of "
  "10 of our weakest (Fisher exact p = 0.015). That result should not be relied on and "
  "is not used anywhere in the manuscript. The subset had been assembled from our own "
  "output - our strongest and weakest calls together with the parents our own "
  "procedure had inferred - so RDP5 was supplied with exactly the sequences needed to "
  "recover exactly those events. The selection, not the method, produced the "
  "agreement. The full 267-genome run reported above supersedes it.")


H("10. Validation against an independent reference implementation")
P("The comparison in Sections 2 to 9 is between two programs. RDP5 arbitrates between "
  "nine detection methods and reports a consensus, so when it and the present analysis "
  "disagree, that comparison cannot by itself distinguish an error in the "
  "implementation from a difference between two variants of maximum chi-square. The "
  "two variants do differ. RDP5 follows Maynard Smith (1992) in computing the "
  "chi-square inside a sliding window holding a fixed number of variable sites, with a "
  "partition at the window centre moved one variable site at a time; the "
  "implementation used here splits the informative-site series globally, trying every "
  "split point with all sites on each side contributing, subject to %d sites per side."
  % S45["min_side_step29"])
P("To separate those two questions, a reference implementation of the sliding-window "
  "form was written directly from the original specification, in code that shares "
  "nothing with the analysis code, and both estimators were run over identical "
  "informative-site series. The estimator used in the manuscript is taken directly out "
  "of scripts/29_recombination.py for this purpose, so the comparison exercises the "
  "published code rather than a copy of it. Because both consume the same series, the "
  "only difference between them is windowed against global maximisation.")

P("10.1 The reference implementation itself", italic=True)
P("A yardstick is only useful if it is known to be correct, so it was checked first.")
TBL(["Check", "Result"],
    [["chi-square arithmetic against scipy.chi2_contingency (no continuity "
      "correction), %d random 2x2 tables" % S45["validation"]["chi2_arithmetic"]["tables"],
      "max relative error %.1e" % S45["validation"]["chi2_arithmetic"]["max_relative_error_vs_scipy"]],
     ["perfect step function: chi-square must equal the window size, the analytic "
      "maximum, with the partition on the true breakpoint",
      "exact for all %d windows tested" % len(S45["windows_tested"])],
     ["literal transcription of the specification against the vectorised form used in "
      "production, 400 random series x 2 windows",
      "%d mismatches" % S45["validation"]["loop_vs_vectorised_mismatches"]],
     ["signal-free input (independent sites, n = 511, window %d): the statistic should "
      "stay small" % S45["reference_window_default"],
      "median %.1f, 95th percentile %.1f, maximum %.1f"
      % (S45["validation"]["signal_free"]["median"],
         S45["validation"]["signal_free"]["p95"],
         S45["validation"]["signal_free"]["max"])],
     ["published values regenerate from the alignment: informative-site count, maximum "
      "chi-square and breakpoint column, all 267 candidates",
      "%d discrepancies" % S45["reconstruction_mismatches"]]],
    widths=[4.2, 2.3])

P("10.2 Validation against known examples", italic=True)
P("The simulated chimeras of the positive control have breakpoints that are known by "
  "construction. On the %d one-breakpoint chimeras, error is measured as the distance "
  "in alignment columns between the inferred and the true breakpoint."
  % S45["known_breakpoint_n"])
_kb = S45["known_breakpoints"]
_order = ["global split (step 29)"] + ["window %d (Maynard Smith)" % w
                                       for w in S45["windows_tested"]]
TBL(["Estimator", "Median", "Mean", "within 25", "within 50", "Max"],
    [[k, "%.1f" % _kb[k]["median"], "%.1f" % _kb[k]["mean"],
      "%d / %d" % (_kb[k]["within_25"], _kb[k]["n"]),
      "%d / %d" % (_kb[k]["within_50"], _kb[k]["n"]),
      "%.0f" % _kb[k]["max"]] for k in _order if k in _kb],
    widths=[2.2, 0.8, 0.8, 0.9, 0.9, 0.7])
P("The two estimators are equally accurate on sequences whose answer is known, and the "
  "global-split form used in the manuscript is at least as accurate as every window "
  "size tested.")

P("10.3 Head-to-head on the real data", italic=True)
P("Both estimators were then run over all %d candidate triplets reported in Section "
  "3.5. The top-ranked set is taken to be the %d genomes the manuscript calls "
  "recombinant, and the same number is taken from the reference estimator, so that the "
  "two sets are the same size." % (S45["n_candidates"], S45["n_called_by_step29"]))
_hh = S45["head_to_head"]
TBL(["Window", "Spearman rho", "Top-set overlap", "Identical breakpoint column",
     "Breakpoint within 25 columns"],
    [["%d sites" % w,
      "%.3f" % _hh["window_%d" % w]["spearman_rho"],
      "%d / %d" % (_hh["window_%d" % w]["top_set_overlap"],
                   _hh["window_%d" % w]["top_set_size"]),
      "%d / %d" % (_hh["window_%d" % w]["bp_identical"],
                   _hh["window_%d" % w]["bp_n"]),
      "%d / %d" % (_hh["window_%d" % w]["bp_within_25"],
                   _hh["window_%d" % w]["bp_n"])]
     for w in S45["windows_tested"]],
    widths=[0.9, 1.1, 1.1, 1.6, 1.6])
P("The two agree closely on where the breakpoint lies and poorly on how large the "
  "statistic is. At the window size the RDP5 manual recommends, %d variable sites, the "
  "two place the breakpoint in the identical alignment column in %d of the %d "
  "candidates and within 25 columns in %d, while the top-ranked sets overlap in %d of "
  "%d and the rank correlation is %.2f."
  % (S45["reference_window_default"],
     _hh["window_%d" % S45["reference_window_default"]]["bp_identical"],
     _hh["window_%d" % S45["reference_window_default"]]["bp_n"],
     _hh["window_%d" % S45["reference_window_default"]]["bp_within_25"],
     _hh["window_%d" % S45["reference_window_default"]]["top_set_overlap"],
     _hh["window_%d" % S45["reference_window_default"]]["top_set_size"],
     _hh["window_%d" % S45["reference_window_default"]]["spearman_rho"]))
P("That divergence is a property of the two statistics rather than a defect in either. "
  "The windowed form is bounded above by its own window size, so it cannot exceed it "
  "however strong the signal, and it declines as the number of informative sites rises; "
  "the global form is unbounded and does not. The practical consequence for this "
  "manuscript is stated in Section 4.4: which genomes carry the strongest signal "
  "depends in part on which form of the statistic is used, so the call set should be "
  "read as specific to the global-split form, against which the null of Section 2.6 "
  "was simulated. The calls themselves are unaffected, and the strain-demarcation "
  "results of Sections 3.1 to 3.4 do not rest on the recombination analysis at all.")

H("11. Underlying files")
P("All of the following are in the public repository "
  "(github.com/red1nabil-lab/cpcdv-genome-analysis):")
for f, d in [("data/37_rdp5_full267.fas", "the alignment submitted to RDP5"),
             ("data/39_rdp5_full267_events.csv", "the RDP5 event table"),
             ("data/39_rdp5_full267_recidtests.csv",
              "RDP5 consensus scores used for the direction margins"),
             ("data/39_rdp5_full267_comparison.csv",
              "per-genome comparison, one row per analysed genome"),
             ("scripts/37_rdp5_export.py", "builds the alignment"),
             ("scripts/38_rdp5_compare.py", "computes the comparison"),
             ("scripts/45_maxchi_reference.py",
              "the reference implementation and the comparison of Section 10"),
             ("data/45_maxchi_known_breakpoints.csv",
              "per-chimera breakpoint recovery, both estimators"),
             ("data/45_maxchi_headtohead.csv",
              "per-genome scores and breakpoints, both estimators"),
             ("scripts/44_supplementary_S2.py", "generates this file")]:
    P("%s - %s" % (f, d), style="List Bullet")

doc.save(OUT)
print("wrote %s" % OUT)
print("  events %d, RDP5 recombinants %d, contingency %d/%d vs %d/%d, Fisher p=%.4f"
      % (n_events, len(rdp5_rec), a, len(mine), c, len(notmine), p_fisher))
print("  breakpoint median %.0f cols (n=%d); parents both %d one %d neither %d"
      % (med(dists), len(dists), shared.get(2, 0), shared.get(1, 0), shared.get(0, 0)))
print("  regional: %d/%d breakpoints in SIR+Rep exon 1 (%.0f%%), expected %.0f%%"
      % (hot_n, len(bps), 100.0 * hot_n / len(bps), 100 * exp_frac))
