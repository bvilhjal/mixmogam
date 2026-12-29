#!/usr/bin/env python
"""Write the report's tables from the archives 20261228-benchmark-suite and 20261229-hratt-defaults.

HRATT's rows have its present defaults, ten folds and HE, and come from the second archive. The claims fixed in
advance are judged by the runs of the protocol, with five folds and REML, and the present defaults stand beside them.
The script reads the archived summaries and fits nothing. It records the hashes
of its inputs and outputs in suite_table_manifest.json. Rejection rates of the
weighted and case-control tests are pooled over replicates and divided by the
nominal rate, and lambda_GC uses variants with a minor allele frequency of at
least 5%.
"""
import csv
import gzip
import hashlib
import json
from pathlib import Path
from statistics import fmean, median

ROOT = Path(__file__).resolve().parents[1]
SUITE = ROOT / "benchmarks/results/20261228-benchmark-suite"
NOW = ROOT / "benchmarks/results/20261229-hratt-defaults"
OUT = ROOT / "report"
INPUTS = {}

OFFICIAL = ("LDAK-KVIK", "BOLT-LMM", "BOLT-LMM inf", "REGENIE", "fastGWA", "Linear regression")
OURS = ("HRATT", "HRATT, no pairs", "BOLT-style mixture", "BOLT-style inf")
SIX = [(d, t) for d in ("unrelated", "siblings", "admixed") for t in ("polygenic", "sparse")]


def read(name, archive=None):
    path = (archive or SUITE) / name
    data = path.read_bytes()
    INPUTS[str(path.relative_to(ROOT))] = hashlib.sha256(data).hexdigest()
    return data


def rows(name, archive=None):
    return list(csv.DictReader(read(name, archive).decode().splitlines()))


def compared(name):
    """A table of the comparison of programs, HRATT with its present defaults and everything else from the suite."""
    ours = lambda r: r["program"].startswith("HRATT")
    return [r for r in rows(f"programs/{name}.csv") if not ours(r)] + list(filter(ours, rows(f"programs/{name}.csv", NOW)))


def sci(value):
    """One significant digit as a power of ten. Zero stays zero."""
    if value == 0:
        return "0"
    mantissa, exponent = f"{value:.0e}".split("e")
    return f"${mantissa}\\times10^{{{int(exponent)}}}$"


def num(r, name, digits=2, scale=1.):
    """Estimate with the half-width of its symmetric 95% interval."""
    if r is None:
        return "--"
    value, low, high = (scale*float(r[name + s]) for s in ("", "_lo", "_hi"))
    return f"{value:.{digits}f} $\\pm$ {(high - low)/2:.{digits}f}"


def ratio(r, name, digits=2):
    """Ratio with its 95% interval."""
    if r is None:
        return "--"
    value, low, high = (float(r[name + s]) for s in ("", "_lo", "_hi"))
    return f"{value:.{digits}f} ({low:.{digits}f}--{high:.{digits}f})"


def table(name, lines):
    path = OUT / "tables" / f"{name}.tex"
    path.write_text("\n".join(lines) + "\n")
    return path


def grouped(names, line, width):
    """Rows of the official programs, a rule, and those of mixmogam."""
    out = []
    for title, group in (("Official programs", OFFICIAL + ("REGENIE Firth", "REGENIE SPA", "SAIGE", "fastGWA-GLMM")),
                         ("mixmogam", OURS + ("HRATT, both options", "BOLT-style inf, spectral", "Exact LOCO"))):
        part = [n for n in names if n in group]
        if part:
            out += [rf"\multicolumn{{{width}}}{{@{{}}l}}{{\emph{{{title}}}}} \\", *map(line, part), r"\addlinespace"]
    return out[:-1]


def geometry():
    data = {(float(r["theta"]), r["method"], r["bin"]): r for r in rows("geometry/summary.csv")}
    out = []
    for theta in (0., .05, .2):
        for method, label in (("constant", "One constant"), ("spectral", "Rank 4 and flat bulk")):
            one = [num(data[theta, method, b], "analytic_fpr_01", 2, 100) for b in ("all", "q1", "q5")]
            tail = [num(data[theta, method, b], "analytic_fpr_5e8", 2, 2e7) for b in ("q1", "q5")]
            out.append(" & ".join([f"{theta:g}" if method == "constant" else "", label, *one, *tail]) + r" \\")
        out.append(r"\addlinespace")
    return [table("geometry", out[:-1])]


def programs():
    cells = {(r["design"], r["trait"], r["covariates"], r["program"]): r for r in compared("cells")}
    pairs = {(r["design"], r["trait"], r["covariates"], r["program"], r["reference"]): r for r in compared("contrasts")}
    names = OFFICIAL + OURS

    def six(value):
        return [value(d, t) for d, t in SIX]

    calibration = grouped(names, lambda p: " & ".join(
        [p, *six(lambda d, t: num(cells.get((d, t, "pcs", p)), "null_chi2")),
         num(cells.get(("admixed", "polygenic", "nopcs", p)), "null_chi2", 2)]) + r" \\", 8)
    signal = grouped([p for p in names if p != "LDAK-KVIK"], lambda p: " & ".join(
        [p, *six(lambda d, t: num(pairs.get((d, t, "pcs", p, "LDAK-KVIK")), "signal_ratio"))]) + r" \\", 7)
    slopes = {(r["design"], r["program"], r["target"]): r for r in compared("slopes")}
    sparse = grouped(names, lambda p: " & ".join(
        [p, *(num(slopes.get((d, p, "own")), "slope", 3) for d in ("unrelated", "siblings", "admixed")),
         *(num(cells.get((d, "sparse", "pcs", p)), "detection_matched", 1) for d in ("unrelated", "siblings", "admixed"))])
        + r" \\", 7)
    scores = (("HRATT", "Ten folds"), ("HRATT, 5 folds", "Five folds"), ("HRATT, in-sample", "In sample"),
              ("HRATT, GLS", "Ten folds, GLS"))

    def block(title, value, names=scores):
        return [rf"\multicolumn{{7}}{{@{{}}l}}{{\emph{{{title}}}}} \\",
                *(" & ".join([label, *six(lambda d, t: value(d, t, p))]) + r" \\" for p, label in names), r"\addlinespace"]
    folds = [*block("Signal relative to LDAK-KVIK", lambda d, t, p: num(pairs.get((d, t, "pcs", p, "LDAK-KVIK")), "signal_ratio")),
             *block("Signal relative to in-sample scores", lambda d, t, p: num(pairs[d, t, "pcs", p, "HRATT, in-sample"], "signal_ratio", 3), scores[:2]),
             *block("Slope of effects", lambda d, t, p: num(slopes.get((d, p, "own")) if t == "sparse" else None, "slope"))][:-1]
    protocol = {(r["claim"], r["cell"]): r for r in rows("programs/criteria.csv")}
    present = protocol | {(r["claim"], r["cell"]): r for r in rows("programs/criteria.csv", NOW)}
    if len(present) != len(protocol):
        raise ValueError("the present defaults have a check that the protocol does not")

    if any(protocol[k]["verdict"] != present[k]["verdict"] for k in protocol):
        raise ValueError("a check comes out differently with the present defaults: the table and the text say that none does")

    def claim(key, text, criterion, estimate, use=lambda r: True):
        out = []
        for judged in (protocol, present):
            checks = [r for (c, _), r in judged.items() if c == key]
            values = [float(r["estimate"]) for r in checks if use(r)]
            out.append(estimate(min(values), max(values), checks))
        verdicts = [r["verdict"] for r in checks]
        tally = ", ".join(f"{verdicts.count(v)} {v}" for v in ("pass", "fail", "undecided") if v in verdicts)
        return " & ".join([key, text, criterion, *out, tally]) + r" \\"
    span = lambda digits: lambda low, high, _=None: f"{low:.{digits}f}--{high:.{digits}f}"
    claims = [
        claim("C1", "HRATT is calibrated with PCs and, in siblings, the known pairs", r"Mean null $\chi^2$ 0.95--1.05", span(2)),
        claim("C2", "HRATT has the power of LDAK-KVIK", r"Signal ratio $\ge0.98$", span(2)),
        claim("C3", "BOLT-style inf reproduces BOLT-LMM's infinitesimal test", r"Ratio of mean $\chi^2$ 0.98--1.02", span(2)),
        claim("C4", "HRATT's effects are unbiased (sparse trait, whole-genome target)", "Slope 0.98--1.02", span(3)),
        claim("C5", "Dropping the PCs shifts every program more than the programs differ with them",
              rf"Shift in mean null $\chi^2$ above {protocol['C5', 'HRATT']['bound'].split()[-1]}", span(2)),
        claim("C6", "Heavy tails give every program false associations, and ranks remove them",
              r"Hits below $5\times10^{-8}$ on the raw trait, none on ranks", lambda low, high, _: f"{low:.0f}--{high:.0f}",
              lambda r: r["cell"].endswith("raw")),
        claim("C7", "HRATT is calibrated for case-control traits and has the power of REGENIE",
              r"As C1 and C2, against Firth's correction", span(2)),
        claim("C8", "Without PCs one constant is too small for variants that load on ancestry, and PCs remove that",
              "Highest over lowest fifth below 0.95 without PCs and 0.90--1.10 with them",
              lambda low, high, checks: " ".join(f"{span(2)(min(v), max(v))} {word}" for word, v in (
                  (part, [float(r["estimate"]) for r in checks if (", no PCs" in r["cell"]) == (part == "without,")])
                  for part in ("without,", "with"))))]
    binary = grouped(("LDAK-KVIK", "REGENIE Firth", "REGENIE SPA", "fastGWA-GLMM", "SAIGE", "HRATT"), lambda p: " & ".join(
        [p, *(num(cells.get((d, t, "pcs", p)), "null_chi2") for d in ("unrelated", "siblings") for t in ("cases10", "cases2")),
         *("1" if p == "REGENIE Firth" else num(pairs.get((d, t, "pcs", p, "REGENIE Firth")), "signal_ratio")
           for d in ("unrelated", "siblings") for t in ("cases10", "cases2"))]) + r" \\", 9)
    rare = {(r["design"], r["trait"], r["covariates"], r["program"], r["variants"]): r for r in compared("rare")}

    def tail(p):
        own = p == "HRATT, both options"
        ranked = rare.get(("groups", "heavy" if own else "heavy-ranked", "pcs", p, "5-40"))
        raw = None if own else rare.get(("groups", "heavy", "pcs", p, "5-40"))
        uneven = [rare.get(("groups", "unequal", "pcs", p, f"below 1%, {s} only")) for s in ("European", "West African")]
        return " & ".join([p, *("--" if r is None else r["count_5e-08"] for r in (raw, ranked)),
                           *(num(r, "rejection_1", 2) for r in uneven)]) + r" \\"
    tails = grouped(("LDAK-KVIK", "BOLT-LMM", "BOLT-LMM inf", "REGENIE", "Linear regression", "HRATT", "BOLT-style inf",
                     "HRATT, both options"), tail, 5)
    load = {(r["design"], r["covariates"], r["program"], r["fifth"]): r for r in compared("loading")
            if r["trait"] == "polygenic"}
    loading = grouped(("LDAK-KVIK", "BOLT-LMM", "BOLT-LMM inf", "REGENIE", "Linear regression", "HRATT", "BOLT-style inf",
                       "BOLT-style inf, spectral", "Exact LOCO"), lambda p: " & ".join(
        [p, *(x for c in ("nopcs", "pcs") for x in (num(load.get(("neutral", c, p, "1")), "null_chi2", 2),
                                                    num(load.get(("neutral", c, p, "5")), "null_chi2", 2),
                                                    ratio(load.get(("neutral", c, p, "5")), "ratio")))]) + r" \\", 7)
    return [table(f"programs_{k}", v) for k, v in dict(claims=claims, calibration=calibration, signal=signal, sparse=sparse, folds=folds,
                                                       binary=binary, tails=tails, loading=loading).items()]


def protocol_defaults():
    """HRATT with the defaults of the protocol, five folds and REML, beside the present ones, on the same panels."""
    cells = {(r["design"], r["trait"], r["program"]): r for r in rows("programs/cells.csv", NOW) if r["covariates"] == "pcs"}
    before, now = ({(r["design"], r["trait"], r["reference"]): r for r in rows("programs/contrasts.csv", archive)
                    if r["covariates"] == "pcs" and r["program"] == "HRATT"} for archive in (SUITE, NOW))
    out = []
    for title, reference, traits in (("Signal relative to LDAK-KVIK", "LDAK-KVIK", SIX), (
            "Signal relative to REGENIE with Firth's correction", "REGENIE Firth",
            [(d, t) for d in ("unrelated", "siblings") for t in ("cases10", "cases2")])):
        out.append(rf"\multicolumn{{6}}{{@{{}}l}}{{\emph{{{title}}}}} \\")
        for d, t in traits:
            label = {"cases10": "10\\% cases", "cases2": "2\\% cases"}.get(t, t)
            out.append(" & ".join([f"{d.capitalize()}, {label}", *(num(cells[d, t, p], "null_chi2", 3) for p in ("HRATT, protocol", "HRATT")),
                                   *(num(x[d, t, reference], "signal_ratio", 3) for x in (before, now)),
                                   num(now[d, t, "HRATT, protocol"], "signal_ratio", 3)]) + r" \\")
        out.append(r"\addlinespace")
    return [table("protocol_defaults", out[:-1])]


def he_against_reml():
    """HRATT with its heritability from HE beside REML, ten folds in both."""
    cells = {(r["design"], r["trait"], r["covariates"], r["program"]): r for r in rows("programs/cells.csv", NOW)}
    pairs = {(r["design"], r["trait"], r["covariates"], r["program"], r["reference"]): r for r in rows("programs/contrasts.csv", NOW)}
    label = {"cases10": "10\\% cases", "cases2": "2\\% cases", "unequal": "unequal variance", "heavy": "heavy tails"}
    given = [(*c, "pcs", "HRATT") for c in SIX + [(d, t) for d in ("unrelated", "siblings") for t in ("cases10", "cases2")]
             + [("groups", "unequal"), ("groups", "heavy")]]
    missing = [("siblings", "polygenic", "pcs", "HRATT, no pairs"), ("siblings", "sparse", "pcs", "HRATT, no pairs"),
               ("admixed", "polygenic", "nopcs", "HRATT"), ("neutral", "polygenic", "nopcs", "HRATT")]
    out = []
    for title, keys, he in (("Components and pairs given: HE is the default", given, ""),
                            ("Pairs or components missing: REML is the default", missing, ", HE")):
        out.append(rf"\multicolumn{{4}}{{@{{}}l}}{{\emph{{{title}}}}} \\")
        for d, t, c, p in keys:
            name = {"groups": "Two ancestries", "neutral": "Admixed, trait without ancestry"}.get(d, d.capitalize())
            name += "" if d == "neutral" else f", {label.get(t, t)}"
            name += ", pairs not given" if "no pairs" in p else ", no components" if c == "nopcs" else ""
            out.append(" & ".join([name, num(cells[d, t, c, f"{p}, REML"], "null_chi2", 3), num(cells[d, t, c, p + he], "null_chi2", 3),
                                   num(pairs[d, t, c, p + he, f"{p}, REML"], "signal_ratio", 3)]) + r" \\")
        out.append(r"\addlinespace")
    return [table("he_against_reml", out[:-1])]


SLQ_PANELS = {
    "unstructured_pc": r"Two populations, covariate, 5{,}000/29{,}998",
    "structure_in_kinship": r"Four populations, $F_{ST}=0.1$, 3{,}000/19{,}970",
    "structure_with_pcs": r"The same with covariates, 3{,}000/19{,}971",
    "h2_0.95": r"Simulated $h^2=0.95$, 3{,}000/20{,}000",
    "fewer_markers_than_samples": r"Simulated $h^2=0.95$, 3{,}000/1{,}500",
    "small_n_strong_structure": r"Six populations, $F_{ST}=0.35$, 500/3{,}910",
}


def slq():
    summary, out = json.loads(read("estimators/slq.json")), []
    for case, label in SLQ_PANELS.items():
        s = summary[case]
        at = {p: s[f"probes_{p}"]["steps_24"] for p in (12, 48)}
        cells = [f"{v['mean']:.4f} $\\pm$ {v['sd']:.4f} ({v['max_abs_error']:.4f})" for v in at.values()]
        steps = max(v["max_abs_change_vs_96_steps"] for v in at.values())
        out.append(" & ".join([label, f"{s['exact_h2']:.4f}", *cells, sci(steps)]) + r" \\")
    return [table("slq", out)]


# ----------------------------------------------------------------------
# Weighted and case-control validations
# ----------------------------------------------------------------------
Q, B = "quantitative", "binary"


def relative(value, nominal):
    v = float(value)/nominal
    return f"{v:.2f}" if v < 10 else f"{v:.0f}"


def aggregate(name):
    """Of the new runs: pooled rates by (fst, architecture, trait, prevalence, scenario, covariates, method, variant, stratum)."""
    index = {}
    for r in rows(name, NOW):
        prevalence = None if r["prevalence"] in ("", "None") else float(r["prevalence"])
        key = (float(r["fst"]), r["architecture"], r["trait"], prevalence, r["scenario"], r.get("covariates", "c"),
               r["method"], r["variant"], r["stratum"])
        if key in index:
            raise ValueError(f"Duplicate aggregate row for {key}")
        index[key] = r
    return index


def left_out():
    """Replicates of the weighted study without a converged fit, per cell and method. A failed fit is an error,
    except for the in-sample case-control scores, whose failures the protocol allows."""
    out = {}
    for r in rows("followups/statuses.csv", NOW):
        if r["status"] == "failed" and r["method"] != "hratt-bin-insample":
            raise ValueError(f"Failed fit: {r}")
        if r["status"] != "ok":
            cell = (float(r["fst"]), r["architecture"], r["trait"], float(r["prevalence"]) if r["prevalence"] else None,
                    r["scenario"], r["covariates"])
            out.setdefault((cell, r["method"]), set()).add(int(r["rep"]))
    return out


def null(index, cell, method, variant="p", stratum="maf>=0.01", missing=()):
    row = index.get((*cell, method, variant, stratum))
    if row is None or int(row["replicates"]) != 30 - len(missing):
        raise ValueError(f"Expected {30 - len(missing)} null replicates for {cell}, {method}, {variant}, {stratum}")
    return row


def cell_label(cell):
    fst, _, trait, prevalence, scenario, covariates = cell
    return ((f"{100*prevalence:g}\\%, " if trait == B else "") + scenario.replace("-", " ")
            + (f", $F_{{ST}}={fst:g}$" if fst else "") + (", PCs" if covariates == "c+PCs" else ""))


def two_sided(index, cell, method, variant="p", missing=()):
    """lambda_GC and rates over nominal: 1e-3 for MAF 1-5% and above 5%, 1e-4 for all."""
    low, common, pooled = (null(index, cell, method, variant, s, missing) for s in ("maf<0.05", "maf>=0.05", "maf>=0.01"))
    return [f"{float(common['lambda_gc']):.3f}", relative(low["rate_0.001"], 1e-3), relative(common["rate_0.001"], 1e-3),
            relative(pooled["rate_0.0001"], 1e-4)]


def blocks(cells, entries, values, rule=r"\addlinespace"):
    out = []
    for cell in cells:
        out += [" & ".join([cell_label(cell) if k == 0 else "", label, *values(cell, *entry)]) + r" \\"
                for k, (label, *entry) in enumerate(entries(cell))]
        out.append(rule)
    return out[:-1]


def weights():
    """Selection and case-control tables: effects at the QTL, then null rejection of quantitative and binary traits."""
    index, out = aggregate("followups/aggregate.csv"), left_out()
    f1 = {(tuple(r["cell"]), r["method"], r["estimand"]): r
          for r in json.loads(read("followups/criteria.json", NOW))["F1"]["all_methods"]}
    chi2 = {}
    for s in json.loads(gzip.decompress(read("followups/cases.json.gz", NOW))).values():
        c = s["config"]
        if c["architecture"] == "mixed":
            cell = tuple(c[k] for k in ("fst", "architecture", "trait", "prevalence", "scenario", "covariates"))
            for method, m in s["methods"].items():
                if c["rep"] not in out.get((cell, method), ()):
                    chi2.setdefault((cell, method), {})[c["rep"]] = m["qtl"]["chi2"]

    def effects(cell, method):
        r = f1[cell, method, "population_log_or" if cell[2] == B else "within_slopes" if cell[0] else "population_slopes"]
        reps, expected = chi2.get((cell, method), {}), sorted(set(range(1, 11)) - out.get((cell, method), set()))
        if r["replicates"] != len(expected) or sorted(reps) != expected or any(len(v) != 10 for v in reps.values()):
            raise ValueError(f"Expected replicates {expected} with 10 QTL for {cell}, {method}")
        return [f"${100*r['relative_bias']:+.1f}$ ({100*r['mcse']:.1f})", f"{fmean(x for v in reps.values() for x in v):.1f}"]
    mixed = blocks([(0., "mixed", Q, None, s, "c") for s in ("S0", "S1", "S2", "S3")]
                   + [(.05, "mixed", Q, None, s, c) for s, c in (("S0", "c"), ("S0", "c+PCs"), ("S4", "c+PCs"))]
                   + [(0., "mixed", B, .05, s, "c") for s in ("S0", "S5-1:4")],
                   lambda cell: [("HRATT", "hratt"), ("in-sample scores", "hratt-insample"), ("weighted HRATT", "hratt-w"),
                                 ("weighted LS", "wls-w")] if cell[2] == Q else
                   [("HRATT", "hratt-bin"), ("in-sample scores", "hratt-bin-insample"), ("weighted HRATT", "hratt-bin-w"),
                    ("logistic", "logistic") if cell[4] == "S0" else ("weighted logistic", "logistic-w")], effects)

    def tests(cell):
        """The weighted test (unweighted in binary S0) and what replaces its tails, variance or allele frequencies."""
        _, _, trait, _, scenario, covariates = cell
        method = ("hratt-bin" if scenario == "S0" and not cell[0] else "hratt-bin-w") if trait == B else "hratt-w"
        if scenario == "S4" and covariates == "c":
            return [("HRATT", method)]
        return [("HRATT", method), *([("doubled tails", method, "p_doubled")] if trait == B else []),
                ("normal tails", method, "p_normal"),
                *([("sandwich (HC0)", method, "p_hc0")] if trait == Q else []),
                *([("model-based variance", method, "p_model")] if method == "hratt-bin" else []),
                *([("no weights", method.removesuffix("-w"))] if scenario.startswith("S5") or (trait == Q and not cell[0]) else []),
                *([("pooled frequencies", f"{method}-pooled")] if scenario == "S4" else [])]

    def tails(cell, method, variant="p"):
        missing = out.get((cell, method), ())
        r = null(index, cell, method, variant, missing=missing)
        return [f"{float(null(index, cell, method, variant, 'maf>=0.05', missing)['lambda_gc']):.3f}",
                *(relative(r[f"{side}_ratio_{a}"], 1) for a in ("0.001", "0.0001") for side in ("up", "down"))]
    quantitative = blocks([(0., "null", Q, None, s, "c") for s in ("S0", "S1", "S2", "S3")]
                          + [(.05, "null", Q, None, s, "c+PCs") for s in ("S0", "S1", "S4")]
                          + [(.05, "null", Q, None, "S4", "c")], tests,
                          lambda cell, method, variant="p": two_sided(index, cell, method, variant, out.get((cell, method), ())))
    binary = blocks([(0., "null", B, k, "S0", "c") for k in (.01, .05, .2)]
                    + [(0., "null", B, .05, s, "c") for s in ("S1", "S2", "S3", "S5-1:1", "S5-1:4")]
                    + [(.05, "null", B, .05, s, "c+PCs") for s in ("S0", "S4")] + [(.05, "null", B, .05, "S4", "c")],
                    tests, tails)
    return [table("weights_effects", mixed), table("weights_quantitative", quantitative), table("weights_binary", binary)]


def regmap():
    names = {"avrPphB": r"\emph{avrPphB}", "avrRpm1": r"\emph{avrRpm1}", "avrRpt2": r"\emph{avrRpt2}", "avrB": r"\emph{avrB}",
             "FRI": "FRI expression", "Na23": "Na", "Mo98": "Mo", "FLC": "FLC expression"}
    n = {r["phenotype_id"]: r["n"] for r in rows("atwell/scans.csv") if r["method"] == "exact"}
    genes = {}
    for r in rows("atwell/windows.csv") + [r for r in rows("atwell/windows.csv", NOW) if r["estimator"] == "reml"]:  # the default there
        genes.setdefault((r["phenotype_id"], r["gene"]), {})[r["method"]] = r
    out = []
    for (trait, gene), by in genes.items():
        r = by["exact"]
        cells = [f"{sci(float(by[m]['best_p']))} ({by[m]['genome_rank']})" + ("" if by[m]["recovered"] == "True" else r"$^\dagger$")
                 for m in ("exact", "bolt-inf", "hratt", "ols+pcs")]
        out.append(" & ".join([names[r["trait"]] + ("" if r["criterion"] == "True" else "$^*$"), gene, n[trait], *cells]) + r" \\")
    return [table("atwell_controls", out)]


def scalability():
    """Median seconds of the usual and the reduced path. For PGEN the usual path is the faster dense reader."""
    records = json.loads(read("scalability/measurements.json")) | {"gram": json.loads(read("scalability/gram.json", NOW))}
    workloads = (("PGEN scan, four traits, 98\\% sparse records", 16385, 4096, "sparse-panel", ("packed", "int8"), "native"),
                 ("PGEN scan, four traits, 49\\% sparse records", 16385, 4096, "mixed-control", ("packed", "int8"), "native"),
                 ("PGEN scan, four traits, common variants", 16385, 4096, "dense-control", ("packed", "int8"), "native"),
                 ("PGEN scan, one trait, 97\\% sparse records, TSV output", 500000, 1024, "highn-file", ("packed", "int8"), "native"),
                 ("BOLT-style inf, four traits, one by one or as a matrix", 2048, 4096, "bolt", ("independent",), "batch"),
                 ("HRATT, 2~MB for Gram matrices, rebuilt or on disk", 4096, 6144, "gram", ("partial",), "spill"))
    out = []
    for label, n, m, task, usual, reduced in workloads:
        by = {}
        for r in records["pgen"] + records["bolt"] + records["gram"]:
            if r["task"] == task:
                by.setdefault(r["mode"], []).append(r["seconds"])
        before, after = min(median(by[mode]) for mode in usual), median(by[reduced])
        out.append(" & ".join([label, *(f"{v:,}".replace(",", "{,}") for v in (n, m)), f"{before:.3f}", f"{after:.3f}",
                               f"{before/after:.1f}"]) + r" \\")
    return [table("scalability", out)]


def cost():
    # Times are from the rounds with HRATT's present defaults. Peaks are from the quiet run: under memory pressure they read too low.
    cells, quiet, now = {}, rows("cost/measurements.csv"), rows("cost/measurements.csv", NOW)
    timed = {r["program"] for r in now}
    for k, column, source in ((0, "wall_seconds", now + [r for r in quiet if r["program"] not in timed]), (1, "peak_gib", quiet)):
        for r in source:
            cells.setdefault((int(r["samples"]), r["program"].removesuffix(" again")), ([], []))[k].append(float(r[column]))
    names = ("HRATT-HE", "HRATT-REML", "BOLT-style inf", "Exact LOCO", "LDAK-KVIK", "BOLT-LMM", "REGENIE")
    out = []
    for n in sorted({n for n, _ in cells}):
        line = [f"{n:,}".replace(",", "{,}")]
        for name in names:
            runs = cells.get((n, name))
            line.append("--" if runs is None else f"{median(runs[0]):.1f} / {median(runs[1]):.2f}")
        out.append(" & ".join(line) + r" \\")
    return [table("cost", out)]


def main():
    outputs = geometry() + programs() + protocol_defaults() + he_against_reml() + slq() + weights() + regmap() + scalability() + cost()
    generator = Path(__file__).resolve()
    (OUT / "suite_table_manifest.json").write_text(json.dumps({
        "purpose": "Render archived evidence only; no simulation or fitting", "inputs": dict(sorted(INPUTS.items())),
        "generator_sha256": hashlib.sha256(generator.read_bytes()).hexdigest(),
        "outputs": {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in outputs}}, indent=2) + "\n")


if __name__ == "__main__":
    main()
