# The mixmogam benchmark suite: what it measures, and what it does not

[README.md](README.md) lists the current studies and their commands. This page
says which kind of question each driver answers, what the evidence can
support, how to add a driver, and where the suite is still blind.

## Four kinds of evidence

| Kind | Question | Drivers | What it can support |
|---|---|---|---|
| Invariants | Do two ways of computing the same thing agree? | `gcta_anchor.py`, `run_benchmarks.py`, `slq_defaults.py`, `hratt_he_validation.py`, `scale_study.py` arm A | That the code computes the intended estimator |
| Statistics | Is a test calibrated, and what does it find? | `programs.py`, `denominator_geometry.py`, `hratt_followups.py`, `hratt_weights_binary.py`, `atwell_controls.py` | Error rates, signal and bias under a known truth, against the official programs |
| Cost between programs | What do time and memory do as samples grow? | `program_cost.py`, `scale_study.py` arm C, `scaling_ladder.py` | Ratios within one archive, and exponents in the range measured |
| Cost between versions | Is a change faster? | `revision_pairs.py`, `efficiency_paired.py` | A speed claim, when outputs agree and the ratio exceeds the noise between equal runs |

## Gaps

| Gap | Status |
|---|---|
| Comparisons with the programs users know | Closed on 28 December 2026 for LDAK-KVIK, BOLT-LMM, REGENIE, fastGWA and SAIGE. Quickdraws needs a GPU and is open |
| Relatives | Full sibs in `programs.py`. Larger pedigrees and cryptic relatedness are open |
| Information per segment | The simulated samples have N·h²/M near 0.9. Biobanks reach 3 and more, where polygenic scores gain more signal |
| Real human data | Open for complete mixed-model scans. Expression traits test the tail only |
| Genome-wide step 1 beyond 100,000 people | Open. The largest PGEN scan tests 1,024 variants from a saved fit |

## Archive layout and rules

New drivers write one layout, so runs can be compared:

```
benchmarks/results/<run-id>-<name>/
  manifest.json        command, arguments, versions, plan hash, panel definitions
  plan.md              the protocol the run followed (copied, hashed)
  src/                 source snapshot: snapshot.json (commit and file hashes
                       on a clean tree, otherwise a file copy), the driver, the plan
  measurements.csv     one row per measured fit
  <arm>/               per-arm results, logs, per-variant outputs, comparisons
  README.md            a human-readable summary of the same numbers
```

Two policies keep new archives small without weakening provenance.
`_harness.snapshot()` records the commit and the SHA-256 of every package
`.py` file when the tree matches HEAD (checking `git diff HEAD` and the
untracked files), and copies the files only for dirty or non-git trees or
when a caller passes `copy_files=True`. Evidence tracked in git is a
compact bundle by default — the selected records a claim needs, with a
manifest mapping each one to the full local archive it was copied from
(the October, dev11 and dev13 bundles follow this); the full archive
stays on local storage, as the dev5 run does on Extreme SSD. Historical
tracked archives are immutable: the policy applies to new runs, it does
not rewrite old ones.

Every measurement follows three rules.

1. One measurement is one fresh process. Wall time, user and system CPU
   time and peak resident set size come from the child's own operating
   system counters (`os.wait4`), never from Python allocation tracing.
   The `wait4` form applies to the subprocess-harness drivers; the few
   in-process drivers name their own counters instead (Atwell reads
   process `getrusage`, Mailman times products in-process, and the dev13
   allocation check uses tracemalloc for traced bytes, not RSS).
2. The configuration is stated, not implied: threads, native-library
   limits, memory budgets, storage format and package versions are in the
   manifest and in every row.
3. A number that can be checked against an invariant is checked: the
   scale study compares every configuration with a reference
   configuration of the same method and reports the difference, instead
   of asserting that the configuration does not matter.

Drivers that answer a scientific question have a protocol written before
the first measurement (`*_plan.md`). The archive keeps its hash, so a
later reader can tell a prespecified protocol from one written after the
fact. `_harness.py` holds the shared infrastructure. Older drivers keep their
own copies.

Timings add four rules. Every fit waits until the one-minute load is below 3,
the order of programs rotates between repeats, and one program runs twice in
each repeat to show the noise between equal runs. A ratio inside that noise is
no difference. Before a program is timed, look up which maths library it loads
(`DYLD_PRINT_LIBRARIES=1` on macOS, `ldd` on Linux), and compare its times with
the last archive.

## Limits

* One workstation, haplotypes of a few hundred donors and one real panel.
  Nothing here is a calibration study of a human cohort.
* The dense exact scan is affordable to a few thousand samples. Above that the
  two-step methods are compared with each other.
* Timings from different archives are not comparable. Ratios within one
  archive are.
* Programs that run under emulation can be compared on their statistics and
  not on their speed.
* The ladder varies the number of samples at 20,000 variants with LD in blocks
  of 100. Longer LD costs more per variant.
