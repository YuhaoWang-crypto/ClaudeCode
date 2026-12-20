# Verification protocol — the BootLoops gates applied to this pipeline

The twelve vendored BootLoops skills (`.claude/skills/<name>/`, see
`.claude/skills/BOOTLOOPS_NOTICE.md`) state the discipline in general terms.
This file is the translation layer: which gate binds which module here, what
this pipeline already satisfies, and where it does not. Read the vendored
SKILL.md for the rule; read this for where it lands.

The honesty labels (✅ rigorous / ⚠️ hypothesis) that `SKILL.md` already
enforces are the *reporting* half. The gates below are the *earning* half —
what a claim must survive before it may wear ✅.

---

## 1. acceptance-gate → every reproduction and every biomarker claim

The gate's core demand — *survive a check that could have failed, run by a
route that could not have known the answer* — maps onto two claim types here.

**Literature reproductions (M15, M20, M20b).** M15 reproduces the Markevich
2004 bistable window `[39.25, 57.38]` nM and the three-state table. Status
against the gate:

| Gate step | M15 status |
|---|---|
| 1. never-fit points | ⚠️ **partially violated**: `Km5 ≈ 78` nM was *back-solved* from the report's OFF steady state. Values derived from that OFF state cannot certify it. |
| 2. independent route | ✅ **met by M20b**: the curated BioModels SBML (BIOMD27) gives `Km5 = 78` independently, simulated through libRoadRunner — different code, different source. |
| 4. precision rerun | ⚠️ not run; the bisection tolerance was never raised and the digit count re-counted. |
| 5. controls | ✅ positive control is M18 (titration across the known bifurcation recovers the peak); ⚠️ no negative control — no perturbed-parameter run has been watched to *break* the window. |

The missing pieces are cheap and specific: re-run the fold bisection at a
tolerance decade tighter and record how many digits of `39.25 / 57.38`
actually stabilize, and perturb one `k_cat` to confirm the window moves.

**Biomarker claims (M16–M19, M21, M22).** Here "the independent route" is not
a second evaluator but a second *kind* of evidence. The eigenvalue τ = −1/λ_max
comes from the Jacobian; the variance and lag-1 autocorrelation come from
Langevin simulation. These are genuinely disjoint computations, and their
agreement (τ diverging where SD/AR1 peak) is the pipeline's strongest internal
check. **Record the two numbers side by side**, as M18 does, rather than
reporting only the statistic.

**Digit discipline.** BootLoops' thirty-digit bar does not transfer: this is a
noisy biology pipeline, not a loop integral. Scale it, do not drop the
structure. The usable bar here: a reproduction claim states how many decimals
match and at what solver tolerance; a biomarker claim states the peak ratio
*and* the baseline it is a ratio of (the 4.9× of M18, not "a clear peak").

---

## 2. planted-truth → M18 is the model; generalize it

M18 is already a textbook planted-truth control: the M15 switch generates
synthetic truth, the known answer (the bifurcation at 39.25 nM) is written
down first, and **the analysis code is identical to M17's**, which is the clause
that makes it count. Two gaps against the full protocol:

- **Order.** M18 was built *after* M17's negative real-data result, to resolve
  its ambiguity. That is the honest reason, and the finding stands — but the
  protocol's step 0 (freeze controls before opening real data) was not met. For
  any *new* pathway, plant first.
- **Corruption catches.** Step 2 is unrun. No deliberately broken input has
  been fed to the early-warning statistics — no shuffled time axis, no
  row-swapped trace, no truncated series. Until one has been, the statistics
  have never been shown to *fail*. Cheap fix, large value: phase-randomize a
  real ERK trace and confirm the lag-1 autocorrelation rise disappears.

**Standing order for new pathways** (`adding-a-pathway.md`): plant a known
saddle-node, recover its location through the full `m19.bistable_window` path,
*then* run the real system.

---

## 3. independence-bookkeeping → the Km5 ledger, and the M10 overturn

The one-way contamination rule is the sharpest gate for this repository,
because it names exactly what happened with `Km5`:

```
value:     Km5 = 78 nM
accuracy:  2 significant figures
generator: back-solved from the uploaded report's OFF steady state
           (M=437.73, Mp=12.85, Mpp=49.42 @ MAPKK=50)
contacts:  fed M15's rate law  -> MAY NOT certify M15's OFF state
certified: independently by BIOMD0000000027 (M20b), which states Km5=78
           without reference to the report
date:      recorded retrospectively (the protocol wants this at creation)
```

That last-but-one line is the gate passing: M20b is the disjoint route, and
the repository should keep saying so rather than citing the self-consistency
of the two-equation check alone. The two-equation consistency (dM=0 *and*
dMpp=0 both satisfied) is real evidence but it is **internal** — in the
protocol's vocabulary, self-consistency mistaken for a control.

**M10 is the pipeline's independence success story.** Boltz `opt_score`
(ρ=+0.60) and `binding_confidence` (ρ=−0.20) were tested against measured
ChEMBL IC50 values that fed no ranking. The oracle was disjoint, the gate
could fail, and it *did* — M7's ranking was overturned. Keep that framing in
the report: a fired gate is the record's most valuable entry.

**Open ledger items.** Every externally fetched value (ChEMBL IC50s, the
Pertz EKAR traces, BioModels SBML) needs a birth record with its accession and
retrieval date. The EKAR data is fetched at runtime and not vendored, so a
pinned commit for `dmattek/shiny-timecourse-inspector` belongs in
`data-access.md` — without it, the M17 numbers are not reproducible.

---

## 4. reading-contract → the literature parameters and the data-availability findings

Every parameter taken from a paper (`Km1=50, Km2=500, Km3=22, Km4=18`;
`k_cat` values; `[MAPK]=500, [MKP3]=100`) is an extracted fact and needs a
locator at the contract's resolution — the report cites "Markevich 2004 Fig. 3",
which is a locator, and the DOI, which is bibliographic identity. That clears
the bar. What does not automatically clear it: any parameter in
`m19_switch_library` or `m20_literature_bistable` described as "classic" or
"literature-grounded" without a figure or table pointer. M19's own caveat is
honest about this (⚠️ mechanistic forms parameterized by pathway biology, not
fitted) — the contract's requirement is that the caveat travel with every
*restatement*, not sit only in the module note.

The **data-availability findings** (idr0064 single-dose-only, no deposited
single-cell trajectories; Albeck-Lab repositories are analysis code) are
negative claims, and the contract scopes them to the search performed. They
are already written that way — "actually listed the repositories", "checked
the annotation table" — which is the correct form. Keep the search describable
and dated; a negative claim about a public archive rots as the archive changes.

---

## 5. timing-discipline → the one gate this pipeline has not needed, yet

Nothing here has run long: the modules are seconds-to-minutes. The gate binds
the moment one of the realistic next steps is taken — re-tracking IDR imaging
for Goglia, or a parameter sweep over a multi-variable literature model. Both
are the shape the protocol warns about: a measured pilot first, with the
projection and its provenance written down, and a restructure rather than an
overnight run if the projection exceeds a couple of hours. For re-tracking in
particular, pilot on one well and project from the measured per-well rate.

---

## 6. tool-stewardship → already the house style; keep it

`SKILL.md` already routes new work to the generic engines
(`m19.bistable_window`, `m21.find_hopf`, `m4.benettin_lle`, `m17._ar1`) rather
than re-derivation, which is the ladder's "use as-is" rung. Two habits to hold:
the "hard-won gotchas" list *is* the four-question page's fourth question
(what the output means and how it misleads) — every new gotcha goes there the
day it is found, not later. And when a module supersedes another's conclusion
(M10 over M7, M20b over M15's back-solve), the superseded claim keeps a
pointer rather than being quietly dropped.

---

## 7. The research skills → when they apply here

- **prose-lint** — before `REPORT.md` or the HTML summary is circulated.
  Directly relevant: this report quotes many numbers across several surfaces
  (module notes, tables, the HTML report), and the linter's number-discipline
  pass exists for exactly that drift.
- **ref-check** — before any bibliography ships. The report cites DOIs, PMIDs
  and BioModels accessions inline; these are the entries to verify against
  canonical records rather than against each other.
- **lit-review** — required before any novelty claim. The strongest candidate
  claim here ("critical slowing as a cross-pathway biomarker") sits in a large
  and old literature (Scheffer, Chen–Aihara, Gutenkunst–Sethna); the protocol
  exists to keep that claim scoped to what is actually new, which is plausibly
  the *pipeline*, not the phenomenon.
- **referee-sim** — the audience that will object hardest is the experimental
  one, and its objection is already known and recorded: the decisive dataset
  does not exist yet (M17). A referee pass would check that this answer sits
  where that reader looks, which is the abstract, not module 17 of 22.
- **prove-protocol** — not applicable; nothing here is a theorem-proving task.

---

## Checklist — before a new claim enters REPORT.md

- [ ] Claim labeled ✅ or ⚠️, and the label matches what was actually run.
- [ ] If it reproduces a published number: the source, a locator, how many
      decimals match, and at what solver tolerance.
- [ ] If any input was back-solved from the target, the independent route that
      re-derives it is named — or the claim is ⚠️, not ✅.
- [ ] If it is a biomarker claim: the Jacobian number (τ, λ_max) and the
      statistic (SD, AR1, spectrum, ISI) reported together, with the peak
      stated as a ratio to its named baseline.
- [ ] A control that could have failed was run, and it is said which.
- [ ] Negative claims scoped to the search actually performed, with the date.
- [ ] A superseded earlier claim carries a pointer to what replaced it.
