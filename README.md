# grn-pipeline

A small, fully-runnable pipeline that applies four "irreducibility / symmetry"
mathematical tools to gene-regulatory and metabolic networks, on concrete
literature-grounded systems where every number is *computed*, not asserted.

| Module | Tool | System | Key result |
|---|---|---|---|
| `m1_symmetry` | graph automorphism → quotient | RTK/RAS/RAF/MEK/ERK | \|Aut\|=S₃; 9→7 nodes (3 RAS paralogues → 1 core) |
| `m2_crnt` | CRNT deficiency δ | A⇌B⇌C vs Schlögl | δ=0 monostable / δ=1 bistable switch |
| `m3_efm` | elementary flux modes | 4-metabolite network | 3 irreducible flux generators span the cone |
| `m4_dnb_lyapunov` | DNB / critical slowing / Lyapunov | 2-gene fold bifurcation | LLE→0, SD/autocorr/DNB rise at tipping point |
| `m5_kras_real` | symmetry breaking on a real target | KRAS G12C + covalent drugs (ChEMBL/Boltz/Inductive Bio) | covalent G12C drug breaks paralog symmetry S₃(6)→S₂(2) |
| `m6_integrate` | binding → network stability | sotorasib vs adagrasib | real ChEMBL+Boltz binding → engagement → DNB biomarker |
| `m7_screen` | Boltz-2.1 library screen | 10 G12C ligands (ChEMBL) | ranked by binding; 4 analogues out-rank sotorasib |
| `m8_clinical` | biomarker → trial endpoints | CodeBreaK 100 (NCT03600883) | layers mapped to ORR/DOR, PFS/OS, Cmax/AUC, QTc |
| `m9_occupancy` | PK occupancy → μ calibration | sotorasib (IC50=30 nM) | 98% occupancy at approved dose → network near tipping |
| `m10_validate` | Boltz ranking vs ChEMBL truth | 5 G12C ligands w/ measured IC50 | opt_score tracks potency (ρ=+0.6); binding_confidence doesn't (ρ=−0.2) |
| `m11_fibration` | input-tree fibration (Morone) | expanded MAPK paralogue graph | 27→11 fibers; generalises M1 automorphism to fiber representatives |
| `m12_dualphos` | real ERK double-phospho core | Markevich-style mass-action | CRNT deficiency δ=2; bistable ERK switch; EFM = 2 futile cycles |
| `m13_fim_sloppy` | FIM / sloppy / stiff axes | ERK dual-phospho ODE | sloppy spectrum (38 orders); flux-ratio observables load best |
| `m14_atlas` | 18-pathway systematic atlas | JAK-STAT…mevalonate | fibration compression + biomarker class per pathway; JAK-STAT top (3.0×) |
| `m15_markevich_mm` | exact Markevich 2004 MM ERK cycle | published parameters (JCB 2004) | reproduces bistable window [39.25, 57.38] nM + 3-state table to the decimal |
| `m16_erk_dnb` | DNB / critical slowing on the real switch | M15 saddle-nodes 39.25/57.38 nM | λ_max→0, τ≈4720 s at boundaries; SD/autocorr/DNB rise (early warning) |
| `m17_realdata` | validate M16 on real single-cell ERK imaging | Pertz-lab EKAR traces (FGF pulses + EGF dose) | lag-1 autocorr rises before ERK pulses (p≈0.004); variance flat; EGF all supra-threshold — partial validation |
| `m18_titration_benchmark` | positive control: MEKi titration across the real bifurcation | simulated from M15 Markevich switch | variance & lag-1 autocorr PEAK near threshold (≈5×), tracking τ — pipeline is sensitive, not blind |
| `m19_switch_library` | migrate the critical-slowing engine to many pathways | 10 canonical bistable switches (MAPK, Rb-E2F, apoptosis, Cdc2, CaMKII, Wnt, Cdc42, lac, Schlögl, master-TF) | 10/10 show variance+autocorr rising to their saddle-node — biomarker is universal to the bifurcation |
| `m20_literature_bistable` | multi-variable literature switches + hysteresis | Rb-E2F (Yao 2008), apoptosis (Eissing 2004) topology | bistability + hysteresis loops reproduced; eigenvalue→0 at folds (exact params not open-access-fetchable) |
| `m21_oscillators` | extend framework to oscillatory (Hopf) pathways | Goodwin (circadian), p53-Mdm2, Brusselator (glycolytic) | approaching Hopf: variance rises AND a spectral peak sharpens at the intrinsic frequency — distinct from saddle-node |
| `m20b_biomodels_exact` | fetch + simulate EXACT curated models (fills M20 gap) | Markevich2004 (BIOMD27), Legewie2006 apoptosis (BIOMD102) | download method = biomodels GitHub mirror + libRoadRunner; official Km5=78 confirms hand-coded M15 (states to the decimal); Legewie caspase switch bistable in XIAP synthesis |
| `m22_snic_mixed` | mixed bifurcation: saddle-node ON a limit cycle (SNIC) | θ / Ermentrout-Kopell normal form (cell-cycle / excitable) | finite-amplitude spikes whose period diverges (T~π/√I, log-log slope −0.50; frequency→0) — signature distinct from both Hopf and pure saddle-node; ISI mean+CV both grow |

## Run

```bash
pip install numpy scipy networkx matplotlib
python3 -m grn_pipeline.run_all       # full pipeline + figures
python3 -m grn_pipeline.m1_symmetry   # or any single module
```

Figures are written to `figures/`. A full write-up with numbers, rigour
labels, and the interpretation (including the Lyapunov-exponent biomarker
question) is in [`REPORT.md`](REPORT.md).

## `illumina_cro/` — open-asset replacements for Illumina's post-sequencing analysis lines

**Start here:** `python3 -m illumina_cro.build_overview` renders the single overview page that
indexes everything — the five published reports, the nine business lines, the five molecular
evidence layers, the two client deliverable templates, and two tables that matter more than any
metric: the **prediction ledger** (eight predictions stated before their runs: 3 held, 2 partial,
1 not supported, 2 unresolvable) and the **silent-failure bugs** (five defects that returned wrong
answers without erroring — a cached empty fetch, two coloc windows that excluded their own peak,
a star-allele reference fallback, and a verdict that filed "could not be tested" under "not
supported").

Nine runnable demos, one per Illumina post-sequencing business line. Each follows the same
pattern: pre-computed public references and pre-trained models are the fixed asset, ONE client
sample is projected onto them, and the result is checked against public ground truth.

| Module | Illumina line | Open assets | Validation (computed, not quoted) |
|---|---|---|---|
| `d1_pgx_sv` | ① DRAGEN star-allele / SV | CPIC allele definitions, 1000G 3202 | allele freqs vs CPIC published: r=0.93, MAD 0.037 |
| `d2_variant_ai` | ② PrimateAI-3D / SpliceAI | AlphaMissense, SpliceAI, CADD, REVEL, ESM2-650M | 2179 ClinVar missense: AUROC 0.966 (AlphaMissense), consensus 0.959; SpliceAI 0.985 on non-canonical splice |
| `d3_rare_disease` | ③ Emedgene XAI | HPO + Resnik IC, gnomAD constraint, ClinVar, GIAB HG002 background | 30 simulated probands: top-1 90%, top-5 100% (pheno-only 37%) |
| `d4_tumor_cgp` | ④ TSO500 / Connected Insights | TCGA/cBioPortal, COSMIC SBS v3.4, CIViC, Cancer Hotspots, ClinicalTrials.gov | TMB ρ=0.990 vs cBioPortal; panel-vs-WES 10 mut/Mb agreement 0.942; MSI AUROC 0.968 |
| `d5_signature_engine` | ⑤ Correlation Engine | LINCS L1000 consensus sigs, GEO perturbations, Repurposing Hub | cross-platform same-drug AUROC 0.625, top-5% recall 0.264 (random 0.05) |
| `d6_qtl_coloc` | ⑥ QTL / Connected Multiomics | GLGC LDL sumstats, eQTL Catalogue GTEx liver, 1000G EUR LD | SORT1 PP.H4=1.000; rs12740374 PIP=1.00 in both traits; MR direction matches Musunuru 2010 |
| `d7_prs_impute` | ⑦ PRS Predict + imputation | PGS Catalog locked weights, 1000G haplotype panel | ancestry percentile shift; Li–Stephens imputation concordance by MAF vs baseline |
| `d8_methylation` | ⑧ 5-Base / EpiSign | Horvath / Hannum / PhenoAge / Zhang clocks (pyaging weights) | GSE87571 (n=365): Horvath r=0.974, MAE 3.69 y; sex inference 0.995 |
| `d9_crispr_offtarget` | ⑨ CRISPR off-target | hg38, Doench 2016 CFD matrices, Hsu 2013 MIT, GUIDE-seq truth | CFD AUROC 0.911 vs MIT 0.677 vs mismatch-count 0.734 |

```bash
pip install numpy pandas scipy matplotlib scikit-learn statsmodels pysam torch fair-esm py2bit
python3 -m illumina_cro.d4_tumor_cgp     # any single demo
python3 -m illumina_cro.build_site       # render results/*/summary.json into site/index.html
```

### Client deliverable template (D4)

`illumina_cro/deliverables/d4_cgp/` packages the tumour-CGP demo the way a CRO would hand it
to a research customer: a designed single-file `report.html`, a schema-versioned `report.json`
for LIMS ingestion, tiered-variant / evidence / trial CSVs, the figure, the cohort validation
numbers, and a `manifest.json` carrying SHA-256 checksums plus the database-version snapshot
that makes a run reproducible and auditable. `SERVICE_SPEC.md` is the service side: inputs,
QC gates, deliverable list, measured analytical performance, TAT, pricing dimensions, change
control and compliance. Three worked samples (MSI-H CRC, EGFR-driven LUAD, BRCA1-LoF OV).
Research use only — not a clinical report.

```bash
python3 -m illumina_cro.d4_client_report          # rebuild all packages
python3 -m illumina_cro.d4_client_report CRC_MSI_H
```

`illumina_cro/deliverables/d6_gwas2gene/` does the same for the target-causality demo, keyed by
locus instead of sample. Each package carries a **rule-based verdict** on the nominated gene —
supported / not supported (distinct causal variant) / insufficient evidence — with the threshold
rule printed in the report so a reviewer can argue with the rule rather than a black box.
"Insufficient evidence" is a first-class result: HMGCR, a statin target, gets that verdict because
liver steady-state expression is the wrong evidence layer for it, and the report says which layer
to add instead. Every batch ships the SORT1 positive control so the pipeline proves it reproduces
a known answer. `SERVICE_SPEC.md` covers tiers, TAT, pricing dimensions, and the two method risks
clients must be told about (out-of-sample LD overconfidence; the boundary of a negative result).

```bash
python3 -m illumina_cro.d6_client_report          # all loci
python3 -m illumina_cro.d6_client_report SORT1_1p13
```

`d6b_sqtl.py` tests the interpretive hypothesis the D6 HMGCR report put in writing — that the
mechanism is splicing-mediated and therefore invisible to a cis-eQTL. It is a falsifiable test and
it partly failed: in GTEx liver all four molecular layers (ge / exon / txrev / leafcutter) were
tested and none is significant (permutation p_beta 0.42–0.67), so switching layers does not rescue
the target in that dataset. But scanning the 20 largest leafcutter datasets finds a significant
HMGCR intron sQTL in 7 of them (strongest GEUVADIS LCL n=445, p_beta 4.4e-08), oesophagus mucosa
colocalises with the LDL GWAS at PP.H4=0.796, and the coloc lead variant in both datasets is
rs3846662 — the literature exon-13 skipping variant. So the liver negative is better explained by
power (n=208) than by absence of splicing regulation, and the actionable lesson is that "add an
sQTL layer" is not enough: it has to be an adequately powered one. The result ships as Appendix A
of the HMGCR deliverable.

```bash
python3 -m illumina_cro.d6b_sqtl
```

`d6c_pqtl.py` adds the protein layer (Sun 2018 INTERVAL SomaScan, n=3301) and the
epitope-artefact screen. Three results shape how the layer is reported: only 2 of 6 candidate
genes have a probe at all, so "not measured" is kept as a third state distinct from "measured
and null"; SORT1's permutation-significant pQTL lead is an indel absent from the LDL GWAS, so it
is dropped at harmonisation and its protein signal is never actually evaluated by the
cross-layer coloc (PP.H4 0.021) — variant-representation normalisation has to come first; and the
PAV screen, which returns "no common PAV" for both measured genes, carries a positive control
(TM6SF2 rs58542926 p.Glu167Lys) proving the screen still detects a known PAV. Only an aptamer
platform is openly accessible, so the antibody cross-platform check remains a stated gap.

```bash
python3 -m illumina_cro.d6c_pqtl
```

`d6d_sceqtl.py` adds cell-type resolution (OneK1K, 24 PBMC cell types, n≈530–981 each — several
times the GTEx liver sample size D6 relied on) and states a falsifiable prediction before testing
it: if the 1p13 effect is C/EBP-dependent, it should favour monocytes over lymphocytes. The result
is **could not be tested**, not "not supported" — the 1p13 genes reach detectable expression in only
2 of 24 PBMC cell types, leaving no lymphoid comparison group. Both of those are monocytes, which is
directionally consistent with C/EBP but is an expression-presence observation, not an eQTL-preference
one, and is labelled as such. The operative lesson for the service: check whether the gene is
expressed in the available cell types before selling cell-type resolution, because PBMC cannot
address a hepatic lipid locus no matter its sample size.

Building it surfaced a robustness bug in the shared `fetch_region` cache: a connection reset
mid-transfer left a zero-row file that was then cached as a permanent "no data", which had silently
turned one colocalisation into a false negative. An empty fetch now raises instead of being cached.

```bash
python3 -m illumina_cro.d6d_sceqtl
```

`d6e_reqtl.py` adds the response-eQTL layer — effects that only exist once the cell is
activated, the mechanism behind "the genotype looks harmless until the patient is dosed or
infected". Data is Randolph 2021: the same 89 donors resting and 6 h after influenza, five paired
cell types. Its pre-stated prediction is the one that held: stimulation-only eQTLs should be
enriched for interferon-stimulated genes, and pooled they are (OR 8.12, Fisher p 4.0e-05; 7/304
vs 188/64988 background). Two caveats ship in the report body rather than an appendix — the
enrichment is driven by B / CD4 T / CD8 T while NK and monocytes hit no ISG at all (monocytes
should be the main interferon responder, so this is most likely a power problem at 20
stimulation-only genes), and "condition-specific" here means crossing a threshold on one side
only, which is not a formal G×E interaction test and is anti-conservative for a paired design.
The layer is therefore positioned as a screen, not a verdict.

```bash
python3 -m illumina_cro.d6e_reqtl
```

`d6f_immune_locus.py` runs the whole five-layer stack on a locus where every layer is on-tissue:
**IL6R 1q21.3 against rheumatoid arthritis** — the target of tocilizumab against the drug's own
indication. Changing the locus is what makes the stack earn its keep: IL6R is detectable in 12 of
24 PBMC cell types where the LDL genes managed 2. Three predictions were stated before the run and
came back differently, which is the point:

- **Mechanism read**: expression colocalises weakly with RA (PP.H4 0.20) while **splicing reaches
  0.959 and plasma protein 0.955**. The causal mechanism runs through splicing and receptor
  shedding, not transcript abundance — the same lesson as HMGCR, now with the positive result.
  GTEx liver, included as a deliberately off-tissue control, is non-significant.
- **P1 failed.** The pQTL lead is rs11265611, not the missense rs2228145, and the epitope screen
  did not fire: the known functional p.Asp358Ala sits at r²=0.39 with the lead, under the 0.8
  threshold. A screen that can return negatives had its threshold tested and found leaky, so it
  now reports two tiers — r²≥0.8 as a strong flag, any common PAV in the gene body as a weak
  caution (which does fire here).
- **P3 partially supported**: T cells 2/7 significant vs non-T 0/5; Fisher p=0.32 (ns) but
  Mann-Whitney on the strength distribution p=0.037. Two tests agreeing in direction with only one
  crossing threshold is reported as partial, not as support.

The stimulation layer returns nothing at FDR<0.05 (n=89) and is reported as a power limit, not a
biological result.

```bash
python3 -m illumina_cro.d6f_immune_locus
```

Raw downloads cache in `illumina_cro/cache/` (git-ignored, ~8 GB when every demo has run).
Each demo writes `illumina_cro/results/<id>/summary.json` carrying its assets, methods,
validation metrics, deliverables, limitations, and per-claim honesty labels
(`rigorous` / `hypothesis` / `demo-only`). Research and method-benchmark use only — no demo
output is a clinical result.
