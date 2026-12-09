# Implementation plan

This project was built iteratively with an AI coding assistant ([Claude Code](https://claude.com/claude-code); Claude Sonnet 5 and Claude Opus 5.5) between 15 November and 8 December 2026. This document sets out the plan the work converged on: the question, the pipeline stages, the design decisions and why they were made, how each stage was checked, and what remains open.

It was written at the end of the project from the development history, so it describes the plan as carried out rather than a plan fixed in advance. The prompts that drove each step are in [`prompt_history.md`](prompt_history.md).

## 1. Question and scope

**Question.** In nanobody–protein complexes, which parts of the VHH contact the antigen? How often does the framework, rather than the CDRs, form a major part of the paratope ("side-on" binding)? Do sequence features such as CDR3 length and the hallmark tetrad predict the binding mode?

**Scope.** All high-resolution nanobody crystal structures in SAbDab with a protein or peptide antigen. The analysis is descriptive and structural, with no modelling or design.

**Deliverables.**

- Per-complex buried surface area (BSA) for CDR1, CDR2, CDR3 and the framework.
- A multi-panel figure (panels a–h).
- A methods section.
- A pipeline that anyone can clone and run with one command to reproduce every number and panel.

## 2. How the work was divided between the researcher and the AI

| | Researcher | AI assistant |
|---|---|---|
| Scientific direction | Posed the questions, chose analyses (BSA per region, framework as a region, CDR3 length, UMAP), judged which results were meaningful | Proposed options when asked (e.g. extra panels), explained methods and interpretation |
| Implementation | — | Wrote and ran all code, chose libraries and parameters, debugged |
| Design and presentation | Final say on figure content, colours, layout and wording | Produced drafts, applied requested changes, flagged inconsistencies (e.g. mislabelled panel h, panel-letter gaps) |
| Verification | Reviewed every plot and number; questioned counts and filters (which led to the methods corrections) | Cross-checked outputs against independent sources; re-ran the full pipeline from scratch to confirm reproducibility |

Working rules that emerged:

1. **Numbers come from code, not from memory.** Every count, parameter and software version in the methods was read back from the scripts, logs or package metadata.
2. **Hidden failures are treated as bugs.** Anything that could shrink the dataset without telling anyone is made to fail loudly; several such failures were found (§6).
3. **Corrections are reported.** When an earlier statement turned out to be wrong (e.g. which structure was the superposition reference), it was corrected in the documents and pointed out explicitly, not quietly edited.

## 3. Pipeline architecture

```
SAbDab summary (snapshot)            data/sd_summary.tsv
   │  fetch       select SD-H, X-ray ≤2.5 Å, unique CDR1–3 → download → IMGT numbering
   ▼
results/vhh/*.pdb, vhh_table.csv     606 numbered chains
   │  superpose   framework-only Kabsch fit + QC
   ▼
superposition_qc.csv, aligned/       600 pass
   │  bsa         full RCSB deposition → antigen chains → FreeSASA → per-region BSA
   ▼
bsa/cdr_bsa.csv (519) → rank_regions → bsa/region_ranking.csv (439 protein/peptide)
   │
   ├── sequence   IMGT-aligned sequences → UMAP / PCA
   ├── plots      ggplot2 panels c–h
   ├── render     PyMOL renders + workflow schematic (panels a, h)
   ├── chimerax   ChimeraX sessions (panels b, h)   [optional]
   ▼
results/figure/                     one folder per panel + data tables
```

- **One entry point:** `run_pipeline.sh`. Steps run in a fixed order and can be run on their own.
- **Data passed between steps:** every step reads only files written by earlier steps in `results/`.
- **Counts:** the number of structures left after each filter is recorded in `results/pipeline_counts.json`, which the workflow schematic reads.

## 4. Phases

Each phase lists what was built, the main decisions, and the checks that had to pass.

### Phase 0: Data source and environment

- **Built:** SAbDab single-domain summary as the starting point, plus a conda environment (Python, PyMOL, R) defined in `environment.yml`.
- **Decisions:**
  - Use SAbDab rather than RCSB text search, which silently caps results at 2,000.
  - Ship a dated snapshot of the summary so that results reproduce exactly, with `--fresh-summary` to analyse the current database instead.
- **Checks:**
  - A fresh environment builds from `environment.yml`.
  - All tools (Python packages, `hmmalign`, PyMOL, R with ggplot2) run.

### Phase 1: Dataset curation and IMGT numbering (`fetch`)

- **Built:**
  - Filters: heavy-chain single domains, X-ray structures at 2.5 Å or better, and one structure per unique CDR1+2+3 set (best resolution kept).
  - Download of SAbDab's antibody-only mmCIFs.
  - IMGT numbering by `hmmalign` against ANARCI's alpaca heavy-chain HMM, whose 128 match states are IMGT positions.
- **Decisions:**
  - Call `hmmalign` directly, because ANARCI's own parser fails with HMMER 3.4.
  - Bundle the single HMM needed, so ANARCI isn't a dependency.
  - Never use `--trim` (see §6).
- **Checks:**
  - Residue and numbering lists must be the same length, otherwise the run stops.
  - The CDRs derived here are compared with SAbDab's own IMGT annotation (`--validate`).

### Phase 2: Superposition and quality control (`superpose`)

- **Built:**
  - Kabsch fit on IMGT framework Cα atoms only, paired by IMGT number.
  - Stepwise outlier rejection (8 → 4 → 3 → 2.5 → 2 Å).
  - Automatic QC that drops a chain if it shares fewer than 60 framework Cα with the reference, if its framework RMSD exceeds 2 Å, or if its FR4 is displaced (domain swap).
- **Decisions:**
  - Fit on the framework only, so long CDR3s don't distort the fit.
  - Match residues by IMGT number rather than by sequence alignment.
  - The superposition is used for QC and pictures only; BSA uses the deposited coordinates.
  - Domain-swap detection started as a hand-made exclusion list and was replaced by a rule that reproduces the same six exclusions.
- **Checks:**
  - Every rejected chain is written with its reason to `superposition_qc.csv`.
  - The automatic QC removes the same six chains as the original manual review.

### Phase 3: Antigen pairing and buried surface area (`bsa`)

- **Built:**
  - Antigen chains taken from SAbDab's annotation and extracted from the full RCSB deposition.
  - FreeSASA (Lee–Richards algorithm, 1.4 Å probe, element radii).
  - Per atom, BSA = SASA(nanobody alone) − SASA(nanobody in complex), summed by IMGT region.
- **Decisions:**
  - Report BSA on the nanobody side.
  - Treat the framework (FR1–4) as a fourth region alongside the CDRs, to capture side-on binding.
  - Match polymer antigens by author chain ID and small-molecule antigens by label chain ID (see §6).
- **Checks:**
  - The nanobody coordinates must match the deposition to within 0.01 Å.
  - Antigen atoms must not overlap the nanobody (catches chain mix-ups).
  - SASA results must contain no NaN values.
  - Any failed download stops the run (see §6).

### Phase 4: Binding-mode classification (`rank_regions`)

- **Built:**
  - Keep antigens that contain protein or peptide (519 → 439).
  - Rank the four regions by BSA; record the most- and second-most-buried region in raw Å² and as a percentage of nanobody BSA.
- **Decisions:**
  - Use raw BSA on the scatter axes. Percentage and per-residue versions were explored and set aside.
  - A 300 Å² minimum interface excludes probable crystal contacts; none of the 439 fell below it.
- **Checks:** results were spot-checked against the example structures by eye (panel h renders).

### Phase 5: Sequence analyses (`sequence`)

- **Built:**
  - Full SAbDab VH sequences, IMGT-aligned.
  - UMAP (Hamming distance) and PCA (one-hot encoding), coloured by binding mode, CDR3 length and hallmark tetrad.
  - CDR3 length compared across binding-mode groups (Kruskal–Wallis test, then pairwise Mann–Whitney tests with Holm correction).
- **Decisions:**
  - Use full sequences rather than crystal-modelled residues, so disordered loops aren't counted as gaps.
  - Fix the random seed so UMAP is reproducible.
- **Checks:** the CDRs derived here match SAbDab's IMGT CDRs for 100%, 99% and 100% of sequences (CDR1, CDR2, CDR3).

### Phase 6: Figures (`plots`, `render`, `chimerax`)

- **Built:**
  - ggplot2 panels in one style (thin black outlines, no titles, unlabelled y = x line).
  - PyMOL renders of example complexes and of the ensemble.
  - ChimeraX sessions with transparent CDR surfaces.
  - A compact workflow schematic for panel a.
- **Decisions:**
  - One palette, ColorBrewer Spectral (CDR1 #66c2a5, CDR2 #fdae61, CDR3 #3288bd, framework #d53e4f), defined once in `src/bsa_palettes.py` and passed to R.
  - Every plot saved as a 300-dpi PNG; only the panels used in the figure are drawn.
- **Checks:**
  - Panel labels were checked against the data. This caught panel h, where 9FWW and 8K33 were swapped.
  - The schematic's counts are read from `pipeline_counts.json`, so they can't drift from the data.

### Phase 7: Packaging and reproducibility

- **Built:**
  - A clean repository containing only the scripts behind the figure.
  - Configuration through environment variables.
  - Plot export that works on macOS and Linux.
  - A guided ChimeraX install (`install_chimerax.sh`).
  - README, methods, this plan and the prompt history.
- **Decisions:** ChimeraX is not downloaded automatically, because UCSF requires each user to accept its licence. The step is optional and is skipped if ChimeraX is missing.
- **Acceptance test (passed 8 Dec 2026):** a fresh copy, with a fresh environment and no cached data, was run with `./run_pipeline.sh`:
  - The counts were 4,759 → 607 → 606 → 600 → 519 → 439.
  - `cdr_bsa.csv`, `region_ranking.csv` and `sequence_embedding.csv` were identical, column for column, to the original analysis, including the UMAP coordinates.
  - The full run took about 9 minutes.

## 5. Key decisions

| Decision | Alternative considered | Reason |
|---|---|---|
| IMGT numbering via `hmmalign` + ANARCI HMM | ANARCI's Python API | API incompatible with HMMER 3.4; HMM states map 1:1 to IMGT positions |
| Framework-only superposition, IMGT-paired | Whole-chain or sequence-aligned fit | CDR3 length biases whole-chain fits; sequence alignment can mis-thread divergent frameworks |
| BSA from deposited coordinates | Superposed coordinates | Avoids transforming the antigen; superposition only needed for QC and pictures |
| Framework as a 4th region | CDRs only | Needed to detect and quantify side-on binding |
| Raw BSA (Å²) on the scatter | % of paratope; per-residue | Researcher's choice; preserves interface size information |
| Non-redundancy by unique CDR1–3 | Sequence-identity clustering | Simple and transparent; documented as a limitation |
| Ship the SAbDab snapshot | Always download latest | Exact reproducibility of published numbers |
| Hard failure on incomplete downloads | Skip and continue | A partial download silently shrank the dataset during testing (§6) |

## 6. Problems found during development

| Problem | How it was caught | Fix |
|---|---|---|
| `hmmalign --trim` dropped leading residues, shifting the numbering of about 18% of chains by one | Derived CDRs disagreed with SAbDab's annotation | Never trim; stop the run if the residue and numbering lists differ in length |
| C-terminal tags numbered into FR4 gave about 19 Å RMSD for correct structures | Outliers in the framework RMSD distribution | Stepwise outlier rejection |
| Domain-swapped crystal forms looked fine after outlier rejection | Visual inspection of the ensemble | FR4-displacement QC rule |
| Small-molecule antigens use label chain IDs, and in 1ZV5 the nanobody itself was read as antigen (NaN BSA) | NaN check in the SASA output | Label-ID matching for non-polymers only; antigen–nanobody overlap guard |
| A SAbDab download batch failed silently, leaving 506 chains instead of 606 | Clean-copy acceptance test | Retries, resumable downloads, hard failure if anything is missing; same for RCSB |
| Methods named the wrong superposition reference (12PG instead of 6XYM) | Comparing the methods with the clean run's output | Corrected in both copies; 12PG is only the display structure |
| R's cairo device needed XQuartz on macOS | Export errors | Device fallback (ragg, then cairo, then Quartz) |
| On the fresh clone, `Rscript` resolved to a system R in `/usr/local/bin` ahead of the conda environment; its cairo device claims to work but cannot draw text without XQuartz ("invalid font type") | First run from a fresh GitHub clone stopped at the plots step | `run_pipeline.sh` uses the active conda environment's own executables; R export tries each graphics device and falls back when one fails |
| Downloads failed with `CERTIFICATE_VERIFY_FAILED` on a network that inspects HTTPS; Python doesn't use the macOS certificate store | First run from a fresh GitHub clone (the earlier tests had the certificate configured by hand) | Use the operating system's trust store via `truststore`; stop immediately with instructions on certificate errors instead of retrying |
| `conda env create` never finished solving on a second Mac with conda 22.11 (classic solver, full Anaconda install); adding the libmamba solver failed because the plugin needed a newer conda | Cloning and installing on a second computer | Environment pinned to conda-forge only (`nodefaults`); README recommends conda ≥ 23.10 or Miniforge, with the no-prompt Miniforge install |
| `freesasa` on pip has no Linux build, so installing on CoCalc/Linux would need a C compiler | Checking that the environment installs on Linux | Use conda-forge's prebuilt `freesasa-python` 2.2.1 (same version); BSA results confirmed identical, column for column |
| The UMAPs came out upside down on another computer despite the fixed seed (UMAP is only reproducible on the same hardware and library build) | Comparing panels d and e from a run on a second computer | Each UMAP is rigidly rotated/reflected (orthogonal Procrustes) onto the published layout stored in `data/umap_reference.csv`; distances are unchanged, and on the original computer the coordinates are unchanged |

## 7. Limitations and possible extensions

**Limitations to state in the paper**

- **Non-camelid entries:** 25 human and 21 synthetic single domains are included alongside 391 camelid VHHs.
- **Redundancy:** filtering is by unique CDR sequences only. Different nanobodies against the same antigen are all kept.
- **Disordered residues:** 31 structures lack some CDR residues, so BSA may be slightly underestimated for those regions.
- **Antigen chains:** only the chains SAbDab lists as antigen are counted. Symmetry copies and crystal contacts are ignored.
- **Causality:** the association between CDR3 length and binding mode is confounded with hallmark residues and germline origin.

**Extensions discussed but not done**

1. Logistic regression of framework-dominant binding on CDR3 length and F42 status, to separate the two effects.
2. The CDR3-length test repeated on a non-redundant subset (one structure per nanobody, or per antigen).
3. A per-position antigen-contact map along the IMGT numbering, showing which framework residues contact antigen.
4. CDR sequence logos (overall, and split by binding mode) to look for conserved motifs; explored during development but not included.
5. The analysis restricted to camelid VHHs as a sensitivity check.
