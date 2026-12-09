# VHH paratope buried-surface-area analysis

Which parts of a nanobody (VHH) touch its antigen? This pipeline takes every
high-resolution nanobody–protein crystal structure in SAbDab, numbers it in
the IMGT scheme, and measures how much surface each CDR and the framework
buries against the antigen. It then relates the binding mode to sequence
features (CDR3 length, hallmark tetrad, sequence clustering).

One command regenerates every number and panel in the figure.

## Quick start

```bash
git clone <this-repo-url> vhh-paratope-bsa
cd vhh-paratope-bsa
conda env create -f environment.yml
conda activate vhh-bsa
./run_pipeline.sh
```

Needs conda 23.10 or newer, or [Miniforge](https://github.com/conda-forge/miniforge); with older
conda the environment may never finish solving (see Troubleshooting).

Everything is written to `results/`; the finished figure panels are collected
in `results/figure/`.

**No conda (e.g. CoCalc or a shared Linux server).** Install Miniforge in your home
folder first; this needs no administrator rights:

```bash
curl -L -O "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
bash Miniforge3-$(uname)-$(uname -m).sh -b -p ~/miniforge3
~/miniforge3/bin/conda init bash
```

Open a new terminal, then run the quick start above. Afterwards, `conda clean -a -y` frees
about 1 GB of downloaded package files. Everything together (Miniforge, the
environment and the results) needs about 3–4 GB of disk space and internet access
(to download structures from SAbDab and the RCSB PDB).

**How long it takes:** creating the environment takes about 5–10 min the first time. A full run takes about 10 min, most of it
downloading ~1,100 structure files and computing surface areas; the results
take ~700 MB. Later runs reuse the downloaded files, and running one
step (e.g. `./run_pipeline.sh plots figure`) takes seconds.

**ChimeraX (optional).** ChimeraX is only needed for the ChimeraX sessions in panels b and h. It is not on
conda, and UCSF asks each user to accept its licence (free for academic use) when
downloading, so it can't be installed automatically. Run

```bash
./install_chimerax.sh
```

This checks whether ChimeraX is already installed. If it isn't, the script opens the right download page for
your system and explains the install. Without ChimeraX that one step is skipped and
everything else still runs. Once it's installed, run `./run_pipeline.sh chimerax figure`.
It is found automatically in `/Applications`, `~/Applications` or on `PATH`, or
can be set with `CHIMERAX=/path/to/ChimeraX`.

## What each step does

| Step | Script | Output (in `results/`) |
|---|---|---|
| `fetch` | `src/fetch_sabdab_vhh.py` | `cif/`, `vhh/<id>.pdb` (IMGT-numbered), `vhh_table.csv` |
| `superpose` | `src/superpose_vhh.py` | `aligned/`, `superposition_qc.csv` |
| `bsa` | `src/cdr_bsa.py`, `src/rank_regions.py` | `full_cif/`, `bsa/cdr_bsa.csv`, `bsa/region_ranking.csv`, `bsa/skipped.tsv` |
| `sequence` | `src/sequence_embedding.py` | `bsa/embedding/` |
| `plots` | `R/*.R` | ggplot2 panels in `bsa/` |
| `render` | `src/render_bsa_examples.py`, `src/render_workflow_images.py`, `src/make_workflow_panel.py` | `bsa/example_renders/`, `bsa/workflow/` |
| `chimerax` | `chimerax/*.py` | `chimerax/*.cxs` |
| `figure` | (copy) | `figure/` — one folder per panel + `data/` tables |

To run only some steps (for example after changing a plot), list them: `./run_pipeline.sh plots figure`.
Steps always run in the order above, and each one reads the previous step's output from
`results/`.

### Dataset filters

| Filter | Chains left |
|---|---|
| SAbDab single-domain summary (snapshot in `data/`) | 4,759 |
| Heavy-chain single domains (`SD-H`), X-ray, resolution ≤ 2.5 Å, one per unique CDR1+2+3 (best resolution kept) | 607 |
| Parsed and IMGT-numbered | 606 |
| Superposition QC: ≥ 60 framework Cα shared with the reference, robust framework RMSD ≤ 2 Å, FR4 not displaced (domain swaps) | 600 |
| Antigen chain found in the full PDB deposition; nanobody coordinates match the deposition | 519 |
| Antigen contains protein or peptide; total BSA ≥ 300 Å² | **439** |

Every figure panel uses the final 439 complexes. The exact counts from your
run are written to `results/pipeline_counts.json`, and the reason each
structure was dropped is in `results/superposition_qc.csv` and `results/bsa/skipped.tsv`.

### Figure panels → files

| Panel | Content | Made by | File(s) in `results/figure/` |
|---|---|---|---|
| a | Workflow schematic | `make_workflow_panel.py` | `a_workflow/workflow_panel_grid.*` |
| b | CDR ensemble (439) | `chimerax/bsa_ensemble.py`, `chimerax/bsa_single.py` | `b_ensemble/*.cxs` (images rendered interactively in ChimeraX) |
| c | CDR length histograms (one per CDR) | `R/plot_cdr_lengths.R` | `c_cdr_lengths/` |
| d, e | UMAP by CDR3 length / hallmark | `src/sequence_embedding.py`, `R/plot_sequence_embedding.R` | `d_e_umap/` |
| f | Most- vs second-most-buried region | `R/plot_bsa_scatter.R` | `f_bsa_scatter/` |
| g | CDR3 length by most-buried region (+ stats printed) | `R/plot_cdr3_length_by_region.R` | `g_cdr3_by_region/` |
| h | Example complexes (bars + structures) | `R/plot_bsa_examples.R`, `src/render_bsa_examples.py` | `h_examples/` |

## Settings

Set these as environment variables, e.g. `BSA_PALETTE=okabe_ito ./run_pipeline.sh plots render figure`.

| Variable | Default | Meaning |
|---|---|---|
| `SUMMARY` | `data/sd_summary.tsv` | SAbDab summary to start from |
| `SKIP_DOWNLOAD` | unset | `1` = reuse `results/cif/` from an earlier run |
| `BSA_PALETTE` | `spectral_mixed` | colour scheme; options in `src/bsa_palettes.py` |
| `EXAMPLES` | `3g9a_B 8h5u_B 9fww_B 8k33_B` | complexes shown in panel h |
| `FIG_FONT` | Arial (macOS) / sans | font for all plots |
| `PYTHON`, `PYMOL`, `RSCRIPT`, `CHIMERAX` | on `PATH` | executables to use |
| `SSL_CERT_FILE` | unset | CA bundle to use instead of the system certificates (rarely needed, see Troubleshooting) |

**Reproducing the paper and updating the data.** SAbDab is updated weekly. `data/sd_summary.tsv` is the
snapshot used for the figure (downloaded 15 Nov 2026), so the default run
reproduces the published numbers. To analyse the current database instead, run:

```bash
./run_pipeline.sh --fresh-summary
```

This downloads today's summary into `data/` and runs everything on it.

## Troubleshooting

**`conda env create` hangs at "Solving environment".** Conda older than 23.10
(check with `conda --version`) uses a slow solver that may never finish on an
environment with both R and PyMOL, and older Anaconda installs often can't add the
fast solver. Install [Miniforge](https://github.com/conda-forge/miniforge), a small
conda that uses conda-forge and the fast solver by default:

```bash
curl -L -O "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
bash Miniforge3-$(uname)-$(uname -m).sh -b -p ~/miniforge3
~/miniforge3/bin/conda init "$(basename "$SHELL")"
```

Open a new terminal (`which conda` should now show `miniforge3`) and run
`conda env create -f environment.yml` again; it should solve in under a minute.
An existing Anaconda install is left in place. The "Using .* with relational
operator is superfluous" warnings are harmless.

**`CERTIFICATE_VERIFY_FAILED` when downloading.** Your network (typically a
corporate or university firewall such as Netskope or Zscaler) inspects HTTPS,
and Python doesn't trust the firewall's certificate. The pipeline uses your
operating system's certificates (the ones your browser trusts) through the `truststore`
package. If you created the environment before this was added, run:

```bash
conda activate vhh-bsa
conda env update -f environment.yml     # or: pip install truststore
```

If it still fails, ask IT for the firewall's root certificate and run
`export SSL_CERT_FILE=/path/to/certificate-bundle.pem` before `./run_pipeline.sh`.

## Methods in brief

- **Numbering**: `hmmalign` (HMMER 3.4) against ANARCI's alpaca heavy-chain
  profile HMM, whose 128 match states are IMGT positions 1–128 (bundled in
  `data/hmm/`, so ANARCI itself is not needed). CDR1 27–38, CDR2 56–65,
  CDR3 105–117; framework = FR1–4; hallmarks IMGT 42/49/50/52.
- **Superposition**: Kabsch fit on IMGT framework Cα only, paired by IMGT
  number, with stepwise outlier rejection (8 → 4 → 3 → 2.5 → 2 Å). Used for
  QC and the ensemble images; BSA uses the deposited coordinates.
- **BSA**: FreeSASA (Lee–Richards, 1.4 Å probe, element radii C 1.70,
  N 1.55, O 1.52, S/other 1.80 Å). Per atom, BSA = SASA(nanobody alone) −
  SASA(nanobody in complex), summed by IMGT region.
- **Sequences**: full SAbDab VH sequences, IMGT-aligned; UMAP (Hamming,
  15 neighbours, min_dist 0.3, seed 42; rotated/reflected onto the stored
  layout in `data/umap_reference.csv` so it is drawn the same way on every
  computer) and PCA (one-hot).

The full methods text is in [`docs/methods.md`](docs/methods.md).

## Repository layout

```
run_pipeline.sh       entry point
install_chimerax.sh   guided ChimeraX install (optional)
environment.yml       conda environment (Python, PyMOL, R)
data/
  sd_summary.tsv      SAbDab single-domain summary snapshot (15 Nov 2026)
  hmm/alpaca_H.hmm    IMGT profile HMM from ANARCI
  umap_reference.csv  published UMAP layout, used only to orient new UMAPs
src/                  Python: data, numbering, superposition, BSA, sequence analyses, PyMOL renders
R/                    ggplot2 figure panels
chimerax/             ChimeraX session scripts
docs/methods.md       methods section
docs/implementation_plan.md  how the pipeline was planned, built and verified (AI-assisted)
docs/prompt_history.md       every prompt given to the AI assistant during development
results/              everything generated (not tracked by git)
```

## Development with AI

This pipeline was developed with an AI coding assistant (Claude Code). The researcher directed the work and reviewed every result. The assistant wrote and tested the code.
- [`docs/implementation_plan.md`](docs/implementation_plan.md) describes the stages, the design decisions, how each stage was verified, and the bugs found along the way.
- [`docs/prompt_history.md`](docs/prompt_history.md) lists every prompt in order.

## Credits

- SAbDab: Dunbar et al., *Nucleic Acids Res.* 2014; Schneider et al., *Nucleic Acids Res.* 2022.
- ANARCI HMMs (BSD-3): Dunbar & Deane, *Bioinformatics* 2016.
- FreeSASA: Mitternacht, *F1000Research* 2016.
- HMMER: Eddy, *PLoS Comput. Biol.* 2011.
- UMAP: McInnes et al. 2018.
