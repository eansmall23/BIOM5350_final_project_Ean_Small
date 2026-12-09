# Methods

## Dataset curation

Single-domain antibody structures were obtained from the Structural Antibody Database (SAbDab; accessed November 2026) [ref]. Of 4,759 single-domain chain entries, we kept heavy-chain single domains (SAbDab type SD-H) solved by X-ray crystallography at a resolution of 2.5 Å or better. To remove redundancy, chains with identical CDR1, CDR2 and CDR3 sequences were collapsed to the single highest-resolution structure, giving 607 chains.

## IMGT numbering

Each chain was numbered in the IMGT scheme [ref] by aligning its sequence with `hmmalign` (HMMER 3.4) [ref] to the alpaca heavy-chain profile HMM distributed with ANARCI [ref]. The HMM's 128 match states correspond to IMGT positions 1–128, so residue numbers and insertion codes were read directly from the alignment. Residues outside the variable domain (expression tags, linkers) were discarded.

Regions were defined as follows:

| Region | IMGT positions |
|---|---|
| FR1 | 1–26 |
| CDR1 | 27–38 |
| FR2 | 39–55 |
| CDR2 | 56–65 |
| FR3 | 66–104 |
| CDR3 | 105–117 |
| FR4 | 118–128 |

The framework is the combination of FR1–FR4. Hallmark residues were taken at IMGT positions 42, 49, 50 and 52. One chain could not be parsed, leaving 606 numbered chains. CDR sequences derived this way matched SAbDab's IMGT CDR annotations for 100%, 99% and 100% of CDR1, CDR2 and CDR3 sequences, respectively, in the final dataset.

## Structural superposition and quality control

All chains were superposed onto a common reference, using the IMGT framework Cα atoms only so that the CDR loops did not influence the fit. The reference was the chain with the most modelled framework positions (PDB 6XYM, chain A). Atoms were paired by IMGT position, and chains sharing fewer than 60 framework Cα positions with the reference were removed.

Fits were calculated by the Kabsch algorithm with stepwise outlier rejection. At each round, Cα atoms deviating by more than 8, 4, 3, 2.5 and then 2 Å were excluded, with at least 35 atoms always retained. This prevents C-terminal tags numbered into FR4 from distorting the superposition.

A chain was removed if either of the following applied:

- the final framework RMSD exceeded 2 Å;
- at least 50% of its FR4 Cα atoms lay more than 3 Å from the reference after fitting, indicating a domain-swapped or strand-exchanged crystal form.

QC removed 6 chains (5 with displaced FR4 and 1 with only 38 modelled framework Cα), leaving 600. The superposition was used only for quality control and to visualise the CDR ensemble; all surface-area calculations used the original deposited coordinates.

## Antigen assignment

For each nanobody, the antigen chain(s) annotated by SAbDab were extracted from the complete RCSB PDB deposition, because SAbDab's coordinate files contain only the antibody chain. Polymer antigens were matched by author chain ID and non-polymer antigens by label chain ID. Water and hydrogen atoms were removed, while glycans, ligands and ions on the antigen chain(s) were retained.

A complex was excluded if any of the following applied:

- no antigen was annotated (66);
- the annotated antigen chain was absent from the deposition (7);
- the IMGT-numbered nanobody coordinates did not reproduce the deposited coordinates to within 0.01 Å (8).

Antigen atoms lying within 0.5 Å of nanobody atoms were treated as a chain-assignment error, although no complex failed this check. These steps yielded 519 nanobody–antigen complexes. Of these, the 439 complexes whose antigen included a protein or peptide were analysed. The remaining 80, with only small-molecule (hapten) and/or ion antigens, were excluded. Interfaces with a total BSA below 300 Å² would also have been excluded as probable crystal contacts, but none of the 439 fell below this threshold.

## Buried surface area

Solvent-accessible surface area (SASA) was calculated per atom with FreeSASA 2.2.1 [ref] using the Lee–Richards algorithm, a 1.4 Å probe and element-based radii:

| Element | Radius (Å) |
|---|---|
| C | 1.70 |
| N | 1.55 |
| O | 1.52 |
| S and others | 1.80 |

SASA was computed for the nanobody alone, the antigen alone and the complex. The nanobody-side buried surface area (BSA) of each atom was defined as SASA(nanobody alone) − SASA(nanobody in complex).

Atom BSA values were summed by IMGT region to give BSA for CDR1, CDR2, CDR3 and the framework. Each region was also expressed as a percentage of the total nanobody BSA. For each complex, regions were ranked by BSA to identify the most-buried and second-most-buried regions. BSA was not corrected for unmodelled residues. In 31 of the 439 structures, a few CDR residues are disordered (CDR1, 16; CDR2, 5; CDR3, 11; one structure in more than one category), which may lead to a slight underestimate of BSA for those regions.

## CDR length and sequence analyses

CDR lengths and all sequence analyses used the full variable-domain sequence from SAbDab rather than the residues modelled in the crystal structure, so that disordered loop residues were counted.

**Sequence logos.** Within each CDR, gaps and insertions were placed by the IMGT convention: shorter loops lose positions from the loop apex outwards, and longer CDR3s gain insertions at positions 111 and 112 (111.1, 112.1, 111.2, …). Logos were generated with Logomaker 0.8.7 [ref]. Column height was information content (log₂20 − Shannon entropy), or residue frequency, multiplied by the fraction of sequences occupying that position. Positions occupied by fewer than 5% of sequences were omitted. After removing identical CDR1–3 sets, 438 sequences were used.

**Sequence embedding.** IMGT-aligned sequences (all positions, or CDR positions only) were one-hot encoded (20 amino acids plus gap) for principal component analysis (scikit-learn 1.9.1) [ref]. They were also integer encoded for UMAP (umap-learn 0.5.12; Hamming distance, 15 neighbours, minimum distance 0.3, random seed 42) [ref]. Pairwise sequence identity was calculated over IMGT positions occupied in both sequences.

## Statistics

CDR3 lengths were compared across most-buried-region groups by the Kruskal–Wallis test, followed by pairwise two-sided Mann–Whitney U tests with Holm correction. The association between CDR3 length and the fraction of BSA contributed by CDR3 was measured by Spearman's rank correlation. Analyses were performed in R 4.6.1 [ref] and Python (NumPy 2.4.6, pandas 3.0.5).

## Visualisation

Plots were made with ggplot2 4.0.3 [ref] and Matplotlib 3.11.2 [ref]. Structures were rendered in PyMOL 3.1.0 [ref] and UCSF ChimeraX 1.11.1 [ref]. In the ensemble view, the CDR loops of the 439 complexes are shown on the reference framework after framework superposition, with translucent molecular surfaces drawn over each CDR.

## Code availability

All scripts used for data retrieval, numbering, superposition, BSA calculation and figure generation are available at [repository/DOI]. A single command (`run_pipeline.sh`) regenerates every result and figure panel from the SAbDab summary snapshot included in the repository.
