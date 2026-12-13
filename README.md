# PhytoOmics Studio — overview

PhytoOmics Studio is a desktop application (R/Shiny) for analysing plant omics data on your own computer. It is built for plant biologists who need publication-standard analyses without writing code. Every result is reproducible: each step is also an R function, and the app writes a methods paragraph, with versions and citations, that matches the settings that were run.

This repository describes **how the application works**: the analysis flow, the decision taken at each step and the reason for it, and how the results were validated. The source code is kept in a private repository; access for review is available on request ([contact](https://minjaebae-727.github.io/#contact)).

**Developer:** Min Jae Bae ([minjaebae-727.github.io](https://minjaebae-727.github.io/))
**Status:** RNA-seq and protein structure modules working (including HADDOCK result import and a 3D viewer with PyMOL export); Windows installer built; other modules planned.

![Home screen](docs/screenshots/home.jpg)

## Design principles

1. **Use established, cited methods.** The app does not invent statistics. It runs Bioconductor methods with the defaults recommended by their method papers, and every step cites its source.
2. **Data stay on the user's computer.** Nothing is uploaded, so unpublished data can be analysed safely.
3. **The analysis explains itself.** The Methods tab writes the methods text and reference list from what was actually run, so the paper and the analysis cannot drift apart.
4. **Check against reference implementations.** Each method is compared with an independent implementation before it is trusted (see [Validation](#validation)).

## RNA-seq analysis flow

```mermaid
flowchart TD
    A[FASTQ files] -->|Salmon, selective alignment<br/>decoy-aware index, bias correction| B[Transcript quantification]
    A2[Salmon output folder] --> B
    B -->|tximport, length offsets| C[Gene-level counts]
    A3[Count table] --> C
    C --> D{Species detected<br/>from gene IDs}
    D --> E[Filter low-count genes]
    E --> F[QC: VST → PCA, sample distances<br/>flag samples < 50% mapped]
    E --> G[DESeq2 Wald test<br/>BH adjustment]
    G --> H[DEG table, volcano, MA<br/>apeglm-shrunken fold changes]
    G --> I[GO enrichment analysis<br/>KEGG pathway enrichment]
    G --> J[GSEA, ranked by Wald statistic]
    I --> K[Remove redundant GO terms<br/>Wang similarity]
    C --> L[qPCR reference gene stability<br/>geNorm · NormFinder · BestKeeper · ΔCt]
    H & K & J & L --> M[Methods text + references<br/>figures with version metadata]
```

### Why each step is done this way

| Step | Choice | Reason | Reference |
|---|---|---|---|
| Quantification | Salmon selective alignment with genome decoys; sequence-bias and (paired-end) GC-bias correction | Decoys stop reads from unannotated genomic regions being forced onto transcripts; bias correction improves transcript-level accuracy | Patro et al. 2017; Srivastava et al. 2020; Love et al. 2016 |
| Gene level | tximport, with average transcript lengths passed to DESeq2 as offsets | Corrects for changes in isoform usage between samples | Soneson et al. 2015 |
| Filtering | Keep genes with ≥ 10 reads in at least as many samples as the smallest group | Removes genes with no power to be tested without removing genes expressed in only one condition | Love et al. 2014 |
| Differential expression | DESeq2 Wald test; Benjamini–Hochberg after independent filtering; optional test against a fold-change threshold | Standard negative-binomial model for small-n experiments; the threshold test asks "changed by more than X", not only "changed" | Love et al. 2014; Benjamini & Hochberg 1995 |
| Effect size | apeglm shrinkage for plots and ranking only | Stops noisy low-count genes from dominating fold-change rankings; P values are not affected | Zhu et al. 2019 |
| QC | PCA of the 500 most variable genes after variance-stabilising transformation | Equalises variance across expression levels before distances are computed | Anders & Huber 2010 |
| GO / KEGG | Hypergeometric test, background = genes actually tested | Using the whole genome as background inflates enrichment | Wu et al. 2021; Timmons et al. 2015 |
| Redundant GO terms | Keep the most significant term among terms with Wang similarity > 0.7 | Turns long lists of near-duplicate terms into readable results | Wang et al. 2007; Yu et al. 2010 |
| GSEA | All genes ranked by Wald statistic, fgsea, sets of 15–500 genes | Detects coordinated small changes that a DEG cut-off misses | Subramanian et al. 2005; Korotkevich et al. 2016 |
| qPCR reference genes | Published candidate panel per species, ranked by four methods and combined as a geometric mean (RefFinder) | No single stability measure is accepted on its own; MIQE requires validated reference genes | Vandesompele et al. 2002; Andersen et al. 2004; Pfaffl et al. 2004; Silver et al. 2006; Xie et al. 2023; Bustin et al. 2009 |

### Screens

| Plots | GO enrichment analysis |
|---|---|
| ![Plots](docs/screenshots/plots.jpg) | ![GO](docs/screenshots/go.jpg) |
| **GSEA** | **Methods text** |
| ![GSEA](docs/screenshots/gsea.jpg) | ![Methods](docs/screenshots/methods.jpg) |

All screenshots use the built-in simulated demo data.

## Protein structure flow

```mermaid
flowchart TD
    H[HADDOCK web server result<br/>clusters, scores, Z-scores] --> S
    S[Complex model<br/>PDB · AlphaFold 3 · HADDOCK] --> T[Interface contacts ≤ 5.5 Å<br/>buried surface, FreeSASA]
    U[UniProt domains] --> V
    T --> V[Which domain binds<br/>numbering checked against UniProt]
    T --> W[Binding affinity estimate<br/>PRODIGY]
    W --> X[Temperature dependence<br/>Gibbs–Helmholtz, ΔCp from buried surface]
    T --> Y[pH dependence<br/>PROPKA pKa shifts, Tanford linkage]
    V & W --> Z[Consensus across models<br/>which site is most supported]
    V --> R[3D view coloured by domain<br/>PyMOL script export]
```

The module interprets existing models; it does not predict whether two proteins bind. Affinities are reported as estimates (PRODIGY's typical error is 1.5–2 kcal/mol), not as measured Kd values.

## Species

*Arabidopsis thaliana* (TAIR), rice (RAP-DB / MSU), tomato (ITAG4) and maize (B73 v3/v4/v5). The species is detected from the gene IDs. Annotations come from org.At.tair.db and Ensembl Plants release 63, with only one-to-one ID conversions kept. The qPCR reference gene panels (about 9 genes per species) were taken from published validation studies, and each gene ID was checked against the primer sequences.

## Validation

- **Differential expression:** on a 12-sample *Arabidopsis* RNA-seq experiment, the results matched the NASA GeneLab bulk RNA-seq workflow run on the same quantifications. The correlation of Wald statistics was r = 0.9999 in each of four contrasts, and more than 98% of differentially expressed genes were shared.
- **Reference gene methods:** the geNorm, NormFinder and BestKeeper implementations agree with NormqPCR and ctrlGene to six decimal places on their published example data.
- **Automated tests:** 227 test expectations cover input parsing, each analysis function, the plots, the app server logic, an end-to-end Salmon run and an end-to-end structure analysis of a public complex (PDB 1BRS).
- **Installer:** silent install, run and uninstall were tested on a clean path containing spaces and non-ASCII characters.

## Example: the same flow from R

See [`examples/analysis_flow.R`](examples/analysis_flow.R) for the RNA-seq flow as function calls.

## Roadmap

NicE-seq / ATAC-seq (chromatin accessibility) → LC-MS proteomics (limma) → integration of one gene across RNA, chromatin and protein layers → public release.

## Citation and rights

Bae MJ (2026). PhytoOmics Studio: integrated multi-omics analysis for plant chromatin and stress biology.

© 2026 Min Jae Bae. All rights reserved. This repository is a description of the software, not a release of it.
