# **DO-MS Renew**

<u>D</u>ata-Driven <u>O</u>ptimization of <u>M</u>ass <u>S</u>pectrometry Methods - **Renewed for DIA-NN 2.0+**

## About This Fork

This is a renewed version of [DO-MS](https://github.com/SlavovLab/DO-MS) originally developed by the [Slavov Lab](https://slavovlab.net/).

### Why This Fork?

| Original DO-MS | DO-MS Renew |
|----------------|-------------|
| MaxQuant + DIA-NN 1.8 support | **DIA-NN 2.0+ focused** |
| Dinosaur for feature detection (last updated 2016) | Exploring modern alternatives (AlphaPept, etc.) |
| Individual run analysis | **Group-based QC analysis** |

### Key Changes

**1. DIA-NN 2.0+ First-Class Support**
- DIA-NN is now the primary focus (MaxQuant support maintained but not prioritized)
- Support for new DIA-NN 2.0+ output columns (FWHM, Spectrum.Similarity, etc.)
- Variable window DIA scheme analysis

**2. New Group QC Module (16 modules)**
- Experimental group comparison (Condition × Gradient × Replicate)
- Replicate consistency metrics (CV, Jaccard overlap, Pearson correlation)
- RT deviation analysis, outlier detection

**3. CLI Visualization Skills**
- Standalone R scripts for batch processing
- Parallel agent-based execution support

### Roadmap

- [ ] Full DIA-NN 2.0+ feature support
- [ ] Replace Dinosaur with modern feature detection (AlphaPept or alternatives)
- [ ] Configurable group definition via YAML
- [ ] Enhanced reporting and export

---

## Original Project

**Original Repository:** [SlavovLab/DO-MS](https://github.com/SlavovLab/DO-MS)

**Original Authors:** Slavov Lab, Northeastern University

**Publications:**
- [DO-MS: Data-Driven Optimization of Mass Spectrometry Methods](https://pubs.acs.org/doi/10.1021/acs.jproteome.9b00039) - Journal of Proteome Research
- [DO-MS 2.0 Preprint](https://www.biorxiv.org/content/10.1101/2023.02.02.526809v1) - bioRxiv

**Original License:** [MIT License](https://github.com/SlavovLab/DO-MS/blob/master/LICENSE)

---

## Getting Started

### Requirements
- R >= 4.0.0
- RStudio (recommended)
- DIA-NN >= 2.0 output files

### Running the Application

1. Open `DO-MS.Rproj` in RStudio
2. Open `server.R` and click "Run App"
3. Upload your DIA-NN output files (report.tsv, tic.tsv, fill_times.tsv, features.tsv)

### New Group QC Tab

The new **Group QC** tab provides:

| Module | Description |
|--------|-------------|
| TIC Heatmap | TIC across RT by experimental group |
| TIC CV | Within-group reproducibility |
| TIC Outlier | Z-score based outlier detection |
| Fill Time Heatmap | Ion accumulation patterns (RT × m/z) |
| Window Width | Fixed vs Variable DIA comparison |
| Precursor Overlap | Jaccard similarity between replicates |
| Intensity Correlation | Quantitative reproducibility |
| RT Deviation | RT drift detection |

---

## License

This project is distributed under the [MIT License](LICENSE), same as the original DO-MS.

## Contributing

Issues and pull requests are welcome at [GitHub](https://github.com/Hayoung-hiro/DO-MS_renew).
