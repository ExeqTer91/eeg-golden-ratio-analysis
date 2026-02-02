# Golden Ratio Organization in Human EEG

[![Frontiers](https://img.shields.io/badge/Frontiers-1781338-blue)](https://www.frontiersin.org)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

## Overview

Analysis code for **"Golden Ratio Organization in Human EEG is Associated with Theta-Alpha Frequency Convergence: A Validation Study"**

Manuscript ID: 1781338 | Frontiers in Human Neuroscience

**Key Finding:** N=109 subjects show φ-organization (r=0.674, p<10⁻³⁵)

## Dataset

| Dataset | N | Sampling Rate | Channels |
|---------|---|---------------|----------|
| PhysioNet EEGBCI | 109 | 160 Hz | 64 |

## Installation

```bash
git clone https://github.com/ExeqTer91/eeg-golden-ratio-analysis.git
cd eeg-golden-ratio-analysis
pip install -r requirements.txt
```

## Quick Start

```python
from src.pci_analysis import compute_pci, compute_convergence, compute_spectral_centroid

# Example: Compute PCI for a theta/alpha ratio
ratio = 1.65  # alpha_centroid / theta_centroid
pci = compute_pci(ratio)
print(f"PCI: {pci:.3f} ({'φ-organized' if pci > 0 else '2:1 organized'})")

# Example: Compute convergence
conv = compute_convergence(f_theta=6.0, f_alpha=10.0)
print(f"Convergence: {conv:.3f}")
```

## Key Results

| Metric | Value |
|--------|-------|
| N | 109 |
| r(PCI-Conv) | 0.674*** |
| Spearman ρ | 0.837*** |
| % φ-organized | 87.2% |
| Mean α/θ ratio | 1.678 |

***p < 10⁻³⁵

### Validation Results

- **Null Model:** Observed r=0.674 exceeds null expectation by >4 SD (z=4.52)
- **Frontal Theta:** r=0.718 rules out volume conduction artifacts
- **φ-Specificity:** Association remains robust at φ=1.618 in parameter sweep
- **Epsilon Sensitivity:** Stable across ε = [0.001, 0.01, 0.1, 0.5, 1.0] (r = 0.41–0.78)

## Core Metrics

### Phi Coupling Index (PCI)

```
PCI = log((|R - 2.0| + ε) / (|R - φ| + ε))
```

Where:
- R = f_alpha / f_theta (ratio of spectral centroids)
- φ = 1.618034 (golden ratio)
- ε = 0.1 (regularization)

**Interpretation:**
- PCI > 0: Ratio closer to φ (1.618) → φ-organized
- PCI < 0: Ratio closer to 2:1 harmonic → harmonic organization

### Spectral Centroid

```
f_centroid = Σ(f × PSD(f)) / Σ(PSD(f))
```

Computed within theta (4-8 Hz) and alpha (8-13 Hz) bands using Welch's method.

### Theta-Alpha Convergence

```
Convergence = 1 / |f_alpha - f_theta|
```

Higher values indicate frequencies approaching the ~8 Hz boundary.

## Repository Structure

```
eeg-golden-ratio-analysis/
├── README.md
├── LICENSE
├── requirements.txt
├── src/
│   ├── __init__.py
│   ├── pci_analysis.py      # Core PCI computation
│   ├── validation.py        # Null model, φ-specificity sweep
│   └── preprocessing.py     # EEG preprocessing pipeline
├── data/
│   ├── README.md
│   └── physionet_109_metrics.csv
└── figures/
    └── (generated plots)
```

## Preprocessing Pipeline

EEG data were preprocessed using MNE-Python (Gramfort et al., 2013):

1. Bandpass filter: 1-45 Hz (FIR filter)
2. Bad channel detection: >3 SD variance threshold
3. Bad channel interpolation: spherical splines
4. Re-referencing: average reference
5. Epoching: 4-second segments
6. Epoch rejection: ±100 μV threshold
7. PSD: Welch's method (4s Hann windows, 50% overlap)

## Data Source

- **PhysioNet EEGBCI:** https://physionet.org/content/eegmmidb/1.0.0/
  - Schalk, G., McFarland, D.J., Hinterberger, T., Birbaumer, N., & Wolpaw, J.R. (2004)

## Citation

```bibtex
@article{ursachi2026golden,
  title={Golden Ratio Organization in Human EEG is Associated with 
         Theta-Alpha Frequency Convergence: A Validation Study},
  author={Ursachi, Andrei},
  journal={Frontiers in Human Neuroscience},
  year={2026},
  note={Manuscript ID: 1781338}
}
```

## Author

**Andrei Ursachi**  
Independent Researcher, Bucharest, Romania

## License

MIT License - see [LICENSE](LICENSE) for details.
