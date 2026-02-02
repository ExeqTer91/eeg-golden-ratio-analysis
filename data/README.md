# Data

Computed EEG metrics from N=109 subjects (PhysioNet EEGBCI dataset).

## Files

- `physionet_109_metrics.csv` - PhysioNet EEGBCI dataset (N=109)

## Columns

| Column | Description |
|--------|-------------|
| subject_id | Unique subject identifier |
| dataset | Source dataset (PhysioNet) |
| f_theta | Theta spectral centroid (Hz) |
| f_alpha | Alpha spectral centroid (Hz) |
| ratio | Alpha/theta ratio |
| pci | Phi Coupling Index |
| convergence | Theta-alpha convergence |
| phi_organized | Boolean (PCI > 0) |

## Summary Statistics

| Metric | Value |
|--------|-------|
| N | 109 |
| % φ-organized | 87.2% |
| Mean ratio | 1.678 |
| r(PCI-Conv) | 0.674 |

## Raw Data Source

Download raw EEG from:

- **PhysioNet EEGBCI:** https://physionet.org/content/eegmmidb/1.0.0/
  - Schalk et al. (2004)

## Processing

All metrics computed using:
- Bandpass filter: 1-45 Hz (FIR)
- PSD: Welch's method (4s Hann windows, 50% overlap)
- Spectral centroids: power-weighted mean frequency within bands
- Theta band: 4-8 Hz
- Alpha band: 8-13 Hz
