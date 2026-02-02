"""
EEG Golden Ratio Analysis Package

Phi Coupling Index (PCI) analysis for theta-alpha frequency organization.
"""

from .pci_analysis import (
    compute_pci,
    compute_convergence,
    compute_spectral_centroid,
    analyze_subject,
    PHI,
    HARMONIC
)

from .validation import (
    null_model_simulation,
    phi_specificity_sweep,
    epsilon_sensitivity
)

from .preprocessing import (
    bandpass_filter,
    epoch_data,
    reject_epochs,
    preprocess_pipeline
)

__version__ = "1.0.0"
__author__ = "Andrei Ursachi"
