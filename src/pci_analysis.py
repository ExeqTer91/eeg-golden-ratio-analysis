"""
Phi Coupling Index (PCI) Analysis
Golden Ratio Organization in Human EEG

Author: Andrei Ursachi
Manuscript: Frontiers 1781338
"""

import numpy as np
from scipy.signal import welch

PHI = 1.618033988749895
HARMONIC = 2.0


def compute_spectral_centroid(psd, freqs, band):
    """
    Compute spectral centroid for a frequency band.
    
    Parameters
    ----------
    psd : array-like
        Power spectral density values
    freqs : array-like
        Frequency values corresponding to PSD
    band : tuple
        (low_freq, high_freq) defining the band of interest
        
    Returns
    -------
    float
        Spectral centroid (power-weighted mean frequency)
    """
    mask = (freqs >= band[0]) & (freqs <= band[1])
    power = psd[mask]
    f = freqs[mask]
    
    if np.sum(power) == 0:
        return np.mean(f)
    
    return np.sum(f * power) / np.sum(power)


def compute_pci(ratio, phi=PHI, harmonic=HARMONIC, epsilon=0.1):
    """
    Compute Phi Coupling Index.
    
    PCI quantifies whether theta-alpha frequency ratio is closer to
    the golden ratio (φ ≈ 1.618) or to the harmonic 2:1 ratio.
    
    Parameters
    ----------
    ratio : float
        Alpha/theta frequency ratio (f_alpha / f_theta)
    phi : float, optional
        Golden ratio reference (default: 1.618034)
    harmonic : float, optional
        Harmonic ratio reference (default: 2.0)
    epsilon : float, optional
        Regularization parameter (default: 0.1)
        
    Returns
    -------
    float
        PCI value
        - PCI > 0: closer to φ (φ-organized)
        - PCI < 0: closer to harmonic (2:1 organized)
    """
    return np.log((np.abs(ratio - harmonic) + epsilon) / 
                  (np.abs(ratio - phi) + epsilon))


def compute_convergence(f_theta, f_alpha, boundary=8.0):
    """
    Compute theta-alpha convergence.
    
    Measures tendency for theta and alpha frequencies to approach
    the ~8 Hz boundary.
    
    Parameters
    ----------
    f_theta : float
        Theta spectral centroid (Hz)
    f_alpha : float
        Alpha spectral centroid (Hz)
    boundary : float, optional
        Theoretical boundary frequency (default: 8.0 Hz)
        
    Returns
    -------
    float
        Convergence value (higher = frequencies closer together)
    """
    return 1.0 / (np.abs(f_alpha - f_theta) + 0.1)


def analyze_subject(eeg_data, sfreq, theta_band=(4, 8), alpha_band=(8, 13)):
    """
    Full analysis pipeline for one subject.
    
    Parameters
    ----------
    eeg_data : array-like
        EEG time series data
    sfreq : float
        Sampling frequency (Hz)
    theta_band : tuple, optional
        Theta frequency range (default: 4-8 Hz)
    alpha_band : tuple, optional
        Alpha frequency range (default: 8-13 Hz)
        
    Returns
    -------
    dict
        Analysis results including:
        - f_theta: theta spectral centroid
        - f_alpha: alpha spectral centroid
        - ratio: alpha/theta ratio
        - pci: Phi Coupling Index
        - convergence: theta-alpha convergence
        - phi_organized: boolean (PCI > 0)
    """
    # Compute PSD using Welch's method
    nperseg = min(int(sfreq * 2), len(eeg_data))
    freqs, psd = welch(eeg_data, fs=sfreq, nperseg=nperseg)
    
    # Compute spectral centroids
    f_theta = compute_spectral_centroid(psd, freqs, theta_band)
    f_alpha = compute_spectral_centroid(psd, freqs, alpha_band)
    
    # Compute metrics
    ratio = f_alpha / f_theta
    pci = compute_pci(ratio)
    convergence = compute_convergence(f_theta, f_alpha)
    
    return {
        'f_theta': f_theta,
        'f_alpha': f_alpha,
        'ratio': ratio,
        'pci': pci,
        'convergence': convergence,
        'phi_organized': pci > 0
    }


if __name__ == "__main__":
    # Example usage
    print("Phi Coupling Index Analysis")
    print("=" * 40)
    
    # Test with example ratio
    test_ratio = 1.65
    pci = compute_pci(test_ratio)
    print(f"\nExample ratio: {test_ratio}")
    print(f"PCI: {pci:.3f}")
    print(f"Organization: {'φ-organized' if pci > 0 else '2:1 harmonic'}")
    
    # Test convergence
    conv = compute_convergence(6.5, 10.5)
    print(f"\nExample convergence (θ=6.5, α=10.5): {conv:.3f}")
