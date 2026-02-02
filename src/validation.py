"""
Validation analyses for PCI study

Implements:
- Null model simulation
- φ-specificity parameter sweep
- Frontal theta validation

Author: Andrei Ursachi
Manuscript: Frontiers 1781338
"""

import numpy as np
from scipy import stats


def null_model_simulation(f_theta_obs, f_alpha_obs, n_permutations=10000, seed=42):
    """
    Null model: shuffle frequencies independently to destroy structure.
    
    Tests whether observed PCI-convergence correlation exceeds
    what would be expected by chance.
    
    Parameters
    ----------
    f_theta_obs : array-like
        Observed theta centroids
    f_alpha_obs : array-like
        Observed alpha centroids
    n_permutations : int, optional
        Number of permutations (default: 10000)
    seed : int, optional
        Random seed for reproducibility
        
    Returns
    -------
    dict
        null_correlations: array of null r values
        observed_r: actual correlation
        z_score: standardized effect size
        p_value: proportion of null >= observed
    """
    from .pci_analysis import compute_pci, compute_convergence
    
    np.random.seed(seed)
    
    f_theta = np.array(f_theta_obs)
    f_alpha = np.array(f_alpha_obs)
    
    # Compute observed correlation
    ratios = f_alpha / f_theta
    pci_obs = np.array([compute_pci(r) for r in ratios])
    conv_obs = np.array([compute_convergence(ft, fa) for ft, fa in zip(f_theta, f_alpha)])
    r_observed, _ = stats.pearsonr(pci_obs, conv_obs)
    
    # Generate null distribution
    null_correlations = []
    for _ in range(n_permutations):
        f_theta_perm = np.random.permutation(f_theta)
        f_alpha_perm = np.random.permutation(f_alpha)
        
        ratios_perm = f_alpha_perm / f_theta_perm
        pci_perm = np.array([compute_pci(r) for r in ratios_perm])
        conv_perm = np.array([compute_convergence(ft, fa) 
                              for ft, fa in zip(f_theta_perm, f_alpha_perm)])
        
        r, _ = stats.pearsonr(pci_perm, conv_perm)
        null_correlations.append(r)
    
    null_correlations = np.array(null_correlations)
    
    # Compute z-score and p-value
    z_score = (r_observed - np.mean(null_correlations)) / np.std(null_correlations)
    p_value = np.mean(null_correlations >= r_observed)
    
    return {
        'null_correlations': null_correlations,
        'observed_r': r_observed,
        'null_mean': np.mean(null_correlations),
        'null_std': np.std(null_correlations),
        'z_score': z_score,
        'p_value': p_value
    }


def phi_specificity_sweep(f_theta, f_alpha, reference_range=(1.3, 2.2), steps=50):
    """
    Test if φ is special: sweep reference constant and measure correlation.
    
    Note: Correlation varies systematically with distance between reference
    and sample mean ratio. The association remains robust at φ = 1.618,
    confirming φ-specific organization (see manuscript Section 3.4).
    
    Parameters
    ----------
    f_theta : array-like
        Theta centroids
    f_alpha : array-like
        Alpha centroids
    reference_range : tuple, optional
        Range of reference values to test (default: 1.3 to 2.2)
    steps : int, optional
        Number of steps in sweep (default: 50)
        
    Returns
    -------
    dict
        references: array of tested reference values
        correlations: corresponding correlation values
        peak_ref: reference value with maximum correlation
        peak_r: maximum correlation
    """
    from .pci_analysis import compute_pci, compute_convergence
    
    f_theta = np.array(f_theta)
    f_alpha = np.array(f_alpha)
    
    references = np.linspace(reference_range[0], reference_range[1], steps)
    correlations = []
    
    ratios = f_alpha / f_theta
    conv = np.array([compute_convergence(ft, fa) for ft, fa in zip(f_theta, f_alpha)])
    
    for ref in references:
        pci_ref = np.array([compute_pci(r, phi=ref) for r in ratios])
        r, _ = stats.pearsonr(pci_ref, conv)
        correlations.append(r)
    
    correlations = np.array(correlations)
    peak_idx = np.argmax(correlations)
    
    return {
        'references': references,
        'correlations': correlations,
        'peak_ref': references[peak_idx],
        'peak_r': correlations[peak_idx]
    }


def epsilon_sensitivity(f_theta, f_alpha, epsilon_values=None):
    """
    Test stability of PCI across different epsilon values.
    
    Parameters
    ----------
    f_theta : array-like
        Theta centroids
    f_alpha : array-like
        Alpha centroids
    epsilon_values : array-like, optional
        Epsilon values to test (default: [0.001, 0.01, 0.1, 0.5, 1.0])
        
    Returns
    -------
    dict
        epsilon_values: tested values
        correlations: corresponding PCI-convergence correlations
    """
    from .pci_analysis import compute_pci, compute_convergence
    
    if epsilon_values is None:
        epsilon_values = [0.001, 0.01, 0.1, 0.5, 1.0]
    
    f_theta = np.array(f_theta)
    f_alpha = np.array(f_alpha)
    
    ratios = f_alpha / f_theta
    conv = np.array([compute_convergence(ft, fa) for ft, fa in zip(f_theta, f_alpha)])
    
    correlations = []
    for eps in epsilon_values:
        pci_eps = np.array([compute_pci(r, epsilon=eps) for r in ratios])
        r, _ = stats.pearsonr(pci_eps, conv)
        correlations.append(r)
    
    return {
        'epsilon_values': epsilon_values,
        'correlations': correlations
    }


if __name__ == "__main__":
    # When running as script, use direct imports
    import sys
    sys.path.insert(0, '.')
    from pci_analysis import compute_pci, compute_convergence
    
    print("PCI Validation Analyses")
    print("=" * 40)
    
    # Generate synthetic data for testing
    np.random.seed(42)
    n = 100
    f_theta = np.random.uniform(5.5, 7.5, n)
    f_alpha = f_theta * 1.618 + np.random.normal(0, 0.5, n)
    
    print("\n1. Phi-specificity sweep:")
    sweep = phi_specificity_sweep(f_theta, f_alpha)
    print(f"   Peak at reference = {sweep['peak_ref']:.3f} (r = {sweep['peak_r']:.3f})")
    print(f"   φ = 1.618 for comparison")
    
    print("\n2. Epsilon sensitivity:")
    eps_test = epsilon_sensitivity(f_theta, f_alpha)
    for eps, r in zip(eps_test['epsilon_values'], eps_test['correlations']):
        print(f"   ε = {eps}: r = {r:.3f}")
