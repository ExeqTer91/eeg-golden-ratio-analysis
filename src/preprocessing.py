"""
EEG Preprocessing Pipeline

Implements standard preprocessing for resting-state EEG analysis.

Author: Andrei Ursachi
Manuscript: Frontiers 1781338
"""

import numpy as np
from scipy.signal import butter, filtfilt


def bandpass_filter(data, lowcut, highcut, fs, order=4):
    """
    Apply bandpass filter to EEG data.
    
    Parameters
    ----------
    data : array-like
        EEG time series
    lowcut : float
        Lower cutoff frequency (Hz)
    highcut : float
        Upper cutoff frequency (Hz)
    fs : float
        Sampling frequency (Hz)
    order : int, optional
        Filter order (default: 4)
        
    Returns
    -------
    array
        Filtered data
    """
    nyq = 0.5 * fs
    low = lowcut / nyq
    high = highcut / nyq
    b, a = butter(order, [low, high], btype='band')
    return filtfilt(b, a, data)


def detect_bad_channels(data, threshold_sd=3.0):
    """
    Detect bad channels based on variance threshold.
    
    Parameters
    ----------
    data : array-like
        EEG data (channels x samples)
    threshold_sd : float, optional
        Number of SDs from mean variance for rejection (default: 3.0)
        
    Returns
    -------
    list
        Indices of bad channels
    """
    variances = np.var(data, axis=1)
    mean_var = np.mean(variances)
    std_var = np.std(variances)
    
    threshold = mean_var + threshold_sd * std_var
    bad_channels = np.where(variances > threshold)[0]
    
    return list(bad_channels)


def reject_epochs(epochs, threshold_uv=100):
    """
    Reject epochs exceeding amplitude threshold.
    
    Parameters
    ----------
    epochs : array-like
        Epoched data (n_epochs x n_channels x n_samples)
    threshold_uv : float, optional
        Rejection threshold in microvolts (default: 100)
        
    Returns
    -------
    array
        Clean epochs
    list
        Indices of rejected epochs
    """
    n_epochs = epochs.shape[0]
    rejected = []
    
    for i in range(n_epochs):
        if np.max(np.abs(epochs[i])) > threshold_uv:
            rejected.append(i)
    
    clean_epochs = np.delete(epochs, rejected, axis=0)
    
    return clean_epochs, rejected


def epoch_data(data, fs, epoch_length=4.0, overlap=0.5):
    """
    Segment continuous data into epochs.
    
    Parameters
    ----------
    data : array-like
        Continuous EEG data
    fs : float
        Sampling frequency (Hz)
    epoch_length : float, optional
        Epoch duration in seconds (default: 4.0)
    overlap : float, optional
        Overlap fraction (default: 0.5)
        
    Returns
    -------
    array
        Epoched data (n_epochs x n_samples)
    """
    samples_per_epoch = int(epoch_length * fs)
    step = int(samples_per_epoch * (1 - overlap))
    
    epochs = []
    start = 0
    
    while start + samples_per_epoch <= len(data):
        epochs.append(data[start:start + samples_per_epoch])
        start += step
    
    return np.array(epochs)


def preprocess_pipeline(raw_data, fs, lowcut=1.0, highcut=45.0):
    """
    Full preprocessing pipeline.
    
    Parameters
    ----------
    raw_data : array-like
        Raw EEG data
    fs : float
        Sampling frequency (Hz)
    lowcut : float, optional
        Lower bandpass frequency (default: 1.0 Hz)
    highcut : float, optional
        Upper bandpass frequency (default: 45.0 Hz)
        
    Returns
    -------
    dict
        Preprocessed data and metadata
    """
    # 1. Bandpass filter
    filtered = bandpass_filter(raw_data, lowcut, highcut, fs)
    
    # 2. Epoch data
    epochs = epoch_data(filtered, fs, epoch_length=4.0, overlap=0.5)
    
    # 3. Reject bad epochs
    clean_epochs, rejected = reject_epochs(epochs, threshold_uv=100)
    
    return {
        'filtered': filtered,
        'epochs': clean_epochs,
        'n_epochs_original': len(epochs),
        'n_epochs_clean': len(clean_epochs),
        'n_rejected': len(rejected),
        'rejected_indices': rejected
    }


if __name__ == "__main__":
    print("EEG Preprocessing Pipeline")
    print("=" * 40)
    
    # Generate synthetic data for testing
    fs = 256
    duration = 60  # seconds
    t = np.linspace(0, duration, int(fs * duration))
    
    # Synthetic EEG: 6 Hz theta + 10 Hz alpha + noise
    data = (np.sin(2 * np.pi * 6 * t) + 
            1.5 * np.sin(2 * np.pi * 10 * t) + 
            0.5 * np.random.randn(len(t)))
    
    # Run preprocessing
    result = preprocess_pipeline(data, fs)
    
    print(f"\nSynthetic data: {duration}s at {fs} Hz")
    print(f"Original epochs: {result['n_epochs_original']}")
    print(f"Clean epochs: {result['n_epochs_clean']}")
    print(f"Rejected: {result['n_rejected']}")
