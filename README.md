# Bridge Vibration Signal Processing – Final Presentation

## 1. Project Overview

This project applies signal processing techniques to real-world bridge vibration measurements.

The dataset contains acceleration signals collected from a long-span cable-stayed bridge in China. The measurements were provided through the **IPC-SHM** benchmark dataset.

The objective is to investigate how different signal processing techniques affect the time-domain and frequency-domain characteristics of bridge vibration signals.

The methods used in this project include:

- Butterworth Low-Pass Filtering
- Empirical Mode Decomposition (EMD)
- Singular Spectrum Analysis (SSA)
- Short-Time Fourier Transform (STFT)
- Power Spectral Density (PSD) Analysis

## 2. Dataset Description

| Item | Description |
|---|---|
| Data Source | IPC-SHM |
| Structure | Long-span cable-stayed bridge |
| Location | China |
| Sensors | 38 accelerometers |
| Sampling Frequency | 20 Hz |
| Measurement Period | January–February 2012 |
| Total Measurement Duration | 1,440 hours |
| Selected Data File | `2012-01-31 11-VIB.mat` |
| Selected Channel | Channel 14 |
| Analysis Duration | First 20 seconds |
| Number of Samples | 400 |

**Note:** The original dataset is not included in this repository. Please obtain the data from the dataset organizer.

## 3. Signal Processing Methods

### 3.1 Preprocessing

The original acceleration signal is first extracted from Channel 14.

The first 20 seconds of the signal are selected for analysis. Linear detrending is then applied to remove the fitted linear trend before further processing.

### 3.2 Butterworth Low-Pass Filtering

A sixth-order Butterworth low-pass filter is used to investigate the effect of high-frequency attenuation.

- Filter type: Butterworth low-pass
- Filter order: 6
- Cutoff frequency: 8 Hz
- Filtering method: Zero-phase filtering using `filtfilt`

### 3.3 Empirical Mode Decomposition (EMD)

EMD decomposes the input signal into intrinsic mode functions (IMFs) and a residual component.

In this project, the first IMF is excluded, and the remaining components are reconstructed to examine the effect of removing the first decomposed component.

### 3.4 Singular Spectrum Analysis (SSA)

SSA is used to decompose and reconstruct the input signal.

The main parameters are:

- Embedding dimension: 40
- Selected components: 1–6

The reconstructed signal is obtained using the selected SSA components.

## 4. Analysis and Comparison

The processing results are evaluated using the following approaches:

- **Time-domain comparison:** Compare the original, detrended, and processed signals.
- **Residual analysis:** Examine the differences between the input and reconstructed signals.
- **STFT:** Visualize the time-frequency characteristics of the vibration signal.
- **PSD:** Compare the frequency-domain characteristics using Welch's method.
- **RMSE:** Calculate the difference between the input and processed signals.

**Note:** RMSE measures the difference between the input and processed signals. A lower RMSE indicates greater similarity to the input signal, but does not necessarily indicate better noise reduction or more accurate signal restoration.

## 5. Project Structure

```text
Bridge-Vibration-Signal-Processing/
│
├── final.m
├── ssa_filter.m
└── README.md
```

### File Description

- `final.m`: Main MATLAB script for loading the dataset, preprocessing, signal processing, and result visualization.
- `ssa_filter.m`: MATLAB function implementing Singular Spectrum Analysis (SSA), including trajectory matrix construction, singular value decomposition, component selection, and diagonal averaging.

## 6. Requirements

- MATLAB
- Signal Processing Toolbox
- MATLAB EMD functionality
- Original IPC-SHM dataset

## 7. How to Run

1. Obtain the original IPC-SHM dataset from the dataset organizer.
2. Place `2012-01-31 11-VIB.mat` in the MATLAB working directory.
3. Place `final.m` and `ssa_filter.m` in the same directory.
4. Open MATLAB.
5. Run `final.m`.

## 8. Acknowledgment

The bridge vibration measurements used in this project are from the IPC-SHM benchmark dataset.

The original dataset is not redistributed in this repository.
