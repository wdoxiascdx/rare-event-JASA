# Rare-Event Independence Testing and Feature Screening

This repository contains the code for the simulation studies and real-data applications of RIT and BIT, including two-stage feature screening and downstream prediction using SplitNN.

## 1. Repository Structure

All files are organized under `rare_event_upload/`.

| Directory | Description |
|---|---|
| `rare event simu` | Simulation Studies 1–4 and additional simulation experiments. |
| `real data 3 dataset` | Independence tests on the p53, Credit, and merchant datasets. |
| `real data splitnn new` | Two-stage BIT feature screening, SplitNN classification, and sensitivity analysis of feature grouping. |

## 2. Software Requirements

- **R** with `ggplot2`, `Rcpp`, and `Ball`. Study 4 additionally requires a C++ compiler.
- **Python** with `numpy`, `pandas`, `scipy`, `scikit-learn`, `matplotlib`, and `torch`.

CUDA-compatible PyTorch is recommended for GPU acceleration.

## 3. Data Availability and File Descriptions

### 3.1 Simulation Studies (`rare event simu`)

The R scripts implement Simulation Studies 1–4 and additional simulation experiments. All simulated data are generated within the scripts.

### 3.2 p53 Mutants Dataset (`p53real data`)

- `p53_real_data.R` implements RIT and BIT for the 2D and 3D feature groups.
- `K8.data` is available from the [UCI Machine Learning Repository](https://doi.org/10.24432/C5T89H) and should be placed in this directory.

### 3.3 Credit Dataset (`credit real data`)

- `credit_real_data.R` implements RIT and BIT for the three feature groups using 200 permutations to determine the critical values.
- `cs-training.csv` is the original training dataset obtained from [Kaggle](https://www.kaggle.com/c/GiveMeSomeCredit/data).

### 3.4 Merchant Dataset (`shouqianba real data`)

- `shouqianba_real_data_parallel.R` implements RIT and BIT for the seven merchant feature groups.
- `features_preprocessed.csv` contains a preprocessed subset of 170 merchant observations for demonstration purposes.

### 3.5 Feature Screening and SplitNN (`real data splitnn new`)

- `real_data_dcov_bit_optimized.py` implements two-stage BIT feature screening, SplitNN classification, and sensitivity analysis with respect to group size and random grouping.
- `features_preprocessed.csv` contains the same demonstration dataset as in Section 3.4.
- The experimental settings for SplitNN are summarized below.

| Parameter | Setting |
|---|---|
| Data split | 80% training and 20% testing |
| Number of stratified random splits | 100 |
| Feature screening | Training data only |
| Maximum group size | $G=50$ |
| Subsampling parameter | $s\in\{5,10,15,2\log n\}$ |
| Number of selected features | $K\in\{60,80,100,120,140\}$ |
| Client network | Input → 4096 → 128 |
| Server network | 128 → 64 → 2 |
| Activation function | ReLU |
| Dropout rate | 0.2 |
| Optimizer | Adam |
| Learning rate | 0.0001 |
| Batch size | 512 |
| Training epochs | 30 |
| Baseline | SplitNN using all features |
| Evaluation metrics | Test AUC and computational time |

Results are averaged over 100 stratified random splits. The sensitivity analysis considers $G\in\{25,50,100\}$ with five random feature partitions for each group size using the first training split.

**Note:** Due to confidentiality restrictions, the full merchant dataset is unavailable. The provided synthetic dataset allows users to run the code, although the results will differ from those reported in the manuscript.

## 4. Supplementary Materials

- [p53 Mutants Dataset](https://github.com/wdoxiascdx/rare-event-JASA/releases/tag/p53-data) provides the `K8.data` file required for the p53 analysis.
- [Sensitivity Analysis of BIT Feature Screening](https://github.com/wdoxiascdx/rare-event-JASA/releases/tag/grouping-sensitivity) provides supplementary results on the effects of random grouping and group size on the selection of the top 140 features.
