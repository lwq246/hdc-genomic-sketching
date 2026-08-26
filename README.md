# Hyperdimensional Computing Classifiers for Genomic Sketching: A Benchmark Comparison Against Core VSA Taxonomies

**University of Malaya - WQF7023 Artificial Intelligence Research Project (Project 1)**  
**Candidate:** Lee Wei Quan (Matric No: 25068956)  
**Supervisor:** Professor Loo Chu Kiong  

## 📌 Project Overview
This repository contains the Proof of Concept (POC) and baseline establishment for evaluating Classical Hyperdimensional Computing (HDC) in genomic sequence classification. 

Current genomic VSA applications (e.g., HyperGen) rely on single-pass, random indexing mapping schemes ("bag-of-words"). This approach destroys genomic context, rendering classifiers blind to structural sequence variants (like chromosomal rearrangements). This project empirically evaluates the integration of **context-aware structural encoding via HDC cyclic permutations (Π)** to retain sequence order, alongside margin-based iterative retraining to dynamically adjust class boundaries on skewed data.

## 📂 Repository Structure
* `/data_dummy/` - Contains real *E. coli* genome assemblies (NCBI RefSeq: `GCF_000005845.2`) used to validate the HyperGen baseline.
* `/src/test_permutation.py` - The proposed TorchHD Python script demonstrating the mathematical detection of structural sequence mutations using cyclic permutations and generating a visual comparative analysis.
* `run_baseline.ps1` - PowerShell execution commands used to establish the foundational HyperGen sketching and ANI distance calculations.
* `test_hdc.py` - Initial VSA mathematical sandbox environment.

## ⚙️ Environment Setup

To replicate the TorchHD Proof of Concept locally, build the Conda environment:

```bash
conda create -n hdc_project python=3.10 -y

conda activate hdc_project

pip install -r requirements.txt
```

## 🚀 Execution Instructions

### 1. Proposed Method (TorchHD Python POC)

To run the structural variant detection benchmark and generate the comparative bar chart:

```bash
python src/test_permutation.py
```

### 2. Control Baseline (HyperGen Rust Execution)

> **Note:** Requires the original HyperGen Rust framework to be compiled locally.

```powershell
./run_baseline.ps1
```




