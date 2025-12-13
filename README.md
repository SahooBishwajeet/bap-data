# Berth Allocation Problem (BAP) Dataset: Canonical & Synthetic

This repository hosts a comprehensive dataset for the **Berth Allocation Problem (BAP)**, designed to support research in operations research, combinatorial optimization, and specifically **Reinforcement Learning (RL)** and Machine Learning (ML) approaches.

It contains:

1.  **Canonical Instances:** The standard benchmark instances from the literature (Ernst et al., 2017), converted into machine-readable CSV formats.
2.  **Synthetic Augmentation:** A large-scale generated dataset that statistically preserves the properties of the canonical families (Noon, Uniform, etc.) but expands the volume to support data-intensive training (e.g., Deep RL).

## Repository Structure

```text
.
├── BAP_DATA/              # Original raw data source (Excel/.dat files)
├── data/                  # Processed, ready-to-use CSV instances
│   ├── 16_1_Noon_...csv
│   ├── 64_3_Uniform_...csv
│   └── ...
├── distributions.json     # Statistical marginals fitted to the canonical families
├── generate_instances.py  # Script to generate new synthetic instances
└── README.md
```

## Dataset Details

### 1\. The Canonical Data (`BAP_DATA/`)

This folder contains the original raw files as provided by the widely accepted benchmark in the literature. These instances are traditionally used to evaluate exact solvers (MIP) and metaheuristics.

- **Source:** Ernst et al. (2017)
- **Format:** Heterogeneous (Excel, DAT, Text)

### 2\. The Processed Data (`data/`)

All original instances have been parsed and converted to a unified CSV schema (transposed lists for `Arrival`, `Processing`, `Length`). The `data/` folder includes all the converted canonical instances.

**CSV Schema:**

```csv
length, 1000
Vessels, 64
Begin, 0, 0, ...
End, 100, 100, ...
Processing, 12, 15, 8, ...
Length, 180, 200, 150, ...
Arrival, 10, 25, 40, ...
```

### 3\. Synthetic Data (`generated_data/`)

To overcome the "small data" limitation for RL training, we fitted statistical models (marginals) to the canonical families. The `generated_data/` folder includes these synthetic instances, which preserve the original arrival patterns (e.g., periodic peaks in 'Noon', steady flow in 'Uniform') while providing unique stochastic realizations.

## Usage

### Requirements

- Python 3.8+
- `numpy`, `pandas`, `scipy`

### Generating New Instances

If you wish to generate a fresh batch of synthetic data (e.g., for a new training seed), you can use the provided script. The configurations can be found inside the script.

```bash
python generate_instances.py
```

## Citation

If you use this dataset, please cite both the original benchmark authors and our work regarding the synthetic augmentation and RL architecture.

**Original Benchmark (Canonical Data):**

> Ernst, Andreas T., et al. "Mathematical models for the berth allocation problem in dry bulk terminals." Journal of Scheduling 20.5 (2017): 459-473.

```text
@article{ernst2017mathematical,
  title={Mathematical models for the berth allocation problem in dry bulk terminals},
  author={Ernst, Andreas T and O{\u{g}}uz, Ceyda and Singh, Gaurav and Taherkhani, Gita},
  journal={Journal of Scheduling},
  volume={20},
  number={5},
  pages={459--473},
  year={2017},
  publisher={Springer}
}
```

**This Dataset (Synthetic Augmentation & Standardization):**

> [OUR PAPER TBD].

```text
[TBD]
```

## License

This data is provided for research purposes. The original instances in `BAP_DATA` retain the license and copyright of their respective authors. The synthetic generation code and processed files are released under the MIT License.

```

```
