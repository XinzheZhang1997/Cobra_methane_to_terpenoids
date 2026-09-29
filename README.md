# Computational Scripts for Methane-to-Terpenoid Biomanufacturing

This repository contains the computational scripts and metabolic model used for the computational analyses presented in the study:

> **Computationally remodeled methanotrophic chassis enables landmark methane-based terpenoid overproduction**

The repository provides the Python scripts used for genome-scale metabolic modeling, flux balance analysis (FBA), flux perturbation analysis, phenotypic phase plane analysis, metabolic flux redistribution analysis, and visualization of the computational results presented in the manuscript.

---

## Overview

This study establishes a model-guided metabolic engineering framework for methane-based terpenoid biosynthesis in the methanotroph *Methylotuvimicrobium buryatense* 5GB1C.

Genome-scale metabolic modeling and flux balance analysis were integrated with experimental metabolic engineering to investigate carbon flux redistribution and identify metabolic bottlenecks in methane assimilation.

The computational analyses focused particularly on:

- Reinforcement of the methylerythritol phosphate (MEP) pathway
- NADPH regeneration
- Carbon flux redistribution between the ribulose monophosphate (RuMP) and tetrahydromethanopterin (H4MPT) pathways
- Flux coupling at the RuMP–EMP junction
- PFK/FBA module reinforcement
- Theoretical germacrene A production
- Genome-scale metabolic flux redistribution

The customized genome-scale metabolic model and Python scripts used for these analyses are provided in this repository.

---

## Software Requirements

The computational analyses were performed using **Miniconda (conda 26.1.1)** with **Python 3.13.9**. The required Python packages include **COBRApy 0.31.1**, **NumPy 2.5.1**, **Matplotlib 3.10.8**, **Pandas 3.0.3**, and **Seaborn 0.13.2**. These software and package versions correspond to the computational environment used to generate the results reported in this study. For reproducibility, users are recommended to use the same or compatible software versions.

## Repository Contents

```text
.
├── Figure1d.py
├── Figure1e.py
├── Figure2a.py
├── Figure2c.py
├── Figure2d.py
├── Figure2e.py
├── Figure3a.py
├── FigureS4a.py
├── FigureS4b.py
├── FigureS4c.py
├── FigureS4d.py
├── FigureS5.py
├── GA03.xml
└── README.md
