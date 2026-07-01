# Swirling Jet CFD Post-Processing Pipeline

![Python](https://img.shields.io/badge/Python-3.8%2B-blue?logo=python&logoColor=white)
![MATLAB](https://img.shields.io/badge/MATLAB-R2021a%2B-orange?logo=mathworks&logoColor=white)
![ParaView](https://img.shields.io/badge/ParaView-5.9%2B-lightgrey?logo=paraview)
![Fluid Dynamics](https://img.shields.io/badge/Domain-Aerospace%20CFD-success)
![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)

## Project Overview
This repository contains an engineering data pipeline designed to extract, process, and analyze massive, multiscale multiphase flow datasets. Developed to analyze a solid swirling liquid jet operating in a fully flooded regime, the pipeline bridges raw computational fluid dynamics (CFD) outputs with actionable macroscopic and microscopic atomization statistics.

## Scope & Ownership Boundaries
To ensure strict academic and professional integrity, the core components of this research are decoupled as follows:
* **My Engineering Contribution:** Complete design and development of the post-processing architecture, Python/ParaView data extraction scripts, MATLAB morphological/kinematic analysis algorithms, data visualization, and engineering interpretation.
* **External Resources (Not Included):** The original Eulerian Volume of Fluid (VOF) simulations, Adaptive Mesh Refinement (AMR) algorithms, and raw `.htg` files were generated using the open-source **Basilisk** solver by external researchers and are strictly excluded from this repository.

## Engineering Highlights
* **Big Data Handling:** Automated the ingestion and spatial reduction of high-density AMR grids using Python and ParaView `pvpython`.
* **Physics-Based Algorithms:** Programmed custom MATLAB modules to compute complex fluid dynamic metrics, including Local/Global Swirl Numbers, Sauter Mean Diameter ($D_{32}$), and spatial kinematic profiles.
* **Advanced Morphological Filtering:** Designed a 3D voxelization routine coupled with Graph-Theory clustering (26-connectivity) and inertia tensor evaluation to mathematically separate stable spherical droplets from transient fluid ligaments via Aspect Ratio thresholds.
* **Data Validation:** Implemented strict Eulerian mass-conservation checks to ensure statistical validity prior to microscopic sampling.

## Methodology & Pipeline Architecture

The workflow is highly modular, executing a structured progression from raw unstructured grids to final engineering metrics.

1. **Extraction:** `pvpython` ingest Basilisk `.htg` files, applies a Z-axis clipping plane, isolates the liquid core via a $f > 10^{-6}$ threshold, and exports lightweight coordinate/kinematic CSVs.
2. **Kinematics:** MATLAB calculates dimensionless groups (Re, We, Oh), verifies mass flow stationarity, and integrates momentum fluxes to track vortex breakdown.
3. **Morphology:** A custom 98th-percentile filter tracks the spatial envelope of the liquid jet, calculating the Breakup Length ($L_b$) via kinematic gradient discontinuities and extracting the effective spray half-angle.
4. **Atomization:** The domain is voxelized. A 3D component analysis calculates equivalent diameters and isolates viable droplets ($AR \le 1.6$) from transient ligaments to compute the Sauter Mean Diameter.

## 🔄 Pipeline Architecture Scheme

The following flowchart illustrates the automated progression of data from raw Eulerian simulations to finalized macroscopic and microscopic engineering metrics.

```mermaid
flowchart TD
    %% Define styles
    classDef python fill:#3776AB,stroke:#fff,stroke-width:2px,color:#fff;
    classDef matlab fill:#e16723,stroke:#fff,stroke-width:2px,color:#fff;
    classDef data fill:#2d3436,stroke:#fff,stroke-width:2px,color:#fff;
    classDef output fill:#00b894,stroke:#fff,stroke-width:2px,color:#fff;

    %% Nodes
    DB[("Raw CFD Data\n(Basilisk .htg / .dat)")]:::data

    subgraph Stage 1: Data Reduction
        PV["Python & ParaView (pvpython)\nZ-axis Clipping & VOF Thresholding"]:::python
    end

    subgraph Stage 2: MATLAB Engineering Algorithms
        KIN["1. Kinematics Analysis\nRe, We, Oh, Local/Global Swirl"]:::matlab
        MOR["2. Morphology Analysis\n98th-Percentile Envelope, Lb, Spray Angle"]:::matlab
        ATO["3. Droplet Statistics\n3D Voxelization, AR Filter, SMD (D32)"]:::matlab
    end

    OUT(("Final Engineering\nMetrics & Plots")):::output

    %% Connections
    DB --> PV
    PV -->|Kinematic .csv| KIN
    PV -->|Native Interface .dat| MOR
    PV -->|Volumetric .csv| ATO
    
    KIN --> OUT
    MOR --> OUT
    ATO --> OUT
```
## Limitations & Future Work
* **Steady-State Assumption:** Due to the extreme computational costs of highly refined AMR grids, current microscopic statistics are derived from quasi-steady instantaneous snapshots. **Future Work:** Deploy temporal aggregation across thousands of timesteps to resolve long-term turbulent acoustic wave propagation.
* **Ambient Thermodynamic Conditions:** The current algorithms evaluate standard air/water interfaces at 20°C. **Future Work:** Integrate supercritical thermodynamic equations of state (EoS) to model complex propellants like LOx/CH4 in operational rocket engine environments.

## Frequently Asked Questions (FAQ)
**Q: Where are the raw CFD simulation files?** 💡 Due to data ownership boundaries and extreme file sizes (frequently exceeding 50GB per run), the raw `.htg` Basilisk files are proprietary and strictly excluded via `.gitignore`. A tiny sample dataset is provided purely for verifying the software architecture.

**Q: Why use the 3D Inertia Tensor (Aspect Ratio) to filter droplets?** 💡 Under extreme aerodynamic shear (We > 6000), large fluid chunks tear off the main continuous core before capillary forces have time to contract them into spheres. Including these elongated, transient ligaments heavily skews secondary vaporization calculations. Evaluating the 3D inertia tensor ensures we isolate and analyze only the viable secondary atomization field.

## Acknowledgements & Citation
This data pipeline and software architecture was independently developed as the primary engineering contribution for my Bachelor's Degree Dissertation in Aerospace Engineering at the "Università degli Studi di Napoli Federico II" (2025/2026).

If this codebase, workflow, or mathematical methodology assists in your computational research, please consider linking back to this repository.

## License
Distributed under the MIT License. See `LICENSE` for more information.

> **Note:** This license applies strictly to the post-processing software pipeline provided in this repository and does not cover external numerical solver technologies, CFD algorithms, or proprietary `.htg`/`.dat` datasets.

