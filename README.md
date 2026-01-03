# Team Patras 2025 Modeling Repository

This repository contains the complete computational modeling framework for Team Patras 2025's sepsis detection biosensor project. The project integrates machine learning, molecular kinetics, biochemical simulations, and device optimization to develop a comprehensive diagnostic system based on microRNA biomarkers.

Machine Learning & High-Dimensional Data Analysis: Engineered a robust anomaly detection framework by benchmarking multiple classifiers (XGBoost, Random Forest, SVM). Integrated SHAP analysis for model interpretability and feature importance ranking to isolate critical signal components.


Leveraged Generative AI (AlphaFold) and 3D geometric optimization techniques to model complex structural interactions, applying energy minimization algorithms and thermodynamic evaluation for high-fidelity predictive modeling.


Developed non-linear dynamical system models (ODEs) using MATLAB to simulate time-series data. Performed sensitivity analysis and parameter optimization to maximize Signal-to-Noise Ratio (SNR) in stochastic environments.





## Repository Overview

The repository is organized into six main modeling components, each addressing different aspects of the sepsis detection system:

```
📂 Biomarker Selection/          # Machine learning for optimal biomarker identification
📂 Catalytic Hairpin Assembly/   # DNA kinetics and thermodynamic modeling  
📂 Collateral Cleavage and Activation/  # CRISPR dynamics simulation
📂 Device Scalability/           # Point-of-care device optimization
📂 Diagnosis Software/           # Complete ML pipeline and applications
📂 Kinetics and Activation/      # Cas13a enzyme kinetics modeling
```

## Directory Descriptions

### 🧬 Biomarker Selection
**Purpose**: Machine learning pipeline for identifying optimal microRNA biomarker combinations for sepsis detection

**Key Components**:
- Multi-algorithm feature selection (8 different methods)
- XGBoost-based biomarker ranking and validation
- SHAP analysis for model interpretability  
- Decision boundary visualization
- Cross-validation performance assessment

**Languages & Tools**: Python, scikit-learn, XGBoost, SHAP, pandas, matplotlib
**Key Results**: Identified hsa-miR-150-5p and hsa-miR-486-5p as optimal biomarker pair

### 🧪 Catalytic Hairpin Assembly  
**Purpose**: NUPACK-based kinetic modeling of DNA strand displacement reactions for signal amplification

**Key Components**:
- Hertel nucleation model for forward rate prediction
- NUPACK thermodynamic analysis for reverse rates
- ODE simulation of complete reaction cascade
- Temperature and salt condition optimization

**Languages & Tools**: Python, NUPACK, SciPy, NumPy, matplotlib
**Key Results**: Optimized rate constants and reaction conditions for 1 μM hairpin, 100 nM initiator concentrations

### ✂️ Collateral Cleavage and Activation
**Purpose**: CRISPR-Cas13a collateral cleavage dynamics simulation for signal generation

**Key Components**:
- ODE models for cis/trans cleavage kinetics
- Eight-state detailed mechanism model
- Reduced Michaelis-Menten approximation
- Time-course visualization and analysis

**Languages & Tools**: Python, Jupyter Notebook, SciPy, matplotlib, pandas
**Key Results**: Quantitative understanding of CRISPR signal amplification dynamics

### 📱 Device Scalability
**Purpose**: Dimensionality reduction and optimization for point-of-care diagnostic deployment

**Key Components**:
- PCA-based feature compression (95% variance preservation)
- Multi-method composite feature selection
- Cross-validation performance analysis
- Device constraint optimization

**Languages & Tools**: Python, scikit-learn, pandas, matplotlib
**Key Results**: 30-biomarker optimal panel with maintained diagnostic performance

### 💻 Diagnosis Software
**Purpose**: Complete machine learning pipeline from raw data to deployable applications

**Key Components**:
- Data engineering pipeline (R scripts for preprocessing)
- Three ML models: sepsis detection, gram-negative classification, SOFA scoring
- Desktop GUI application for clinical workstations
- HTTP server for IoT integration
- ESP32 firmware for embedded electrochemical sensors

**Languages & Tools**: 
- **Data Processing**: R (readr, readxl, dplyr)
- **Machine Learning**: Python (scikit-learn, pandas, numpy)
- **Applications**: Python (tkinter, Flask), Arduino C++ (ESP32)
- **Hardware**: ESP32, EmStat potentiostat, OLED displays

**Key Results**: End-to-end diagnostic system from sensor to diagnosis

### ⚗️ Kinetics and Activation
**Purpose**: Cas13a enzyme kinetics modeling using MATLAB SimBiology for quantitative analysis

**Key Components**:
- SimBiology-based enzyme kinetics model
- Michaelis-Menten parameter estimation
- Sensitivity analysis for key rate constants
- Dose-response characterization
- miRNA-dependent enzyme activation modeling

**Languages & Tools**: MATLAB, SimBiology Toolbox
**Key Results**: Quantitative kinetic parameters for Cas13a-mediated hairpin cleavage

## Technologies and Languages Used

### Programming Languages
- **Python** (Primary ML and data analysis): pandas, NumPy, scikit-learn, matplotlib, SciPy, Flask, tkinter
- **R** (Statistical analysis and data engineering): readr, readxl, dplyr, ggplot2
- **MATLAB** (Enzyme kinetics modeling): SimBiology Toolbox
- **Arduino C++** (Embedded firmware): ESP32, WiFi, sensor integration
- **Jupyter Notebooks** (Interactive modeling and visualization)

### Specialized Software and Libraries
- **NUPACK** - DNA thermodynamics and structure prediction
- **SHAP** - Machine learning model interpretability  
- **XGBoost** - Gradient boosting for biomarker selection
- **EmStat** - Electrochemical potentiostat control
- **SciPy** - ODE integration and scientific computing
- **SimBiology** - Systems biology modeling and simulation

### Hardware Integration
- **ESP32-S3** - Microcontroller for IoT sensing
- **EmStat potentiostat** - Electrochemical measurements
- **OLED displays** - Real-time feedback
- **WiFi connectivity** - Data transmission and remote diagnosis

## Scientific Workflow

```
Raw miRNA Data → Biomarker Selection → Device Optimization
                        ↓
Molecular Kinetics ← DNA Assembly ← CRISPR Dynamics  
                        ↓
Enzyme Modeling → Signal Amplification → Diagnosis Software
                        ↓
Laboratory Validation ← Clinical Application ← IoT Deployment
```

## Contributors

**Team Patras 2025 Modeling Team**
- Konstantinos Anastasopoulos
- Andreas Katsaros  
- Grigoris Tzortzakis

## License

This project is licensed under the terms specified in the LICENSE file.

---