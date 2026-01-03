# Sepsis Detection System using miRNA Biomarkers

This directory implements a complete machine learning pipeline for sepsis detection using microRNA biomarkers. The system processes gene expression data, trains multiple ML models, and provides both desktop and embedded device interfaces for real-time sepsis diagnosis.

## Directory Overview

The goal is to develop a practical sepsis detection system based on two key microRNA biomarkers (hsa-miR-150-5p and hsa-miR-486-5p). The framework includes data preprocessing, model training, and deployment solutions ranging from desktop applications to IoT devices with electrochemical sensors.

## Directory Structure

```
├── data/                               # Data files and trained models
│   ├── GPL21572-124634.xlsx               # Platform annotation file (is not provided)
│   ├── GSE134358_series_matrix.xlsx       # Raw gene expression data (is not provided)
│   ├── miRNA-4_0-st-v1.cdf               # Platform definition file (is not provided)
│   ├── miRNA-4_0-st-v1.psi               # Platform information file (is not provided)
│   ├── CEL_Files/                         # Raw CEL data files (is not provided)
│   ├── miRNA_probeset_intensities.csv    # Raw probeset intensity data (is not provided)
│   ├── human_miRNA_intensities.csv        # Processed human miRNA expression data (is not provided)
│   ├── human_miRNA_binary_labeled.csv     # Binary classification dataset (is not provided)
│   ├── human_miRNA_concentrations.csv     # Concentration-converted data (is not provided)
│   ├── human_miRNA_concentrations_pM.csv  # Picomolar concentration data (is not provided)
│   ├── human_miRNA_currents_uA.csv        # Amperometric current predictions (is not provided)
│   ├── human_miRNA_currents_uA_gram_negative.csv  # Gram-negative classification data (is not provided)
│   ├── human_miRNA_currents_uA_sepsis_SOFA.csv    # SOFA score prediction data (is not provided)
│   ├── human_miRNA_mapping.csv            # MIMAT ID to miRNA name mapping
│   ├── sample_mapping_reference.csv       # Sample metadata and classifications
│   ├── amperometry_scaling_reference.csv  # Electrochemical scaling parameters
│   ├── langmuir_model_parameters.csv      # Biosensor calibration parameters
│   ├── sepsis_model.pkl                   # Trained sepsis detection model
│   ├── sepsis_scaler.pkl                  # Feature scaler for sepsis model
│   ├── sepsis_model_config.json           # Sepsis model hyperparameters
│   ├── gram_model.pkl                     # Trained gram-negative classifier
│   ├── gram_scaler.pkl                    # Feature scaler for gram model
│   ├── gram_model_config.json             # Gram-negative model configuration
│   ├── sofa_model.pkl                     # Trained SOFA score predictor
│   ├── sofa_scaler.pkl                    # Feature scaler for SOFA model
│   └── sofa_model_config.json             # SOFA model configuration
├── data_engineering/                   # Data preprocessing scripts
│   ├── extract_human_miRNAs_fixed.r       # Human miRNA extraction from raw data
│   ├── id_extractor_working.r             # Probe ID mapping and validation
│   ├── create_binary_labeled_dataset.r    # Binary classification dataset creation
│   ├── create_concentration_dataset.r     # Concentration conversion pipeline
│   ├── convert_to_amperometry.r           # Electrochemical current prediction
│   ├── create_gram_negative_dataset.r     # Gram-negative classification dataset
│   └── convert_to_sofa_scores.r           # SOFA score dataset preparation
├── training/                           # Machine learning model training
│   ├── sepsis.py                          # Sepsis detection model training
│   ├── gram.py                            # Gram-negative classifier training
│   └── sofa.py                            # SOFA score predictor training
└── demonstration/                      # Application interfaces
    ├── device.py                          # Desktop GUI application
    ├── server.py                          # HTTP server for IoT integration
    └── client.ino                         # ESP32 client firmware
```

## System Description

### Biomarker Selection
The system focuses on two clinically validated microRNA biomarkers:
- **hsa-miR-150-5p**: Primary sepsis indicator with high sensitivity
- **hsa-miR-486-5p**: Complementary biomarker for specificity enhancement

### Multi-Model Architecture
1. **Sepsis Detection**: Binary classification (sepsis vs. healthy)
2. **Gram-Negative Classification**: Bacterial type identification
3. **SOFA Score Prediction**: Disease severity assessment

### Decision Logic
- **Low Risk** (Sepsis probability < 80%): Display probability only
- **High Risk** (Sepsis probability ≥ 80%): Provide comprehensive diagnosis including bacterial type and severity score

## Data Engineering Pipeline

### 1. `extract_human_miRNAs_fixed.r`
**Purpose**: Extract and map human microRNA expressions from raw microarray data

**Process**:
- Reads raw probeset intensity data from processed CEL files
- Maps probe IDs to human miRNA names using GPL annotation
- Filters for human-specific miRNAs (hsa-* prefix)
- Creates clean expression matrix with proper miRNA identifiers

**Input**: Raw probeset data, GPL21572-124634.xlsx (is not provided)
**Output**: `human_miRNA_intensities.csv` (is not provided), `human_miRNA_mapping.csv`

### 2. `create_binary_labeled_dataset.r`
**Purpose**: Create binary classification dataset with sepsis/healthy labels

**Process**:
- Assigns binary labels based on sample metadata
- Applies quality control filters
- Normalizes expression values
- Creates balanced dataset for classifier training

**Input**: `human_miRNA_intensities.csv` (is not provided), sample metadata
**Output**: `human_miRNA_binary_labeled.csv` (is not provided)

### 3. `create_concentration_dataset.r`
**Purpose**: Convert normalized expression values to physiological concentrations

**Process**:
- Applies calibration curves from literature
- Converts to picomolar concentration units
- Validates concentration ranges against published data
- Creates concentration-based feature matrices

**Input**: `human_miRNA_binary_labeled.csv` (is not provided)
**Output**: `human_miRNA_concentrations.csv` (is not provided), `human_miRNA_concentrations_pM.csv` (is not provided)

### 4. `convert_to_amperometry.r`
**Purpose**: Predict electrochemical sensor responses using Langmuir adsorption model

**Process**:
- Applies Langmuir isotherm to convert concentrations to current
- Uses biosensor calibration parameters
- Simulates differential pulse voltammetry (DPV) responses
- Creates amperometric dataset for device training

**Input**: `human_miRNA_concentrations_pM.csv` (is not provided)
**Output**: `human_miRNA_currents_uA.csv` (is not provided)

### 5. `create_gram_negative_dataset.r` & `convert_to_sofa_scores.r`
**Purpose**: Create specialized datasets for gram-negative classification and SOFA score prediction

**Process**:
- Applies clinical metadata for bacterial typing
- Calculates SOFA scores from clinical parameters
- Creates multi-label datasets for comprehensive diagnosis

**Input**: Clinical metadata, current predictions (is not provided)
**Output**: `human_miRNA_currents_uA_gram_negative.csv` (is not provided), `human_miRNA_currents_uA_sepsis_SOFA.csv` (is not provided)

## Machine Learning Models

### 1. `sepsis.py`
**Purpose**: Train primary sepsis detection classifier

**Algorithm**: Multi-Layer Perceptron (MLP) Neural Network
**Features**: hsa-miR-150-5p and hsa-miR-486-5p current values
**Optimization**: GridSearchCV with stratified cross-validation
**Metric**: F1-score (balanced precision and recall)

**Hyperparameters**:
- Hidden layers: [50-100] neurons, 1-2 layers
- Learning rate: 0.001-0.01
- Regularization: L2 penalty (alpha: 0.0001-0.01)
- Maximum iterations: 500

**Output**: `sepsis_model.pkl`, `sepsis_scaler.pkl`, `sepsis_model_config.json`

### 2. `gram.py`
**Purpose**: Train gram-negative bacteria classifier

**Algorithm**: MLP Neural Network
**Target**: Binary classification (gram-positive vs. gram-negative)
**Features**: Same miRNA biomarker current values
**Application**: Guides antibiotic selection when sepsis detected

**Output**: `gram_model.pkl`, `gram_scaler.pkl`, `gram_model_config.json`

### 3. `sofa.py`
**Purpose**: Train SOFA score predictor for disease severity

**Algorithm**: MLP Neural Network (regression)
**Target**: SOFA score (0-24 range)
**Features**: Same miRNA biomarker current values
**Application**: Assesses sepsis severity and prognosis

**Output**: `sofa_model.pkl`, `sofa_scaler.pkl`, `sofa_model_config.json`

## Application Interfaces

### 1. `device.py`
**Purpose**: Desktop GUI application for clinical workstation deployment

**Features**:
- OLED-style black interface mimicking medical devices
- Real-time slider inputs for miRNA concentration values
- Automatic prediction updates
- Comprehensive result display with color coding
- Clinical workflow integration

**Interface Components**:
- miRNA level input sliders with physiological ranges
- Real-time diagnosis display
- Status indicators (Ready/Analyzing/Complete)
- Input value validation and bounds checking

### 2. `server.py`
**Purpose**: HTTP server for IoT device integration and remote diagnosis

**Features**:
- RESTful API endpoints for diagnosis requests
- JSON input/output for machine-to-machine communication
- Flexible peak value parsing (handles different units)
- Comprehensive error handling and logging
- Health check endpoints for system monitoring

**API Endpoints**:
- `POST /diagnose`: Main diagnosis endpoint accepting miRNA measurements
- `GET /health`: System health and model status check
- `GET /`: Server information and available endpoints

### 3. `client.ino`
**Purpose**: ESP32 firmware for embedded electrochemical sensor device

**Features**:
- Dual-electrode differential pulse voltammetry (DPV)
- EmStat potentiostat integration via UART
- WiFi connectivity with WPS setup
- OLED display for real-time feedback
- Battery monitoring and power management
- Automated measurement scheduling (2-hour intervals, 24-hour cycles)

**Hardware Integration**:
- EmStat potentiostat control via MethodSCRIPT
- 1.3" I2C OLED display (SSD1306)
- Dual electrode multiplexing
- Push-button controls (power/start)
- Battery voltage monitoring
- WiFi module for data transmission

**Measurement Protocol**:
1. Electrode A (miR-150-5p) DPV measurement
2. Electrode B (miR-486-5p) DPV measurement
3. Peak current extraction and transmission
4. Server diagnosis request and response display

## Workflow Pipeline

1. **Data Preprocessing** (R scripts in `data_engineering/`)
   - Extract human miRNAs from microarray data
   - Create binary classification datasets
   - Convert to physiological concentrations
   - Simulate electrochemical sensor responses
   - Generate specialized datasets for multi-model training

2. **Model Training** (Python scripts in `training/`)
   - Train sepsis detection classifier with cross-validation
   - Train gram-negative bacteria classifier
   - Train SOFA score predictor
   - Save optimized models and preprocessing scalers

3. **Deployment** (Applications in `demonstration/`)
   - Desktop GUI for clinical workstations
   - HTTP server for IoT integration
   - ESP32 firmware for portable devices

## Key Results

### Model Performance
- **Sepsis Detection**: F1-score optimized MLP with stratified cross-validation
- **Gram Classification**: Binary classifier for bacterial type identification
- **SOFA Prediction**: Regression model for severity assessment

### Clinical Integration
- **Decision Threshold**: 80% sepsis probability triggers comprehensive diagnosis
- **Rapid Results**: <30 second analysis from sensor measurement to diagnosis
- **Portable Design**: Battery-powered ESP32 device for point-of-care use
- **Remote Monitoring**: WiFi-enabled data transmission and cloud diagnosis

### Device Specifications
- **Measurement Range**: Picomolar to nanomolar miRNA concentrations
- **Detection Method**: Differential pulse voltammetry
- **Response Time**: ~20 seconds per electrode
- **Battery Life**: 24-hour continuous monitoring cycle
- **Connectivity**: WiFi with WPS setup capability

## Requirements

### R Environment (Data Engineering)
- `readr` - CSV file handling
- `readxl` - Excel file processing
- `dplyr` - Data manipulation
- `ggplot2` - Visualization (optional)

### Python Environment (Machine Learning)
- `pandas` - Data manipulation
- `numpy` - Numerical computations
- `scikit-learn` - Machine learning algorithms
- `pickle` - Model serialization
- `flask` - Web server framework
- `tkinter` - GUI development

### Hardware Requirements (ESP32 Client)
- ESP32-S3 microcontroller
- EmStat potentiostat (UART communication)
- 1.3" I2C OLED display (SSD1306)
- Dual working electrodes with reference/counter
- Li-ion battery with voltage monitoring
- Push-button controls

## Usage

### Data Processing Pipeline
Run R scripts in sequence:
```bash
Rscript data_engineering/extract_human_miRNAs_fixed.r
Rscript data_engineering/create_binary_labeled_dataset.r
Rscript data_engineering/create_concentration_dataset.r
Rscript data_engineering/convert_to_amperometry.r
Rscript data_engineering/create_gram_negative_dataset.r
Rscript data_engineering/convert_to_sofa_scores.r
```

### Model Training
Train all three models:
```bash
python training/sepsis.py
python training/gram.py
python training/sofa.py
```

### Application Deployment

**Desktop GUI**:
```bash
python demonstration/device.py
```

**HTTP Server**:
```bash
python demonstration/server.py
```

**ESP32 Client**:
1. Update server IP in `client.ino`
2. Flash firmware to ESP32
3. Configure WiFi via WPS
4. Begin automated measurement cycles

## Applications

### Clinical Deployment
- **Emergency Departments**: Rapid sepsis screening and triage
- **Intensive Care Units**: Continuous monitoring and severity assessment
- **Rural Healthcare**: Point-of-care diagnosis with limited laboratory access
- **Ambulatory Care**: Early detection in outpatient settings

### Research Applications
- **Biomarker Validation**: Platform for testing new miRNA candidates
- **Algorithm Development**: Framework for ML model comparison
- **Clinical Studies**: Data collection and analysis pipeline
- **Device Optimization**: Sensor calibration and performance validation

### Industrial Integration
- **Medical Device Manufacturing**: Reference implementation for sepsis detectors
- **Laboratory Automation**: High-throughput screening systems
- **Telemedicine Platforms**: Remote diagnosis and monitoring integration
- **Healthcare IoT**: Connected device ecosystem for patient monitoring

The Diagnosis Software provides a complete, clinically-relevant solution for miRNA-based sepsis detection, bridging the gap between research discoveries and practical healthcare applications.