# microRNA Biomarker Selection for Sepsis Detection

This directory implements a machine learning pipeline for identifying optimal microRNA biomarkers for sepsis detection using the GSE134358 dataset. The workflow includes data preprocessing, feature selection, and comprehensive model evaluation.

##    Directory Overview

The goal is to identify the most effective combination of microRNA biomarkers that can distinguish between sepsis patients healthy/non-infectious ones, using literature-validated biomarkers and multiple machine learning approaches.

## Directory Structure

```
├── data/                           # Data files and results
│   ├── GSE134358_series_matrix.xlsx    # Raw gene expression data
│   ├── GPL21572-124634.xlsx            # Probe ID to microRNA mapping
│   ├── bibliography_biomarkers.xlsx    # Literature-validated biomarkers
│   ├── preprocessed_data.xlsx          # Cleaned and labeled dataset
│   ├── pruned_preprocessed_data.xlsx   # Filtered to validated biomarkers
│   ├── 1_xgboost_results.xlsx          # Single biomarker ranking results
│   ├── 2_xgboost_results.xlsx          # Two-biomarker combination results
│   ├── f1_ranking/                     # F1-score optimized model results
│   │   ├── biomarker_model_results_f1_ranking.xlsx
│   │   └── shap_plots/                 # SHAP analysis plots for F1 ranking
│   ├── recall_ranking/                 # Recall-optimized model results
│   │   ├── biomarker_model_results_recall_ranking.xlsx
│   │   └── shap_plots/                 # SHAP analysis plots for recall ranking
│   ├── decision_boundary_plots/        # Decision boundary visualizations
│   │   ├── decision_boundary_[model]_[optimization]_optimized.png
│   │   └── best_models_comparison.png  # Side-by-side comparison
│   ├── pics_1_xgboost/                 # SHAP plots for top single biomarkers
│   └── pics_2_xgboost/                 # SHAP plots for top biomarker pairs
└── src/                            # Source code
    ├── preprocessor.py                # Data preprocessing pipeline
    ├── feature_pruner.py              # Literature-based feature filtering
    ├── feature_ranker.py              # Biomarker combination analysis
    ├── chosen_biomarkers_test.py      # Model comparison and optimization
    └── decision_boundary_visualizer.py # Decision boundary visualization
```

## Data Files Description

### Input Data
- **`GSE134358_series_matrix.xlsx`**: Raw microRNA expression data from GEO dataset GSE134358 (is not provided)
- **`GPL21572-124634.xlsx`**: Platform annotation file mapping probe IDs to microRNA identifiers (is not provided)
- **`bibliography_biomarkers.xlsx`**: Curated list of microRNA biomarkers validated in sepsis literature (found by the team)

### Processed Data
- **`preprocessed_data.xlsx`**: Cleaned dataset with:
  - Mapped probe IDs to human microRNA names
  - Binary labels (1=sepsis, 0=healthy/noninfectious)
  - Filtered to human microRNAs only (hsa-*)
  
- **`pruned_preprocessed_data.xlsx`**: Further filtered dataset containing only literature-validated biomarkers

### Results Files
- **`1_xgboost_results.xlsx`**: Performance metrics for individual biomarkers
- **`2_xgboost_results.xlsx`**: Performance metrics for all two-biomarker combinations
- **`f1_ranking/biomarker_model_results_f1_ranking.xlsx`**: Model comparison optimized for F1-score
- **`recall_ranking/biomarker_model_results_recall_ranking.xlsx`**: Model comparison optimized for recall

### Visualization Files
- **`f1_ranking/shap_plots/`**: SHAP analysis plots for F1-optimized models
- **`recall_ranking/shap_plots/`**: SHAP analysis plots for recall-optimized models
- **`decision_boundary_plots/`**: 2D decision boundary visualizations showing how models classify samples
- **`pics_1_xgboost/`**: Feature importance plots for top individual biomarkers
- **`pics_2_xgboost/`**: Feature importance plots for top biomarker pairs

## Source Code Description

### 1. `preprocessor.py`
**Purpose**: Initial data cleaning and preparation
- Maps probe IDs to microRNA names using platform annotation
- Filters samples to sepsis vs. healthy controls only
- Creates binary classification labels
- Removes non-human microRNAs

**Input**: `GSE134358_series_matrix.xlsx`, `GPL21572-124634.xlsx`
**Output**: `preprocessed_data.xlsx`

### 2. `feature_pruner.py`
**Purpose**: Literature-based feature selection
- Filters dataset to include only biomarkers validated in sepsis literature
- Maintains sample labels and structure
- Reduces feature space to manageable, biologically relevant subset

**Input**: `preprocessed_data.xlsx`, `bibliography_biomarkers.xlsx`
**Output**: `pruned_preprocessed_data.xlsx`

### 3. `feature_ranker.py`
**Purpose**: Comprehensive biomarker combination analysis
- Tests all possible combinations of 1 and 2 biomarkers
- Uses XGBoost with 10-fold stratified cross-validation
- Evaluates combinations using F1-score and ROC-AUC
- Generates SHAP plots for top 5 performing combinations
- Identifies optimal biomarker pairs for sepsis detection

**Input**: `pruned_preprocessed_data.xlsx`
**Output**: `1_xgboost_results.xlsx`, `2_xgboost_results.xlsx`, SHAP plots

### 4. `chosen_biomarkers_test.py`
**Purpose**: In-depth model comparison and optimization
- Focuses on specific biomarkers: `hsa-miR-150-5p` and `hsa-miR-486-5p`
- Compares 4 ML algorithms: SVM, Random Forest, XGBoost, MLP
- Performs extensive hyperparameter tuning with GridSearchCV
- Runs two separate optimization rounds:
  - **Recall optimization**: Models tuned to maximize recall (minimize false negatives)
  - **F1 optimization**: Models tuned to maximize F1-score (balance precision and recall)
- Creates distinct ranking strategies for each optimization approach
- Generates comprehensive SHAP analysis for model interpretability

**Input**: `pruned_preprocessed_data.xlsx`
**Output**: Separate model comparison results and SHAP visualizations for each optimization strategy

### 5. `decision_boundary_visualizer.py`
**Purpose**: Visual analysis of model decision-making processes
- Recreates optimized models from both F1 and recall ranking results
- Generates 2D decision boundary plots showing classification regions
- Creates individual plots for each model-optimization combination (8 total)
- Produces side-by-side comparison of best F1 vs best recall models
- Visualizes how optimization objectives affect decision boundaries
- Shows actual patient samples overlaid on decision regions

**Input**: `pruned_preprocessed_data.xlsx`, F1 and recall ranking result files
**Output**: Decision boundary visualization plots in `decision_boundary_plots/` folder

## Workflow Pipeline

1. **Data Preprocessing** (`preprocessor.py`)
   - Load raw expression data
   - Map probes to microRNA names
   - Filter samples and features
   - Create classification labels

2. **Feature Pruning** (`feature_pruner.py`)
   - Apply literature-based filtering
   - Retain only validated biomarkers

3. **Feature Ranking** (`feature_ranker.py`)
   - Test all biomarker combinations
   - Rank by performance metrics
   - Generate feature importance plots

4. **Model Optimization** (`chosen_biomarkers_test.py`)
   - Compare multiple ML algorithms
   - Run separate optimizations for recall and F1-score
   - Optimize hyperparameters for each objective
   - Create interpretability visualizations

5. **Decision Boundary Analysis** (`decision_boundary_visualizer.py`)
   - Visualize model decision-making processes
   - Generate 2D classification boundary plots
   - Compare optimization strategies visually

## Key Findings

The pipeline identifies optimal microRNA biomarker combinations for sepsis detection, with particular focus on:
- **hsa-miR-150-5p**: Consistently high-performing individual biomarker
- **hsa-miR-486-5p**: Strong complementary biomarker for combination analysis

Results demonstrate that two-biomarker combinations generally outperform individual biomarkers, with performance varying based on the optimization objective (F1-score vs. recall). Decision boundary visualizations reveal how different optimization strategies lead to distinct classification behaviors, with recall-optimized models being more aggressive in predicting sepsis to minimize false negatives.

## Requirements

- Python 3.x
- pandas
- scikit-learn
- xgboost
- shap
- matplotlib
- numpy
- openpyxl

## Usage

Run the scripts in order:
1. `python src/preprocessor.py`
2. `python src/feature_pruner.py`
3. `python src/feature_ranker.py`
4. `python src/chosen_biomarkers_test.py`
5. `python src/decision_boundary_visualizer.py` (optional, for visualization)

Each script will generate the corresponding output files in the `data/` directory.
