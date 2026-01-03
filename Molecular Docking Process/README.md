# Molecular Docking Process for miRNA-LwaCas13a Interactions

This directory implements a comprehensive molecular docking analysis framework for investigating the binding interactions between microRNAs (miR-150-5p and miR-486-5p) and the LwaCas13a protein. The project focuses on structural prediction, 3D modeling, and molecular docking simulations to understand the mechanism of CRISPR-Cas13a mediated microRNA detection.

## Directory Overview

The goal is to evaluate the molecular interactions between LwaCas13a protein and target microRNAs through advanced structural modeling and docking analysis. The framework generates 3D structures for both protein and RNA components, performs molecular docking simulations, and analyzes binding affinities and interaction patterns for microRNA-based diagnostic applications.

## Directory Structure

```

├── Guide_rna_150-5p/                    # Guide RNA structures for miR-150-5p
│   ├── 150_5p_guide.png                 # Visual representation of guide RNA structure
│   └── guide_150_5p.1.pdb               # 3D structure file for miR-150-5p guide RNA
├── Guide_rna_486-5p/                    # Guide RNA structures for miR-486-5p
│   ├── guide_486_5p_1.pdb               # 3D structure file for miR-486-5p guide RNA
│   └── predicted_guide_486-5p.png       # Visual representation of guide RNA structure
├── Lwcas13a_analysis/                   # LwaCas13a protein analysis and structure
│   ├── AF-U2PSH1-F1-model_v4.pdb        # AlphaFold LwaCas13a protein structure
│   └── protein_analysis.ipynb           # Comprehensive protein structure analysis
├── Mir 150-5p/                         # Mature miRNA structures for miR-150-5p
│   └── 150_5p_mature_1.pdb              # 3D structure file for mature miR-150-5p
└── Mir 486-5p/                         # Mature miRNA structures for miR-486-5p
    └── 486_5p_mature_1.pdb              # 3D structure file for mature miR-486-5p
```

## Data Files Description

### Input Data

**Protein Structure**
- `AF-U2PSH1-F1-model_v4.pdb`: AlphaFold-predicted structure of LwaCas13a protein 
  - Source: UniProt database (ID: U2PSH1) from Leptotrichia wadei
  - Mean pLDDT confidence score (range: 31.13-96.57)


**Guide RNA Structures**
- `guide_150_5p.1.pdb`: 3D structure of guide RNA for miR-150-5p targeting
  - Generated using 3DRNA server from top-scoring Cluster-1 model
  - Validated canonical geometry and natural conformation

- `guide_486_5p_1.pdb`: 3D structure of guide RNA for miR-486-5p targeting 
  - Generated using 3DRNA server from top-scoring Cluster-1 model
  - Confirmed suitable structure for molecular docking

**Mature miRNA Structures**
- `150_5p_mature_1.pdb`: 3D structure of mature miR-150-5p 
  - Mature microRNA sequence
  - Optimized for binding interaction studies

- `486_5p_mature_1.pdb`: 3D structure of mature miR-486-5p 
  - Mature microRNA sequence
  - Validated structural conformation for docking analysis

### Output Data

**Analysis Results**
- `protein_analysis.ipynb`: Comprehensive protein structure analysis notebook
- Confidence score analysis and structural validation reports

### Analysis Framework

The molecular docking analysis employs a multi-stage pipeline designed for optimal structure prediction and binding analysis:

**Structure Generation Pipeline**:
- AlphaFold protein structure validation and confidence assessment
- 3DRNA server-based RNA structure prediction with clustering analysis
- PyMOL structural validation and geometry verification
- PDB format standardization for molecular docking compatibility

**Docking Preparation**:
- RNA structure optimization and conformational validation
- Binding site prediction based on CRISPR-Cas13a mechanism

**Quality Assessment**:
- AlphaFold confidence score evaluation (pLDDT analysis)
- RNA structure clustering and model selection
- Geometric validation and canonical form verification
- Cross-validation with experimental CRISPR-Cas structures

#### Target Specifications

**Protein Analysis**:
- LwaCas13a structure validation with 78.98 mean confidence
- Active site mapping for RNA binding domains
- Structural flexibility assessment in loop regions
- HEPN nuclease domain characterization

**RNA Structure Optimization**:
- Guide RNA design for specific miRNA targeting
- 3D conformation prediction with minimal energy states
- Cluster-based model selection for optimal structures
- Mature miRNA structure validation for binding studies

**Docking Compatibility**:
- PDB format standardization for all molecular components
- Coordinate system alignment and structural preparation
- Binding site accessibility analysis
- Molecular interaction potential assessment

## Source Code Description

### protein_analysis.ipynb

**Purpose**: Comprehensive AlphaFold protein structure analysis and validation for molecular docking

**Key Features**:

**Structure Analysis Pipeline**:
- PDB file parsing and structural validation
- Sequence extraction and amino acid composition analysis
- Chain and residue counting with atomic detail assessment
- Secondary structure prediction and domain identification

**AlphaFold Confidence Assessment**:
- Per-residue confidence score (pLDDT) extraction and analysis
- Statistical analysis of confidence distribution
- High-confidence region identification (>90 pLDDT)
- Low-confidence region mapping for structural flexibility

**Visualization Framework**:
- Confidence score plotting along protein sequence
- Histogram distribution of pLDDT scores
- Regional confidence mapping for functional domains
- Structural reliability assessment for docking preparation

**Analysis Output Generation**:
- Comprehensive summary file creation with sequence data
- Confidence statistics and structural metrics
- High-confidence region identification for active sites
- Uncertain region mapping for flexible loops and terminals

**3D Structure Generation**:
- 3DRNA server utilization for crRNA structure prediction
- Cluster-based model selection with energy optimization
- Top-scoring model identification from largest clusters
- PyMOL validation for geometric accuracy

**Model Selection Criteria**:
- **miR-150-5p**: Cluster-1 selection with score ~31.5512
  - Consistent scoring across predictions (minimal variance)
  - Strong structural convergence indicating stable folding
  - Canonical geometry validation via PyMOL

- **miR-486-5p**: Cluster-1 selection with score ~30.2539
  - Tight score distribution with low variance
  - Clean structural validation suitable for docking
  - Optimal combination of low energy and high reliability


## Requirements

### Computational Tools
- **BioPython** - PDB structure parsing and sequence analysis
- **PyMOL** - Molecular visualization and structural validation
- **3DRNA Server** - RNA structure prediction and modeling
- **NumPy** - Numerical analysis and statistical calculations
- **Matplotlib** - Data visualization and plotting

### System Requirements
- **Memory**: Minimum 8GB RAM for large protein structure analysis
- **Processing**: Multi-core CPU recommended for structure calculations
- **Storage**: ~500MB for all structural files and analysis results
- **Python**: Version 3.7+ with scientific computing packages

### External Databases
- **UniProt**: AlphaFold protein structure database access
- **3DRNA Server**: Online RNA structure prediction service
- **PDB Format**: Standard molecular structure file format support

## Usage

### Structure Analysis Workflow

1. **Protein Analysis**:
   ```python
   # Run the protein analysis notebook
   jupyter notebook Lwcas13a_analysis/protein_analysis.ipynb
   ```

2. **Structure Validation**:
   - Open PDB files in PyMOL for visual inspection
   - Verify geometric accuracy and canonical conformations
   - Assess binding site accessibility and electrostatic properties

3. **Docking Preparation**:
   - Align molecular coordinates for docking simulations
   - Prepare binding site definitions and interaction parameters
   - Optimize structural conformations for molecular interactions

### Output Generation

**Analysis Results**:
- Protein confidence analysis and structural assessment
- RNA structure validation and energy optimization
- Binding site identification and accessibility mapping
- Molecular interaction preparation for docking studies

**Visualization Output**:
- Confidence score plots for protein reliability assessment
- RNA structure representations for validation
- Molecular surface visualizations for binding analysis
- Structural alignment results for docking optimization


This molecular docking framework provides a robust foundation for investigating miRNA-LwaCas13a interactions, supporting the development of microRNA-based diagnostic systems with validated structural models and comprehensive analysis protocols.