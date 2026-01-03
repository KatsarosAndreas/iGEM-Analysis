# Catalytic Hairpin Assembly Kinetic Modeling

This directory implements a comprehensive kinetic modeling framework for DNA Catalytic Hairpin Assembly (CHA) systems. The project focuses on predicting hybridization rates, calculating thermodynamic equilibria, and simulating the complete strand displacement cascade using NUPACK-based thermodynamic analysis.

## Directory Overview

The goal is to model the kinetics of a two-step catalytic hairpin assembly system for biosensor applications. The framework calculates forward hybridization rates using the Hertel nucleation model, determines reverse rates from thermodynamic equilibrium, and simulates the complete reaction cascade using ordinary differential equations (ODEs).

## Directory Structure

```
├── forward_rate_calculation.py      # Hertel model for forward rate prediction
├── reverse_rates_calculation.py     # Thermodynamic analysis for reverse rates
├── strand_displacement_ode_model.py # Complete ODE simulation
├── two_reaction_strand_displacement.png # Generated kinetic plot
└── README.md                        # This file
```

## System Description

The catalytic hairpin assembly system consists of two DNA hairpins (h1, h2) and an initiator strand that triggers a cascade reaction:

### DNA Sequences
- **Initiator**: `CACCTAGCCCGCACACTTT` (19 nt)
- **Hairpin h1**: `AAAGTGTGCGGGGCTAGGTGACATTAACTACACCTAGCCCC` (40 nt)
- **Hairpin h2**: `GTAGGTGTAGTTAATGTCACCTAGCCCACATTAACTA` (37 nt)

### Reaction Cascade
1. **Step 1**: `initiator + h1 ⇌ initiator:h1` (nucleation and strand displacement)
2. **Step 2**: `initiator:h1 + h2 ⇌ h1:h2 + initiator` (branch migration and product formation)

### System Conditions
- **Temperature**: 37°C
- **Na⁺ concentration**: 140 mM
- **Mg²⁺ concentration**: 0 mM
- **Initial concentrations**: 5 μM (hairpins), 1-5 μM (initiator)

## Source Code Description

### 1. `forward_rate_calculation.py`
**Purpose**: Implements the Hertel et al. nucleation model for predicting DNA hybridization kinetics

**Key Features**:
- NUPACK-based thermodynamic calculations for all 49 possible 3-base nucleation sites
- Hertel model equation: `P_nucleation = 1/(1 + exp(γ + ΔG/RT))`
- Comprehensive energy analysis using minimum free energy (MFE) calculations
- Fallback methods for robust calculation when NUPACK fails
- Rate constant estimation: `k_forward = κ × (L-n+1)⁻² × Σ P_nucleation`

**Input**: DNA sequence pairs (initiator, h1 complement)
**Output**: Forward rate constant (~3×10⁶ M⁻¹s⁻¹), nucleation probability analysis

**Algorithm**:
1. Generate all possible 3-base nucleation subsequences
2. Calculate ΔG for each nucleation complex using NUPACK MFE
3. Apply Hertel model to compute nucleation probabilities
4. Sum probabilities and apply length normalization
5. Estimate rate constant using empirical κ parameter

### 2. `reverse_rates_calculation.py`
**Purpose**: Calculates reverse rate constants using thermodynamic equilibrium principles

**Key Features**:
- Complete NUPACK thermodynamic analysis of all reaction complexes
- Equilibrium constant calculation: `K_eq = exp(-ΔG°_rxn/RT)`
- Reverse rate derivation: `k_reverse = k_forward/K_eq`
- Detailed energy balance verification
- Reaction favorability analysis

**Input**: DNA sequences for all species, forward rate constants
**Output**: Reverse rate constants, equilibrium constants, thermodynamic analysis

**Thermodynamic Approach**:
1. Calculate individual complex free energies using NUPACK
2. Determine reaction free energies: `ΔG°_rxn = ΔG°_products - ΔG°_reactants`
3. Compute equilibrium constants from Gibbs free energy
4. Calculate reverse rates maintaining detailed balance

### 3. `strand_displacement_ode_model.py`
**Purpose**: Simulates the complete two-reaction strand displacement cascade

**Key Features**:
- Coupled ODE system for 5 species: [initiator], [h1], [h2], [initiator:h1], [h1:h2]
- Hardcoded rate constants from thermodynamic analysis
- High-resolution time course simulation (millisecond scale)
- Comprehensive visualization with conversion efficiency analysis
- Mass balance verification and equilibrium validation

**Input**: Rate constants from previous calculations, initial concentrations
**Output**: Time course data, kinetic plots, conversion efficiencies

**ODE System**:
```
d[I]/dt = -v₁ + v₂
d[h1]/dt = -v₁
d[h2]/dt = -v₂
d[IH1]/dt = v₁ - v₂
d[h1h2]/dt = v₂
```

Where:
- `v₁ = k₁f[I][h1] - k₁r[IH1]` (reaction 1 net velocity)
- `v₂ = k₂f[IH1][h2] - k₂r[h1h2][I]` (reaction 2 net velocity)

## Workflow Pipeline

1. **Forward Rate Calculation** (`forward_rate_calculation.py`)
   - Apply Hertel nucleation model to initiator-h1 hybridization
   - Calculate nucleation energies for all possible 3-base sites
   - Determine forward rate constant (~3×10⁶ M⁻¹s⁻¹)

2. **Reverse Rate Calculation** (`reverse_rates_calculation.py`)
   - Perform complete thermodynamic analysis using NUPACK
   - Calculate equilibrium constants for both reactions
   - Determine reverse rate constants maintaining detailed balance

3. **ODE Simulation** (`strand_displacement_ode_model.py`)
   - Simulate complete reaction cascade using calculated rate constants
   - Generate high-resolution time course data (4 seconds, 10,000 points)
   - Analyze conversion efficiencies and equilibrium behavior

## Key Results

### Rate Constants (at 37°C, 140 mM Na⁺)
- **k₁f** = 3.00×10⁶ M⁻¹s⁻¹ (initiator + h1 → initiator:h1)
- **k₁r** = 3.70×10⁻³ s⁻¹ (initiator:h1 → initiator + h1)
- **k₂f** = 3.00×10⁶ M⁻¹s⁻¹ (initiator:h1 + h2 → h1:h2 + initiator)
- **k₂r** = 3.01×10⁴ M⁻¹s⁻¹ (h1:h2 + initiator → initiator:h1 + h2)

### Thermodynamic Properties
- **Reaction 1**: Highly favorable (ΔG°₁ ≈ -12 kcal/mol, K_eq₁ ≈ 10⁸)
- **Reaction 2**: Moderately favorable (ΔG°₂ ≈ -2 kcal/mol, K_eq₂ ≈ 10²)

### Kinetic Behavior
- **Reaction 1**: Fast equilibration (~100 ms timescale)
- **Reaction 2**: Rate-limiting step (~1-4 second timescale)
- **Overall conversion**: >90% efficiency under optimal conditions

## Model Validation

The model incorporates several validation mechanisms:
1. **Mass conservation**: Total DNA concentration remains constant
2. **Detailed balance**: Forward/reverse rate ratios match equilibrium constants
3. **Thermodynamic consistency**: Free energy calculations align with experimental data
4. **Kinetic reasonableness**: Rate constants fall within expected ranges for DNA hybridization

## Requirements

### Python Packages
- `numpy` - Numerical computations
- `scipy` - ODE integration (`scipy.integrate.odeint`)
- `matplotlib` - Plotting and visualization
- `nupack` - Thermodynamic calculations (DNA04 parameters)

### NUPACK Configuration
- Material: `dna04` (DNA parameters at 37°C)
- Salt conditions: 140 mM Na⁺, 0 mM Mg²⁺
- Temperature: 37°C (310.15 K)

## Usage

Run the scripts in order for complete analysis:

1. **Calculate forward rates**:
   ```bash
   python forward_rate_calculation.py
   ```
   - Outputs: Forward rate constant, nucleation analysis

2. **Calculate reverse rates**:
   ```bash
   python reverse_rates_calculation.py
   ```
   - Outputs: Reverse rate constants, thermodynamic data

3. **Run ODE simulation**:
   ```bash
   python strand_displacement_ode_model.py
   ```
   - Outputs: `two_reaction_strand_displacement.png`, time course analysis