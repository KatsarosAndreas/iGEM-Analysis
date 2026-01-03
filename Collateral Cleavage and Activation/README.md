# Collateral Cleavage & Activation — Simulation Notebook

This folder contains a single Jupyter notebook, **`Collateral_cleavage.ipynb`**, that simulates collateral (trans) and target (cis) cleavage dynamics for CRISPR-based detection using ordinary differential equations (ODEs). The notebook uses SciPy’s `solve_ivp` (LSODA) to integrate the system and Matplotlib to visualize species concentrations over time.

## Contents
- **`Collateral_cleavage.ipynb`** — main notebook with two models:
  1. **Eight-state model** (`syst`) with species: Pa, C, GC, GCT, Tc, Tuc, Pi, G.
  2. **Reduced Michaelis–Menten style model** (`syst2`) tracking Tu, Pa, Pi, Tc.

## Quick start
1. Install Python 3.9+ and the packages below.
2. Launch Jupyter Lab/Notebook and open `Collateral_cleavage.ipynb`.
3. Run the cells top-to-bottom. Plots will appear inline. (Optional: uncomment the `plt.savefig(...)` lines to write figures.)

```bash
# recommended: create a virtual environment first
python -m venv .venv && source .venv/bin/activate   # on Windows: .venv\Scripts\activate
pip install numpy scipy matplotlib pandas seaborn imageio
jupyter lab
