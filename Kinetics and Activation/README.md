# Cas13a Hairpin Cleavage — SimBiology model (amounts, 1 L)

This README accompanies the MATLAB/SimBiology script that builds and simulates the model named **`Aechmi_Cas13a_H0_fixed`**.  
It tracks initiator production (**I**) from a hairpin substrate (**H0**) by an enzyme (**E**, Cas13a RNP), using **amounts** (nmol) in a **1-liter** compartment so that *1 nM ≡ 1 nmol numerically*.

---

## Model summary

**Species**
- `E` – active enzyme (Cas13a RNP)
- `H0` – hairpin substrate
- `EH0` – enzyme–substrate complex
- `I` – initiator (reporter product)
- `TUC` – miRNA/trigger (tracked, used to set `E0` optionally)

**Reactions (per minute)**
1. `E + H0  --k1-->  EH0` (association)
2. `EH0    --k2-->  E + H0` (dissociation)
3. `EH0    --k3-->  E + I`  (productive cleavage)
4. `I      --rI-->  ∅`      (initiator decay)

> All kinetics are implemented as **mass-action on amounts**: `k1` has units `1/(nmol·min)`; `k2`, `k3`, `rI` have units `1/min`.

**Solver & units**
- 1-L compartment with constant capacity  
- Time in minutes, solver: `ode15s`  
- Unit conversion/dimensional analysis are enabled when available

---

## What the script does

1. **Builds the SimBiology model** with parameters (per minute):  
   `k1=10/60`, `k2=0.1/60`, `k3=1000/60`, `rI=0.5`.
2. **Initial conditions** (nmol ≡ nM): `E0_base=20`, `TUC0=50`, `H0` swept over `H0_list=[10 … 2000]`.
3. **Optional E0 from miRNA**: `useMiRNAtoSetE` maps `TUC`→`E0` via saturation  
   `E0 = Emax * TUC/(KD_TUC + TUC)` with `Emax=100`, `KD_TUC=50`.
4. **H0 sweep:** simulates `I(t)` for each `H0`, computes initial slope `v0` from the first 0.2 min.
5. **Michaelis–Menten comparison:** overlays theory with `Vmax = k3·E0` and `Km = (k2+k3)/k1`; optional least-squares **Km fit**.
6. **Sanity check:** warns if `max(I) > H0_0` (mass balance).
7. **Sensitivity plots:** `I(t)` for different `k1`, `k3` (converted from hr⁻¹), and `rI`.
8. **“Experimental-style” plots:**  
   a) different `H0` with `rI=0` (plateaus) in a 30-min window;  
   b) dose response vs `TUC` where `E0` follows the saturation above and the readout is `I(t=20 min)`.
9. **Linearity check:** `v0` vs `E0` at fixed `H0` with quasi-steady-state initialization for `EH0`.
10. Prints a short **parameter/fit summary** when `estimate_Km_from_sim = true`.

**Figures produced (titles)**
- `Initiator production over time`
- `Initial rate vs [H0]`
- `I(t) with different k1`
- `I(t) with different k3`
- `I(t) with different rI`
- `Exp-style: different H0 (no decay)`
- `Exp-style: dose response vs miRNA (via E0)`
- `v0 vs E0`

---

## Requirements

- **MATLAB** (R2020b or newer recommended)
- **SimBiology Toolbox**

No other toolboxes are strictly required (`fminbnd`, `polyfit`, plotting are in base MATLAB).

---

## How to run

1. Save the script as, for example, **`Aechmi_Cas13a_SimBiology.m`**.
2. Open MATLAB and ensure **SimBiology** is installed/available.
3. Run the script (`Run` button or `Aechmi_Cas13a_SimBiology` at the command line).  
   Figures will pop up; a parameter summary is printed in the Command Window.

> If you prefer *fixed* E0, set `useMiRNAtoSetE = false`.  
> To link E0 to `TUC`, set `useMiRNAtoSetE = true` and adjust `Emax`, `KD_TUC`.

---

## Key parameters to tweak

- **Kinetics:** `k1`, `k2`, `k3`, `rI` (per minute)
- **Initials:** `E0_base`, `TUC0`, `H0_list`, `t_end`
- **Km fit & overlays:** `estimate_Km_from_sim` (true/false)
- **Dose-response:** `Emax`, `KD_TUC`, `TUC_grid`, readout time

**Theory reminders**
- `Vmax = k3·E0`
- `Km   = (k2 + k3)/k1`
- For `H0 ≫ Km`, `v0 ≈ Vmax` ; for `H0 ≪ Km`, `v0 ≈ (Vmax/Km)·H0` (linear)

---

## Exporting data / saving figures

Add lines like these where desired:
```matlab
% Save a figure:
saveas(gcf, 'figure_name.png');

% Export the H0 sweep as a table:
T = table(H0_list(:), v0_all(:), 'VariableNames', {'H0_0','v0'});
writetable(T, 'v0_vs_H0.csv');
