# Convert relative concentrations to realistic pM scale and apply amperometry equation
# Based on equation: I(μA) = 0.2543 * log10(C(pM)) + 0.5970

cat("=== Converting Concentrations to Amperometry Current (μA) ===\n")
cat("Using equation: I(μA) = 0.2543 * log10(C(pM)) + 0.5970\n\n")

# === 1. Load concentration dataset ===
cat("Step 1: Loading concentration dataset...\n")
concentration_file <- "../data/human_miRNA_concentrations.csv"
concentration_matrix <- as.matrix(read.csv(concentration_file, row.names = 1))

cat("Dataset dimensions:", nrow(concentration_matrix), "miRNAs ×", ncol(concentration_matrix), "samples\n")

# Show current concentration range
current_range <- range(as.numeric(concentration_matrix), na.rm = TRUE)
cat("Current relative concentration range:", round(current_range, 4), "\n")

# Verify column names from previous step (should already be clean 0/1)
colnames_present <- colnames(concentration_matrix)
cat("Column names (first 10):", paste(head(colnames_present, 10), collapse = ", "), "\n")

# === 2. Define target pM scaling parameters ===
cat("\nStep 2: Setting up realistic pM scaling...\n")

# Target range for clinical miRNA concentrations in pM
# Based on literature: miRNAs typically found in fM to pM range in clinical samples
Cmin_target <- 0.001   # 0.001 pM (lower bound)
Cmax_target <- 10      # 10 pM (upper bound)

cat("Target pM range:", Cmin_target, "to", Cmax_target, "pM\n")
cat("This covers ~4 orders of magnitude, typical for clinical miRNA levels\n")

# === 3. Calculate robust min/max of current concentrations ===
cat("\nStep 3: Computing robust bounds from current data...\n")

# Use percentiles to avoid extreme outliers affecting the scaling
vals <- as.numeric(concentration_matrix)
valid_vals <- vals[!is.na(vals) & vals > 0]  # Remove NAs and zeros

if (length(valid_vals) == 0) {
  stop("No valid concentration values found!")
}

# Use 1st and 99th percentiles for robust scaling
Rmin <- quantile(valid_vals, probs = 0.01, na.rm = TRUE)
Rmax <- quantile(valid_vals, probs = 0.99, na.rm = TRUE)

# Safety checks to prevent mathematical issues
eps <- 1e-12
Rmin <- max(Rmin, eps)  # Ensure positive
Rmax <- max(Rmax, Rmin * 1.0001)  # Ensure Rmax > Rmin

cat("Robust relative concentration bounds:\n")
cat("  Rmin (1st percentile):", round(Rmin, 6), "\n")
cat("  Rmax (99th percentile):", round(Rmax, 4), "\n")

# === 4. Define log-linear scaling function ===
cat("\nStep 4: Setting up log-linear scaling function...\n")

# Log-linear mapping preserves relative ratios and fold-changes
# This is appropriate for biological concentrations which span orders of magnitude
map_rel_to_pM <- function(x, Rmin, Rmax, Cmin, Cmax) {
  # Clamp values to prevent extrapolation beyond bounds
  x_clamped <- pmin(pmax(x, Rmin), Rmax)
  
  # Apply log-linear interpolation
  # Formula: C_pM = exp(ln(Cmin) + (ln(Cmax) - ln(Cmin)) * (ln(x) - ln(Rmin)) / (ln(Rmax) - ln(Rmin)))
  scaled_conc <- exp(
    log(Cmin) + (log(Cmax) - log(Cmin)) * 
    (log(x_clamped) - log(Rmin)) / (log(Rmax) - log(Rmin))
  )
  
  return(scaled_conc)
}

cat("Log-linear scaling function created\n")
cat("This preserves biological fold-changes and ratios\n")

# === 5. Apply scaling to all concentration values ===
cat("\nStep 5: Scaling all concentrations to pM...\n")

# Apply scaling function to entire matrix
pM_matrix <- matrix(
  sapply(as.numeric(concentration_matrix), map_rel_to_pM, 
         Rmin = Rmin, Rmax = Rmax, 
         Cmin = Cmin_target, Cmax = Cmax_target),
  nrow = nrow(concentration_matrix),
  dimnames = list(rownames(concentration_matrix), colnames(concentration_matrix))
)

# Check scaling results
pM_range <- range(pM_matrix, na.rm = TRUE)
cat("Scaled concentration range (pM):", round(pM_range, 6), "\n")

# Show some statistics
pM_stats <- summary(as.numeric(pM_matrix))
cat("Scaled concentration statistics (pM):\n")
print(pM_stats)

# === 6. Apply amperometry equation ===
cat("\nStep 6: Applying amperometry equation...\n")

# Published equation: I(μA) = 0.2543 * log10(C(pM)) + 0.5970
# This converts pM concentrations to microamperes (μA) current
I_matrix <- 0.2543 * log10(pM_matrix) + 0.5970

# Ensure I_matrix has the same clean column names
colnames(I_matrix) <- colnames(pM_matrix)

# Check current results
I_range <- range(I_matrix, na.rm = TRUE)
cat("Predicted current range (μA):", round(I_range, 4), "\n")

# Show current statistics
I_stats <- summary(as.numeric(I_matrix))
cat("Predicted current statistics (μA):\n")
print(I_stats)

# === 7. Save results ===
cat("\nStep 7: Saving results...\n")

# Save scaled concentrations in pM
pM_file <- "../data/human_miRNA_concentrations_pM.csv"
write.csv(pM_matrix, pM_file, row.names = TRUE)
cat("Scaled concentrations (pM) saved to:", pM_file, "\n")

# Save predicted amperometry currents
current_file <- "../data/human_miRNA_currents_uA.csv"
write.csv(I_matrix, current_file, row.names = TRUE)
cat("Predicted currents (μA) saved to:", current_file, "\n")

# === 8. Create scaling reference ===
cat("\nStep 8: Creating scaling reference...\n")

scaling_info <- data.frame(
  Parameter = c(
    "Original_Range_Min", "Original_Range_Max",
    "Robust_Min_1pct", "Robust_Max_99pct", 
    "Target_pM_Min", "Target_pM_Max",
    "Scaled_pM_Min", "Scaled_pM_Max",
    "Current_uA_Min", "Current_uA_Max",
    "Amperometry_Slope", "Amperometry_Intercept"
  ),
  Value = c(
    current_range[1], current_range[2],
    Rmin, Rmax,
    Cmin_target, Cmax_target,
    pM_range[1], pM_range[2],
    I_range[1], I_range[2],
    0.2543, 0.5970
  ),
  Unit = c(
    "relative", "relative",
    "relative", "relative",
    "pM", "pM", 
    "pM", "pM",
    "μA", "μA",
    "μA/log10(pM)", "μA"
  ),
  Description = c(
    "Minimum of original relative concentrations",
    "Maximum of original relative concentrations", 
    "1st percentile (robust minimum)",
    "99th percentile (robust maximum)",
    "Target minimum concentration in pM",
    "Target maximum concentration in pM",
    "Actual minimum after scaling",
    "Actual maximum after scaling",
    "Minimum predicted current",
    "Maximum predicted current",
    "Slope of amperometry equation",
    "Intercept of amperometry equation"
  )
)

scaling_ref_file <- "../data/amperometry_scaling_reference.csv"
write.csv(scaling_info, scaling_ref_file, row.names = FALSE)
cat("Scaling reference saved to:", scaling_ref_file, "\n")

# === 9. Validation and summary ===
cat("\nStep 9: Validation and summary...\n")

# Check for any issues
na_count_pM <- sum(is.na(pM_matrix))
na_count_I <- sum(is.na(I_matrix))
inf_count_pM <- sum(!is.finite(pM_matrix))
inf_count_I <- sum(!is.finite(I_matrix))

cat("Data quality check:\n")
cat("  NAs in pM data:", na_count_pM, "\n")
cat("  NAs in current data:", na_count_I, "\n")
cat("  Non-finite values in pM:", inf_count_pM, "\n")
cat("  Non-finite values in current:", inf_count_I, "\n")

# Show sample values for verification
cat("\nSample values (first miRNA, first 5 samples):\n")
cat("Original relative:", round(concentration_matrix[1, 1:5], 4), "\n")
cat("Scaled pM:", round(pM_matrix[1, 1:5], 4), "\n")
cat("Current μA:", round(I_matrix[1, 1:5], 4), "\n")

# === 10. Final summary ===
cat("\n=== Amperometry Conversion Summary ===\n")
cat("Input: Relative concentrations from Langmuir model\n")
cat("Scaling: Log-linear mapping to realistic pM range\n")
cat("Equation: I(μA) = 0.2543 * log10(C(pM)) + 0.5970\n")
cat("Output: Predicted amperometry currents in microamperes\n\n")

cat("Files created:\n")
cat("1. Scaled concentrations (pM):", pM_file, "\n")
cat("2. Predicted currents (μA):", current_file, "\n") 
cat("3. Scaling reference:", scaling_ref_file, "\n\n")

cat("Dataset structure preserved:\n")
cat("  Rows:", nrow(I_matrix), "miRNAs\n")
cat("  Columns:", ncol(I_matrix), "samples (0/1 labels)\n")
cat("  pM range:", round(pM_range, 6), "\n")
cat("  Current range (μA):", round(I_range, 4), "\n")
cat("\n=== Ready for amperometry-based diagnostic analysis ===\n")