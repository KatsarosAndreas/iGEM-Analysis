# Create concentration dataset from binary labeled intensities
# Keep original file intact and create new concentration dataset
library(readr)
library(dplyr)
library(stats)

cat("=== Creating Concentration Dataset (Separate File) ===\n")
cat("Using Langmuir Adsorption Model: I = a * (c / (b + c)) + d\n\n")

# === 1. Read the original binary labeled miRNA dataset (intensities) ===
cat("Step 1: Loading original binary labeled dataset (intensities)...\n")
original_file <- "../data/human_miRNA_binary_labeled.csv"
mirna_data <- read.csv(original_file, row.names = 1)
cat("Original dataset dimensions:", nrow(mirna_data), "miRNAs ×", ncol(mirna_data), "samples\n")
cat("Original file preserved at:", original_file, "\n")

# Get summary statistics for intensities
intensity_stats <- summary(as.vector(as.matrix(mirna_data)))
cat("Intensity range and statistics:\n")
print(intensity_stats)

# === 2. Verify clean column names from previous step ===
cat("\nStep 2: Verifying column names from previous step...\n")
original_colnames <- colnames(mirna_data)
cat("Column names (first 10):", paste(head(original_colnames, 10), collapse = ", "), "\n")

# Count class distribution (should already be clean 0/1)
class_counts <- table(original_colnames)
cat("Class distribution:\n")
print(class_counts)

# === 3. Prepare data for parameter estimation ===
cat("\nStep 3: Preparing data for Langmuir model parameter estimation...\n")

# Convert wide format to long format for modeling
long_data <- mirna_data %>%
  tibble::rownames_to_column("miRNA_ID") %>%
  tidyr::pivot_longer(cols = -miRNA_ID, names_to = "sample", values_to = "intensity") %>%
  filter(!is.na(intensity) & intensity > 0)  # Remove invalid intensities

cat("Total data points for modeling:", nrow(long_data), "\n")

# === 4. Estimate initial parameters for Langmuir model ===
cat("\nStep 4: Estimating initial parameters for Langmuir model...\n")

# Estimate background (d) as the lower quantile of intensities
d_init <- quantile(long_data$intensity, 0.05, na.rm = TRUE)
cat("Initial background estimate (d):", round(d_init, 2), "\n")

# Estimate maximum signal (a) as the range between high and low quantiles
a_init <- quantile(long_data$intensity, 0.95, na.rm = TRUE) - d_init
cat("Initial maximum signal estimate (a):", round(a_init, 2), "\n")

# Estimate half-saturation constant (b)
b_init <- 1.0  # Starting value - will be optimized
cat("Initial half-saturation constant (b):", b_init, "\n")

# === 5. Create synthetic concentration estimates for initial fitting ===
cat("\nStep 5: Creating initial concentration estimates...\n")

# Map intensities to concentration scale using quantile normalization approach
intensity_quantiles <- ecdf(long_data$intensity)
long_data$conc_init <- qnorm(intensity_quantiles(long_data$intensity), mean = 1, sd = 0.5)
long_data$conc_init <- pmax(long_data$conc_init, 0.01)  # Ensure positive concentrations

cat("Initial concentration range:", round(range(long_data$conc_init), 3), "\n")

# === 6. Fit Langmuir model using nonlinear least squares ===
cat("\nStep 6: Fitting Langmuir model using nonlinear least squares...\n")

# Sample subset for faster fitting if dataset is very large
if (nrow(long_data) > 10000) {
  cat("Using random sample for parameter estimation (n=10000)...\n")
  fit_data <- long_data[sample(nrow(long_data), 10000), ]
} else {
  fit_data <- long_data
}

# Fit the model with robust error handling
cat("Fitting Langmuir model...\n")
tryCatch({
  langmuir_fit <- nls(
    intensity ~ a * (conc_init / (b + conc_init)) + d,
    data = fit_data,
    start = list(a = a_init, b = b_init, d = d_init),
    control = nls.control(maxiter = 1000, tol = 1e-6),
    algorithm = "port",
    lower = c(a = 0, b = 0.001, d = 0),
    upper = c(a = 10 * a_init, b = 100, d = 2 * d_init)
  )
  
  # Extract fitted parameters
  fitted_params <- coef(langmuir_fit)
  a_fitted <- fitted_params["a"]
  b_fitted <- fitted_params["b"] 
  d_fitted <- fitted_params["d"]
  
  cat("Fitted parameters:\n")
  cat("  a (max signal):", round(a_fitted, 4), "\n")
  cat("  b (half-saturation):", round(b_fitted, 4), "\n")
  cat("  d (background):", round(d_fitted, 4), "\n")
  
  # Model diagnostics
  cat("Model fit statistics:\n")
  cat("  Residual standard error:", round(summary(langmuir_fit)$sigma, 4), "\n")
  cat("  Degrees of freedom:", summary(langmuir_fit)$df[2], "\n")
  
}, error = function(e) {
  cat("Error in model fitting:", e$message, "\n")
  cat("Using initial parameter estimates...\n")
  a_fitted <- a_init
  b_fitted <- b_init
  d_fitted <- d_init
})

# === 7. Compute estimated concentrations for all data ===
cat("\nStep 7: Computing estimated concentrations for all miRNA data...\n")

# Inverse Langmuir equation to solve for concentration c given intensity I:
compute_concentration <- function(intensity, a, b, d) {
  # Handle edge cases and ensure valid concentrations
  adjusted_intensity <- pmax(intensity - d, 0.001)  # Subtract background
  max_signal <- a - 0.001  # Avoid division by zero
  
  # Apply inverse Langmuir equation
  concentration <- b * adjusted_intensity / (max_signal - adjusted_intensity)
  concentration <- pmax(concentration, 0)  # Ensure non-negative
  concentration <- ifelse(is.infinite(concentration) | is.nan(concentration), 
                         max(concentration[is.finite(concentration)], na.rm = TRUE), 
                         concentration)
  return(concentration)
}

# Apply concentration calculation to entire dataset
cat("Calculating concentrations for all", nrow(mirna_data), "miRNAs...\n")

# Convert to concentration matrix
concentration_matrix <- mirna_data
for (i in 1:nrow(mirna_data)) {
  for (j in 1:ncol(mirna_data)) {
    intensity_val <- mirna_data[i, j]
    if (!is.na(intensity_val)) {
      concentration_matrix[i, j] <- compute_concentration(intensity_val, a_fitted, b_fitted, d_fitted)
    }
  }
  if (i %% 100 == 0) {
    cat("Processed", i, "miRNAs...\n")
  }
}

# === 8. Preserve column names in concentration matrix ===
cat("\nStep 8: Preserving column names (already clean 0/1) for concentration dataset...\n")
colnames(concentration_matrix) <- original_colnames

# Summary statistics for concentrations
conc_stats <- summary(as.vector(as.matrix(concentration_matrix)))
cat("Estimated concentration statistics:\n")
print(conc_stats)

# === 9. Save concentration dataset as separate file ===
cat("\nStep 9: Saving concentration dataset as separate file...\n")
concentration_file <- "../data/human_miRNA_concentrations.csv"
write.csv(concentration_matrix, file = concentration_file)
cat("Concentration dataset saved to:", concentration_file, "\n")

# === 10. Save model parameters ===
cat("\nStep 10: Saving model parameters...\n")
model_info <- data.frame(
  Parameter = c("a_max_signal", "b_half_saturation", "d_background"),
  Value = c(a_fitted, b_fitted, d_fitted),
  Description = c(
    "Maximum signal intensity at saturation",
    "Concentration at half-maximum binding", 
    "Background signal intensity"
  )
)

model_file <- "../data/langmuir_model_parameters.csv"
write.csv(model_info, file = model_file, row.names = FALSE)
cat("Model parameters saved to:", model_file, "\n")

# === 11. Final Summary ===
cat("\n=== Summary ===\n")
cat("Original dataset (intensities):", original_file, "\n")
cat("New dataset (concentrations):", concentration_file, "\n")
cat("Model: Langmuir Adsorption (I = a * c/(b+c) + d)\n")
cat("Fitted parameters:\n")
cat("  Maximum signal (a):", round(a_fitted, 4), "\n")
cat("  Half-saturation (b):", round(b_fitted, 4), "\n")
cat("  Background (d):", round(d_fitted, 4), "\n")
cat("\nDataset comparison:\n")
cat("  Structure: Both datasets have", nrow(concentration_matrix), "miRNAs ×", ncol(concentration_matrix), "samples\n")
cat("  Intensity range:", round(range(as.vector(as.matrix(mirna_data)), na.rm = TRUE), 2), "\n")
cat("  Concentration range:", round(range(as.vector(as.matrix(concentration_matrix)), na.rm = TRUE), 4), "\n")
cat("  Column labels: Clean 0/1 (0=healthy/noninfectious, 1=sepsis)\n")
cat("  Class distribution:", paste(names(class_counts), "=", class_counts, collapse = ", "), "\n")
cat("\n=== Concentration dataset creation completed ===\n")
