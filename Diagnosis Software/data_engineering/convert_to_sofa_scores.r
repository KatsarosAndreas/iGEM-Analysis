# Convert Sepsis Samples to SOFA Scores

# Function to filter sepsis samples and assign SOFA scores
convert_to_sofa_scores <- function(input_file, output_file) {
  
  cat("Loading dataset from:", input_file, "\n")
  
  # Read the CSV file without headers first to get the actual first row
  temp_data <- read.csv(input_file, header = FALSE, nrows = 1)
  class_labels <- as.numeric(temp_data[1, -1])  # Exclude first column which is empty
  
  # Now read the full dataset with proper headers
  data <- read.csv(input_file, row.names = 1, header = TRUE, skip = 0)
  
  cat("Original dataset dimensions:", dim(data), "\n")
  cat("Original class distribution - 0:", sum(class_labels == 0), "1:", sum(class_labels == 1), "\n")
  
  # Filter to keep only sepsis samples (class 1)
  class_1_indices <- which(class_labels == 1)
  
  if(length(class_1_indices) == 0) {
    stop("No sepsis samples (class 1) found in the dataset")
  }
  
  cat("Filtering to sepsis samples only...\n")
  cat("Keeping", length(class_1_indices), "sepsis samples out of", length(class_labels), "total samples\n")
  
  # Create filtered dataset with only sepsis samples
  filtered_data <- data[, class_1_indices]
  
  cat("Filtered dataset dimensions:", dim(filtered_data), "\n")
  
  # Find the rows for miR-150-5p and miR-486-5p
  mir_150_row <- which(rownames(filtered_data) == "hsa-miR-150-5p")
  mir_486_row <- which(rownames(filtered_data) == "hsa-miR-486-5p")
  
  if(length(mir_150_row) == 0 || length(mir_486_row) == 0) {
    stop("Could not find miR-150-5p or miR-486-5p in the dataset")
  }
  
  cat("Found miR-150-5p at row:", mir_150_row, "\n")
  cat("Found miR-486-5p at row:", mir_486_row, "\n")
  
  # Extract miRNA expression values for sepsis samples
  mir_150_values <- as.numeric(filtered_data[mir_150_row, ])
  mir_486_values <- as.numeric(filtered_data[mir_486_row, ])
  
  cat("miR-150-5p range:", range(mir_150_values, na.rm = TRUE), "\n")
  cat("miR-486-5p range:", range(mir_486_values, na.rm = TRUE), "\n")
  
  # Set seed for reproducibility
  set.seed(42)
  
  # Normalize miRNA values to [0,1] range
  # miR-150-5p: lower values = more severe sepsis (inverse relationship)
  mir_150_normalized <- (max(mir_150_values, na.rm = TRUE) - mir_150_values) / 
                       (max(mir_150_values, na.rm = TRUE) - min(mir_150_values, na.rm = TRUE))
  
  # miR-486-5p: higher values = more severe sepsis (direct relationship)
  mir_486_normalized <- (mir_486_values - min(mir_486_values, na.rm = TRUE)) / 
                       (max(mir_486_values, na.rm = TRUE) - min(mir_486_values, na.rm = TRUE))
  
  # Create composite score (0-2 range)
  composite_score <- mir_150_normalized + mir_486_normalized
  
  # Scale to SOFA range 1-24
  scaled_scores <- 1 + (composite_score / 2) * 23
  
  # Add realistic noise (±2 points)
  noisy_scores <- scaled_scores + rnorm(length(scaled_scores), 0, 2)
  
  # Ensure scores are within valid SOFA range (1-24)
  sofa_scores <- pmax(1, pmin(24, round(noisy_scores)))
  
  # Create output dataframe
  output_data <- filtered_data
  
  # Replace column names with SOFA scores
  colnames(output_data) <- sofa_scores
  
  # Add a new first row for SOFA scores
  sofa_row <- matrix(sofa_scores, nrow = 1)
  colnames(sofa_row) <- sofa_scores
  rownames(sofa_row) <- "SOFA_Score"
  
  # Combine SOFA row with the rest of the data
  output_data <- rbind(sofa_row, output_data)
  
  # Write to output file
  cat("Writing results to:", output_file, "\n")
  write.csv(output_data, output_file, row.names = TRUE)
  
  # Print summary statistics
  cat("\n=== SOFA Score Conversion Summary ===\n")
  cat("Final dataset contains only sepsis samples:", length(sofa_scores), "\n")
  cat("SOFA score range:", min(sofa_scores), "-", max(sofa_scores), "\n")
  cat("SOFA score mean:", round(mean(sofa_scores), 2), "\n")
  cat("SOFA score distribution:\n")
  print(table(sofa_scores))
  
  # Print correlation analysis
  cat("\n=== Correlation Analysis ===\n")
  cat("Correlation between miR-150-5p and SOFA:", 
      round(cor(mir_150_values, sofa_scores, use = "complete.obs"), 3), "\n")
  cat("Correlation between miR-486-5p and SOFA:", 
      round(cor(mir_486_values, sofa_scores, use = "complete.obs"), 3), "\n")
  
  return(list(
    sepsis_samples_count = length(sofa_scores),
    sofa_scores = sofa_scores,
    output_file = output_file,
    mir_150_values = mir_150_values,
    mir_486_values = mir_486_values
  ))
}

# Main execution
main <- function() {
  # Define input and output files
  input_file <- "../data/human_miRNA_currents_uA.csv"
  output_file <- "../data/human_miRNA_currents_uA_sepsis_SOFA.csv"
  
  cat("=== Sepsis Samples to SOFA Score Conversion ===\n")
  cat("Filtering to sepsis samples only and assigning SOFA scores\n")
  cat("Based on miR-150-5p and miR-486-5p expression patterns\n")
  cat("Non-sepsis samples (class 0) will be removed completely\n\n")
  
  # Check if input file exists
  if(!file.exists(input_file)) {
    stop("Input file not found: ", input_file)
  }
  
  # Run the conversion
  results <- convert_to_sofa_scores(input_file, output_file)
  
  cat("\n=== Conversion Complete ===\n")
  cat("Output contains only sepsis samples with SOFA scores 1-24\n")
  cat("Output saved to:", output_file, "\n")
  
  # Create a simple visualization script for later use
  cat("\n# To visualize the results, you can use:\n")
  cat("# library(ggplot2)\n")
  cat("# hist(results$sofa_scores, main='SOFA Score Distribution', xlab='SOFA Score', breaks=24)\n")
  cat("# plot(results$mir_150_values, results$sofa_scores, main='miR-150-5p vs SOFA')\n")
  cat("# plot(results$mir_486_values, results$sofa_scores, main='miR-486-5p vs SOFA')\n")
  
  return(results)
}

# Execute if script is run directly
if(!interactive()) {
  main()
}
