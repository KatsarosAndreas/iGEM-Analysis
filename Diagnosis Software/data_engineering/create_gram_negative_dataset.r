# Create Gram-Negative Bacteria Classification Dataset

# Function to create gram-negative bacteria classification
create_gram_negative_dataset <- function(input_file, output_file) {
  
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
  
  # Find the row for miR-150-5p (our only feature for this analysis)
  mir_150_row <- which(rownames(filtered_data) == "hsa-miR-150-5p")
  
  if(length(mir_150_row) == 0) {
    stop("Could not find miR-150-5p in the dataset")
  }
  
  cat("Found miR-150-5p at row:", mir_150_row, "\n")
  
  # Extract miR-150-5p expression values for sepsis samples
  mir_150_values <- as.numeric(filtered_data[mir_150_row, ])
  
  cat("miR-150-5p range:", range(mir_150_values, na.rm = TRUE), "\n")
  cat("miR-150-5p mean:", round(mean(mir_150_values, na.rm = TRUE), 4), "\n")
  cat("miR-150-5p std:", round(sd(mir_150_values, na.rm = TRUE), 4), "\n")
  
  # Set seed for reproducibility
  set.seed(123)
  
  # Find the 20th percentile threshold for miR-150-5p
  threshold_20th <- quantile(mir_150_values, 0.20, na.rm = TRUE)
  cat("20th percentile threshold for miR-150-5p:", round(threshold_20th, 4), "\n")
  
  # Identify samples in the lowest 20% of miR-150-5p expression
  low_mir150_indices <- which(mir_150_values <= threshold_20th)
  cat("Number of samples in lowest 20% of miR-150-5p:", length(low_mir150_indices), "\n")
  
  # Initialize gram-negative bacteria classification (0 = no, 1 = yes)
  gram_negative_class <- rep(0, length(mir_150_values))
  
  # Assign gram-negative classification with 90% probability to lowest 20% samples
  n_low_samples <- length(low_mir150_indices)
  
  # Generate random probabilities for each low miR-150-5p sample
  random_probs <- runif(n_low_samples)
  
  # Assign class 1 (gram-negative) with 90% probability
  gram_negative_indices <- low_mir150_indices[random_probs <= 0.90]
  gram_negative_class[gram_negative_indices] <- 1
  
  cat("Final gram-negative class distribution:\n")
  cat("Class 0 (non-gram-negative):", sum(gram_negative_class == 0), "\n")
  cat("Class 1 (gram-negative):", sum(gram_negative_class == 1), "\n")
  
  # Create output dataframe
  output_data <- filtered_data
  
  # Replace column names with gram-negative classifications
  colnames(output_data) <- gram_negative_class
  
  # Add a new first row for gram-negative classifications
  gram_neg_row <- data.frame(matrix(gram_negative_class, nrow = 1))
  colnames(gram_neg_row) <- gram_negative_class
  rownames(gram_neg_row) <- "Gram_Negative_Bacteria"
  
  # Combine classification row with the rest of the data
  output_data <- rbind(gram_neg_row, output_data)
  
  # Write to output file
  cat("Writing results to:", output_file, "\n")
  write.csv(output_data, output_file, row.names = TRUE)
  
  # Print summary statistics and validation
  cat("\n=== Gram-Negative Classification Summary ===\n")
  cat("Total sepsis samples:", length(gram_negative_class), "\n")
  cat("Gram-negative samples (class 1):", sum(gram_negative_class == 1), "\n")
  cat("Non-gram-negative samples (class 0):", sum(gram_negative_class == 0), "\n")
  cat("Gram-negative percentage:", round(100 * sum(gram_negative_class == 1) / length(gram_negative_class), 1), "%\n")
  
  # Analyze the relationship between miR-150-5p and gram-negative classification
  cat("\n=== miR-150-5p Analysis by Gram-Negative Status ===\n")
  
  # Calculate mean miR-150-5p for each class
  mir150_gram_neg <- mir_150_values[gram_negative_class == 1]
  mir150_non_gram_neg <- mir_150_values[gram_negative_class == 0]
  
  cat("miR-150-5p in gram-negative samples:\n")
  cat("  Mean:", round(mean(mir150_gram_neg, na.rm = TRUE), 4), "\n")
  cat("  Std:", round(sd(mir150_gram_neg, na.rm = TRUE), 4), "\n")
  cat("  Range:", round(range(mir150_gram_neg, na.rm = TRUE), 4), "\n")
  
  cat("miR-150-5p in non-gram-negative samples:\n")
  cat("  Mean:", round(mean(mir150_non_gram_neg, na.rm = TRUE), 4), "\n")
  cat("  Std:", round(sd(mir150_non_gram_neg, na.rm = TRUE), 4), "\n")
  cat("  Range:", round(range(mir150_non_gram_neg, na.rm = TRUE), 4), "\n")
  
  # Perform t-test to check if means are significantly different
  if(length(mir150_gram_neg) > 1 && length(mir150_non_gram_neg) > 1) {
    t_test_result <- t.test(mir150_gram_neg, mir150_non_gram_neg)
    cat("T-test p-value:", format(t_test_result$p.value, scientific = TRUE), "\n")
    cat("Mean difference:", round(t_test_result$estimate[1] - t_test_result$estimate[2], 4), "\n")
  }
  
  # Calculate correlation (should be negative due to our design)
  correlation <- cor(mir_150_values, gram_negative_class, use = "complete.obs")
  cat("Correlation between miR-150-5p and gram-negative classification:", round(correlation, 3), "\n")
  
  return(list(
    sepsis_samples_count = length(gram_negative_class),
    gram_negative_class = gram_negative_class,
    mir_150_values = mir_150_values,
    threshold_20th = threshold_20th,
    output_file = output_file,
    correlation = correlation
  ))
}

# Main execution function
main <- function() {
  # Define input and output files
  input_file <- "../data/human_miRNA_currents_uA.csv"
  output_file <- "../data/human_miRNA_currents_uA_gram_negative.csv"
  
  cat("=== Gram-Negative Bacteria Classification Dataset Creation ===\n")
  cat("Based on miR-150-5p expression levels in sepsis samples\n")
  cat("Algorithm:\n")
  cat("1. Filter to sepsis samples only (remove class 0)\n")
  cat("2. Find lowest 20% of miR-150-5p expression values\n")
  cat("3. Assign gram-negative classification with 90% probability\n\n")
  
  # Check if input file exists
  if(!file.exists(input_file)) {
    stop("Input file not found: ", input_file)
  }
  
  # Run the classification
  results <- create_gram_negative_dataset(input_file, output_file)
  
  cat("\n=== Classification Complete ===\n")
  cat("Output contains only sepsis samples with gram-negative bacteria classification\n")
  cat("Output saved to:", output_file, "\n")
  
  # Create visualization suggestions
  cat("\n# To visualize the results, you can use:\n")
  cat("# library(ggplot2)\n")
  cat("# hist(results$mir_150_values, main='miR-150-5p Distribution', xlab='miR-150-5p Expression')\n")
  cat("# boxplot(results$mir_150_values ~ results$gram_negative_class, \n")
  cat("#         main='miR-150-5p by Gram-Negative Status', \n")
  cat("#         xlab='Gram-Negative (0=No, 1=Yes)', ylab='miR-150-5p Expression')\n")
  cat("# table(results$gram_negative_class)\n")
  
  return(results)
}

# Execute if script is run directly
if(!interactive()) {
  main()
}
