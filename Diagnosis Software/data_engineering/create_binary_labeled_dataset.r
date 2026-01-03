# Create binary labeled dataset from human miRNA data using series matrix labels
library(readxl)
library(readr)

cat("=== Creating Binary Labeled Dataset ===\n")

# === 1. Load the original human miRNA dataset ===
cat("Loading original human miRNA dataset...\n")
original_data <- read.csv("../data/human_miRNA_intensities.csv", row.names = 1)
cat("Original dataset dimensions:", nrow(original_data), "miRNAs ×", ncol(original_data), "samples\n")

# === 2. Read the series matrix file ===
cat("Reading series matrix file...\n")
series_matrix_file <- "../data/GSE134358_series_matrix.xlsx"

# Read row 63 (GSM sample IDs) and row 38 (class labels)
# Note: Excel rows are 1-indexed, so row 63 is actually row 63
gsm_ids_row <- read_excel(series_matrix_file, range = "A63:ZZ63", col_names = FALSE)
class_labels_row <- read_excel(series_matrix_file, range = "A38:ZZ38", col_names = FALSE)

cat("GSM IDs row dimensions:", ncol(gsm_ids_row), "columns\n")
cat("Class labels row dimensions:", ncol(class_labels_row), "columns\n")

# Convert to vectors
gsm_ids <- as.character(gsm_ids_row[1, ])
class_labels <- as.character(class_labels_row[1, ])

# Remove NA values
valid_indices <- !is.na(gsm_ids) & !is.na(class_labels)
gsm_ids <- gsm_ids[valid_indices]
class_labels <- class_labels[valid_indices]

cat("Valid GSM-label pairs:", length(gsm_ids), "\n")

# === 3. Create mapping from GSM IDs to class labels ===
cat("Creating GSM to class label mapping...\n")
gsm_to_class <- setNames(class_labels, gsm_ids)

# Show sample of the mapping
cat("Sample mappings:\n")
print(head(gsm_to_class, 10))

# === 4. Extract GSM IDs from CEL filenames ===
cat("Extracting GSM IDs from CEL filenames...\n")
cel_filenames <- colnames(original_data)
cat("Total CEL files:", length(cel_filenames), "\n")

# Extract GSM IDs from filenames (e.g., "GSM3943133_09_12_2015_A01_hv190.CEL" -> "GSM3943133")
gsm_from_cel <- gsub("^(GSM\\d+).*", "\\1", cel_filenames)
cat("Extracted GSM IDs from CEL names\n")

# === 5. Get corresponding class labels ===
cat("Mapping CEL files to class labels...\n")
cel_class_labels <- sapply(gsm_from_cel, function(gsm) {
  if (gsm %in% names(gsm_to_class)) {
    return(gsm_to_class[[gsm]])
  } else {
    return(NA)
  }
})

# Show mapping results
cat("CEL files with valid class labels:", sum(!is.na(cel_class_labels)), "\n")
cat("Sample class labels:\n")
print(table(cel_class_labels, useNA = "ifany"))

# === 6. Filter for target disease states ===
cat("Filtering for target disease states...\n")
target_states <- c("disease state: healthy", "disease state: sepsis", "disease state: noninfectious")

# Find samples with target disease states
target_mask <- cel_class_labels %in% target_states
cat("Samples with target disease states:", sum(target_mask), "\n")

# Show breakdown
cat("Disease state breakdown:\n")
target_labels <- cel_class_labels[target_mask]
print(table(target_labels))

# === 7. Create filtered dataset ===
cat("Creating filtered dataset...\n")
filtered_data <- original_data[, target_mask]
filtered_labels <- cel_class_labels[target_mask]

cat("Filtered dataset dimensions:", nrow(filtered_data), "miRNAs ×", ncol(filtered_data), "samples\n")

# === 8. Convert class labels to binary ===
cat("Converting class labels to binary...\n")
binary_labels <- sapply(filtered_labels, function(label) {
  if (label == "disease state: sepsis") {
    return("1")
  } else if (label %in% c("disease state: healthy", "disease state: noninfectious")) {
    return("0")
  } else {
    return(NA)
  }
})

# Verify conversion
cat("Binary label conversion:\n")
print(table(binary_labels, useNA = "ifany"))

# === 9. Update column names with clean binary labels ===
cat("Updating column names with clean binary labels...\n")
# Ensure binary labels are proper character strings
clean_binary_labels <- as.character(binary_labels)
colnames(filtered_data) <- clean_binary_labels

# === 10. Save the new dataset with proper column names ===
cat("Saving new binary labeled dataset with clean column names...\n")
output_file <- "../data/human_miRNA_binary_labeled.csv"

# Use a method that preserves clean column names
write.table(filtered_data, file = output_file, sep = ",", 
            row.names = TRUE, col.names = NA, quote = FALSE)
cat("New dataset saved to:", output_file, "\n")

# === 11. Save sample mapping for reference ===
cat("Saving sample mapping for reference...\n")
mapping_df <- data.frame(
  CEL_Filename = cel_filenames[target_mask],
  GSM_ID = gsm_from_cel[target_mask],
  Original_Label = filtered_labels,
  Binary_Label = binary_labels,
  stringsAsFactors = FALSE
)
mapping_output <- "../data/sample_mapping_reference.csv"
write.csv(mapping_df, file = mapping_output, row.names = FALSE)
cat("Sample mapping saved to:", mapping_output, "\n")

# === 12. Final Summary ===
cat("=== Final Summary ===\n")
cat("Original dataset:", nrow(original_data), "miRNAs ×", ncol(original_data), "samples\n")
cat("New dataset:", nrow(filtered_data), "miRNAs ×", ncol(filtered_data), "samples\n")
cat("Samples by class:\n")
cat("  Sepsis (1):", sum(binary_labels == "1"), "\n")
cat("  Healthy/Noninfectious (0):", sum(binary_labels == "0"), "\n")
cat("Files created:\n")
cat("  - Binary labeled dataset:", output_file, "\n")
cat("  - Sample mapping reference:", mapping_output, "\n")
cat("Original dataset preserved at: ../data/human_miRNA_intensities.csv\n")

cat("=== Binary labeled dataset creation completed ===\n")