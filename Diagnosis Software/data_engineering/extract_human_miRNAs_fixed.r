# Extract only human miRNAs from the processed data
library(readr)
library(readxl)

cat("=== Extracting Human miRNAs Only ===\n")

# === 1. Read the processed miRNA data ===
cat("Reading miRNA probeset intensities...\n")
mirna_data <- read.csv("../data/miRNA_probeset_intensities.csv", row.names = 1)
cat("Original data dimensions:", nrow(mirna_data), "miRNAs ×", ncol(mirna_data), "samples\n")

# === 2. Read the GPL annotation file ===
cat("Reading GPL annotation file...\n")
gpl_file <- "../data/GPL21572-124634.xlsx"

# Read the annotation file - skip the header rows and read the data
annotation_data <- read_excel(gpl_file, skip = 9)  # Skip the first 9 rows which are headers
cat("Annotation data dimensions:", nrow(annotation_data), "×", ncol(annotation_data), "\n")

# Check the column names
cat("Annotation columns:\n")
print(colnames(annotation_data))

# === 3. Create mapping from MIMAT IDs to miRNA names ===
cat("Creating MIMAT to miRNA name mapping...\n")

# The annotation file has the probe ID in column 2 and miRNA info in column 16 (0-indexed: column 15)
# But let's check what columns we actually have
id_column <- annotation_data[[2]]  # Second column - probe IDs
mirna_column <- annotation_data[[16]]  # 16th column - miRNA names

# Create a mapping dictionary
mapping_dict <- setNames(mirna_column, id_column)

# Remove NA mappings
mapping_dict <- mapping_dict[!is.na(mapping_dict) & !is.na(names(mapping_dict))]
cat("Valid mappings found:", length(mapping_dict), "\n")

# === 4. Map MIMAT IDs to miRNA names ===
cat("Mapping MIMAT IDs to miRNA names...\n")

# Get the row names (MIMAT IDs) from our data
mimat_ids <- rownames(mirna_data)
cat("Total MIMAT IDs to map:", length(mimat_ids), "\n")

# Clean the MIMAT IDs (remove any suffixes like "_st")
clean_mimat_ids <- gsub("_st$", "", mimat_ids)

# Map to miRNA names
mapped_names <- sapply(clean_mimat_ids, function(id) {
  if (id %in% names(mapping_dict)) {
    return(mapping_dict[[id]])
  } else {
    return(id)  # Keep original if no mapping found
  }
})

cat("Successfully mapped:", sum(mapped_names != clean_mimat_ids), "IDs\n")

# === 5. Filter for human miRNAs only ===
cat("Filtering for human miRNAs...\n")

# Keep only miRNAs that start with "hsa-" (human)
human_mask <- grepl("^hsa-", mapped_names)
cat("Human miRNAs found:", sum(human_mask), "\n")

# Filter the data
human_mirna_data <- mirna_data[human_mask, ]
human_mirna_names <- mapped_names[human_mask]

# Update row names to use the human miRNA names
rownames(human_mirna_data) <- human_mirna_names

cat("Final human miRNA data dimensions:", nrow(human_mirna_data), "×", ncol(human_mirna_data), "\n")

# === 6. Save results ===
cat("Saving human miRNA data...\n")

# Save the filtered data
output_file <- "../data/human_miRNA_intensities.csv"
write.csv(human_mirna_data, file = output_file)
cat("Saved to:", output_file, "\n")

# Save the mapping for reference
mapping_df <- data.frame(
  MIMAT_ID = clean_mimat_ids[human_mask],
  Human_miRNA = human_mirna_names
)
mapping_output <- "../data/human_miRNA_mapping.csv"
write.csv(mapping_df, file = mapping_output, row.names = FALSE)
cat("Saved mapping to:", mapping_output, "\n")

# === 7. Summary ===
cat("=== Summary ===\n")
cat("Original miRNAs:", nrow(mirna_data), "\n")
cat("Human miRNAs:", nrow(human_mirna_data), "\n")
cat("Samples:", ncol(human_mirna_data), "\n")
cat("Sample human miRNAs:\n")
print(head(rownames(human_mirna_data), 10))

cat("=== Human miRNA extraction completed ===\n")
