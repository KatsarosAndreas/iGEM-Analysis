# Working miRNA ID extraction using PSI mapping
library(affy)

cat("=== miRNA ID Extraction with PSI Mapping ===\n")

# === 1. Read CEL files ===
cel.path <- file.path("../data", "CEL_Files")
cel.files <- list.celfiles(cel.path, full.names = TRUE)
cat("Found", length(cel.files), "CEL files\n")

# Start with a subset for testing, then process all
cat("Reading all CEL files...\n")
raw.data <- ReadAffy(filenames = cel.files)
cat("CEL files loaded successfully\n")
cat("AffyBatch dimensions:", nrow(exprs(raw.data)), "probe-level features ×", ncol(exprs(raw.data)), "samples\n")

# === 2. Extract probe-level intensities ===
probe.matrix <- exprs(raw.data)
cat("Probe matrix dimensions:", nrow(probe.matrix), "×", ncol(probe.matrix), "\n")

# === 3. Read and parse PSI file ===
cat("Reading PSI file...\n")
psi_file <- "../data/miRNA-4_0-st-v1.psi"

# Read the PSI file properly - it's a simple format with no real header
psi_lines <- readLines(psi_file)
cat("Total lines in PSI:", length(psi_lines), "\n")

# Skip the first line (comment) and parse the rest
psi_data <- psi_lines[-1]  # Remove comment line
cat("Data lines:", length(psi_data), "\n")

# Parse each line: probeset_number  miRNA_ID  probe_count
psi_parsed <- do.call(rbind, lapply(psi_data, function(line) {
  parts <- strsplit(line, "\t")[[1]]
  if (length(parts) >= 3) {
    return(data.frame(
      probeset_number = as.numeric(parts[1]),
      miRNA_ID = parts[2],
      probe_count = as.numeric(parts[3]),
      stringsAsFactors = FALSE
    ))
  }
  return(NULL)
}))

cat("Parsed PSI data:", nrow(psi_parsed), "entries\n")
cat("miRNA ID range:", range(psi_parsed$probeset_number), "\n")
cat("Sample miRNA IDs:\n")
print(head(psi_parsed, 10))

# === 4. Group probes by probeset and summarize ===
cat("Grouping probes by probeset...\n")

# Create probeset-level data by averaging probes within each probeset
# Each probeset has multiple probes, we need to group them
probeset_matrix <- matrix(0, nrow = nrow(psi_parsed), ncol = ncol(probe.matrix))
rownames(probeset_matrix) <- psi_parsed$miRNA_ID
colnames(probeset_matrix) <- colnames(probe.matrix)

# For each probeset, find its probes and average them
for (i in 1:nrow(psi_parsed)) {
  probeset_num <- psi_parsed$probeset_number[i]
  probe_count <- psi_parsed$probe_count[i]
  
  # Calculate which probe indices belong to this probeset
  # Assuming probes are grouped sequentially by probeset
  start_probe <- (probeset_num - 1) * probe_count + 1
  end_probe <- probeset_num * probe_count
  
  # Check if probe indices are within bounds
  if (end_probe <= nrow(probe.matrix)) {
    # Average the probes for this probeset
    if (start_probe == end_probe) {
      probeset_matrix[i, ] <- probe.matrix[start_probe, ]
    } else {
      probeset_matrix[i, ] <- colMeans(probe.matrix[start_probe:end_probe, , drop = FALSE])
    }
  } else {
    cat("Warning: Probeset", probeset_num, "extends beyond available probes\n")
  }
  
  if (i %% 1000 == 0) {
    cat("Processed", i, "probesets\n")
  }
}

cat("Final probeset matrix dimensions:", nrow(probeset_matrix), "×", ncol(probeset_matrix), "\n")

# === 5. Save results ===
output_file <- "../data/miRNA_probeset_intensities.csv"
cat("Saving results to:", output_file, "\n")
write.csv(probeset_matrix, file = output_file, quote = FALSE)

# === 6. Save probe-to-miRNA mapping ===
mapping_file <- "../data/miRNA_probeset_mapping.csv"
write.csv(psi_parsed, file = mapping_file, row.names = FALSE, quote = FALSE)
cat("Saved mapping to:", mapping_file, "\n")

# === 7. Summary ===
cat("=== Summary ===\n")
cat("Total probesets:", nrow(probeset_matrix), "\n")
cat("Total samples:", ncol(probeset_matrix), "\n")
cat("Sample miRNA IDs (first 10):\n")
cat(head(rownames(probeset_matrix), 10), sep = "\n")

cat("=== Process completed successfully ===\n")
