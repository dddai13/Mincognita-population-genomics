import numpy as np

# Load the data
lc50 = np.loadtxt("phenotype.gemma.txt")

# Step1: Log10 transformation
log_lc50 = np.log10(lc50)

# Step2: Z-score standardization
z_lc50 = (log_lc50 - np.mean(log_lc50)) / np.std(log_lc50)

# Save the results
np.savetxt("phenotype.log.txt", log_lc50, fmt="%.6f")
np.savetxt("phenotype.zscore.txt", z_lc50, fmt="%.6f")
