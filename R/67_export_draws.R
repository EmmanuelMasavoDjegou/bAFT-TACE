# 67_export_draws.R : writes the posterior draws of the vague-prior models (model parameters only, no patient data)
# to results/posterior/*_vague_draws.csv for the stand-alone calculator (calculator_bAFT.R).
FITS <- readRDS("results/main/fits.rds"); dir.create("results/posterior", showWarnings = FALSE, recursive = TRUE)
for (m in c("OS", "F", "D")) { D <- FITS[[m]]$vague$draws; write.csv(round(D, 7), file.path("results/posterior", paste0(m, "_vague_draws.csv")), row.names = FALSE) }
cat("draws written\n")
