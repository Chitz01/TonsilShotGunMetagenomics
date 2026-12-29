A <- "/lunarc/nobackup/projects/lu2025-12-46/CHETANA/ANALYSIS"
W <- file.path(A, "rubber_search")

q <- do.call(rbind, lapply(c("hmp_tonsil","hmp_oral"), function(d)
  read.delim(file.path(A, d, "07_mags/mag_quality_summary.tsv"),
             check.names = FALSE, stringsAsFactors = FALSE)))

ds <- read.delim(file.path(W, "mag_dataset.tsv"), header = FALSE,
                 col.names = c("bin","site"), stringsAsFactors = FALSE)

q <- merge(ds, q[, c("bin","completeness","contamination")], by = "bin")
q$site <- factor(q$site, levels = c("hmp_oral","hmp_tonsil"))
cat("MAGs analysed:", nrow(q), "  (expect 1253)\n")
print(table(q$site))

hits <- read.delim(file.path(W, "filtered_hits.tsv"), header = FALSE,
                   col.names = c("protein","class","ref"),
                   stringsAsFactors = FALSE)
hits$bin <- sub("\\|.*", "", hits$protein)

cat("\n--- completeness by site ---\n")
print(tapply(q$completeness, q$site, summary))
print(wilcox.test(completeness ~ site, data = q))

for (e in c("NYLA_PAEUR","NYLC_PAEUR","DSZA_RHOSG")) {
  q$has <- as.integer(q$bin %in% hits$bin[hits$ref == e])
  cat("\n===", e, " carriers:", sum(q$has), "===\n")
  print(summary(glm(has ~ site + completeness, data = q,
                    family = binomial))$coefficients)
}
