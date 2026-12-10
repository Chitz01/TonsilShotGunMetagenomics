options(bitmapType="cairo")
REP <- "/lunarc/nobackup/projects/lu2025-12-46/CHETANA/ANALYSIS/scripts/TonsilShotGunMetagenomics/rubber_search/results"
ST  <- "/lunarc/nobackup/projects/lu2025-12-46/CHETANA/ANALYSIS/rubber_search/structures"
cl <- c("Rubber_Lcp","Rubber_Rox","PET_cutinase","Polyurethane",
        "Phthalate_esterase","Styrene_sty","Polyethylene_alkane",
        "Nylon_polyamide","Desulfurization_dsz")
ar <- read.delim(file.path(ST,"all_ranked.tsv"), header=FALSE, stringsAsFactors=FALSE)
n  <- as.numeric(table(factor(ar$V2, levels=cl)))
png(file.path(REP,"fig1_hits_per_class.png"), width=1700, height=1000, res=170, type="cairo")
par(mar=c(5,16,4,3))
b <- barplot(rev(n), names.arg=rev(cl), horiz=TRUE, las=1, border=NA, cex.names=0.85,
  col=ifelse(rev(n)>0,"#2c7fb8","#d9d9d9"), xlim=c(0,max(n)*1.15),
  xlab="Filtered hits (>=30% identity, >=70% reference coverage)",
  main="Enzyme classes detected in tonsil and oral MAGs")
text(rev(n), b, labels=rev(n), pos=4, cex=0.9)
dev.off()
pc <- read.delim(file.path(REP,"positive_control_foldseek.tsv"), header=FALSE, stringsAsFactors=FALSE)
tm <- sort(setNames(pc$V3, sub("^AF-","",pc$V2)), decreasing=TRUE)
png(file.path(REP,"fig2_tmscore_calibration.png"), width=1700, height=1000, res=170, type="cairo")
par(mar=c(10,5,4,3))
barplot(tm, las=2, border=NA, ylim=c(0,1), cex.names=0.8, col=ifelse(tm>0.5,"#2c7fb8","#d9d9d9"),
  ylab="TM-score vs AlphaFold model of Q3L8N0",
  main="Positive control: Q3L8N0 vs 14 of 22 references above E-value cutoff")
abline(h=0.5, lty=2, col="grey40")
dev.off()
cat("figures written\n")
bh  <- read.delim(file.path(REP,"best_structural_hit.tsv"), header=FALSE, stringsAsFactors=FALSE)
lab <- sub("^MEGAHIT-MetaBAT2Refined-","",bh$V1)
col <- rep("#2c7fb8", nrow(bh))
col[grep("POSCTRL", bh$V1)]      <- "#31a354"
col[grep("MLFCJP_00842", bh$V1)] <- "#d95f02"
png(file.path(REP,"fig3_candidate_tmscores.png"), width=1900, height=1100, res=170, type="cairo")
par(mar=c(15,5,4,3))
barplot(bh$V3, names.arg=lab, las=2, border=NA, col=col, ylim=c(0,1), cex.names=0.75,
  ylab="TM-score vs best reference",
  main="Candidate structures against reference enzymes")
legend("topright", bty="n", fill=c("#31a354","#2c7fb8","#d95f02"),
  legend=c("positive control","candidates","verified negative"))
dev.off()
