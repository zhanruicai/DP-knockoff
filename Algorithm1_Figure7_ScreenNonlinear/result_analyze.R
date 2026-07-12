rm(list = ls())
setwd("./results/")
dir.create("figure", showWarnings = FALSE)

n.seq = seq(1000, 5000, by = 1000)
ii = 1
n = 1000
fdr.dc <- fdr.mc <- power.dc <- power.mc <- rep(0, length(n.seq))
for(jj in 1:length(n.seq)){
  n = n.seq[jj]
  filename_read = paste("n", n, ".rda", sep = "")
  load(filename_read)  
  fpvec = colMeans(results_df[,-1])
  fdr.dc[jj] = fpvec[3]
  fdr.mc[jj] = fpvec[7]
  power.dc[jj] = fpvec[4]
  power.mc[jj] = fpvec[8]
}

pdf(file.path("figure", "FDR_McDcNonlinear.pdf"), width = 6, height = 5)
plot(n.seq,fdr.dc, type = "l", lty = 3, col = "red", lwd = 2, ylim = c(0, 0.3), xlab = "Sample size", ylab = "FDR")
lines(n.seq,fdr.mc, lty = 2, col = "blue", lwd = 2)
# Add a legend
legend("topleft", legend = c("MC", "DC"), lwd = c(2,2),
       lty = c(2, 3), col = c("blue", "red"), bty = "n")
dev.off()

pdf(file.path("figure", "Pow_McDcNonlinear.pdf"), width = 6, height = 5)
plot(n.seq, power.dc, type = "l", lty = 3, lwd = 2, col = "red", ylim = c(0, 1), xlab = "Sample size", ylab = "Power")
lines(n.seq, power.mc, lty = 2, lwd = 2, col = "blue")
legend("topleft", legend = c("MC", "DC"), lwd = c(2,2),
       lty = c(2, 3), col = c("blue", "red"), bty = "n")
dev.off()




