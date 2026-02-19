rm(list = ls())
setwd("./results/")

n.seq = seq(1000, 5000, by = 1000)
ii = 1
n = 1000
fdr.n0 <- fdr.n1 <- power.n0 <- power.n1 <- rep(0, length(n.seq))
for(jj in 1:length(n.seq)){
  n = n.seq[jj]
  n.sum = data.frame()
  for (ii in 1:10) {
    filename_read = paste("n", n, "_", "ii", ii, ".rda", sep = "")
    load(filename_read)  
    d1 = data.frame(result)
    n.sum = rbind(n.sum, d1)
  }
  #print(paste("n =", n))
  fpvec = colMeans(n.sum)
  fdr.n0[jj] = fpvec[1]
  fdr.n1[jj] = fpvec[3]
  power.n0[jj] = fpvec[2]
  power.n1[jj] = fpvec[4]
}

pdf("~/Dropbox/Research/Knockoffs DP/figure/FDRcase1.pdf", width = 6, height = 5)
plot(n.seq,fdr.n0, type = "l", lty = 3, col = "red", lwd = 2, ylim = c(0, 0.3), xlab = "Sample size", ylab = "FDR")
lines(n.seq,fdr.n1, lty = 2, col = "blue", lwd = 2)
# Add a legend
legend("topleft", legend = c("DP", "NP"), lwd = c(2,2),
       lty = c(2, 3), col = c("blue", "red"), bty = "n")
dev.off()

pdf("~/Dropbox/Research/Knockoffs DP/figure/Powercase1.pdf", width = 6, height = 5)
plot(n.seq, power.n0, type = "l", lty = 3, lwd = 2, col = "red", ylim = c(0, 1), xlab = "Sample size", ylab = "Power")
lines(n.seq, power.n1, lty = 2, lwd = 2, col = "blue")
legend("bottomright", legend = c("DP", "NP"), lwd = c(2,2),
       lty = c(2, 3), col = c("blue", "red"), bty = "n")
dev.off()





