rm(list = ls())
setwd("./results/")
dir.create("figure", showWarnings = FALSE)

n.seq = seq(1000, 3000, by = 500)
sig.seq = seq(0.6, 1.2, by = 0.2)
p= 1000

fdrdp <- powerdp <- c()
for (sigs in sig.seq) {
  fdr.n0 <- fdr.n1 <- power.n0 <- power.n1 <- rep(0, length(n.seq))
  for(jj in 1:length(n.seq)){
    n = n.seq[jj]
    n.sum = data.frame()
    filename_read = paste("n", n, "_", "sig", sigs, ".rda", sep = "")
    load(filename_read)  
    d1 = data.frame(result_df)
    
    print(paste("n =", n,",", "signal =", p=sigs))
    print(colMeans(d1))  
    
    fpvec = colMeans(d1)
    fdr.n0[jj] = fpvec[1]
    fdr.n1[jj] = fpvec[3]
    power.n0[jj] = fpvec[2]
    power.n1[jj] = fpvec[4]
  }
  fdrdp = rbind(fdrdp, fdr.n1)
  powerdp = rbind(powerdp, power.n1)
}

  filename1 = file.path("figure", paste("FdrRidgeSig", ".pdf", sep = ""))
pdf(filename1, width = 6, height = 5)
plot(n.seq, fdrdp[1,], type = "l", lty = 2, col = "red", lwd = 2, ylim = c(0, 0.5), xlab = "Sample size", ylab = "FDR")
lines(n.seq, fdrdp[2,], lty = 3, col = "green", lwd = 2)
lines(n.seq, fdrdp[3,], lty = 4, col = "orange", lwd = 2)
lines(n.seq, fdrdp[4,], lty = 5, col = "purple", lwd = 2)
# Add legend with beta values
legend("topright",
        legend = c("beta = 0.6", "beta = 0.8", "beta = 1.0", "beta = 1.2"),
        col = c("red", "green", "orange", "purple"),
        lty = c(2, 3, 4, 5),
        lwd = 2,
        title = "Beta Values")
dev.off()

  filename1 = file.path("figure", paste("PowerRidgeSig", ".pdf", sep = ""))
pdf(filename1, width = 6, height = 5)
plot(n.seq, powerdp[1,], type = "l", lty = 2, col = "red", lwd = 2, ylim = c(0, 1), xlab = "Sample size", ylab = "Power")
lines(n.seq, powerdp[2,], lty = 3, col = "green", lwd = 2)
lines(n.seq, powerdp[3,], lty = 4, col = "orange", lwd = 2)
lines(n.seq, powerdp[4,], lty = 5, col = "purple", lwd = 2)
# Add legend with beta values
legend("topleft",
       legend = c("beta = 0.6", "beta = 0.8", "beta = 1.0", "beta = 1.2"),
       col = c("red", "green", "orange", "purple"),
       lty = c(2, 3, 4, 5),
       lwd = 2,
        title = "Beta Values", cex = 1)
dev.off()

sigs = 1
fdr_all <- power_all <- matrix(NA, nrow =  length(n.seq), ncol = 3)
for(jj in 1:length(n.seq)){
  n = n.seq[jj]
  n.sum = data.frame()
  filename_read = paste("n", n, "_", "sig", sigs, ".rda", sep = "")
  load(filename_read)  
  d1 = data.frame(result_df)
  
  #print(paste("n =", n,",", "signal =", p=sigs))
  #print(colMeans(d1))  
  
  fpvec = colMeans(d1)
  fdr_all[jj, ] = fpvec[c(1,3,5)]
  power_all[jj, ] = fpvec[c(2,4,6)]
}
  filename1 = file.path("figure", paste("FdrRidge3Sig", sigs*10, ".pdf", sep = ""))
pdf(filename1, width = 6, height = 5)
plot(n.seq,fdr_all[,1], type = "l", lty = 2, col = "darkgreen", lwd = 2, ylim = c(0, 0.75), xlab = "Sample size", ylab = "FDR")
lines(n.seq,fdr_all[,2], lty = 3, col = "red", lwd = 2)
lines(n.seq,fdr_all[,3], lty = 4, col = "blue", lwd = 2)
# Add a legend
legend("topleft", legend = c("DP", "NP", "SLR"), lwd = c(2,2,2),
       lty = c(3, 2, 4), col = c("red", "darkgreen", "blue"), title = "Methods")
dev.off()

  filename2 = file.path("figure", paste("PowerRidge3Sig", sigs*10, ".pdf", sep = ""))
pdf(filename2, width = 6, height = 5)
plot(n.seq,power_all[,1], type = "l", lty = 2, col = "darkgreen", lwd = 2, ylim = c(0, 1), xlab = "Sample size", ylab = "Power")
lines(n.seq,power_all[,2], lty = 3, col = "red", lwd = 2)
lines(n.seq,power_all[,3], lty = 4, col = "blue", lwd = 2)
# Add a legend
legend("bottomright", legend = c("DP", "NP", "SLR"), lwd = c(2,2,2),
       lty = c(3, 2, 4), col = c("red", "darkgreen", "blue"), title = "Methods")
dev.off()




