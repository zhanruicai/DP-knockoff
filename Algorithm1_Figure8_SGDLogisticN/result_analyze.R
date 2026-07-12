rm(list = ls())
setwd("./results/")
dir.create("figure", showWarnings = FALSE)

n.seq = seq(2000, 8000, by = 1000)
bud.seq = seq(1, 3, by = 1)


fdrdp <- powerdp <- c()

for (bud in bud.seq) {
  
  fdr.n0 <- fdr.n1 <- power.n0 <- power.n1 <- rep(0, length(n.seq))
  
  for(jj in 1:length(n.seq)){
    n = n.seq[jj]
    n.sum = data.frame()
    filename_read = paste("n", n, "_", "dp_budget", bud, ".rda", sep = "")
    load(filename_read)  
    d1 = results_df
    
    print(paste("n =", n,",", "budget =", bud))
    print(colMeans(d1[,-1]))  
    
    fpvec = colMeans(d1[,-1])
    fdr.n0[jj] = fpvec[1]
    fdr.n1[jj] = fpvec[3]
    power.n0[jj] = fpvec[2]
    power.n1[jj] = fpvec[4]
  }
  fdrdp = rbind(fdrdp, fdr.n1)
  powerdp = rbind(powerdp, power.n1)
}

  filename1 = file.path("figure", paste("FdrLogisticN", ".pdf", sep = ""))
pdf(filename1, width = 6, height = 5)
plot(n.seq, fdrdp[1,], type = "l", lty = 2, col = "red", lwd = 2, ylim = c(0, 0.5), xlab = "Sample size", ylab = "FDR")
lines(n.seq, fdrdp[2,], lty = 3, col = "blue", lwd = 2)
lines(n.seq, fdrdp[3,], lty = 4, col = "orange", lwd = 2)
# Add legend with beta values
legend("topright", 
       legend = c("mu = 1", "mu = 2", "mu = 3"), 
       col = c("red", "blue", "orange"), 
       lty = c(2,3,4),
       lwd = 2, 
       title = "Privacy budget")
dev.off()

  filename1 = file.path("figure", paste("PowerLogisticN", ".pdf", sep = ""))
pdf(filename1, width = 6, height = 5)
plot(n.seq, powerdp[1,], type = "l", lty = 2, col = "red", lwd = 2, ylim = c(0, 1), xlab = "Sample size", ylab = "Power")
lines(n.seq, powerdp[2,], lty = 3, col = "blue", lwd = 2)
lines(n.seq, powerdp[3,], lty = 4, col = "orange", lwd = 2)
# Add legend with beta values
legend("bottomright", 
       legend = c("mu = 1", "mu = 2", "mu = 3"), 
       col = c("red", "blue", "orange"), 
       lty = c(2,3,4),
       lwd = 2, 
       title = "Privacy budget",
       inset = c(0, 0.35))
dev.off()
