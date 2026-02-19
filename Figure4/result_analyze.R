rm(list = ls())
setwd("./results/")

n.seq = seq(400, 2000, by = 200)
bud.seq = seq(1, 3, by = 1)
p= 1000

fdrdp <- powerdp <- c()
for (bud in bud.seq) {
  fdr.n0 <- fdr.n1 <- power.n0 <- power.n1 <- rep(0, length(n.seq))
  for(jj in 1:length(n.seq)){
    n = n.seq[jj]
    n.sum = data.frame()
    filename_read = paste("n", n, "_", "bud", bud, ".rda", sep = "")
    load(filename_read)  
    d1 = data.frame(result)
    
    print(paste("n =", n,",", "budget =", bud))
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

filename1 = paste("~/Dropbox/Research/Knockoffs DP/figure/FdrBudgetN", ".pdf", sep = "")
pdf(filename1, width = 6, height = 5)
plot(n.seq, fdrdp[1,], type = "l", lty = 2, col = "red", lwd = 2, ylim = c(0, 0.5), xlab = "Sample size", ylab = "FDR")
lines(n.seq, fdrdp[2,], lty = 2, col = "green", lwd = 2)
lines(n.seq, fdrdp[3,], lty = 2, col = "orange", lwd = 2)
# Add legend with beta values
legend("topright", 
       legend = c("mu = 1", "mu = 2", "mu = 3"), 
       col = c("red", "green", "orange"), 
       lty = c(2, 2, 2, 2), 
       lwd = 2, 
       title = "Privacy budget")
dev.off()

filename1 = paste("~/Dropbox/Research/Knockoffs DP/figure/PowerBudgetN", ".pdf", sep = "")
pdf(filename1, width = 6, height = 5)
plot(n.seq, powerdp[1,], type = "l", lty = 2, col = "red", lwd = 2, ylim = c(0, 1), xlab = "Sample size", ylab = "Power")
lines(n.seq, powerdp[2,], lty = 2, col = "green", lwd = 2)
lines(n.seq, powerdp[3,], lty = 2, col = "orange", lwd = 2)
# Add legend with beta values
legend("bottomright", 
       legend = c("mu = 1", "mu = 2", "mu = 3"), 
       col = c("red", "green", "orange"), 
       lty = c(2, 2, 2, 2), 
       lwd = 2, 
       title = "Privacy budget")
dev.off()


