rm(list = ls())
setwd("./results/")

p.seq = seq(400, 2000, by = 200)
bud.seq = seq(1, 3, by = 1)


fdrdp <- powerdp <- c()
for (bud in bud.seq) {
  fdr.n0 <- fdr.n1 <- power.n0 <- power.n1 <- rep(0, length(p.seq))
  for(jj in 1:length(p.seq)){
    p = p.seq[jj]
    n.sum = data.frame()
    filename_read = paste("p", p, "dp.budget", bud, ".rda", sep = "")
    load(filename_read)  
    d1 = data.frame(result)
    
    print(paste("n =", p,",", "budget =", bud))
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

filename1 = paste("~/Dropbox/Research/Knockoffs DP/figure/FdrBudgetP", ".pdf", sep = "")
pdf(filename1, width = 6, height = 5)
plot(p.seq, fdrdp[1,], type = "l", lty = 2, col = "red", lwd = 2, ylim = c(0, 0.5), xlab = "Dimension", ylab = "FDR")
lines(p.seq, fdrdp[2,], lty = 2, col = "green", lwd = 2)
lines(p.seq, fdrdp[3,], lty = 2, col = "orange", lwd = 2)
# Add legend with beta values
legend("topright", 
       legend = c("mu = 1", "mu = 2", "mu = 3"), 
       col = c("red", "green", "orange"), 
       lty = c(2, 2, 2, 2), 
       lwd = 2, 
       title = "Privacy budget")
dev.off()

filename1 = paste("~/Dropbox/Research/Knockoffs DP/figure/PowerBudgetP", ".pdf", sep = "")
pdf(filename1, width = 6, height = 5)
plot(p.seq, powerdp[1,], type = "l", lty = 2, col = "red", lwd = 2, ylim = c(0, 1), xlab = "Dimension", ylab = "Power")
lines(p.seq, powerdp[2,], lty = 2, col = "green", lwd = 2)
lines(p.seq, powerdp[3,], lty = 2, col = "orange", lwd = 2)
# Add legend with beta values
legend("bottomright", 
       legend = c("mu = 1", "mu = 2", "mu = 3"), 
       col = c("red", "green", "orange"), 
       lty = c(2, 2, 2, 2), 
       lwd = 2, 
       title = "Privacy budget")
dev.off()


