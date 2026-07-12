rm(list = ls())
setwd("./results/")
dir.create("figure", showWarnings = FALSE)

m.seq = seq(10, 150, by = 10)
bud.seq = seq(1, 3, by = 1)

fdrdp <- powerdp <- c()
for (bud in bud.seq) {
  fdr.n0 <- fdr.n1 <- power.n0 <- power.n1 <- rep(0, length(m.seq))
  for(jj in 1:length(m.seq)){
    p = m.seq[jj]
    n.sum = data.frame()
    filename_read = paste("m", p, "_dp.budget", bud, ".rda", sep = "")
    load(filename_read)  
    d1 = data.frame(result)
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

  filename1 = file.path("figure", paste("FdrMBudgetP", ".pdf", sep = ""))
pdf(filename1, width = 6, height = 5)
plot(m.seq, fdrdp[1,], type = "l", lty = 2, col = "red", lwd = 2, ylim = c(0, 0.5), xlab = "m", ylab = "FDR")
lines(m.seq, fdrdp[2,], lty = 3, col = "blue", lwd = 2)
lines(m.seq, fdrdp[3,], lty = 4, col = "orange", lwd = 2)
# Add legend with beta values
legend("topright", 
       legend = c("mu = 1", "mu = 2", "mu = 3"), 
       col = c("red", "blue", "orange"), 
       lty = c(2,3,4),
       lwd = 2, 
       title = "Privacy budget")
dev.off()

  filename1 = file.path("figure", paste("PowerMBudgetP", ".pdf", sep = ""))
pdf(filename1, width = 6, height = 5)
plot(m.seq, powerdp[1,], type = "l", lty = 2, col = "red", lwd = 2, ylim = c(0, 1), xlab = "m", ylab = "Power")
lines(m.seq, powerdp[2,], lty = 3, col = "blue", lwd = 2)
lines(m.seq, powerdp[3,], lty = 4, col = "orange", lwd = 2)
# Add legend with beta values
legend("bottomright", 
       legend = c("mu = 1", "mu = 2", "mu = 3"), 
       col = c("red", "blue", "orange"), 
       lty = c(2, 3,4), 
       lwd = 2, 
       title = "Privacy budget",
       inset = c(0, 0.25))
dev.off()

