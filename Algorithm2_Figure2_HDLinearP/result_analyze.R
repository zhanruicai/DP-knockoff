rm(list = ls())
setwd("./results/")
dir.create("figure", showWarnings = FALSE)

p.seq = seq(400, 2000, by = 200)
fdrdp <- powerdp <- c()
fdr_all <- power_all <- matrix(NA, nrow =  length(p.seq), ncol = 3)
for(jj in 1:length(p.seq)){
  p = p.seq[jj]
  n.sum = data.frame()
  filename_read = paste("p", p,"dp.budget1", ".rda", sep = "")
  load(filename_read)  
  d1 = result_df
  
  print(paste("p =", p))
  print(colMeans(d1))  
  
  fpvec = colMeans(d1)
  fdr_all[jj, ] = fpvec[c(1,3,5)]
  power_all[jj, ] = fpvec[c(2,4,6)]
}



  filename1 = file.path("figure", paste("FdrRidge3P", ".pdf", sep = ""))
pdf(filename1, width = 6, height = 5)
plot(p.seq,fdr_all[,1], type = "l", lty = 2, col = "darkgreen", lwd = 2, ylim = c(0, 0.75), xlab = "p", ylab = "FDR")
lines(p.seq,fdr_all[,2], lty = 3, col = "red", lwd = 2)
lines(p.seq,fdr_all[,3], lty = 4, col = "blue", lwd = 2)
# Add a legend
legend("topleft", legend = c("DP", "NP", "SLR"), lwd = c(2,2,2),
       lty = c(3, 2, 4), col = c("red", "darkgreen", "blue"), title = "Methods")
dev.off()

  filename1 = file.path("figure", paste("PowerRidge3P", ".pdf", sep = ""))
pdf(filename1, width = 6, height = 5)
plot(p.seq,power_all[,1], type = "l", lty = 2, col = "darkgreen", lwd = 2, ylim = c(0, 1), xlab = "p", ylab = "Power")
lines(p.seq,power_all[,2], lty = 3, col = "red", lwd = 2)
lines(p.seq,power_all[,3], lty = 4, col = "blue", lwd = 2)
# Add a legend
legend("bottomright", legend = c("DP", "NP", "SLR"), lwd = c(2,2,2),
       lty = c(3, 2, 4), col = c("red", "darkgreen", "blue"), title = "Methods")
dev.off()
