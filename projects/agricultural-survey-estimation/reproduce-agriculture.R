# Adapted workflow from the original survey-sampling coursework.
args <- commandArgs(trailingOnly = TRUE)
N <- 120; Xbar <- 31.2
if (!length(args)) {
  # Only rounded reported summaries, not reconstructed farm records.
  beta <- 1240.018; ybar <- 37384.26
  print(c(sample_mean=ybar, ratio_prediction=Xbar*beta,
          relative_change_pct=100*(Xbar*beta/ybar-1)))
  message("Summary check only; pass granjas.txt for full model fitting.")
} else {
  d <- read.table(args[1], header=TRUE)
  stopifnot(all(c("x","y") %in% names(d)), nrow(d)==27,
            all(is.finite(d$x)), all(is.finite(d$y)), all(d$x>0))
  m <- lm(y~x-1, data=d, weights=1/x)
  free <- lm(y~x, data=d, weights=1/x)
  beta <- unname(coef(m)); u <- residuals(m)/sqrt(d$x)
  estimate <- (sum(d$y)+beta*(N*Xbar-sum(d$x)))/N
  stopifnot(isTRUE(all.equal(estimate, beta*Xbar)))
  print(summary(m)); print(summary(free))
  print(c(correlation=cor(d$x,d$y), sample_mean=mean(d$y), prediction=estimate))
  print(tapply(u,d$x>median(d$x),sd))
  pdf("farm-diagnostics.pdf"); par(mfrow=c(1,2))
  plot(d$x,d$y,xlab="Area",ylab="Production"); abline(m,col="blue"); abline(free,col="darkgreen",lty=2)
  plot(d$x,u,xlab="Area",ylab="Transformed residual"); abline(h=0,lty=2); dev.off()
}
sessionInfo()
