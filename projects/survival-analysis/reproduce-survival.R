# Reproduce the aggregate survival calculations from the coursework case.
# Run from the folder containing risk-set-counts.csv.
# Requires only base R. No participant-level records or dates are needed.
counts <- read.csv("risk-set-counts.csv")
stopifnot(all(counts$at_risk > 0),
          all(counts$deaths + counts$censored <= counts$at_risk))
km <- function(z) {
  z <- z[order(z$month), ]
  n <- z$at_risk; d <- z$deaths
  z$survival <- cumprod(1 - d/n)
  greenwood <- cumsum(d/(n*(n-d)))
  z$se <- z$survival * sqrt(greenwood)
  z$lower <- z$survival * exp(-qnorm(.975)*sqrt(greenwood))
  z$upper <- pmin(1, z$survival * exp(qnorm(.975)*sqrt(greenwood)))
  z
}
a <- km(subset(counts, group == "AZT"))
b <- km(subset(counts, group == "Placebo"))
stopifnot(identical(a$month,b$month))
pooled <- km(aggregate(cbind(at_risk,deaths,censored) ~ month,
                       counts, sum))
for (z in list(a,b,pooled)) {
  print(subset(z, month %in% c(6,12,18,24)))
}
# Log-rank: conditional hypergeometric variance, including tied events.
n <- a$at_risk + b$at_risk; d <- a$deaths + b$deaths
expected <- sum(d*a$at_risk/n)
variance <- sum(a$at_risk*b$at_risk*d*(n-d)/(n^2*(n-1)))
chisq <- (sum(a$deaths)-expected)^2/variance
p <- pchisq(chisq, df=1, lower.tail=FALSE)
print(c(observed_AZT=sum(a$deaths), expected_AZT=expected,
        chisq=chisq, p_value=p))
stopifnot(abs(chisq-5.400841194)<1e-7)
# Six-month actuarial life table, including censoring at month 24.
breaks <- seq(0,30,6)
life <- data.frame(start=head(breaks,-1), end=tail(breaks,-1))
life$deaths <- sapply(life$start,function(t) sum(pooled$deaths[pooled$month>=t & pooled$month<t+6]))
life$censored <- sapply(life$start,function(t) sum(pooled$censored[pooled$month>=t & pooled$month<t+6]))
life$at_risk <- 32-c(0,head(cumsum(life$deaths+life$censored),-1))
life$survival <- cumprod(1-life$deaths/(life$at_risk-life$censored/2))
print(life)
# Restricted mean survival time: descriptive extension of original coursework.
rmst <- function(z, tau=12) {
  i <- z$month < tau
  sum(diff(c(0,z$month[i],tau))*c(1,z$survival[i]))
}
print(c(AZT=rmst(a), Placebo=rmst(b), difference=rmst(a)-rmst(b)))
# Visualize the exact estimated steps, pointwise intervals and censoring.
plot_km <- function(z,col,add=FALSE) {
  x <- c(0,z$month); y <- c(1,z$survival)
  if (!add) plot(x,y,type="n",ylim=c(0,1),xlim=c(0,24),
    xlab="Months since entry",ylab="Estimated survival probability")
  lines(x,c(1,z$lower),type="s",lty=3,col=col)
  lines(x,c(1,z$upper),type="s",lty=3,col=col)
  lines(x,y,type="s",lwd=2,col=col)
  points(z$month[z$censored>0],z$survival[z$censored>0],pch=3,col=col)
}
plot_km(a,"#155B68")
plot_km(b,"#B65E39",TRUE)
legend("bottomleft",c("AZT","Placebo"),col=c("#155B68","#B65E39"),lty=1,bty="n")
