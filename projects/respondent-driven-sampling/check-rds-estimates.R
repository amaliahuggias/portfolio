# Aggregate verification, not replication of the weighting algorithm.
d <- read.csv("reported-estimates.csv")
d$change_pp <- d$weighted_pct-d$unweighted_pct
stopifnot(all(round(d$weighted_pct)==d$published_rounded_pct))
print(d)
# Optional helper for use on correctly coded original indicators and weights.
# Missing responses are excluded; supply one binary indicator and the published weights.
estimate_indicator <- function(y,w) {
  stopifnot(length(y)==length(w))
  ok <- !is.na(y) & !is.na(w)
  y <- y[ok]; w <- w[ok]
  stopifnot(length(y)>0,all(y %in% c(0,1)),all(is.finite(w)),all(w>=0),sum(w)>0)
  c(unweighted=mean(y),weighted=sum(y*w)/sum(w),n=length(y))
}
sessionInfo()
