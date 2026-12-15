# Requires the original workbook, readxl and cluster.
library(readxl)
library(cluster)
d <- as.data.frame(read_excel("datos_culturales.xlsx"))
rownames(d) <- d[[1]]
x <- d[-1]
z <- scale(x)
set.seed(2026)
fits <- lapply(2:5, function(k) kmeans(z, centers=k, nstart=50))
D <- dist(z)
scores <- sapply(fits, function(m) mean(silhouette(m$cluster,D)[,3]))
print(data.frame(k=2:5,silhouette=scores,between=sapply(fits,function(m)m$betweenss/m$totss)))
k <- which.max(scores)+1
m <- fits[[k-1]]
print(split(rownames(x),m$cluster))
print(aggregate(x,list(group=m$cluster),mean))
w <- hclust(D,method="ward.D2")
plot(w); rect.hclust(w,k=k)
for (method in c("ward.D2","average","complete")) print(cor(D,cophenetic(hclust(D,method=method))))
mds <- cmdscale(D,k=2,eig=TRUE)
plot(mds$points,col=m$cluster,pch=19); text(mds$points,rownames(x),pos=3,cex=.65)
print(mds$GOF)

# Alternative non-metric implementation (MASS stress uses a percent scale).
# Optimization and scaling differ from sklearn; results need not be identical.
nm <- MASS::isoMDS(D, k=2, trace=FALSE)
print(nm$stress)
sh <- MASS::Shepard(D,nm$points)
plot(sh$x, sh$y, pch=19, cex=.5)
lines(sh$x, sh$yf, type="S", col="blue")
