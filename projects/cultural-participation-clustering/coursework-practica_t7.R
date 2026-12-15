datos<-read.table("datoscluster1.txt", header=TRUE, sep="\t")
datos
distancia<-dist(datos)
jerarquicobasico<-hclust(distancia)
plot(jerarquicobasico)

solucion_basica<-cutree(tree, k=3, h=NULL)
solcion_basica

row.names(datos)<-as.character(datos$Comunidad_Autonoma)
distancia<-dist(datos)
jerarquicobasico<-hclust(distancia)
plot(as.dendrogram(jerarquicobasico))

rect.hclust(jerarquicobasico, k = 3, border = 3:5)
cor(x = distancia, cophenetic(jerarquicobasico))

datoscluster2<-datoscluster1[,-1]
kmeans(datoscluster2,centers=3,nstart=25)


distancia <- dist(datos, method = "euclidean")

# Vecino más próximo
hclust(distancia, method = "single")

# Vecino más lejano
hclust(distancia, method = "complete")

# Enlace medio
hclust(distancia, method = "average")

# Centroide
hclust(distancia, method = "centroid")

# Mediana
hclust(distancia, method = "median")

# Ward
hclust(distancia, method = "ward.D2")

# Enlace medio ponderado (McQuitty)
hclust(distancia, method = "mcquitty")

set.seed(123)

modelo <- kmeans(datos, centers = 3, nstart = 25)

modelo$cluster
modelo$centers
modelo$size
modelo$withinss
modelo$tot.withinss
modelo$betweenss
modelo$totss
modelo$iter

# Proporción de variabilidad explicada entre grupos
modelo$betweenss / modelo$totss

# Porcentaje de variabilidad explicada entre grupos
100 * modelo$betweenss / modelo$totss

# Caracterización de los grupos
aggregate(datos, by = list(Cluster = modelo$cluster), FUN = mean)
