library(readxl)

datos <- read_excel("datos_culturales.xlsx")

datos <- as.data.frame(datos)
rownames(datos) <- datos[,1]
datos <- datos[,-1]

#set.seed(123)

# 2 conglomerados
km2 <- kmeans(datos, centers = 2, nstart = 25)
km2

# 3 conglomerados
km3 <- kmeans(datos, centers = 3, nstart = 25)
km3

# 4 conglomerados
km4 <- kmeans(datos, centers = 4, nstart = 25)
km4

# 5 conglomerados
km5 <- kmeans(datos, centers = 5, nstart = 25)
km5

# Porcentajes de variabilidad entre conglomerados
100 * km2$betweenss / km2$totss
100 * km3$betweenss / km3$totss
100 * km4$betweenss / km4$totss
100 * km5$betweenss / km5$totss


distancia <- dist(datos, method = "euclidean")

modelo <- hclust(distancia, method = "ward.D2")

plot(modelo, hang = -1)
rect.hclust(modelo, k = 8, border = 2:9)

grupos <- cutree(modelo, k = 8)
grupos

split(names(grupos), grupos)


centros <- matrix(c(
  91.6, 86.5, 6.6, 23.1, 3.4, 84.3, 43.9, 26.4, 39.3, 13.2, 13, 19.1,
  96.9, 85.8, 8.3, 36.8, 5.6, 77.3, 49.6, 19.4, 30.4, 14.7, 12.1, 7,
  93.9, 77.5, 9.2, 33.3, 8.3, 76.5, 34.2, 30.8, 48.8, 29.9, 16.2, 11.8,
  92.3, 84.3, 11.4, 37.4, 6, 76.6, 40.3, 32.3, 60.2, 18.6, 18.1, 14.4
), ncol = 12, byrow = TRUE)

modelo2 <- kmeans(datos, centers = centros)
modelo2

split(rownames(datos), modelo2$cluster)


d_manhattan <- dist(datos, method = "manhattan")
d_euclidea <- dist(datos, method = "euclidean")
d_maximo <- dist(datos, method = "maximum")

# Comprobación de cada opción
all(d_manhattan < d_maximo)    # a
all(d_euclidea > d_manhattan)  # b
all(d_euclidea < d_maximo)     # c
all(d_euclidea > d_maximo)     # d



distancia <- dist(datos, method = "euclidean")

ward <- hclust(distancia, method = "ward.D2")
medias <- hclust(distancia, method = "average")
completo <- hclust(distancia, method = "complete")

cor(distancia, cophenetic(ward))
cor(distancia, cophenetic(medias))
cor(distancia, cophenetic(completo))
