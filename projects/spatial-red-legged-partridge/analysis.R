# Instalar una sola vez desde la consola, si es necesario:
# install.packages(c("rgbif", "sf", "dplyr", "ggplot2", "rnaturalearth",
#                    "rnaturalearthdata", "spdep", "knitr"))
library(rgbif)
library(sf)
library(dplyr)
library(ggplot2)
library(rnaturalearth)
library(spdep)
set.seed(2026)
dir.create("datos", showWarnings = FALSE)
dir.create("resultados", showWarnings = FALSE)


# Creamos la carpeta donde almacenaremos los datos
dir.create("datos", showWarnings = FALSE)

cache <- "datos/gbif_perdiz_ES_2023_trimestre1.rds"

# Definimos las condiciones de búsqueda
consulta <- list(
  scientificName = "Alectoris rufa",
  country = "ES",
  year = 2023,
  month = "1,3",
  hasCoordinate = TRUE,
  hasGeospatialIssue = FALSE,
  occurrenceStatus = "PRESENT",
  basisOfRecord = "HUMAN_OBSERVATION"
)

# Variables de interés para el análisis
campos <- c(
  "key",
  "scientificName",
  "decimalLongitude",
  "decimalLatitude",
  "coordinateUncertaintyInMeters",
  "eventDate",
  "year",
  "datasetKey",
  "license"
)

# Descargamos los datos únicamente si no están guardados
if (!file.exists(cache)) {

  # Consultamos el número de registros disponibles
  total <- do.call(
    rgbif::occ_search,
    c(consulta, list(
      limit = 0,
      curlopts = list(timeout = 30)
    ))
  )$meta$count

  print(total)

  # Descargamos los registros del periodo seleccionado
  respuesta <- do.call(
    rgbif::occ_search,
    c(consulta, list(
      limit = total,
      curlopts = list(timeout = 60)
    ))
  )

  # Comprobamos que la descarga está completa
  stopifnot(nrow(respuesta$data) == total)

  # Guardamos los datos localmente
  saveRDS(
    list(
      datos = respuesta$data,
      total = total,
      consulta = consulta,
      fecha = Sys.time()
    ),
    cache
  )
}

# Cargamos los datos
fuente <- readRDS(cache)
brutos <- as.data.frame(fuente$datos)

# Inspeccionamos la base de datos
dim(brutos)
head(brutos[intersect(campos, names(brutos))])
# Verificar los filtros realmente almacenados y el periodo de los registros.
print(fuente$consulta)
cat("Fecha de descarga:", format(fuente$fecha), "\n")
cat("Total anunciado:", fuente$total, "\n")
if ("month" %in% names(brutos)) print(table(brutos$month, useNA = "ifany"))


# Comprobar columnas esenciales. La incertidumbre puede faltar en algunos registros.
esenciales <- c("key", "decimalLongitude", "decimalLatitude", "year", "datasetKey")
stopifnot(all(esenciales %in% names(brutos)))
if (!"coordinateUncertaintyInMeters" %in% names(brutos)) brutos$coordinateUncertaintyInMeters <- NA_real_
if (!"license" %in% names(brutos)) brutos$license <- NA_character_
if (!"eventDate" %in% names(brutos)) brutos$eventDate <- NA_character_
colSums(is.na(brutos[intersect(campos, names(brutos))]))
# Mantener trazabilidad de cada paso: eliminar claves duplicadas y coordenadas inválidas.
validos <- brutos |>
  mutate(across(c(decimalLongitude, decimalLatitude, coordinateUncertaintyInMeters), as.numeric)) |>
  filter(!is.na(key), is.finite(decimalLongitude), is.finite(decimalLatitude),
         between(decimalLongitude, -180, 180), between(decimalLatitude, -90, 90),
         !(decimalLongitude == 0 & decimalLatitude == 0), year == 2023) |>
  distinct(key, .keep_all = TRUE)
# Para celdas de 25 km, excluimos incertidumbres conocidas superiores a 5 km.
# Los registros sin precisión declarada se conservan y se contabilizan aparte.
limpios <- validos |>
  filter(is.na(coordinateUncertaintyInMeters) | between(coordinateUncertaintyInMeters, 0, 5000))
knitr::kable(data.frame(paso = c("Originales", "Coordenadas y claves válidas", "Filtro de precisión"),
                        n = c(nrow(brutos), nrow(validos), nrow(limpios))))
cat("Registros sin precisión declarada:", sum(is.na(limpios$coordinateUncertaintyInMeters)), "\n")
# No eliminamos dos registros solo por coincidir en coordenadas: podrían ser visitas distintas.
# Para examinar posibles duplicados entre fuentes, revisar identificadores y fechas originales.
head(sort(table(limpios$datasetKey), decreasing = TRUE), 10)
table(limpios$license, useNA = "ifany")
stopifnot(nrow(limpios) > 0)


# Convertir las coordenadas tabulares a un objeto sf.
puntos <- st_as_sf(limpios, coords = c("decimalLongitude", "decimalLatitude"),
                   crs = 4326, remove = FALSE) |>
  st_transform(3035)
espana <- ne_countries(scale = 50, country = "spain", returnclass = "sf") |>
  st_transform(3035) |>
  st_make_valid()
partes <- st_cast(st_union(st_geometry(espana)), "POLYGON")
peninsula <- st_sf(nombre = "España peninsular",
                    geometry = partes[which.max(as.numeric(st_area(partes)))])
puntos <- puntos[lengths(st_intersects(puntos, peninsula)) > 0, ]
cat("Registros dentro del territorio peninsular:", nrow(puntos), "\n")
stopifnot(nrow(puntos) > 0)


# Celdas cuadradas de 25 km x 25 km (625 km2 antes de recortar).
cuadricula <- st_sf(geometry = st_make_grid(peninsula, cellsize = 25000, square = TRUE))
cuadricula$id_celda <- seq_len(nrow(cuadricula))
cuadricula <- cuadricula[lengths(st_intersects(cuadricula, peninsula)) > 0, ]
# Recortamos a los límites nacionales; calcularemos el área de las celdas de borde.
celdas <- suppressWarnings(st_intersection(cuadricula, st_geometry(peninsula)))
celdas$area_km2 <- as.numeric(st_area(celdas)) / 1e6
celdas <- celdas[celdas$area_km2 > 0, ]
# Asignamos cada registro a una única celda; si cae exactamente en un límite,
# se asigna a la primera celda en el orden fijo de la cuadrícula.
idx <- st_intersects(puntos, celdas)
asignacion <- vapply(idx, function(x) if (length(x)) x[1] else NA_integer_, integer(1))
celdas$n_registros <- tabulate(asignacion[!is.na(asignacion)], nbins = nrow(celdas))
celdas$registros_100km2 <- 100 * celdas$n_registros / celdas$area_km2
stopifnot(sum(celdas$n_registros) == sum(!is.na(asignacion)))
cat("Registros asignados:", sum(celdas$n_registros), "\nSin celda:", sum(is.na(asignacion)), "\n")


# Representación agregada para evitar mostrar localizaciones exactas de fauna.
ggplot(celdas) +
  geom_sf(aes(fill = n_registros), colour = NA) +
  geom_sf(data = peninsula, fill = NA, colour = "grey35", linewidth = 0.25) +
  scale_fill_viridis_c(trans = "sqrt", name = "Registros") +
  labs(title = "Registros de perdiz roja: enero-marzo de 2023", subtitle = "España peninsular, cuadrícula de 25 km",
       caption = "Fuente: GBIF; límites Natural Earth. Registros, no individuos ni densidad poblacional.") +
  theme_minimal()


# Densidad de registros por superficie, excluyendo celdas muy recortadas.
# Así evitamos que pequeñas superficies costeras generen valores desproporcionados.
celdas$densidad_mapa <- ifelse(celdas$area_km2 >= 0.8 * 625, celdas$registros_100km2, NA_real_)
ggplot(celdas) +
  geom_sf(aes(fill = densidad_mapa), colour = NA) +
  geom_sf(data = peninsula, fill = NA, colour = "grey35", linewidth = 0.25) +
  scale_fill_viridis_c(trans = "sqrt", na.value = "grey85", name = "Registros / 100 km²") +
  labs(title = "Intensidad de registros por superficie", subtitle = "Gris: celdas con menos del 80 % de su superficie completa",
       caption = "No ajustado por esfuerzo de observación.") + theme_minimal()


analisis <- celdas[celdas$area_km2 >= 0.8 * 625, ]
analisis$z <- log1p(analisis$registros_100km2)
stopifnot(nrow(analisis) > 2, sd(analisis$z) > 0)
vecinos <- poly2nb(analisis, queen = TRUE)
cat("Celdas aisladas:", sum(card(vecinos) == 0), "\n")
# W: pesos estandarizados por fila. zero.policy admite celdas sin vecinos.
pesos <- nb2listw(vecinos, style = "W", zero.policy = TRUE)
set.seed(2026)
resultado <- moran.mc(analisis$z, pesos, nsim = 999, alternative = "two.sided", zero.policy = TRUE)
resultado
moran.plot(analisis$z, pesos, zero.policy = TRUE,
           xlab = "log(1 + registros / 100 km²)", ylab = "Promedio espacial ponderado",
           main = "Diagrama de Moran")


# GeoPackage: conserva geometrías, atributos y sistema de referencia.
# Se exportan capas agregadas, no coordenadas individuales.
archivo <- "resultados/perdiz_roja_2023.gpkg"
st_write(celdas, archivo, layer = "cuadricula_25km", delete_layer = TRUE, quiet = TRUE)
st_write(peninsula, archivo, layer = "limite_peninsular", delete_layer = TRUE, quiet = TRUE)
write.csv(st_drop_geometry(celdas), "resultados/resumen_celdas.csv", row.names = FALSE)
writeLines(c(paste("Consulta:", paste(names(fuente$consulta), fuente$consulta, sep = "=", collapse = "; ")),
             paste("Fecha:", format(fuente$fecha)), paste("Total anunciado:", fuente$total),
             paste("Registros recuperados:", nrow(brutos)), paste("Registros peninsulares:", nrow(puntos)),
             "CRS: EPSG:3035; celdas de 25 km; datos de ocurrencia, no abundancia."),
           "resultados/metadatos.txt")


sessionInfo()
