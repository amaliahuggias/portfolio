# 1. Fuente y objetivo -------------------------------------------------------
# Ejecutar en esta carpeta con Rscript export-flights.R.
# Exportamos las 19 columnas para que ambos motores lean el mismo archivo.
# Instalar una vez, si hace falta: install.packages("nycflights13")
if (!requireNamespace("nycflights13", quietly = TRUE)) {
  stop("Instala nycflights13 antes de exportar los vuelos.")
}
vuelos <- nycflights13::flights
stopifnot(all(c("carrier", "arr_delay") %in% names(vuelos)),
          is.numeric(vuelos$arr_delay), !anyNA(vuelos$carrier))

# 2. Denominador -----------------------------------------------------------
# Si falta el retraso de llegada no sabemos si el vuelo llegó tarde.
# Un retraso de exactamente 15 minutos queda fuera del indicador.
observado <- !is.na(vuelos$arr_delay)
tarde <- observado & vuelos$arr_delay > 15
stopifnot(sum(observado) > 0)
print(data.frame(total = nrow(vuelos), validos = sum(observado),
                 sin_dato = sum(!observado), retrasos = sum(tarde),
                 porcentaje = 100 * sum(tarde) / sum(observado)))

# 3. Control por compañía --------------------------------------------------
# Comprobar tasas y volúmenes por separado antes de contrastarlos con Python.
control <- aggregate(cbind(validos = as.integer(observado),
                           retrasos = as.integer(tarde)),
                     by = list(carrier = vuelos$carrier), FUN = sum)
control$porcentaje <- with(control, ifelse(validos > 0, 100 * retrasos / validos, NA_real_))
stopifnot(sum(control$retrasos) == sum(tarde), sum(control$validos) == sum(observado))
print(control[order(-control$retrasos), ])

# 4. Exportación -----------------------------------------------------------
# Los campos vacíos permiten a Pandas y Polars reconocer los datos ausentes.
# El control anterior queda fuera del tiempo de ejecución de Python.
write.csv(vuelos, "flights.csv", row.names = FALSE, na = "")
print(packageVersion("nycflights13"))
sessionInfo()
