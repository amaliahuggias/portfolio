# Instalar una sola vez, desde la consola, si es necesario:
# install.packages(c("glmmTMB", "DHARMa", "ggplot2", "dplyr", "knitr"))
library(glmmTMB)
library(DHARMa)
library(ggplot2)
library(dplyr)
set.seed(2026)
data("Salamanders", package = "glmmTMB")
original <- as.data.frame(Salamanders)
str(original)
head(original)


variables <- c("count", "mined", "site", "spp", "sample")
stopifnot(all(variables %in% names(original)))
colSums(is.na(original[, variables]))
datos <- original |>
  select(all_of(variables)) |>
  filter(if_all(everything(), ~ !is.na(.x))) |>
  mutate(mined = relevel(factor(mined), ref = "no"),
         site = factor(as.character(site)),
         spp = factor(spp), visita = factor(sample)) |>
  droplevels()


stopifnot(nrow(datos) > 0, all(datos$count >= 0),
          all(datos$count == floor(datos$count)))
# No eliminamos recuentos cero: son resultados válidos de las visitas.
cat("Filas originales:", nrow(original), "\nFilas analizadas:", nrow(datos),
    "\nSitios:", nlevels(datos$site), "\n")
# Una combinación sitio-visita-especie debería identificar un recuento.
cat("Combinaciones repetidas:",
    sum(duplicated(datos[c("site", "visita", "spp")])), "\n")
# ¿Cuántos sitios hay en cada condición? La unidad de exposición es el sitio.
knitr::kable(datos |> distinct(site, mined) |> count(mined),
             caption = "Número de sitios por condición")
# Comprobamos que la condición minera no cambia dentro del sitio.
stopifnot(all((datos |> group_by(site) |> summarise(n = n_distinct(mined)))$n == 1))


resumen <- datos |>
  group_by(mined, spp) |>
  summarise(n = n(), media = mean(count), varianza = var(count),
            porcentaje_ceros = 100 * mean(count == 0), .groups = "drop")
knitr::kable(resumen, digits = 2)

ggplot(datos, aes(mined, count, fill = mined)) +
  geom_boxplot(outlier.alpha = 0.4) +
  facet_wrap(~ spp, scales = "free_y") +
  labs(x = "Minería", y = "Salamandras observadas", title = "Recuentos por especie y condición") +
  theme_bw() + theme(legend.position = "none")

ggplot(datos |> group_by(site, mined) |> summarise(media = mean(count), .groups = "drop"),
       aes(mined, media, colour = mined)) +
  geom_jitter(width = 0.12, height = 0, size = 2) +
  labs(x = "Minería", y = "Recuento medio por sitio", title = "Variabilidad entre sitios") +
  theme_bw() + theme(legend.position = "none")


m_glm <- glm(count ~ mined + spp + visita, family = poisson(link = "log"), data = datos)
summary(m_glm)
# Cociente de Pearson: orientativo; no corrige la dependencia entre visitas.
phi <- sum(residuals(m_glm, type = "pearson")^2) / df.residual(m_glm)
phi


m_pois <- glmmTMB(count ~ mined + spp + visita + (1 | site),
                  family = poisson(link = "log"), data = datos)
m_nb <- glmmTMB(count ~ mined + spp + visita + (1 | site),
                family = nbinom2(link = "log"), data = datos)
summary(m_pois)
summary(m_nb)
VarCorr(m_nb)


# Revisar convergencia antes de interpretar el AIC.
valido <- function(m) isTRUE(m$sdr$pdHess) && isTRUE(m$fit$convergence == 0)
comparacion <- data.frame(modelo = c("GLM Poisson", "GLMM Poisson", "GLMM NB2"),
                          AIC = c(AIC(m_glm), AIC(m_pois), AIC(m_nb)),
                          convergencia = c(m_glm$converged, valido(m_pois), valido(m_nb)))
knitr::kable(comparacion, digits = 2)
# Selección provisional entre modelos mixtos válidos, pendiente de diagnóstico.
candidatos <- list(Poisson = m_pois, NB2 = m_nb)
candidatos <- candidatos[vapply(candidatos, valido, logical(1))]
if (!length(candidatos)) stop("Ningún modelo mixto ha convergido correctamente.")
mejor_nombre <- names(which.min(vapply(candidatos, AIC, numeric(1))))
modelo <- candidatos[[mejor_nombre]]
cat("Modelo mixto provisional:", mejor_nombre, "\n")


set.seed(2026)
r_glm <- simulateResiduals(m_glm, n = 500)
plot(r_glm)
testDispersion(r_glm)

r_mix <- simulateResiduals(modelo, n = 500)
plot(r_mix)
testUniformity(r_mix)
testDispersion(r_mix)
testZeroInflation(r_mix)
plotResiduals(r_mix, form = datos$mined)


# Coeficientes condicionales, razones de recuentos esperados e IC de Wald.
b <- fixef(modelo)$cond
se <- sqrt(diag(vcov(modelo)$cond))
coeficientes <- data.frame(termino = names(b), beta = unname(b),
                           razon = exp(unname(b)),
                           inferior = exp(unname(b - 1.96 * se)),
                           superior = exp(unname(b + 1.96 * se)))
knitr::kable(coeficientes, digits = 3)
mineria <- coeficientes[coeficientes$termino == "minedyes", ]
if (nrow(mineria) == 1) {
  cat(sprintf("Razón ajustada sí/no = %.3f (IC 95%%: %.3f a %.3f).\n",
              mineria$razon, mineria$inferior, mineria$superior))
  cat(sprintf("Cambio porcentual estimado: %.1f%%.\n", 100 * (mineria$razon - 1)))
}


# Predicción para un sitio típico (efecto aleatorio fijado a cero).
# Los intervalos son para la media condicional, no para nuevos recuentos.
nuevos <- expand.grid(mined = levels(datos$mined), spp = levels(datos$spp),
                      visita = levels(datos$visita)[1], site = levels(datos$site)[1],
                      stringsAsFactors = FALSE)
for (v in c("mined", "spp", "visita", "site")) nuevos[[v]] <- factor(nuevos[[v]], levels = levels(datos[[v]]))
pred <- predict(modelo, newdata = nuevos, type = "link", re.form = NA, se.fit = TRUE)
nuevos$media <- exp(pred$fit)
nuevos$li <- exp(pred$fit - 1.96 * pred$se.fit)
nuevos$ls <- exp(pred$fit + 1.96 * pred$se.fit)
ggplot(nuevos, aes(mined, media, colour = mined)) +
  geom_pointrange(aes(ymin = li, ymax = ls)) + facet_wrap(~ spp, scales = "free_y") +
  labs(x = "Minería", y = "Recuento medio estimado (IC 95 %)",
       title = "Predicciones ajustadas para la primera visita") +
  theme_bw() + theme(legend.position = "none")


datos$detectado <- as.integer(datos$count > 0)
m_bin <- glmmTMB(detectado ~ mined + spp + visita + (1 | site),
                 family = binomial(link = "logit"), data = datos)
if (valido(m_bin)) {
  print(summary(m_bin))
  print(exp(fixef(m_bin)$cond)) # Odds ratios, no razones de probabilidades.
  set.seed(2026)
  r_bin <- simulateResiduals(m_bin, n = 500)
  plot(r_bin)
} else {
  message("Revisar convergencia del modelo binomial antes de interpretarlo.")
}


sessionInfo()
