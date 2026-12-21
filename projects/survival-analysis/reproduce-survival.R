# 1. Comprobar la tabla de seguimiento -------------------------------------
# Uso: Rscript reproduce-survival.R desde la carpeta que contiene el CSV.
# R base. Cada fila resume un grupo justo antes de los eventos de ese mes.
# La censura administrativa ya se ha aplicado. No se imputan tiempos individuales.
counts <- read.csv("risk-set-counts.csv", stringsAsFactors = FALSE)
stopifnot(setequal(counts$group, c("AZT", "Placebo")),
          !anyNA(counts), !anyDuplicated(counts[c("group", "month")]))
for (g in split(counts, counts$group)) {
  g <- g[order(g$month), ]
  # Cada evento o censura retira una persona del siguiente conjunto en riesgo.
  remaining <- g$at_risk - g$deaths - g$censored
  stopifnot(all(g$month > 0), all(g$at_risk > g$deaths),
            all(g$deaths >= 0), all(g$censored >= 0),
            all(remaining == c(tail(g$at_risk, -1), 0)))
}

# 2. Estimar supervivencia -------------------------------------------------
# Los eventos preceden a las censuras del mismo mes. Multiplicamos las
# probabilidades de seguir con vida condicionadas a alcanzar cada intervalo.
# Greenwood estima la varianza en escala logarítmica. Los IC son puntuales.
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
# La curva global se estima sumando recuentos, no promediando las dos curvas.
pooled <- km(aggregate(cbind(at_risk,deaths,censored) ~ month,
                       counts, sum))
curves <- list(AZT = a, Placebo = b, Global = pooled)
for (name in names(curves)) {
  cat("\n", name, "\n")
  z <- curves[[name]]
  print(subset(z, month %in% c(6,12,18,24)))
}
# 3. Contrastar las curvas con log-rank -------------------------------------
# Bajo igualdad de curvas se reparten los eventos según el tamaño de cada
# grupo en riesgo. La varianza hipergeométrica tiene en cuenta los empates.
n <- a$at_risk + b$at_risk; d <- a$deaths + b$deaths
expected <- sum(d*a$at_risk/n)
variance <- sum(a$at_risk*b$at_risk*d*(n-d)/(n^2*(n-1)))
chisq <- (sum(a$deaths)-expected)^2/variance
p <- pchisq(chisq, df=1, lower.tail=FALSE)
print(c(observed_AZT=sum(a$deaths), expected_AZT=expected,
        chisq=chisq, p_value=p))
stopifnot(abs(chisq-5.400841194)<1e-7)
# 4. Comparar con el método actuarial ---------------------------------------
# Intervalos [inicio, fin). Se descuenta media exposición por censura al
# suponer que las salidas se distribuyen uniformemente en el intervalo.
breaks <- seq(0,30,6)
life <- data.frame(start=head(breaks,-1), end=tail(breaks,-1))
life$deaths <- sapply(life$start,function(t) sum(pooled$deaths[pooled$month>=t & pooled$month<t+6]))
life$censored <- sapply(life$start,function(t) sum(pooled$censored[pooled$month>=t & pooled$month<t+6]))
life$at_risk <- pooled$at_risk[1]-c(0,head(cumsum(life$deaths+life$censored),-1))
life$survival <- cumprod(1-life$deaths/(life$at_risk-life$censored/2))
print(life)
# Comparar la tabla actuarial con Kaplan-Meier en el mismo límite.
# El intervalo [0,6) no contiene los dos fallecimientos del mes 6.
S_at <- function(z, t, before=FALSE) {
  keep <- if (before) z$month < t else z$month <= t
  tail(c(1, z$survival[keep]), 1)
}
cuts <- c(6,12,18,24)
print(data.frame(month=cuts, actuarial=life$survival[1:4],
  KM_before=sapply(cuts, function(t) S_at(pooled,t,TRUE)),
  KM_inclusive=sapply(cuts, function(t) S_at(pooled,t))))
print(sapply(curves,function(z) z$month[which(z$survival<=0.5)[1]]))
# NA indica que la curva no alcanza el 50 %.
print(data.frame(month=cuts, difference_pp=100*sapply(cuts,function(t)
  S_at(a,t)-S_at(b,t))))

# 5. Tiempo medio restringido (RMST) y varianza de Greenwood ---------------
# Cada rectángulo tiene anchura igual al tiempo entre dos observaciones
# y altura igual a la supervivencia vigente durante ese intervalo.
restricted <- function(z, tau) {
  stopifnot(tau > 0, tau <= max(z$month))
  u <- z[z$month < tau, ]
  widths <- diff(c(0, u$month, tau))
  areas <- widths * c(1, u$survival)
  # Para cada evento se acumula el área restante desde ese mes hasta tau.
  remaining <- rev(cumsum(rev(areas)))[-1]
  inc <- with(u, deaths/(at_risk*(at_risk-deaths)))
  variance <- sum(remaining^2 * inc)
  # Segunda comprobación mediante la covarianza entre alturas de la curva.
  g <- c(0,cumsum(inc))
  check <- sum(outer(areas,areas) * outer(g,g,pmin))
  stopifnot(abs(variance-check) < 1e-9)
  list(mean=sum(areas), variance=variance)
}
compare_rmst <- function(tau) {
  x <- restricted(a,tau)
  y <- restricted(b,tau)
  delta <- x$mean - y$mean
  # Grupos independientes. IC de Wald puntual, aproximado en muestra pequeña.
  se <- sqrt(x$variance + y$variance)
  margin <- qnorm(.975)*se
  data.frame(month=tau, AZT=x$mean, placebo=y$mean, difference=delta,
             se=se, lower=delta-margin, upper=delta+margin,
             risk_AZT=a$at_risk[a$month==tau],
             risk_placebo=b$at_risk[b$month==tau])
}
results <- do.call(rbind,lapply(c(6,12,18), compare_rmst))
print(results)
stopifnot(abs(results$difference[2]-3.243055556)<1e-7,
          abs(results$lower[2]-0.82266226)<1e-6,
          abs(results$upper[2]-5.66344885)<1e-6,
          sum(pooled$deaths)==15, sum(pooled$censored)==17)
write.csv(results, "rmst-results.csv", row.names=FALSE)

# 6. PDF de control. La versión web se genera con figures.py --------------
# Para obtener las etiquetas en inglés, usar Rscript reproduce-survival.R en
en <- "en" %in% commandArgs(trailingOnly=TRUE)
pdf("survival-comparison.pdf", width=8, height=5)
plot_km <- function(z,col,add=FALSE) {
  x <- c(0,z$month)
  if (!add) {
    plot(x,c(1,z$survival),type="n",ylim=c(0,1),xlim=c(0,24),
         xlab=if(en) "Months since enrolment" else "Meses desde la entrada",
         ylab=if(en) "Estimated survival" else "Supervivencia estimada")
    abline(h=.5,v=12,lty=2,col="grey70")
  }
  lines(x,c(1,z$lower),type="s",lty=3,col=col)
  lines(x,c(1,z$upper),type="s",lty=3,col=col)
  lines(x,c(1,z$survival),type="s",lwd=2,col=col)
  j <- z$censored>0
  points(z$month[j],z$survival[j],pch=3,col=col)
}
plot_km(pooled,"#105d69")
plot_km(a,"#105d69")
plot_km(b,"#b75320",TRUE)
legend("bottomleft",c("AZT","Placebo"),col=c("#105d69","#b75320"),lty=1,bty="n")
dev.off()
