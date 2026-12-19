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
# 5. Ampliación del portfolio: tiempo medio restringido ---------------------
# Sumamos rectángulos bajo la curva escalonada hasta tau. Este resultado
# está en meses y no extrapola la supervivencia más allá del corte.
rmst <- function(z, tau=12) {
  stopifnot(tau > 0, tau <= max(z$month))
  i <- z$month < tau
  sum(diff(c(0,z$month[i],tau))*c(1,z$survival[i]))
}
# El horizonte principal es 12 meses. Los otros dos muestran sensibilidad.
# Imprimir los tamaños en riesgo ayuda a interpretar la menor precisión final.
print(do.call(rbind, lapply(c(6,12,18), function(t) {
  data.frame(month=t, AZT=rmst(a,t), placebo=rmst(b,t),
             difference=rmst(a,t)-rmst(b,t),
             risk_AZT=a$at_risk[a$month==t],
             risk_placebo=b$at_risk[b$month==t])
})))

# 6. Dibujar ambas curvas --------------------------------------------------
# Las cruces señalan meses con censura. Las líneas punteadas indican IC del 95 %.
pdf("survival-comparison.pdf", width = 8, height = 5)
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

dev.off()
