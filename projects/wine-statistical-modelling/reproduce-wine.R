# Portfolio extension: reconstruction of the documented group-work model.
# Run only with the original wine data; no claim of independent replication.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2) stop("Supply red.csv and white.csv (comma-separated, original column names).")
red <- read.csv(args[1]); white <- read.csv(args[2])
red$type <- "red"; white$type <- "white"
fields <- c("alcohol","specific_gravity","sugar","extract_without_sugar","total_acidity","volatile_acidity","total_sulphur","free_sulphur","year","grape_variety","wine_region","type")
stopifnot(all(fields %in% names(red)),all(fields %in% names(white)))
d <- rbind(red[fields],white[fields]); print(table(d$type))
d <- d[complete.cases(d),]; stopifnot(all(d$specific_gravity>0),all(d$sugar>0))
for (v in c("year","grape_variety","wine_region","type")) d[[v]] <- factor(d[[v]])
m <- lm(alcohol ~ log(specific_gravity)+log(sugar)+extract_without_sugar+total_acidity+volatile_acidity+total_sulphur+free_sulphur+year+grape_variety+wine_region,data=d)
final <- lm(alcohol ~ log(specific_gravity)+log(sugar)+extract_without_sugar+year+grape_variety+wine_region,data=d)
print(summary(final)); print(AIC(m,final))
pdf("wine-diagnostics.pdf"); par(mfrow=c(2,2)); plot(final); dev.off()
sessionInfo()
