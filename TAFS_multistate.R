#### TAFS_multistate.R ============================================================
# 09 October 2026
# Joshua Heishman (heishman.joshua@gmail.com)
# Burbot marginalized model with fully-location and age-specific states

library(jagsUI)      # mcmc
library(tidyverse)
library(loo)         # model selection

### Model settings =============================================================
nAug  <- 200        # data augmentation inflation factor

ni    <- 20000
nt    <- 4
nb    <- ni %/% 3
nc    <- 4
na    <- ni %/% 4

# ((ni - nb) / nt) * nc


source("age_ch.R")

dim(y)              # original data dimensions 5920 x 13

# add dummy occasion, following K&S 2012
y <- cbind(rep(0, dim(y)[1]), y)

# distill down states >=6 to 6
y[y %in% c(seq(11, 29, 2))] <- 9
y[y %in% c(seq(12, 30, 2))] <- 10

collapse.ch <- function(ch){
  options(warn=-1)
  ch.char = apply(ch, 1, function(x) paste(x, collapse = ","))
  ch.sum.out = t(sapply(strsplit(names(table(ch.char)), split = ","), as.numeric))
  fr.out = as.numeric(as.vector(table(ch.char)))
  return(list(ch.sum.out, fr.out))
}

# Data augmentation
pxda <- function(y, nAug) {
  y      <- collapse.ch(y)
  y[[1]] <- rbind(y[[1]], c(rep(11, dim(y[[1]])[2])))      
  y[[2]] <- append(y[[2]], round(dim(y[[1]])[1] * nAug))
  return(y)
}

y[y == 0] <- max(y) + 1
y_marginal <- pxda(y, nAug)

dim(y_marginal[[1]])  # marginalized dimensions 459 x 14


#### JAGS prep =================================================================

# For testing -- this will be replaced by variable that cycles through all 
#   model names in /models/suite/combinations.txt
bugs <- "models/six_stage.jags"

jags.data <- list("n.occasions"  = dim(y_marginal[[1]])[2],
                  "MS"           = dim(y_marginal[[1]])[1], # number unique chs
                  "FR"           = y_marginal[[2]],         # freq of each ch
                  "M"            = sum(y_marginal[[2]]),    # observed + augmented
                  "fr"           = y_marginal[[2]],         # also freq of each ch
                  "ys"           = y_marginal[[1]],         # unique capture histories
                  "n.ages"       = length(2:6),
                  "n.locations"  = 2,
                  "n.states"     = 12)

params <- c("pi", "phi", "p", "psi", "B", "N", "N_ID", "N_BC", "N_total", "loglik")


# ART:  ~ 10 hr

print(Sys.time())

(out <- jags(jags.data, NULL, params, bugs, nc, na, ni, nb, nt, 
             parallel = T))

# traceplot(out, ask = F)


loglik <- as.matrix(out$samples[, grep("^loglik\\[", colnames(as.matrix(out$samples)))])

loo_out <- waic(loglik)


#### Output ====================================================================

options(width = 120, max.print = 1E5)

save("out", file = paste0("output/", "TAFS_age", format(Sys.time(), format = "_%m%d%H%M"), ".RData"))

pdf(paste0("output/", "TAFS_age", format(Sys.time(), format = "_%m%d%H%M"), ".pdf"))
traceplot(out, ask = F)
dev.off()

sink(paste0("output/", "TAGS_age", format(Sys.time(), format = "_%m%d%H%M"), ".txt"))
print(paste0("Model ID: ", "TAFS_age"))
cat(paste0("WAIC:\t", round(loo_out$waic, 2),
           "\nSE:\t", round(loo_out$se_waic, 2),
           "\np_WAIC:\t ", round(loo_out$p_waic, 2)))
cat(paste0("\nMax Rhat: ", round(max(unlist(out$Rhat), na.rm = T), 3)))
cat("\n# # # # # # # # # # # # # # # # # # # # # # # #\n # # # # # # # # # # # # # # # # # # # # # # # \n\n\n")
print(out, digits = 3)
sink()
