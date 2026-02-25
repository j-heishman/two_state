#### create_ch.R
# 20 February 2026
# Joshua Heishman (heishman.joshua@gmail.com)
# Create year-specific capture histories

#### Libraries =================================================================

library(dplyr)        # data verbs
library(magrittr)     # %<>% operator

#### Data ======================================================================

# Load data
sapply(c("tblBBEncounter", "tblEffort", "tblBB", "tblPBT",
         "tblHatcheryReleasePIT"), function (x)
           load(paste0("dependencies/", x, ".RData"), .GlobalEnv))

#### Data ======================================================================

if (exists("nAug") == F) nAug <- 200

# Format effort and encounter records within singular data.frame
y <- inner_join(tblBBEncounter %>% 
                  select(BBID, SetID, TotalLength, CaptureStatus, Weight),
                tblEffort %>% 
                  select(EffortID, SetID, SampleEnd, RiverKm, Duration),
                by = c("SetID"))

# Remove any captures made in Kootenay Lake
# Lake to river transition = RKM 122
# The US/CAN border = RKM 169
# Ambush Rock = RKM 244.5
y %<>% filter(RiverKm >= 122 & RiverKm < 400) %>%
  mutate(IDFG = ifelse(RiverKm >= 169, 1, 2))    # 1 = Idaho, 2 = Canada


# Create field "SampleYear" which will indicate the year in which each encounter
#   is considered against for capture histories.  SampleYears are now defined 
#   to run from 1 August - 31 July to bookmark sampling efforts. 
#   (i.e., 1 October 2021 is in SY 2022, 28 February 2022 is in SY 2022)
y %<>%
  mutate(
    SampleWeek = as.integer(format(SampleEnd, format = "%V")),
    SampleMonth = as.integer(format(SampleEnd, format = "%m")),
    SampleYear = case_when(
      SampleMonth <= 7 ~ as.integer(format(SampleEnd, format = "%Y")),
      SampleMonth > 7 ~ as.integer(format(SampleEnd, format = "%Y")) + 1L))

# Exclude records which predate hatchery production
y %<>% filter(SampleYear >= 2013 & SampleYear <= 2025)  # CHANGE LINE 174 TOO

# Exclude out-of-season records.  Season defined as 01 October - 30 April
y %<>% filter(SampleWeek <= 13 | SampleWeek >= 48)

# Create Session field, which represents each discrete week of sampling that 
#   took place within for each SampleYear
y %<>%
  arrange(SampleEnd) %>%
  group_by(SampleYear) %>%
  mutate(Session = match(SampleMonth, unique(SampleMonth))) %>%
  ungroup()

# Create unique SY-session identifier
y %<>% mutate(SYsession = paste(SampleYear, sprintf("%02d", Session), sep = "-"))


# Save dataframe for generating covariate of netsets later
seshs <- y
movement <- y

#### Format subset of data to be considered ====================================

make.ch <- function(y) {
  y %<>% select(BBID, SampleYear, IDFG)   # Remove unnecessary fields
  
  (ch <- reshape2::dcast(y, BBID ~ SampleYear, fun.aggregate = first,
                         value.var = c("IDFG"), fill = 0))
  
  ch[is.na(ch)] <- 0
  
  # Remove individual ID column
  rownames(ch) <- ch$BBID
  ch %<>% select(-BBID)
  mch <- as.matrix(ch)
  
  return(mch)
}

y <- make.ch(y)


# collapse.ch <- function(ch){
#   options(warn=-1)
#   ch.char = apply(ch, 1, function(x) paste(x, collapse = ","))
#   ch.sum.out = t(sapply(strsplit(names(table(ch.char)), split = ","), as.numeric))
#   fr.out = as.numeric(as.vector(table(ch.char)))
#   return(list(ch.sum.out, fr.out))
# }
# 
# #### Augment data with synthetic individuals ===================================
# pxda <- function(y, nAug) {
#   y <- collapse.ch(y)
#   y[[1]] <- rbind(y[[1]], c(rep(2, dim(y[[1]])[2])))
#   y[[2]] <- append(y[[2]], round(dim(y[[1]])[1] * nAug))
#   return(y)
# }
# 
# y <- make.ch(y)       # make full ch
# reference <- y
# cnames <- colnames(y) # save colname labels
# y <- pxda(y, nAug)    # condense and augment
# 
# 
# session_numbers <- as.integer(substr(cnames, start = 6, stop = 7))
# 
# # summer = 1, winter = 2
# phiA <- ifelse(session_numbers == 1, 1, 2)[-2]
# phiA[1] <- 2
# 
# n.phiA <- length(unique(phiA))
# 
# 
# renumber <- function(vec) {
#   phiC  <- c(rep(NA, length(vec)))
#   phiB <- c(rep(NA, length(vec)))
#   ones <- which(vec == 1)
#   
#   phiC[ones] <- 1:length(ones)
#   phiB[ones] <- 1:length(ones)
#   nyears <- max(phiC, na.rm = T)
#   index1  <- max(phiC, na.rm = T)
#   index2   <- max(phiB, na.rm = T) + 1
#   for (i in 1:length(phiC)) {
#     if (is.na(phiC[i])) {
#       phiC[i]  <- index1
#       phiB[i] <- index2
#     } else {
#       index1 <- index1 + 1
#     }
#   }
#   nyearsC <- max(phiC, na.rm = T)
#   return(list("phiC"   = phiC,
#               "phiB"   = phiB,
#               "nyears" = nyears,
#               "nyearsC"= nyearsC))
# }
# 
# phiC       <- renumber(session_numbers)$phiC[-2] - 1
# phiC[1] <- phiC[1] + 1; phiC[length(phiC) + 1] <- phiC[length(phiC)]
# phiB       <- renumber(session_numbers)$phiB[-2] - 1
# phiD       <- phiB
# phiE       <- phiC
# nsummers   <- renumber(session_numbers)$nyears - 1
# top.winter <- renumber(session_numbers)$nyearsC - 1
# 
# gammaC <- seshs %>%
#   group_by(SYsession) %>%
#   reframe(gamma = case_when(SampleMonth == 11 ~ 1,
#                             SampleMonth == 12 ~ 2,
#                             SampleMonth == 1 ~ 3,
#                             SampleMonth == 2 ~ 4,
#                             SampleMonth == 3 ~ 5,
#                             SampleMonth == 4 ~ 6)) %>%
#   distinct() %>%
#   group_by(SYsession) %>%
#   filter(gamma == max(gamma)) %>%
#   pull(gamma)
# 
# n.gammaC <- max(gammaC)
# 
# gammaB <- as.integer(substr(cnames, 1, 4))[-length(cnames)] - 2012
# gammaB[1] <- gammaB[2]
# 
# nu.w <- ifelse(phiA == 2, 1, 0)
# nu.s <- ifelse(phiA == 1, 1, 0)
# 
# SYstart <- which(c(T, diff(gammaB) != 0))
# SYend   <- which(c(diff(gammaB) != 0, T))
# 
# 
# #### Create covariates =========================================================
# # Count netsets by session
# 
# seshs %<>% 
#   group_by(SYsession) %>%
#   reframe(duration = sum(Duration),
#           count = n())
# 
# nets <- seshs$count
# 
# seshs$scaled <- scale(seshs$count)
# net_sets <- seshs %>% pull(scaled)
# 
# # Extract components of output y
# ys <- y[[1]]
# FR <- y[[2]]
# M  <- sum(FR)
# 
# #### Start movement model ch formatting ========================================
# 
# y <- movement
# 
# movement.ch <- function(y) {
#   # Reshape file with CensusYear as column increment; ch = capture history
#   suppressMessages(ch <- reshape2::dcast(y, BBID ~ SYsession, fill = 0,
#                                          value.var = "RiverKm", fun.aggregate = first))
#   # Replace any NA with 0
#   ch[is.na(ch)] <- 0
#   
#   # Remove individual ID column
#   rownames(ch) <- ch$BBID
#   
#   ch %<>% select(-BBID)
#   
#   #### Convert RiverKm to focal transition ===================================
#   
#   # Lake to river transition = RKM 122
#   # The US/CAN border = RKM 169
#   # Ambush Rock = RKM 244.5
#   
#   # Set transitions to US/Canada border
#   ch <- ifelse(ch != 0, ifelse(ch >= 169, 1, 2), 0)
#   
#   # STATE DEFINITIONS:
#   # 1 = Idaho
#   # 2 = BC
#   # 0 = Unseen
#   
#   marr <- IPMbook::marray(ch)
#   ns <- length(unique(as.numeric(ch))) - 1
#   
#   
#   return(list("marr" = marr, "ns" = ns))
# }
# 
# res <- movement.ch(y)
# marr <- res$marr
# ns <- res$ns
# rm(res)
# 
# #### Formatting for jags.data ==================================================
# # Extract these variables because I've checked what they are too many times
# n.occasions  <- dim(ys)[2]
# MS           <- dim(ys)[1]
# 
# n.phiB       <- max(phiB)
# n.phiD       <- max(n.phiB)
# n.phiC       <- max(phiC)
# n.phiE       <- max(phiE)
# winter       <- max(phiB)
# nsummers     <- nsummers
# net_sets     <- as.vector(c(0, net_sets))
# nyears       <- length(unique(gammaB))
# gammaA       <- rep (1, n.occasions)
# 
# n.gammaA <- max(gammaA)
# n.gammaB <- max(gammaB)
# 
# 
# #### Create CJS age-specific capture history ===================================
# ## Latent Age Matrix ##
# y <- left_join(y, tblBB %>% select(FinalYearClass, BBID), by = "BBID")
# 
# # Add in age data from hatchery release records (fish from pre-2015)
# y %<>% left_join(tblHatcheryReleasePIT %>% select(YearClass, BBID), by = "BBID")
# 
# # Fill in the blanks where possible
# y %<>% mutate(year_class = coalesce(FinalYearClass, YearClass))
# 
# 
# # tblPBT age data, but exclude NAs
# tmp <- tblPBT %>% 
#   select(PBTYearClass, BBID) %>% 
#   mutate(PBTYearClass = as.integer(PBTYearClass)) %>%
#   distinct() %>% 
#   filter(PBTYearClass != "Unknown" & !is.na(PBTYearClass))
# 
# y <- left_join(y, tmp, by = "BBID")
# 
# # Identify any BBIDs with multiple PBTYearClass values
# tmp <- y %>% 
#   group_by(BBID) %>% 
#   reframe(BBID, n_cl = n_distinct(PBTYearClass)) %>% 
#   filter(n_cl > 1) %>% 
#   distinct() %>% 
#   pull(BBID)
# 
# # BBIDs with multiple PBTYearClass values have no known FinalYearClass.  Remove
# #   these PBTYearClasses from being used to generate age
# y$PBTYearClass[y$BBID %in% tmp] <- NA
# 
# # Final coalesce between hatchery and PBT yearclasses
# y %<>% mutate(year_class = coalesce(year_class, PBTYearClass))
# 
# 
# y$age <- y$SampleYear - y$year_class
# y$age[y$age > 20] <- NA
# 
# y %<>% filter(age >= 2)
# 
# make.ch <- function(y) {
#   
#   (ch <- reshape2::dcast(y, BBID ~ SampleYear, fun.aggregate = first, value.var = "age"))
#   
#   ch[is.na(ch)] <- 0
#   
#   # Remove individual ID column
#   rownames(ch) <- ch$BBID
#   ch %<>% select(-BBID)
#   mch <- as.matrix(ch)
#   
#   return(mch)
# }
# 
# mch <- make.ch(y)  # annual capture history
# 
# # Create vector with occasion of marking
# f <- apply(mch, 1, function(x) min(which(x != 0)))
# 
# get_ages <- function(y, f) {
#   latent_ages <- matrix(NA, nrow = nrow(y), ncol = ncol(y))
#   for (i in 1:nrow(y)) {
#     known_age <- y[i, f[i]]
#     # Fill in sequence after and including f[i]
#     latent_ages[i, f[i]:ncol(latent_ages)] <- 
#       seq(known_age, ncol(latent_ages) - f[i] + known_age)
#     # Fill in leading values with counting down integers
#     if (f[i] > 1) {
#       latent_ages[i, 1:(f[i]-1)] <- seq(known_age - (f[i] - 1), known_age - 1, by = 1)
#     }
#   }
#   latent_ages[latent_ages < 0] <- 0
#   return(latent_ages)
# }
# 
# # Latent ages
# ages <- get_ages(mch, f)
# colnames(ages) <- c(2013:2025)
# 
# # Fix y to be binary
# mch[mch > 1] <- 1
# 
# known.state.cjs <- function(ch){
#   state <- ch
#   for(i in 1:dim(ch)[1]){
#     n1 <- min(which(ch[i,] == 1))
#     n2 <- max(which(ch[i,] == 1))
#     state[i,n1:n2] <- 1
#     state[i,n1] <- NA
#   }
#   state[state == 0] <- NA
#   return(state)
# }
# 
# cjs.init.z <- function(ch, f){
#   for(i in 1:dim(ch)[1]){
#     if (sum(ch[i,]) == 1) next
#     n2 <- max(which(ch[i,] == 1))
#     ch[i,f[i]:n2] <- NA
#   }
#   for(i in 1:dim(ch)[1]){
#     ch[i,1:f[i]] <- NA
#   }
#   return(ch)
# }
# 
# n.ind <- dim(mch)[1]
# n.obs <- dim(mch)[2]
# maxA <- max(ages)
# 
# # Create annual net_sets covariate
# annual_nets <- c()
# 
# for (i in 1:length(SYstart)) {
#   annual_nets[i] <- sum(nets[SYstart[i]:SYend[i]])
# }
# annual_nets %<>% scale() %<>% as.vector()
# 
# #### SAFE SPACE ####
# 
# annual_catch <- colSums(mch != 0)
# 
# tmp_age <- mch * ages
# 
# age_props <- matrix(nrow = length(2:maxA), ncol = length(2013:2025))
# rownames(age_props) <- 2:maxA
# colnames(age_props) <- 2013:2025
# 
# 
# catchment <- as.data.frame(tmp_age)
# 
# # Add a column indicating the individual (row number)
# catchment$individual <- rownames(catchment)
# 
# # Reshape the data from wide to long format
# catchment_long <- catchment %>%
#   tidyr::pivot_longer(cols = -individual, names_to = "year", values_to = "age") %>%
#   filter(age >= 2 & age <= maxA)  # Filter for ages between 2 and 12
# 
# # Summarize the proportion of each age per year
# age_summary <- catchment_long %>%
#   group_by(year, age) %>%
#   reframe(count = n()) %>%
#   tidyr::complete(year, age = 2:maxA, fill = list(count= 0 )) %>% # fill missing ages with 0 counts
#   group_by(year) %>%
#   mutate(proportion = count / sum(count)) %>%
#   ungroup()
# 
# catchment_wide <- age_summary %>%
#   select(-count) %>%
#   arrange(age) %>%
#   tidyr::pivot_wider(names_from = year,
#                      values_from = proportion,
#                      values_fill = 0)
# 
# rownames(catchment_wide) <- catchment_wide$age
# props <- catchment_wide %>%
#   select(as.character(2013:2025))
# 
# rownames(props) <- 2:maxA


########