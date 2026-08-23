#### age_ch.R
# 07 August 2026
# Joshua Heishman (heishman.joshua@gmail.com)
# Create 

#### Libraries =================================================================

library(dplyr)        # data verbs
library(magrittr)     # %<>% operator
library(stringr)      # text processing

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
y %<>% 
  filter(RiverKm >= 122 & RiverKm <= 244.5) %>%
  mutate(IDFG = ifelse(RiverKm >= 169, 1, 2))    # 1 = Idaho, 2 = Canada

# Create field "SampleYear" which will indicate the year in which each encounter
#   is considered against for capture histories.  SampleYears are now defined 
#   to run from 1 August - 31 July to bookmark sampling efforts. 
#   (i.e., 1 October 2021 is in SY 2022, 28 February 2022 is in SY 2022)
y %<>%
  mutate(SampleWeek = as.integer(format(SampleEnd, format = "%V")),
         SampleMonth = as.integer(format(SampleEnd, format = "%m")),
         SampleYear = case_when(
           SampleMonth <= 7 ~ as.integer(format(SampleEnd, format = "%Y")),
           SampleMonth > 7 ~ as.integer(format(SampleEnd, format = "%Y")) + 1L
           )
         )

# Exclude records which predate hatchery production
y %<>% filter(SampleYear >= 2013)  # CHANGE LINE 174 TOO

# Exclude out-of-season records.  Season defined as 01 October - 30 April
y %<>% filter(SampleWeek <= 13 | SampleWeek >= 48)

# Recode SampleMonth: 1 = Dec, 2 = Jan, 3 = Feb, 4 = Mar
y %<>% filter(SampleMonth %in% c(12, 1:3))
y$SampleMonth <- y$SampleMonth + 1
y$SampleMonth[y$SampleMonth == 13] <- 1

# Create unique SY-session identifier
y %<>% mutate(SYsession = paste(SampleYear, sprintf("%02d", SampleMonth), sep = "-"))

# Save dataframe for generating covariate of netsets later
ref <- y

#### Append age data ===========================================================

y %<>% left_join(tblBB %>% select(FinalYearClass, BBID), by = "BBID")

# Add in age data from hatchery release records (fish from pre-2015)
y %<>% left_join(tblHatcheryReleasePIT %>% select(YearClass, BBID), by = "BBID")

# Fill in the blanks where possible
y %<>% mutate(year_class = coalesce(FinalYearClass, YearClass))

# tblPBT age data, but exclude NAs
tmp <- tblPBT %>%
  select(PBTYearClass, BBID) %>%
  mutate(PBTYearClass = suppressWarnings(as.integer(PBTYearClass))) %>%
  filter(!is.na(PBTYearClass)) %>%
  distinct() %>%
  group_by(BBID) %>%
  filter(n() == 1) %>%
  ungroup()

y %<>% left_join(tmp, by = "BBID")
y %<>% mutate(year_class = coalesce(year_class, PBTYearClass),
              age = SampleYear - year_class) %>%
  filter(age <= 20 & age >= 2)

rm(tmp)
# State is jointly defined by presence in ID (IDFG status == 1) and age
y %<>% mutate(state = 2 * (age - 2) + IDFG)

# Odd numbers are in ID, Even in BC
# 1 = 1


#### Format subset of data to be considered ====================================
make.ch <- function(y) {
  y %<>% select(BBID, SYsession, state)   # Remove unnecessary fields
  
  (ch <- reshape2::dcast(y, BBID ~ SYsession, fun.aggregate = first,
                         value.var = c("state"), fill = 0))
  
  ch[is.na(ch)] <- 0
  
  # Remove individual ID column
  rownames(ch) <- ch$BBID
  ch %<>% select(-BBID)
  mch <- as.matrix(ch)
  
  return(mch)
}

y %<>% make.ch()

#### Create covariate indices ==================================================

# p(B): effort/deployment lengths
tmp <- tblEffort %>%
  filter(!Fouled %in% c("Fouled", "Missing,", "Missing, Stuck,", "Other,",
                        "Other", "TRUE", "Unretrieved") &
           !str_detect(EffortComments, regex("foul", ignore_case = T))) %>%
  rename(deploy = SampleStart, retrieve = SampleEnd) %>%
  select(deploy, retrieve)

# from A. Black, May 2026
load("dependencies/effort14_16.RData")


### begin

tmp %>%
  mutate(soak = difftime(retrieve, deploy, units = "day"),
         SY = format(retrieve, format = "%Y-%m")) %>%
  group_by(SY) %>%
  reframe(total = sum(soak))

effort14_16 %>%
  mutate(soak = difftime(retrieve, deploy, units = "day"),
                    SY = format(retrieve, format = "%Y-%m")) %>%
  group_by(SY) %>%
  reframe(total = sum(soak)) %>%
  print(n = 20)

# end


tmp <- rbind(tmp, effort14_16)

tmp <- tmp %>%
  anti_join(effort14_16, by = c("deploy", "retrieve")) %>%
  bind_rows(effort14_16)


# Sample Month/Year definitions
tmp %<>%
  mutate(SampleMonth = as.integer(format(retrieve, format = "%m")),
         SampleYear = case_when(
           SampleMonth <= 7 ~ as.integer(format(retrieve, format = "%Y")),
           SampleMonth > 7 ~ as.integer(format(retrieve, format = "%Y")) + 1L
           )
         )

# Exclude out-of-season/non-focal years
tmp %<>%
  filter(SampleMonth %in% c(1:3, 12)) %>%
  filter(SampleYear >= 2014)

tmp %<>% filter(complete.cases(.))

# Recode SampleMonth: 1 = Dec, 2 = Jan, 3 = Feb, 4 = Mar
tmp$SampleMonth <- tmp$SampleMonth + 1L
tmp$SampleMonth[tmp$SampleMonth == 13] <- 1L

# SYsession within effort table
tmp %<>% mutate(SYsession = paste(SampleYear, sprintf("%02d", SampleMonth), sep = "-"))

tmp %<>%
  group_by(SYsession) %>%
  mutate(soak_time = as.numeric(difftime(retrieve, deploy, units = "days"))) %>%
  reframe(soak = sum(soak_time))
