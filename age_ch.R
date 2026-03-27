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

y %<>% mutate(state = 2 * (age - 2) + IDFG)


#### Format subset of data to be considered ====================================

make.ch <- function(y) {
  y %<>% select(BBID, SampleYear, state)   # Remove unnecessary fields
  
  (ch <- reshape2::dcast(y, BBID ~ SampleYear, fun.aggregate = first,
                         value.var = c("state"), fill = 0))
  
  ch[is.na(ch)] <- 0
  
  # Remove individual ID column
  rownames(ch) <- ch$BBID
  ch %<>% select(-BBID)
  mch <- as.matrix(ch)
  
  return(mch)
}

y %<>% make.ch()
