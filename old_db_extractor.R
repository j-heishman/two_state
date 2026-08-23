#### old_db_extractor ======================================================
# Joshua Heishman (heishman.joshua@gmail.com)
# 23 August 2022
# Extract the database from its source material in M.S. Access, format, then  
#   create RData repositories of the tables

#### Libraries =================================================================
library(RODBC)
library(dplyr)
library(stringr)
library(magrittr)

#### Import database ===========================================================
# Define connection strings
dbq_string <- paste0("DBQ=", getwd(),"/dependencies/old_db/2015-16 BURBOT DATABASE final mar311.accdb")
# dbq_string <- paste0("DBQ=", file.choose())
driver_string <- "Driver={Microsoft Access Driver (*.mdb, *.accdb)};"
db_connect_string <- paste0(driver_string, dbq_string)
con <- odbcDriverConnect(db_connect_string)

tables <- sqlTables(con) %>%
  filter(TABLE_TYPE == "TABLE") %>%
  select(TABLE_NAME)

# Extract tables as individual data.frames, renaming 
for (i in 1:nrow(tables)) {
  assign(tables[i,], sqlFetch(con, tables[i,]))
}

# Close the database connection
close(con)

# Clean up
rm(db_connect_string, dbq_string, driver_string, con, i, tables, Sheet4)

#### Save Tables ===============================================================

# Remove tables that are deemed as irrelevant reference tables or summary datasets
rm(DeepCkFishData,
   FishByCatch,
   FishData,
   FishHistory,
   FishSpeciesList,
   PBT,
   `PBT OLD`,
   `PBT OLDISH`,
   TaggingData,
   TaggingDataFINAL)

# Combine set and pull times into datetime field
NetPullData$pull_datetime <- lubridate::ymd_hms(
  paste(as.Date(NetPullData$Date), format(NetPullData$Time, "%H:%M:%S")))
NetSetData$set_datetime <- lubridate::ymd_hms(
  paste(as.Date(NetSetData$Date), format(NetSetData$Time, "%H:%M:%S")))

sets <- inner_join(NetPullData %>% select(NetID, pull_datetime),
                   NetSetData %>% select(NetID, set_datetime))

sets %>%
  mutate(month = as.integer(format(pull_datetime, format = "%m"))) %>%
  group_by(month) %>%
  reframe(duration = sum(pull_datetime - set_datetime))

#### Pull in standalone effort table ===========================================

effort16 <- readxl::read_xlsx("dependencies/old_db/Effort.xlsx")

# Remove any captures made in Kootenay Lake
# Lake to river transition = RKM 122
# The US/CAN border = RKM 169
# Ambush Rock = RKM 244.5
effort16 %<>% filter(RKM >= 122 & RKM <= 244.5)

effort16$deploy <- lubridate::ymd_hms(
  paste(as.Date(effort16$NetSetData.Date), format(effort16$NetSetData.Time, "%H:%M:%S")))
effort16$retrieve <- lubridate::ymd_hms(
  paste(as.Date(effort16$NetPullData.Date), format(effort16$NetPullData.Time, "%H:%M:%S")))


#### Paste 2014-15 DB together with 2016 effort table ==========================

sets %<>% 
  rename(deploy = set_datetime, retrieve = pull_datetime) %>%
  select(deploy, retrieve)
  
effort16 %<>% 
  select(deploy, retrieve)

effort14_16 <- rbind(sets, effort16)

# .RData
save(list = c("effort14_16"), file = paste0("dependencies/effort14_16.RData"))
