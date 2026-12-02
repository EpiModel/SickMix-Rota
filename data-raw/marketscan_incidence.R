# Builds the monthly MarketScan RVGE incidence series used as the calibration target.
# Verbatim copy of "MarketScan Data Exploration and Analysis- Nov 02 2018.R" (Julia Baker),
# from "MarketScan Direct and Indirect Effects/Analysis/" in the project OneDrive folder.
# Its raw inputs, the four AGE_2018_06_24_{inpatient,outpatient}_{young,old}.csv files
# (MarketScan, licensed), live in data/raw/marketscan/. The in_rvge_{0..4}_ts_separate
# objects it builds are the files in data/input/incidence/ (saved separately; the script
# has no saveRDS call). Paths below are unchanged from the original.

###############################################
# MarketScan RV Study
# Data exploration and analysis
# Programer: Julia Baker
# Last updated: Nov 02, 2018
###############################################

.libPaths()
.Library

# SETTING WORKING DIRECTORY
getwd()

setwd("~/OneDrive - Emory/SickMix/MarketScan Direct and Indirect Effects/Analysis/")
# setwd("/Users/juliabaker/Dropbox/AstroSapoNorodataset")

# INSTALLING PACKAGES
# install.packages("plyr")
library(plyr)

# install.packages("zoo")
library(zoo)

# install.packages("foreach")
library(foreach)

# Modeling info:
## http://www.ats.ucla.edu/stat/r/dae/poissonreg.htm
## http://stats.stackexchange.com/questions/66791/where-does-the-offset-go-in-poisson-negative-binomial-regression

# INSTALLING PACKAGES
# install.packages("sandwich")
library(sandwich)

# install.packages("MASS")
library(MASS)

# install.packages("pscl")
library(pscl)

# install.packages("multcomp")
library(multcomp)


# Plotting info

# INSTALLING PACKAGES
# install.packages("plotrix")
library(plotrix)

# install.packages("gplots")
library(gplots)

# install.packages("rlang")
library(rlang)

# install.packages("ggplot2")
library(ggplot2)
# install.packages("colorspace")
 
# install.packages("dplyr")
library(dplyr)

install.packages('gmodels')
library(gmodels)

# install.packages('ggalt')
library(ggalt)

install.packages('gtable')
library(gtable)

install.packages('gridExtra')
library(gridExtra)





###############################################
# DATA PREP
###############################################


### IMPORTING INPATIENT AND OUTPATIENT DATA ###
""
# 5 year age groups (ages 10 years and older)
outpatient_old <- read.csv ("../Raw Data/AGE_2018_06_24_outpatient_old.csv", header = T)
inpatient_old <- read.csv ("../Raw Data/AGE_2018_06_24_inpatient_old.csv", header = T)
# 2,046 observations: (15.5 years x 12 months) x 11 age groups (= 2,046) 

# 1 year age groups (ages 0-9 years)
outpatient_young <- read.csv ("../Raw Data/AGE_2018_06_24_outpatient_young.csv", header = T)
inpatient_young <- read.csv ("../Raw Data/AGE_2018_06_24_inpatient_young.csv", header = T)
# 2,575 observations: (15.5 years x 12 months) x 10 age groups (= 1,860) PLUS 
# positive vaccine status group for 0-9 from Jan 2006 (= 10.5 + 9.5 yrs... 1.5 yrs x 12 mo) - 5 months (blanks for 0 in 2006 cohort) = 715


str(outpatient_old)
summary(outpatient_old)
str(inpatient_old)
summary(inpatient_old)

str(outpatient_young)
summary(outpatient_young)
str(inpatient_young)
summary(inpatient_young)



### FORMATTING DATA IN PREP FOR MERGE ###

# making all variable names lowercase
names(outpatient_old)   <- tolower(names(outpatient_old))
names(inpatient_old)    <- tolower(names(inpatient_old))
names(outpatient_young) <- tolower(names(outpatient_young))
names(inpatient_young)  <- tolower(names(inpatient_young))

library(plyr)
# renaming variables
outpatient_old    <- rename(outpatient_old, c(agegrp2 = "agegrp"))
inpatient_old     <- rename(inpatient_old, c(agegrp2 = "agegrp"))

outpatient_young  <- rename(outpatient_young, c(age.of.patient = "age"))
inpatient_young   <- rename(inpatient_young, c(age.of.patient = "age"))

outpatient_old    <- rename(outpatient_old, c(gastro_a = "count_age"))
inpatient_old     <- rename(inpatient_old, c(gastro_a = "count_age"))
inpatient_old     <- rename(inpatient_old, c(rota_a = "count_rota"))
outpatient_young  <- rename(outpatient_young, c(gastro_a = "count_age"))
inpatient_young   <- rename(inpatient_young, c(gastro_a = "count_age"))
inpatient_young   <- rename(inpatient_young, c(rota_a = "count_rota"))


# making sure the datasets have the same variables
outpatient_old$age          <- NA
outpatient_young$agegrp     <- NA
inpatient_old$age           <- NA
inpatient_young$agegrp      <- NA


#assigning age group to children under 10
outpatient_young$agegrp   <- ifelse(outpatient_young$age >= 0 & outpatient_young$age < 5, 1,
                             ifelse(outpatient_young$age >= 5 & outpatient_young$age < 10, 2, NA))
inpatient_young$agegrp    <- ifelse(inpatient_young$age >= 0 & inpatient_young$age < 5, 1,
                             ifelse(inpatient_young$age >= 5 & inpatient_young$age < 10, 2, NA))



# ### SAVING DATASETS ###
# setwd("H:/RA- Lopman/MarketScan/Data for Analysis")
# save(outpatient_old, file = "outpatient_old.rdata")
# save(outpatient_young, file = "outpatient_young.rdata")
# save(inpatient_old, file = "inpatient_old.rdata")
# save(inpatient_young, file = "inpatient_young.rdata")
# 
# ### LOADING DATASETS ###
# setwd("H:/RA- Lopman/MarketScan/Data for Analysis")
# load("outpatient_old.rdata", .GlobalEnv)
# load("outpatient_young.rdata", .GlobalEnv)
# load("inpatient_old.rdata", .GlobalEnv)
# load("inpatient_young.rdata", .GlobalEnv)



### MERGING DATASETS ###

outpatient  <- rbind(outpatient_young, outpatient_old)
inpatient   <- rbind(inpatient_young, inpatient_old)
# 4621 observations total in each dataset
# 21 age groups (10 young, 11 old) x 12 months x 15.5 years = 3,906
# plus vax groups starting Jan 2006 (10.5 (age 0) + 9.5 (age 1)... 1.5 (age 9)) x 12 months = 720
# minus 5 in vax group (b/c already missing/deleted?-see py table) = -5



### ADDITIONAL FORMATTING ###

# ordering age groups
outpatient$agegrp     <- ordered(outpatient$agegrp,
                                 levels = c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13),
                                 labels = c("0-4", "5-9", "10-14", "15-19", "20-24", "25-29", "30-34", "35-39",
                                            "40-44", "45-49", "50-54", "55-59", "60-64"))
inpatient$agegrp      <- ordered(inpatient$agegrp,
                                 levels = c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13),
                                 labels = c("0-4", "5-9", "10-14", "15-19", "20-24", "25-29", "30-34", "35-39",
                                            "40-44", "45-49", "50-54", "55-59", "60-64"))


### NEW VARIABLES ###


# creating new variable describing year starting in July

# making combined year-month variable
library(zoo)
outpatient$date   <- paste(month.abb[as.numeric(outpatient$month)], outpatient$year, sep="-" ) 
outpatient$date   <- as.yearmon(outpatient$date, format = "%b-%Y")
outpatient$date   <- as.Date(outpatient$date)

inpatient$date    <- paste(month.abb[as.numeric(inpatient$month)], inpatient$year, sep="-" ) 
inpatient$date    <- as.yearmon(inpatient$date, format = "%b-%Y")
inpatient$date    <- as.Date(inpatient$date)


# defining year as July - June with rota season defining year (eg. "2008" includes Jan-Jun 2008 rota season)
outpatient$year2    <- ifelse(outpatient$date >= "2001-07-01" & outpatient$date < "2002-07-01", 2002,
                       ifelse(outpatient$date >= "2002-07-01" & outpatient$date < "2003-07-01", 2003,
                       ifelse(outpatient$date >= "2003-07-01" & outpatient$date < "2004-07-01", 2004,
                       ifelse(outpatient$date >= "2004-07-01" & outpatient$date < "2005-07-01", 2005,
                       ifelse(outpatient$date >= "2005-07-01" & outpatient$date < "2006-07-01", 2006,
                       ifelse(outpatient$date >= "2006-07-01" & outpatient$date < "2007-07-01", 2007,
                       ifelse(outpatient$date >= "2007-07-01" & outpatient$date < "2008-07-01", 2008,
                       ifelse(outpatient$date >= "2008-07-01" & outpatient$date < "2009-07-01", 2009,
                       ifelse(outpatient$date >= "2009-07-01" & outpatient$date < "2010-07-01", 2010,
                       ifelse(outpatient$date >= "2010-07-01" & outpatient$date < "2011-07-01", 2011,
                       ifelse(outpatient$date >= "2011-07-01" & outpatient$date < "2012-07-01", 2012,
                       ifelse(outpatient$date >= "2012-07-01" & outpatient$date < "2013-07-01", 2013,
                       ifelse(outpatient$date >= "2013-07-01" & outpatient$date < "2014-07-01", 2014,
                       ifelse(outpatient$date >= "2014-07-01" & outpatient$date < "2015-07-01", 2015, 
                       ifelse(outpatient$date >= "2015-07-01" & outpatient$date < "2016-07-01", 2016, NA)))))))))))))))

inpatient$year2     <- ifelse(inpatient$date >= "2001-07-01" & inpatient$date < "2002-07-01", 2002,
                       ifelse(inpatient$date >= "2002-07-01" & inpatient$date < "2003-07-01", 2003,
                       ifelse(inpatient$date >= "2003-07-01" & inpatient$date < "2004-07-01", 2004,
                       ifelse(inpatient$date >= "2004-07-01" & inpatient$date < "2005-07-01", 2005,
                       ifelse(inpatient$date >= "2005-07-01" & inpatient$date < "2006-07-01", 2006,
                       ifelse(inpatient$date >= "2006-07-01" & inpatient$date < "2007-07-01", 2007,
                       ifelse(inpatient$date >= "2007-07-01" & inpatient$date < "2008-07-01", 2008,
                       ifelse(inpatient$date >= "2008-07-01" & inpatient$date < "2009-07-01", 2009,
                       ifelse(inpatient$date >= "2009-07-01" & inpatient$date < "2010-07-01", 2010,
                       ifelse(inpatient$date >= "2010-07-01" & inpatient$date < "2011-07-01", 2011,
                       ifelse(inpatient$date >= "2011-07-01" & inpatient$date < "2012-07-01", 2012,
                       ifelse(inpatient$date >= "2012-07-01" & inpatient$date < "2013-07-01", 2013,
                       ifelse(inpatient$date >= "2013-07-01" & inpatient$date < "2014-07-01", 2014,
                       ifelse(inpatient$date >= "2014-07-01" & inpatient$date < "2015-07-01", 2015, 
                       ifelse(inpatient$date >= "2015-07-01" & inpatient$date < "2016-07-01", 2016, NA)))))))))))))))


# shifting months so that July is month 1, etc.
outpatient$month2   <- ifelse(outpatient$month == 1, 7,
                       ifelse(outpatient$month == 2, 8,
                       ifelse(outpatient$month == 3, 9,
                       ifelse(outpatient$month == 4, 10,
                       ifelse(outpatient$month == 5, 11,
                       ifelse(outpatient$month == 6, 12,
                       ifelse(outpatient$month == 7, 1,
                       ifelse(outpatient$month == 8, 2,
                       ifelse(outpatient$month == 9, 3,
                       ifelse(outpatient$month == 10, 4,
                       ifelse(outpatient$month == 11, 5,
                       ifelse(outpatient$month == 12, 6, NA))))))))))))
 
inpatient$month2    <- ifelse(inpatient$month == 1, 7,
                       ifelse(inpatient$month == 2, 8,
                       ifelse(inpatient$month == 3, 9,
                       ifelse(inpatient$month == 4, 10,
                       ifelse(inpatient$month == 5, 11,
                       ifelse(inpatient$month == 6, 12,
                       ifelse(inpatient$month == 7, 1,
                       ifelse(inpatient$month == 8, 2,
                       ifelse(inpatient$month == 9, 3,
                       ifelse(inpatient$month == 10, 4,
                       ifelse(inpatient$month == 11, 5,
                       ifelse(inpatient$month == 12, 6, NA))))))))))))


# indicator variable for pre/post vaccine (0 = pre, 1 = post)
outpatient$prepost     <- ifelse(outpatient$year2 < 2007, 0, ifelse(outpatient$year2 > 2007, 1, NA))
inpatient$prepost      <- ifelse(inpatient$year2 < 2007, 0, ifelse(inpatient$year2 > 2007, 1, NA))



# one indicator variable for pre/post-even/post-odd (0 = pre, 1 = post-even, 2 = post-odd)
outpatient$evenodd   <- ifelse(outpatient$year2 <2007, 0, 
                        ifelse((outpatient$year2 == 2008 | outpatient$year2 == 2010 | outpatient$year2 == 2012 | outpatient$year2 == 2014 | outpatient$year2 == 2016), 1, 
                        ifelse((outpatient$year2 == 2009 | outpatient$year2 == 2011 | outpatient$year2 == 2013 | outpatient$year2 == 2015), 2, NA)))
outpatient$evenodd   <- factor(outpatient$evenodd)

inpatient$evenodd    <- ifelse(inpatient$year2 <2007, 0, 
                        ifelse((inpatient$year2 == 2008 | inpatient$year2 == 2010 | inpatient$year2 == 2012 | inpatient$year2 == 2014 | inpatient$year2 == 2016), 1, 
                        ifelse((inpatient$year2 == 2009 | inpatient$year2 == 2011 | inpatient$year2 == 2013 | inpatient$year2 == 2015), 2, NA)))
inpatient$evenodd    <- factor(inpatient$evenodd)



# indicator variable for pre vs individual post years (0 = pre, 1 = 2008, 2 = 2009, 3, = 2010, etc.)
outpatient$ipostyear    <- ifelse(outpatient$year2 < 2007, 0,
                           ifelse(outpatient$year2 == 2008, 1, 
                           ifelse(outpatient$year2 == 2009, 2,
                           ifelse(outpatient$year2 == 2010, 3,
                           ifelse(outpatient$year2 == 2011, 4,
                           ifelse(outpatient$year2 == 2012, 5,
                           ifelse(outpatient$year2 == 2013, 6, 
                           ifelse(outpatient$year2 == 2014, 7,
                           ifelse(outpatient$year2 == 2015, 8, 
                           ifelse(outpatient$year2 == 2016, 9, NA))))))))))
outpatient$ipostyear    <- factor(outpatient$ipostyear)

inpatient$ipostyear     <- ifelse(inpatient$year2 < 2007, 0,
                           ifelse(inpatient$year2 == 2008, 1, 
                           ifelse(inpatient$year2 == 2009, 2,
                           ifelse(inpatient$year2 == 2010, 3,
                           ifelse(inpatient$year2 == 2011, 4,
                           ifelse(inpatient$year2 == 2012, 5,
                           ifelse(inpatient$year2 == 2013, 6,
                           ifelse(inpatient$year2 == 2014, 7, 
                           ifelse(inpatient$year2 == 2015, 8, 
                           ifelse(inpatient$year2 == 2016, 9, NA)))))))))) 
inpatient$ipostyear     <- factor(inpatient$ipostyear)



# indicator variable for pre-2004 vs 2004 and later (0 = pre, 1 = 2004 onward)
outpatient$i2004    <- ifelse(outpatient$year2 < 2004, 0,
                       ifelse(outpatient$year2 >= 2004, 1, NA))

inpatient$i2004     <- ifelse(inpatient$year2 < 2004, 0,
                       ifelse(inpatient$year2 >= 2004, 1, NA))



# alternative age group categories (same as HCUP)
outpatient$agegrp2  <- ifelse(outpatient$agegrp == "0-4", "0-4",
                       ifelse(outpatient$agegrp %in% c("5-9", "10-14", "15-19"), "5-19",
                       ifelse(outpatient$agegrp %in% c("20-24", "25-29","30-34", "35-39","40-44", "45-49","50-54","55-59"), "20-59",
                       ifelse(outpatient$agegrp %in% c("60-64"), "60+", NA))))

inpatient$agegrp2   <- ifelse(inpatient$agegrp == "0-4", "0-4",
                       ifelse(inpatient$agegrp %in% c("5-9", "10-14", "15-19"), "5-19",
                       ifelse(inpatient$agegrp %in% c("20-24", "25-29","30-34", "35-39","40-44", "45-49","50-54","55-59"), "20-59",
                       ifelse(inpatient$agegrp %in% c("60-64"), "60+", NA))))


# alternative age group categories (similar to Gastanaduy, but broke 5-14 into 5-9 and 10-14)
outpatient$agegrp3  <- ifelse(outpatient$agegrp == "0-4", "0-4",
                       ifelse(outpatient$agegrp %in% c("5-9"), "5-9",
                       ifelse(outpatient$agegrp %in% c("10-14"), "10-14",
                       ifelse(outpatient$agegrp %in% c("15-19", "20-24"), "15-24",
                       ifelse(outpatient$agegrp %in% c("25-29","30-34", "35-39","40-44"), "25-44",
                       ifelse(outpatient$agegrp %in% c("45-49","50-54", "55-59", "60-64"), "45-64", NA))))))

inpatient$agegrp3   <- ifelse(inpatient$agegrp == "0-4", "0-4",
                       ifelse(inpatient$agegrp %in% c("5-9"), "5-9",
                       ifelse(inpatient$agegrp %in% c("10-14"), "10-14",
                       ifelse(inpatient$agegrp %in% c("15-19", "20-24"), "15-24",
                       ifelse(inpatient$agegrp %in% c("25-29","30-34", "35-39","40-44"), "25-44",
                       ifelse(inpatient$agegrp %in% c("45-49","50-54", "55-59", "60-64"), "45-64", NA))))))


# alternative age group categories (same as Gastanaduy for 10+, individual years for <10)
# 1) making "agegrp 4" variable to equal age for those under 10 (automatically NA for those 10+)
# 2) making "agegrp 4" variable equal new groups for those 10+ (they previously = NA for "age")

outpatient$agegrp4 = outpatient$age
inpatient$agegrp4  = inpatient$age

outpatient[outpatient$agegrp %in% c("10-14"), "agegrp4"] <- "10-14"
outpatient[outpatient$agegrp %in% c("15-19", "20-24"), "agegrp4"] <- "15-24"
outpatient[outpatient$agegrp %in% c("25-29","30-34", "35-39","40-44"), "agegrp4"] <- "25-44"
outpatient[outpatient$agegrp %in% c("45-49","50-54", "55-59", "60-64"), "agegrp4"] <- "45-64"

inpatient[inpatient$agegrp %in% c("10-14"), "agegrp4"] <- "10-14"
inpatient[inpatient$agegrp %in% c("15-19", "20-24"), "agegrp4"] <- "15-24"
inpatient[inpatient$agegrp %in% c("25-29","30-34", "35-39","40-44"), "agegrp4"] <- "25-44"
inpatient[inpatient$agegrp %in% c("45-49","50-54", "55-59", "60-64"), "agegrp4"] <- "45-64"



# adding sequential variable in datasets to represent time trend
outpatient$time     = outpatient$year + (outpatient$month-1)/12
outpatient$time_sq  = outpatient$time^2
outpatient$time_cu  = outpatient$time^3

inpatient$time      = inpatient$year + (inpatient$month-1)/12
inpatient$time_sq   = inpatient$time^2
inpatient$time_cu   = inpatient$time^3 



# setting reference month as September
outpatient$imonth   <- outpatient$month
outpatient$imonth   <- factor(outpatient$imonth)
outpatient          <- within(outpatient, imonth <- relevel(imonth, ref = "9"))

inpatient$imonth    <- inpatient$month
inpatient$imonth    <- factor(inpatient$imonth)
inpatient           <- within(inpatient, imonth <- relevel(imonth, ref = "9"))



# indicator variable for "early vaxers"-- those vaccinated at age 0 BEFORE July 2006 (Jan-Jun 2006), followed through time
# eg. for year2 = 2006, it will flag age 0, vaccinated Jul-Dec 2005 (= 0 observations) and Jan-Jun 2006 (6 observations)
# eg. for year2 = 2007, it will flag age 1, vaccinated Jul-Dec 2006 (= 0 observations) and Jan-Jun 2007 (6 observations)
outpatient$early_vax <- ifelse((outpatient$age == 0 & outpatient$vax_status == 1 & outpatient$year2 == 2006), 1,
                        ifelse((outpatient$age == 1 & outpatient$vax_status == 1 & outpatient$year2 == 2007), 1,
                        ifelse((outpatient$age == 2 & outpatient$vax_status == 1 & outpatient$year2 == 2008), 1,
                        ifelse((outpatient$age == 3 & outpatient$vax_status == 1 & outpatient$year2 == 2009), 1,
                        ifelse((outpatient$age == 4 & outpatient$vax_status == 1 & outpatient$year2 == 2010), 1,
                        ifelse((outpatient$age == 5 & outpatient$vax_status == 1 & outpatient$year2 == 2011), 1,
                        ifelse((outpatient$age == 6 & outpatient$vax_status == 1 & outpatient$year2 == 2012), 1,
                        ifelse((outpatient$age == 7 & outpatient$vax_status == 1 & outpatient$year2 == 2013), 1,
                        ifelse((outpatient$age == 8 & outpatient$vax_status == 1 & outpatient$year2 == 2014), 1,
                        ifelse((outpatient$age == 9 & outpatient$vax_status == 1 & outpatient$year2 == 2015), 1, 0)))))))))) 

inpatient$early_vax  <- ifelse((inpatient$age == 0 & inpatient$vax_status == 1 & inpatient$year2 == 2006), 1,
                        ifelse((inpatient$age == 1 & inpatient$vax_status == 1 & inpatient$year2 == 2007), 1,
                        ifelse((inpatient$age == 2 & inpatient$vax_status == 1 & inpatient$year2 == 2008), 1,
                        ifelse((inpatient$age == 3 & inpatient$vax_status == 1 & inpatient$year2 == 2009), 1,
                        ifelse((inpatient$age == 4 & inpatient$vax_status == 1 & inpatient$year2 == 2010), 1,
                        ifelse((inpatient$age == 5 & inpatient$vax_status == 1 & inpatient$year2 == 2011), 1,
                        ifelse((inpatient$age == 6 & inpatient$vax_status == 1 & inpatient$year2 == 2012), 1,
                        ifelse((inpatient$age == 7 & inpatient$vax_status == 1 & inpatient$year2 == 2013), 1,
                        ifelse((inpatient$age == 8 & inpatient$vax_status == 1 & inpatient$year2 == 2014), 1,
                        ifelse((inpatient$age == 9 & inpatient$vax_status == 1 & inpatient$year2 == 2015), 1, 0)))))))))) 



# ### SAVING DATASETS ###
# setwd("H:/RA- Lopman/MarketScan/Data for Analysis")
# save(outpatient, file = "outpatient.rdata")
# save(inpatient, file = "inpatient.rdata")
# 
# 
# ### LOADING DATASETS ###
# setwd("H:/RA- Lopman/MarketScan/Data for Analysis")
# load("outpatient.rdata", .GlobalEnv)
# load("inpatient.rdata", .GlobalEnv)



### SUBSETTING THE DATA ###

inpatient_no_early_vax  <- inpatient[ which(inpatient$early_vax != 1), ]
outpatient_no_early_vax <- outpatient[ which(outpatient$early_vax != 1), ]
# full outpatient/inpatient dataset has 4621, subset a has 4566
# dropped b/c of early vax: 6 mo x 10 yrs (2006-2015, age out by 2016) - 5 (b/c already missing/deleted?-see py table) = 5
write.csv(inpatient_no_early_vax, "H:/RA- Lopman/MarketScan/Data for Analysis/inpatient_no_early_vax.csv")
write.csv(outpatient_no_early_vax, "H:/RA- Lopman/MarketScan/Data for Analysis/outpatient_no_early_vax.csv")

# creating data file without year2 "2007" (July 2006 - June 2007), without Jan-Jun 2001 (year2 NAs) and without the early vaxers
inpatient_a   <- inpatient_no_early_vax[ which(inpatient_no_early_vax$year2 != 2007 | inpatient_no_early_vax$year2 != NA), ]
outpatient_a  <- outpatient_no_early_vax[ which(outpatient_no_early_vax$year2 != 2007 | outpatient_no_early_vax$year2 != NA), ]
# full outpatient/inpatient_no_early_vax dataset has 4566, subset a has 4176
# dropped for 2007: 12 x 11 (age grps 10+) + 12 x 10 (ages <10) + 12 x 1 (vax 0 yr olds) = 264
# dropped b/c NA (Jan-Jun 2001): 6 x 11 (age grps 10+) + 6 x 10 (ages <10) = 126 
# dropped 390 total = 4176 remaining in dataset

# creating data file with ONLY 2007 and without early vaxers
inpatient_2007   <- inpatient_no_early_vax[ which(inpatient_no_early_vax$year2 == 2007), ] 
outpatient_2007  <- outpatient_no_early_vax[ which(outpatient_no_early_vax$year2 == 2007), ]
# 12 x 11 (age grps 10+) + 12 x 10 (ages <10) + 12 x 1 (vax 0 yr olds) = 264 observations

# creating data file with ONLY 2007 and with ONLY UNVACCINATED individuals
inpatient_2007_uv   <- inpatient_no_early_vax[ which(inpatient_no_early_vax$year2 == 2007  & inpatient_no_early_vax$vax_status == 0), ] 
outpatient_2007_uv  <- outpatient_no_early_vax[ which(outpatient_no_early_vax$year2 == 2007 & outpatient_no_early_vax$vax_status == 0), ]
# 12 x 11 (age grps 10+) + 12 x 10 (ages <10) = 252 observations

# creating data file for only rota season (Jan-Jun), without 2007
inpatient_rs    <- inpatient_a[inpatient_a$month %in% c(1,2,3,4,5,6), ]
outpatient_rs   <- outpatient_a[outpatient_a$month %in% c(1,2,3,4,5,6), ]

# setting reference month to June for data files for only rota season 
inpatient_rs    <- within(inpatient_rs, imonth <- relevel(imonth, ref = "6"))
outpatient_rs   <- within(outpatient_rs, imonth <- relevel(imonth, ref = "6"))


#KEEP
in_0to4_a      <- inpatient_a[ which(inpatient_a$agegrp3 == "0-4"), ]
in_5to9_a      <- inpatient_a[ which(inpatient_a$agegrp3 == "5-9"), ]
in_10to14_a    <- inpatient_a[ which(inpatient_a$agegrp3 == "10-14"), ]
in_15to24_a    <- inpatient_a[ which(inpatient_a$agegrp3 == "15-24"), ]
in_25to44_a    <- inpatient_a[ which(inpatient_a$agegrp3 == "25-44"), ]
in_45to64_a    <- inpatient_a[ which(inpatient_a$agegrp3 == "45-64"), ]


# subsetting data files for the two time periods-- pre and post vaccine

#KEEP
in_post       <- inpatient_a[inpatient_a$year2 %in% c(2008, 2009, 2010, 2011, 2012, 2013, 2014, 2015, 2016), ]
in_post_0     <- in_post[ which(in_post$age == 0), ]
in_post_1     <- in_post[ which(in_post$age == 1), ]
in_post_2     <- in_post[ which(in_post$age == 2), ]
in_post_3     <- in_post[ which(in_post$age == 3), ]
in_post_4     <- in_post[ which(in_post$age == 4), ]
in_post_0to4_vax_status <- in_post[ which(in_post$agegrp3 == "0-4"), ]
in_post_5to9_vax_status <- in_post[ which(in_post$agegrp3 == "5-9"), ]

#KEEP
in_rs_post            <- inpatient_rs[inpatient_rs$year2 %in% c(2008, 2009, 2010, 2011, 2012, 2013, 2014, 2015, 2016), ] 
in_rs_post_0to4       <- in_rs_post[ which(in_rs_post$agegrp == "0-4"), ]
in_rs_post_2008_0to4  <- in_rs_post_0to4[ which(in_rs_post_0to4$year2 == 2008), ]
in_rs_post_2009_0to4  <- in_rs_post_0to4[ which(in_rs_post_0to4$year2 == 2009), ]
in_rs_post_2010_0to4  <- in_rs_post_0to4[ which(in_rs_post_0to4$year2 == 2010), ]
in_rs_post_2011_0to4  <- in_rs_post_0to4[ which(in_rs_post_0to4$year2 == 2011), ]
in_rs_post_2012_0to4  <- in_rs_post_0to4[ which(in_rs_post_0to4$year2 == 2012), ]
in_rs_post_2013_0to4  <- in_rs_post_0to4[ which(in_rs_post_0to4$year2 == 2013), ]
in_rs_post_2014_0to4  <- in_rs_post_0to4[ which(in_rs_post_0to4$year2 == 2014), ]
in_rs_post_2015_0to4  <- in_rs_post_0to4[ which(in_rs_post_0to4$year2 == 2015), ]
in_rs_post_2016_0to4  <- in_rs_post_0to4[ which(in_rs_post_0to4$year2 == 2016), ]

#KEEP
in_uv       <- inpatient_a[ which(inpatient_a$vax_status == 0), ]
in_0_uv       <- inpatient_a[ which(inpatient_a$vax_status == 0 & inpatient_a$age == 0), ]
in_1_uv       <- inpatient_a[ which(inpatient_a$vax_status == 0 & inpatient_a$age == 1), ]
in_2_uv       <- inpatient_a[ which(inpatient_a$vax_status == 0 & inpatient_a$age == 2), ]
in_3_uv       <- inpatient_a[ which(inpatient_a$vax_status == 0 & inpatient_a$age == 3), ]
in_4_uv       <- inpatient_a[ which(inpatient_a$vax_status == 0 & inpatient_a$age == 4), ]
in_5_uv       <- inpatient_a[ which(inpatient_a$vax_status == 0 & inpatient_a$age == 5), ]
in_6_uv       <- inpatient_a[ which(inpatient_a$vax_status == 0 & inpatient_a$age == 6), ]
in_7_uv       <- inpatient_a[ which(inpatient_a$vax_status == 0 & inpatient_a$age == 7), ]
in_8_uv       <- inpatient_a[ which(inpatient_a$vax_status == 0 & inpatient_a$age == 8), ]
in_9_uv       <- inpatient_a[ which(inpatient_a$vax_status == 0 & inpatient_a$age == 9), ]
in_0to4_uv    <- inpatient_a[ which(inpatient_a$vax_status == 0 & inpatient_a$agegrp == "0-4"), ]
in_5to9_uv    <- inpatient_a[ which(inpatient_a$vax_status == 0 & inpatient_a$agegrp == "5-9"), ]

#KEEP
in_rs_uv              <- inpatient_rs[ which(inpatient_rs$vax_status == 0), ]
in_rs_0to4_uv         <- inpatient_rs[ which(inpatient_rs$vax_status == 0 & inpatient_rs$agegrp == "0-4"), ]
in_rs_2008_0to4_uv    <- in_rs_0to4_uv[ which(in_rs_0to4_uv$prepost == 0 | in_rs_0to4_uv$year2 == 2008), ]
in_rs_2009_0to4_uv    <- in_rs_0to4_uv[ which(in_rs_0to4_uv$prepost == 0 | in_rs_0to4_uv$year2 == 2009), ]
in_rs_2010_0to4_uv    <- in_rs_0to4_uv[ which(in_rs_0to4_uv$prepost == 0 | in_rs_0to4_uv$year2 == 2010), ]
in_rs_2011_0to4_uv    <- in_rs_0to4_uv[ which(in_rs_0to4_uv$prepost == 0 | in_rs_0to4_uv$year2 == 2011), ]
in_rs_2012_0to4_uv    <- in_rs_0to4_uv[ which(in_rs_0to4_uv$prepost == 0 | in_rs_0to4_uv$year2 == 2012), ]
in_rs_2013_0to4_uv    <- in_rs_0to4_uv[ which(in_rs_0to4_uv$prepost == 0 | in_rs_0to4_uv$year2 == 2013), ]
in_rs_2014_0to4_uv    <- in_rs_0to4_uv[ which(in_rs_0to4_uv$prepost == 0 | in_rs_0to4_uv$year2 == 2014), ]
in_rs_2015_0to4_uv    <- in_rs_0to4_uv[ which(in_rs_0to4_uv$prepost == 0 | in_rs_0to4_uv$year2 == 2015), ]
in_rs_2016_0to4_uv    <- in_rs_0to4_uv[ which(in_rs_0to4_uv$prepost == 0 | in_rs_0to4_uv$year2 == 2016), ]


#KEEP
out_post      <- outpatient_a[outpatient_a$year2 %in% c(2008, 2009, 2010, 2011, 2012, 2013, 2014, 2015, 2016), ]
out_post_0    <- out_post[ which(out_post$age == 0), ]
out_post_1    <- out_post[ which(out_post$age == 1), ]
out_post_2    <- out_post[ which(out_post$age == 2), ]
out_post_3    <- out_post[ which(out_post$age == 3), ]
out_post_4    <- out_post[ which(out_post$age == 4), ]
out_post_0to4_vax_status <- out_post[ which(out_post$agegrp3 == "0-4"), ]
out_post_5to9_vax_status <- out_post[ which(out_post$agegrp3 == "5-9"), ]

#KEEP
out_rs_post           <- outpatient_rs[outpatient_rs$year2 %in% c(2008, 2009, 2010, 2011, 2012, 2013, 2014, 2015, 2016), ] 
out_rs_post_0to4      <- out_rs_post[ which(out_rs_post$agegrp == "0-4"), ]
out_rs_post_2008_0to4 <- out_rs_post_0to4[ which(out_rs_post_0to4$year2 == 2008), ]
out_rs_post_2009_0to4 <- out_rs_post_0to4[ which(out_rs_post_0to4$year2 == 2009), ]
out_rs_post_2010_0to4 <- out_rs_post_0to4[ which(out_rs_post_0to4$year2 == 2010), ]
out_rs_post_2011_0to4 <- out_rs_post_0to4[ which(out_rs_post_0to4$year2 == 2011), ]
out_rs_post_2012_0to4 <- out_rs_post_0to4[ which(out_rs_post_0to4$year2 == 2012), ]
out_rs_post_2013_0to4 <- out_rs_post_0to4[ which(out_rs_post_0to4$year2 == 2013), ]
out_rs_post_2014_0to4 <- out_rs_post_0to4[ which(out_rs_post_0to4$year2 == 2014), ]
out_rs_post_2015_0to4 <- out_rs_post_0to4[ which(out_rs_post_0to4$year2 == 2015), ]
out_rs_post_2016_0to4 <- out_rs_post_0to4[ which(out_rs_post_0to4$year2 == 2016), ]

#KEEP
out_rs_uv              <- outpatient_rs[ which(outpatient_rs$vax_status == 0), ]
out_rs_0to4_uv         <- outpatient_rs[ which(outpatient_rs$vax_status == 0 & outpatient_rs$agegrp == "0-4"), ]
out_rs_2008_0to4_uv    <- out_rs_0to4_uv[ which(out_rs_0to4_uv$prepost == 0 | out_rs_0to4_uv$year2 == 2008), ]
out_rs_2009_0to4_uv    <- out_rs_0to4_uv[ which(out_rs_0to4_uv$prepost == 0 | out_rs_0to4_uv$year2 == 2009), ]
out_rs_2010_0to4_uv    <- out_rs_0to4_uv[ which(out_rs_0to4_uv$prepost == 0 | out_rs_0to4_uv$year2 == 2010), ]
out_rs_2011_0to4_uv    <- out_rs_0to4_uv[ which(out_rs_0to4_uv$prepost == 0 | out_rs_0to4_uv$year2 == 2011), ]
out_rs_2012_0to4_uv    <- out_rs_0to4_uv[ which(out_rs_0to4_uv$prepost == 0 | out_rs_0to4_uv$year2 == 2012), ]
out_rs_2013_0to4_uv    <- out_rs_0to4_uv[ which(out_rs_0to4_uv$prepost == 0 | out_rs_0to4_uv$year2 == 2013), ]
out_rs_2014_0to4_uv    <- out_rs_0to4_uv[ which(out_rs_0to4_uv$prepost == 0 | out_rs_0to4_uv$year2 == 2014), ]
out_rs_2015_0to4_uv    <- out_rs_0to4_uv[ which(out_rs_0to4_uv$prepost == 0 | out_rs_0to4_uv$year2 == 2015), ]
out_rs_2016_0to4_uv    <- out_rs_0to4_uv[ which(out_rs_0to4_uv$prepost == 0 | out_rs_0to4_uv$year2 == 2016), ]



### merging the dataset so there is one observation per period for each age group ###
out_agegrp3_merge <- ddply(outpatient_a, .(year2, month2, agegrp3, imonth, time, time_sq, date), 
                           summarize, count_age = sum(count_age, na.rm = TRUE),
                           py = sum(py, na.rm = TRUE))
in_agegrp3_merge  <- ddply(inpatient_a, .(year2, month2, agegrp3, imonth, time, time_sq, date), 
                           summarize, count_rota = sum(count_rota, na.rm = TRUE), count_age = sum(count_age, na.rm = TRUE),
                           py = sum(py, na.rm = TRUE))
# 6 age groups x 14 years (b/c transition year excluded) x 12 months = 1008 observations

out_post_agegrp3_merge_uv <- ddply(out_post_uv, .(year2, month2, agegrp3, imonth, time, time_sq, date), 
                                   summarize, count_age = sum(count_age, na.rm = TRUE),
                                   py = sum(py, na.rm = TRUE))
in_post_agegrp3_merge_uv  <- ddply(in_post_uv, .(year2, month2, agegrp3, imonth, time, time_sq, date), 
                                   summarize, count_rota = sum(count_rota, na.rm = TRUE), count_age = sum(count_age, na.rm = TRUE),
                                   py = sum(py, na.rm = TRUE))
# 6 age groups x 9 years x 12 months = 648 observations


out_2007_agegrp3_merge <- ddply(outpatient_2007, .(year2, month2, agegrp3, imonth, time, time_sq, date), 
                                summarize, count_age = sum(count_age, na.rm = TRUE),
                                py = sum(py, na.rm = TRUE))
in_2007_agegrp3_merge  <- ddply(inpatient_2007, .(year2, month2, agegrp3, imonth, time, time_sq, date), 
                                summarize, count_rota = sum(count_rota, na.rm = TRUE), count_age = sum(count_age, na.rm = TRUE),
                                py = sum(py, na.rm = TRUE))
# 6 age groups x 1 years x 12 months = 72 observations


out_2007_agegrp3_merge_uv <- ddply(outpatient_2007_uv, .(year2, month2, agegrp3, imonth, time, time_sq, date), 
                                   summarize, count_age = sum(count_age, na.rm = TRUE),
                                   py = sum(py, na.rm = TRUE))
in_2007_agegrp3_merge_uv  <- ddply(inpatient_2007_uv, .(year2, month2, agegrp3, imonth, time, time_sq, date), 
                                   summarize, count_rota = sum(count_rota, na.rm = TRUE), count_age = sum(count_age, na.rm = TRUE),
                                   py = sum(py, na.rm = TRUE))


out_pre_agegrp3_merge   <- out_agegrp3_merge[out_agegrp3_merge$year2 %in% c(2002, 2003, 2004, 2005, 2006), ]
out_post_agegrp3_merge  <- out_agegrp3_merge[out_agegrp3_merge$year2 %in% c(2008, 2009, 2010, 2011, 2012, 2013, 2014, 2015, 2016), ]
in_pre_agegrp3_merge    <- in_agegrp3_merge[in_agegrp3_merge$year2 %in% c(2002, 2003, 2004, 2005, 2006), ]
in_post_agegrp3_merge   <- in_agegrp3_merge[in_agegrp3_merge$year2 %in% c(2008, 2009, 2010, 2011, 2012, 2013, 2014, 2015, 2016), ]

out_pre_0to4     <- out_pre_agegrp3_merge [ which(out_pre_agegrp3_merge$agegrp3 == "0-4"), ]
out_pre_5to9     <- out_pre_agegrp3_merge [ which(out_pre_agegrp3_merge$agegrp3 == "5-9"), ]
out_pre_10to14   <- out_pre_agegrp3_merge [ which(out_pre_agegrp3_merge$agegrp3 == "10-14"), ]
out_pre_15to24   <- out_pre_agegrp3_merge [ which(out_pre_agegrp3_merge$agegrp3 == "15-24"), ]
out_pre_25to44   <- out_pre_agegrp3_merge [ which(out_pre_agegrp3_merge$agegrp3 == "25-44"), ]
out_pre_45to64   <- out_pre_agegrp3_merge [ which(out_pre_agegrp3_merge$agegrp3 == "45-64"), ]

in_pre_0to4     <- in_pre_agegrp3_merge [ which(in_pre_agegrp3_merge$agegrp3 == "0-4"), ]
in_pre_5to9     <- in_pre_agegrp3_merge [ which(in_pre_agegrp3_merge$agegrp3 == "5-9"), ]
in_pre_10to14   <- in_pre_agegrp3_merge [ which(in_pre_agegrp3_merge$agegrp3 == "10-14"), ]
in_pre_15to24   <- in_pre_agegrp3_merge [ which(in_pre_agegrp3_merge$agegrp3 == "15-24"), ]
in_pre_25to44   <- in_pre_agegrp3_merge [ which(in_pre_agegrp3_merge$agegrp3 == "25-44"), ]
in_pre_45to64   <- in_pre_agegrp3_merge [ which(in_pre_agegrp3_merge$agegrp3 == "45-64"), ]

out_post_0to4   <- out_post_agegrp3_merge [ which(out_post_agegrp3_merge$agegrp3 == "0-4"), ]
out_post_5to9   <- out_post_agegrp3_merge [ which(out_post_agegrp3_merge$agegrp3 == "5-9"), ]
out_post_10to14 <- out_post_agegrp3_merge [ which(out_post_agegrp3_merge$agegrp3 == "10-14"), ]
out_post_15to24 <- out_post_agegrp3_merge [ which(out_post_agegrp3_merge$agegrp3 == "15-24"), ]
out_post_25to44 <- out_post_agegrp3_merge [ which(out_post_agegrp3_merge$agegrp3 == "25-44"), ]
out_post_45to64 <- out_post_agegrp3_merge [ which(out_post_agegrp3_merge$agegrp3 == "45-64"), ]

out_post_0to4_uv   <- out_post_agegrp3_merge_uv [ which(out_post_agegrp3_merge_uv$agegrp3 == "0-4"), ]
out_post_5to9_uv   <- out_post_agegrp3_merge_uv [ which(out_post_agegrp3_merge_uv$agegrp3 == "5-9"), ]

in_post_0to4    <- in_post_agegrp3_merge [ which(in_post_agegrp3_merge$agegrp3 == "0-4"), ]
in_post_5to9    <- in_post_agegrp3_merge [ which(in_post_agegrp3_merge$agegrp3 == "5-9"), ]
in_post_10to14  <- in_post_agegrp3_merge [ which(in_post_agegrp3_merge$agegrp3 == "10-14"), ]
in_post_15to24  <- in_post_agegrp3_merge [ which(in_post_agegrp3_merge$agegrp3 == "15-24"), ]
in_post_25to44  <- in_post_agegrp3_merge [ which(in_post_agegrp3_merge$agegrp3 == "25-44"), ]
in_post_45to64  <- in_post_agegrp3_merge [ which(in_post_agegrp3_merge$agegrp3 == "45-64"), ]

in_post_uv      <- in_post[ which(in_post$vax_status == 0), ]
in_post_0to4_uv <- in_post_agegrp3_merge_uv [ which(in_post_agegrp3_merge_uv$agegrp3 == "0-4"), ]
in_post_5to9_uv <- in_post_agegrp3_merge_uv [ which(in_post_agegrp3_merge_uv$agegrp3 == "5-9"), ]

out_2007_0to4   <- out_2007_agegrp3_merge [ which(out_2007_agegrp3_merge$agegrp3 == "0-4"), ]
out_2007_5to9   <- out_2007_agegrp3_merge [ which(out_2007_agegrp3_merge$agegrp3 == "5-9"), ]
out_2007_10to14 <- out_2007_agegrp3_merge [ which(out_2007_agegrp3_merge$agegrp3 == "10-14"), ]
out_2007_15to24 <- out_2007_agegrp3_merge [ which(out_2007_agegrp3_merge$agegrp3 == "15-24"), ]
out_2007_25to44 <- out_2007_agegrp3_merge [ which(out_2007_agegrp3_merge$agegrp3 == "25-44"), ]
out_2007_45to64 <- out_2007_agegrp3_merge [ which(out_2007_agegrp3_merge$agegrp3 == "45-64"), ]

out_2007_0to4_uv   <- out_2007_agegrp3_merge_uv [ which(out_2007_agegrp3_merge_uv$agegrp3 == "0-4"), ]
out_2007_5to9_uv   <- out_2007_agegrp3_merge_uv [ which(out_2007_agegrp3_merge_uv$agegrp3 == "5-9"), ]

in_2007_0to4    <- in_2007_agegrp3_merge [ which(in_2007_agegrp3_merge$agegrp3 == "0-4"), ]
in_2007_5to9    <- in_2007_agegrp3_merge [ which(in_2007_agegrp3_merge$agegrp3 == "5-9"), ]
in_2007_10to14  <- in_2007_agegrp3_merge [ which(in_2007_agegrp3_merge$agegrp3 == "10-14"), ]
in_2007_15to24  <- in_2007_agegrp3_merge [ which(in_2007_agegrp3_merge$agegrp3 == "15-24"), ]
in_2007_25to44  <- in_2007_agegrp3_merge [ which(in_2007_agegrp3_merge$agegrp3 == "25-44"), ]
in_2007_45to64  <- in_2007_agegrp3_merge [ which(in_2007_agegrp3_merge$agegrp3 == "45-64"), ]

in_2007_0to4_uv   <- in_2007_agegrp3_merge_uv [ which(in_2007_agegrp3_merge_uv$agegrp3 == "0-4"), ]
in_2007_5to9_uv   <- in_2007_agegrp3_merge_uv [ which(in_2007_agegrp3_merge_uv$agegrp3 == "5-9"), ]





# ### SAVING SUBSETTED DATASETS ###
# setwd("H:/RA- Lopman/MarketScan/Data for Analysis")
# save(outpatient_no_early_vax, file = "outpatient_no_early_vax.rdata")
# save(inpatient_no_early_vax, file = "inpatient_no_early_vax.rdata")
# save(outpatient_a, file = "outpatient_a.rdata")
# save(outpatient_rs, file = "outpatient_rs.rdata")


#####################################################################################
#####################################################################################
#                                                                                   #
#                                 DATA EXPLORATION                                  #
#                                                                                   #
#####################################################################################
#####################################################################################


### IDENTIFYING KINKS/ISSUES ###

# listing observations w/ "NA"
outpatient_no_early_vax[!complete.cases(outpatient_no_early_vax$rate_age),]
inpatient_no_early_vax[!complete.cases(inpatient_no_early_vax$rate_age),]
# none!(are some if looking at outpatient (before removing the early vaxers))


str(outpatient)
summary(outpatient_no_early_vax)
str(inpatient)
summary(inpatient_no_early_vax)

mean(outpatient$rate_age, na.rm = T)
mean(inpatient$rate_age)
mean(outpatient$rate_rota)

sum(inpatient$count_rota, na.rm = T)


# exploring py in each age group to identify issues

out_py_year_sum <- with(outpatient_no_early_vax, (aggregate(py ~ agegrp + year, FUN=sum)))
write.csv(out_py_year_sum, "H:/RA- Lopman/MarketScan/Data for Analysis/out_py_year_sum.csv")
out_py_year_imonth_sum <- with(outpatient_no_early_vax, (aggregate(py ~ agegrp + year + imonth, FUN=sum)))
write.csv(out_py_year_imonth_sum, "H:/RA- Lopman/MarketScan/Data for Analysis/out_py_year_imonth_sum.csv")
out_py_year_sum_vax <- with(outpatient_no_early_vax, (aggregate(py ~ agegrp + year + vax_status, FUN=sum)))
write.csv(out_py_year_sum_vax, "H:/RA- Lopman/MarketScan/Data for Analysis/out_py_year_sum_vax.csv")
out_py_year2_sum_vax <- with(outpatient_no_early_vax, (aggregate(py ~ agegrp + year2 + vax_status, FUN=sum)))
write.csv(out_py_year2_sum_vax, "H:/RA- Lopman/MarketScan/Data for Analysis/out_py_year2_sum_vax.csv")
out_py_year_sum_agegrp4 <- with(outpatient_no_early_vax, (aggregate(py ~ agegrp4 + year, FUN=sum)))
write.csv(out_py_year_sum_agegrp4, "H:/RA- Lopman/MarketScan/Data for Analysis/out_py_year_sum_agegrp4.csv")

in_py_year_vax <- with(inpatient_no_early_vax, (aggregate(py ~ agegrp + year + vax_status, FUN=mean)))
write.csv(in_py_year_vax, "H:/RA- Lopman/MarketScan/Data for Analysis/in_py_year_vax.csv")


# calculating total number of cases
out_count_age_agegrp  <- with(outatient_no_early_vax, (aggregate(count_age ~ agegrp, FUN=sum)))
out_count_rota_agegrp <- with(outatient_no_early_vax, (aggregate(count_rota ~ agegrp, FUN=sum)))
in_count_rota_agegrp  <- with(inpatient_no_early_vax, (aggregate(count_rota ~ agegrp, FUN=sum)))

# calculating total number of cases per month by age group
in_count_rota_agegrp_month  <- with(inpatient_no_early_vax, (aggregate(count_rota ~ agegrp3 + month, FUN=sum)))
  write.csv(in_count_rota_agegrp_month, "H:/RA- Lopman/MarketScan/Data for Analysis/in_count_rota_agegrp_month.csv")
in_count_rota_agegrp4       <- with(inpatient_no_early_vax, (aggregate(count_rota ~ agegrp4, FUN=sum)))

in_count_age_agegrp_month   <- with(inpatient_no_early_vax, (aggregate(count_age ~ agegrp3 + month, FUN=sum))) 
  write.csv(in_count_age_agegrp_month, "H:/RA- Lopman/MarketScan/Data for Analysis/in_count_age_agegrp_month.csv")
in_count_age_agegrp4        <- with(inpatient_no_early_vax, (aggregate(count_age ~ agegrp4, FUN=sum)))


###########################################################################
#            CALCULATING WEIGHTED AVERAGES (WEIGHTED BY P-Y)              #
###########################################################################

##### INPATIENT RVGE DATA #####
###############################

# monthly time series by agegrp3
in_timeseries_rvge_agegrp3 <- ddply(inpatient_no_early_vax, .(date, agegrp3), function(x) data.frame(wgt_avg_rvge=weighted.mean(x$rate_rota, x$py)))
write.csv(in_timeseries_rvge_agegrp3, "H:/RA- Lopman/MarketScan/Data for Analysis/in_timeseries_rvge_agegrp3.csv")
# monthly time series by agegrp3 and vax status
in_timeseries_rvge_agegrp3_vax <- ddply(inpatient_no_early_vax, .(date, vax_status, agegrp3), function(x) data.frame(wgt_avg_rvge=weighted.mean(x$rate_rota, x$py)))
write.csv(in_timeseries_rvge_agegrp3_vax, "H:/RA- Lopman/MarketScan/Data for Analysis/in_timeseries_rvge_agegrp3_vax.csv")
# monthly time series by agegrp4 and vax status
in_timeseries_rvge_agegrp4_vax <- ddply(inpatient_no_early_vax, .(date, vax_status, agegrp4), function(x) data.frame(wgt_avg_rvge=weighted.mean(x$rate_rota, x$py)))

# DC taking vax_status from the above out, we can caculate the marginal weight average across the vaccination status.
in_timeseries_rvge_agegrp4_marginvax <- ddply(inpatient_no_early_vax, .(date,  agegrp4), function(x) data.frame(wgt_avg_rvge=weighted.mean(x$rate_rota, x$py)))

write.csv(in_timeseries_rvge_agegrp4_vax, "H:/RA- Lopman/MarketScan/Data for Analysis/in_timeseries_rvge_agegrp4_vax.csv")
# monthly time series for everyone combined
in_timeseries_rvge <- ddply(inpatient_no_early_vax, .(date), function(x) data.frame(wgt_avg_rvge=weighted.mean(x$rate_rota, x$py)))
write.csv(in_timeseries_rvge, "H:/RA- Lopman/MarketScan/Data for Analysis/in_timeseries_rvge.csv")

# plotting time series
# pulling out age groups
in_rvge_0_ts  <- in_timeseries_rvge_agegrp4_vax[ which(in_timeseries_rvge_agegrp4_vax$agegrp4 == "0"), ]
in_rvge_1_ts  <- in_timeseries_rvge_agegrp4_vax[ which(in_timeseries_rvge_agegrp4_vax$agegrp4 == "1"), ]
in_rvge_2_ts  <- in_timeseries_rvge_agegrp4_vax[ which(in_timeseries_rvge_agegrp4_vax$agegrp4 == "2"), ]
in_rvge_3_ts  <- in_timeseries_rvge_agegrp4_vax[ which(in_timeseries_rvge_agegrp4_vax$agegrp4 == "3"), ]
in_rvge_4_ts  <- in_timeseries_rvge_agegrp4_vax[ which(in_timeseries_rvge_agegrp4_vax$agegrp4 == "4"), ]

# DC, marginal of vaccination status
in_rvge_0_ts_marginvax  <- in_timeseries_rvge_agegrp4_marginvax[ which(in_timeseries_rvge_agegrp4_marginvax$agegrp4 == "0"), ]
in_rvge_1_ts_marginvax  <- in_timeseries_rvge_agegrp4_marginvax[ which(in_timeseries_rvge_agegrp4_marginvax$agegrp4 == "1"), ]
in_rvge_2_ts_marginvax  <- in_timeseries_rvge_agegrp4_marginvax[ which(in_timeseries_rvge_agegrp4_marginvax$agegrp4 == "2"), ]
in_rvge_3_ts_marginvax  <- in_timeseries_rvge_agegrp4_marginvax[ which(in_timeseries_rvge_agegrp4_marginvax$agegrp4 == "3"), ]
in_rvge_4_ts_marginvax  <- in_timeseries_rvge_agegrp4_marginvax[ which(in_timeseries_rvge_agegrp4_marginvax$agegrp4 == "4"), ]


in_rvge_0to4_ts    <- in_timeseries_rvge_agegrp3_vax[ which(in_timeseries_rvge_agegrp3_vax$agegrp3 == "0-4"), ]
in_rvge_5to9_ts    <- in_timeseries_rvge_agegrp3_vax[ which(in_timeseries_rvge_agegrp3_vax$agegrp3 == "5-9"), ]
in_rvge_10to14_ts  <- in_timeseries_rvge_agegrp3[ which(in_timeseries_rvge_agegrp3$agegrp3 == "10-14"), ]
in_rvge_15to24_ts  <- in_timeseries_rvge_agegrp3[ which(in_timeseries_rvge_agegrp3$agegrp3 == "15-24"), ]
in_rvge_25to44_ts  <- in_timeseries_rvge_agegrp3[ which(in_timeseries_rvge_agegrp3$agegrp3 == "25-44"), ]
in_rvge_45to64_ts  <- in_timeseries_rvge_agegrp3[ which(in_timeseries_rvge_agegrp3$agegrp3 == "45-64"), ]

####### USES MOVING AVERAGE ########
### 0 year age group ###
# separating vax and unvax into separate data files
in_rvge_0_ts_unvax = in_rvge_0_ts[ which(in_rvge_0_ts$vax_status == 0), ]
in_rvge_0_ts_vax   = in_rvge_0_ts[ which(in_rvge_0_ts$vax_status == 1), ]
# calculating rolling means for the two variables
in_rvge_0_ts_unvax$roll_unvax = rollmean(in_rvge_0_ts_unvax$wgt_avg_rvge, 3, na.pad=TRUE)
in_rvge_0_ts_vax$roll_vax     = rollmean(in_rvge_0_ts_vax$wgt_avg_rvge, 3, na.pad=TRUE)

# DC marginal of vaccinate status
in_rvge_0_ts_marginvax$roll_marginvax = rollmean(in_rvge_0_ts_marginvax$wgt_avg_rvge, 3, na.pad=TRUE)


# merging files together
in_rvge_0_ts_separate  <- merge(in_rvge_0_ts_unvax, in_rvge_0_ts_vax, by="date", all = TRUE) 

# DC merge marginal vaccine status with the data
in_rvge_0_ts_separate$roll_marginvax <- in_rvge_0_ts_marginvax$roll_marginvax

# plotting
# png("H:/RA- Lopman/MarketScan/Analysis/RVGE timeseries 0 years.png",    # create PNG for the timeseries
#     width = 5,        # 5 x 300 pixels
#     height = 5,
#     units="in",
#     res = 2000,            # 300 pixels per inch
#     pointsize = 11)        # smaller font size
Fig_1a <- ggplot(in_rvge_0_ts_separate, aes(x = date, y = wgt_avg_rvge.x)) + 
  geom_line(aes(y = roll_unvax, colour="blue3"), size = 1) +
  geom_line(aes(y = roll_vax, colour="orangered"), size = 1) +
  geom_line(aes(y = roll_marginvax, colour="green"), size = 1) +
  labs(x=" ", y="Hospitalization Rate", fill="Age Group") +
  ggtitle("A. Less than 1 year of age") +
  scale_x_date(limits = as.Date(c('2001-06-01','2016-06-01')), date_breaks = "1 year", date_labels = "%Y") +
  scale_colour_manual(labels = c("Unvaccinated", "Vaccinated", "Overall"), values = c("blue3", "orangered", "green")) +
  geom_vline(xintercept = as.numeric(as.Date("2006-07-01")), linetype="dotted") +
  theme(axis.title = element_text(colour="black",family = "Helvetica", size = rel(1)),
        axis.line = element_line(size = .5,colour = "azure4"), 
        panel.background = element_rect(fill = "white"),
        axis.text.x=element_blank(),
        plot.title = element_text(size=11),
        legend.title=element_blank(),
        legend.key = element_rect(fill = "white"),
        legend.justification = c(1, 1), legend.position = c(1, 1)
        )
Fig_1a

ggplot(in_rvge_0_ts_separate, aes(x = date, y = wgt_avg_rvge.x)) + 
  geom_line(aes(y = roll_unvax),  colour="blue3", size = 1) +
  geom_line(aes(y = roll_vax),  colour="orangered", size = 1) +
 geom_line(aes(y = roll_marginvax),  colour="green", size = 1)+
  labs(x=" ", y="Hospitalization Rate", fill="Age Group") +
  ggtitle("A. Less than 1 year of age") +
  scale_x_date(limits = as.Date(c('2001-06-01','2016-06-01')), date_breaks = "1 year", date_labels = "%Y") +

  geom_vline(xintercept = as.numeric(as.Date("2006-07-01")), linetype="dotted") +
  theme(axis.title = element_text(colour="black",family = "Helvetica", size = rel(1)),
        axis.line = element_line(size = .5,colour = "azure4"), 
        panel.background = element_rect(fill = "white"),
        axis.text.x=element_blank(),
        plot.title = element_text(size=11),
        legend.title=element_blank(),
        legend.key = element_rect(fill = "white"),
        legend.justification = c(1, 1), legend.position = c(1, 1)
  )

#dev.off()




### 1 year age group ###
# separating vax and unvax into separate data files
in_rvge_1_ts_unvax = in_rvge_1_ts[ which(in_rvge_1_ts$vax_status == 0), ]
in_rvge_1_ts_vax   = in_rvge_1_ts[ which(in_rvge_1_ts$vax_status == 1), ]
# calculating rolling means for the two variables
in_rvge_1_ts_unvax$roll_unvax = rollmean(in_rvge_1_ts_unvax$wgt_avg_rvge, 3, na.pad=TRUE)
in_rvge_1_ts_vax$roll_vax     = rollmean(in_rvge_1_ts_vax$wgt_avg_rvge, 3, na.pad=TRUE)
# merging files together
in_rvge_1_ts_separate  <- merge(in_rvge_1_ts_unvax, in_rvge_1_ts_vax, by="date", all = TRUE)
# plotting
Fig_1b <- ggplot(in_rvge_1_ts_separate, aes(x = date, y = wgt_avg_rvge.x)) + 
  geom_line(aes(y = roll_unvax), colour="blue3", size = 1) +
  geom_line(aes(y = roll_vax), colour="orangered", size = 1) +
  labs(x=" ", y="Hospitalization Rate", fill="Age Group") +
  ggtitle("B. 1 year of age") +
  scale_x_date(limits = as.Date(c('2001-06-01','2016-06-01')), date_breaks = "1 year", date_labels = "%Y") +
  scale_color_discrete(name = " ", labels = c("moving average")) +
  geom_vline(xintercept = as.numeric(as.Date("2006-07-01")), linetype="dotted") +
  theme(axis.title = element_text(colour="black",family = "Helvetica", size = rel(1)),
        axis.line = element_line(size = .5,colour = "azure4"),
        plot.title = element_text(size=11),
        axis.text.x=element_blank(),
        panel.background = element_rect(fill = "white"))

### 2 year age group ###
# separating vax and unvax into separate data files
in_rvge_2_ts_unvax = in_rvge_2_ts[ which(in_rvge_2_ts$vax_status == 0), ]
in_rvge_2_ts_vax   = in_rvge_2_ts[ which(in_rvge_2_ts$vax_status == 1), ]
# calculating rolling means for the two variables
in_rvge_2_ts_unvax$roll_unvax = rollmean(in_rvge_2_ts_unvax$wgt_avg_rvge, 3, na.pad=TRUE)
in_rvge_2_ts_vax$roll_vax     = rollmean(in_rvge_2_ts_vax$wgt_avg_rvge, 3, na.pad=TRUE)
# merging files together
in_rvge_2_ts_separate  <- merge(in_rvge_2_ts_unvax, in_rvge_2_ts_vax, by="date", all = TRUE)
# plotting
Fig_1c <- ggplot(in_rvge_2_ts_separate, aes(x = date, y = wgt_avg_rvge.x)) + 
  geom_line(aes(y = roll_unvax), colour="blue3", size = 1) +
  geom_line(aes(y = roll_vax), colour="orangered", size = 1) +
  labs(x=" ", y="Hospitalization Rate", fill="Age Group") +
  ggtitle("C. 2 years of age") +
  scale_x_date(limits = as.Date(c('2001-06-01','2016-06-01')), date_breaks = "1 year", date_labels = "%Y") +
  scale_color_discrete(name = " ", labels = c("moving average")) +
  geom_vline(xintercept = as.numeric(as.Date("2006-07-01")), linetype="dotted") +
  theme(axis.title = element_text(colour="black",family = "Helvetica", size = rel(1)),
        axis.line = element_line(size = .5,colour = "azure4"), 
        plot.title = element_text(size=11),
        axis.text.x=element_blank(),
        panel.background = element_rect(fill = "white"))

### 3 year age group ###
# separating vax and unvax into separate data files
in_rvge_3_ts_unvax = in_rvge_3_ts[ which(in_rvge_3_ts$vax_status == 0), ]
in_rvge_3_ts_vax   = in_rvge_3_ts[ which(in_rvge_3_ts$vax_status == 1), ]
# calculating rolling means for the two variables
in_rvge_3_ts_unvax$roll_unvax = rollmean(in_rvge_3_ts_unvax$wgt_avg_rvge, 3, na.pad=TRUE)
in_rvge_3_ts_vax$roll_vax     = rollmean(in_rvge_3_ts_vax$wgt_avg_rvge, 3, na.pad=TRUE)
# merging files together
in_rvge_3_ts_separate  <- merge(in_rvge_3_ts_unvax, in_rvge_3_ts_vax, by="date", all = TRUE)
# plotting
Fig_1d <- ggplot(in_rvge_3_ts_separate, aes(x = date, y = wgt_avg_rvge.x)) + 
  geom_line(aes(y = roll_unvax), colour="blue3", size = 1) +
  geom_line(aes(y = roll_vax), colour="orangered", size = 1) +
  labs(x=" ", y="Hospitalization Rate", fill="Age Group") +
  ggtitle("D. 3 years of age") +
  scale_x_date(limits = as.Date(c('2001-06-01','2016-06-01')), date_breaks = "1 year", date_labels = "%Y") +
  scale_color_discrete(name = " ", labels = c("moving average")) +
  geom_vline(xintercept = as.numeric(as.Date("2006-07-01")), linetype="dotted") +
  theme(axis.title = element_text(colour="black",family = "Helvetica", size = rel(1)),
        axis.line = element_line(size = .5,colour = "azure4"), 
        plot.title = element_text(size=11),
        axis.text.x=element_blank(),
        panel.background = element_rect(fill = "white"))

### 4 year age group ###
# separating vax and unvax into separate data files
in_rvge_4_ts_unvax = in_rvge_4_ts[ which(in_rvge_4_ts$vax_status == 0), ]
in_rvge_4_ts_vax   = in_rvge_4_ts[ which(in_rvge_4_ts$vax_status == 1), ]
# calculating rolling means for the two variables
in_rvge_4_ts_unvax$roll_unvax = rollmean(in_rvge_4_ts_unvax$wgt_avg_rvge, 3, na.pad=TRUE)
in_rvge_4_ts_vax$roll_vax     = rollmean(in_rvge_4_ts_vax$wgt_avg_rvge, 3, na.pad=TRUE)
# merging files together
in_rvge_4_ts_separate  <- merge(in_rvge_4_ts_unvax, in_rvge_4_ts_vax, by="date", all = TRUE)
# plotting
Fig_1e <- ggplot(in_rvge_4_ts_separate, aes(x = date, y = wgt_avg_rvge.x)) + 
  geom_line(aes(y = roll_unvax), colour="blue3", size = 1) +
  geom_line(aes(y = roll_vax), colour="orangered", size = 1) +
  labs(x=" ", y="Hospitalization Rate", fill="Age Group") +
  ggtitle("E. 4 years of age") +
  scale_x_date(limits = as.Date(c('2001-06-01','2016-06-01')), date_breaks = "1 year", date_labels = "%Y") +
  scale_color_discrete(name = " ", labels = c("moving average")) +
  geom_vline(xintercept = as.numeric(as.Date("2006-07-01")), linetype="dotted") +
  theme(axis.title = element_text(colour="black",family = "Helvetica", size = rel(1)),
        axis.line = element_line(size = .5,colour = "azure4"), 
        plot.title = element_text(size=11),
        panel.background = element_rect(fill = "white"))

g1 <- ggplotGrob(Fig_1a)
g2 <- ggplotGrob(Fig_1b)
g3 <- ggplotGrob(Fig_1c)
g4 <- ggplotGrob(Fig_1d)
g5 <- ggplotGrob(Fig_1e)
g  <- rbind(g1, g2, g3, g4, g5, size = "first")
grid.newpage()
grid.draw(g)

plots <- list(Fig_1a,Fig_1b,Fig_1c,Fig_1d, Fig_1e)
grobs = lapply(plots, ggplotGrob)
g = do.call(rbind, c(grobs, size="first"))

g$widths = do.call(unit.pmax, lapply(grobs, "[[", "widths"))
grid.newpage()
grid.draw(g)


### 0-4 age group ###
# separating vax and unvax into separate data files
in_rvge_0to4_ts_unvax = in_rvge_0to4_ts[ which(in_rvge_0to4_ts$vax_status == 0), ]
in_rvge_0to4_ts_vax   = in_rvge_0to4_ts[ which(in_rvge_0to4_ts$vax_status == 1), ]
# calculating rolling means for the two variables
in_rvge_0to4_ts_unvax$roll_unvax = rollmean(in_rvge_0to4_ts_unvax$wgt_avg_rvge, 3, na.pad=TRUE)
in_rvge_0to4_ts_vax$roll_vax     = rollmean(in_rvge_0to4_ts_vax$wgt_avg_rvge, 3, na.pad=TRUE)
# merging files together
in_rvge_0to4_ts_separate  <- merge(in_rvge_0to4_ts_unvax, in_rvge_0to4_ts_vax, by="date", all = TRUE)
# plotting
tiff('test.tiff', units="in", width=5, height=5, res=300)
ggplot(in_rvge_0to4_ts_separate, aes(x = date, y = wgt_avg_rvge.x)) + 
  geom_line(aes(y = roll_unvax, colour="blue3"), size = 1) +
  geom_line(aes(y = roll_vax, colour="orangered"), size = 1) +
  labs(x=" ", y="Hospitalization Rate", fill="Age Group") +
  # ggtitle("A. 5-9 years of age") +
  scale_colour_manual(labels = c("Unvaccinated", "Vaccinated"), values = c("blue3", "orangered"))  +
  scale_x_date(limits = as.Date(c('2001-06-01','2016-06-01')), date_breaks = "1 year", date_labels = "%Y") +
  geom_vline(xintercept = as.numeric(as.Date("2006-07-01")), linetype="dotted") +
  theme(axis.title = element_text(colour="black",family = "Helvetica", size = 14),
        axis.line = element_line(size = .5,colour = "azure4"), 
        axis.text.x = element_blank(),
        axis.text.y = element_text(size = 14),
        panel.background = element_rect(fill = "white"),
        plot.title = element_text(size=11),
        legend.title=element_blank(),
        legend.key = element_rect(fill = "white"),
        legend.justification = c(1, 1), legend.position = c(1, 1),
        legend.text=element_text(size=14))
dev.off()


### 5-9 age group ###
# separating vax and unvax into separate data files
in_rvge_5to9_ts_unvax = in_rvge_5to9_ts[ which(in_rvge_5to9_ts$vax_status == 0), ]
in_rvge_5to9_ts_vax   = in_rvge_5to9_ts[ which(in_rvge_5to9_ts$vax_status == 1), ]
# calculating rolling means for the two variables
in_rvge_5to9_ts_unvax$roll_unvax = rollmean(in_rvge_5to9_ts_unvax$wgt_avg_rvge, 3, na.pad=TRUE)
in_rvge_5to9_ts_vax$roll_vax     = rollmean(in_rvge_5to9_ts_vax$wgt_avg_rvge, 3, na.pad=TRUE)
# merging files together
in_rvge_5to9_ts_separate  <- merge(in_rvge_5to9_ts_unvax, in_rvge_5to9_ts_vax, by="date", all = TRUE)
# plotting
ggplot(in_rvge_5to9_ts_separate, aes(x = date, y = wgt_avg_rvge.x)) + 
  geom_line(aes(y = roll_unvax, colour="blue3"), size = 1) +
  geom_line(aes(y = roll_vax, colour="orangered"), size = 1) +
  labs(x=" ", y="Hospitalization Rate", fill="Age Group") +
  ggtitle("A. 5-9 years of age") +
  scale_colour_manual(labels = c("Unvaccinated", "Vaccinated"), values = c("blue3", "orangered")) +
  scale_x_date(limits = as.Date(c('2001-06-01','2016-06-01')), date_breaks = "1 year", date_labels = "%Y") +
  geom_vline(xintercept = as.numeric(as.Date("2006-07-01")), linetype="dotted") +
  theme(axis.title = element_text(colour="black",family = "Helvetica", size = rel(1)),
        axis.line = element_line(size = .5,colour = "azure4"), 
        axis.text.x=element_blank(),
        panel.background = element_rect(fill = "white"),
        plot.title = element_text(size=11),
        legend.title=element_blank(),
        legend.key = element_rect(fill = "white"),
        legend.justification = c(0, 1), legend.position = c(0, 1))

# 10-14 age group 
ggplot(in_rvge_10to14_ts, aes(x = date, y = wgt_avg_rvge)) + 
  geom_line(aes(y=rollmean(wgt_avg_rvge, 3, na.pad=TRUE)), colour="blue3", size = 1) +
  labs(x=" ", y="Hospitalization Rate", fill="Age Group") +
  ggtitle("B. 10-14 years of age") +
  scale_x_date(limits = as.Date(c('2001-06-01','2016-06-01')), date_breaks = "1 year", date_labels = "%Y") +
  geom_vline(xintercept = as.numeric(as.Date("2006-07-01")), linetype="dotted") +
  theme(axis.title = element_text(colour="black",family = "Helvetica", size = rel(1)),
        axis.line = element_line(size = .5,colour = "azure4"), 
        axis.text.x=element_blank(),
        plot.title = element_text(size=11),
        panel.background = element_rect(fill = "white"))

# 15-24 age group 
ggplot(in_rvge_15to24_ts, aes(x = date, y = wgt_avg_rvge)) + 
  geom_line(aes(y=rollmean(wgt_avg_rvge, 3, na.pad=TRUE)), colour="blue3", size = 1) +
  labs(x=" ", y="Hospitalization Rate", fill="Age Group") +
  ggtitle("C. 15-24 years of age") +
  scale_x_date(limits = as.Date(c('2001-06-01','2016-06-01')), date_breaks = "1 year", date_labels = "%Y") +
  geom_vline(xintercept = as.numeric(as.Date("2006-07-01")), linetype="dotted") +
  theme(axis.title = element_text(colour="black",family = "Helvetica", size = rel(1)),
        axis.line = element_line(size = .5,colour = "azure4"), 
        axis.text.x=element_blank(),
        plot.title = element_text(size=11),
        panel.background = element_rect(fill = "white"))

# 25-44 age group 
ggplot(in_rvge_25to44_ts, aes(x = date, y = wgt_avg_rvge)) + 
  geom_line(aes(y=rollmean(wgt_avg_rvge, 3, na.pad=TRUE)), colour="blue3", size = 1) +
  labs(x=" ", y="Hospitalization Rate", fill="Age Group") +
  ggtitle("D. 25-44 years of age") +
  scale_x_date(limits = as.Date(c('2001-06-01','2016-06-01')), date_breaks = "1 year", date_labels = "%Y") +
  geom_vline(xintercept = as.numeric(as.Date("2006-07-01")), linetype="dotted") +
  theme(axis.title = element_text(colour="black",family = "Helvetica", size = rel(1)),
        axis.line = element_line(size = .5,colour = "azure4"), 
        axis.text.x=element_blank(),
        plot.title = element_text(size=11),
        panel.background = element_rect(fill = "white"))

# 45-64 age group 
ggplot(in_rvge_45to64_ts, aes(x = date, y = wgt_avg_rvge)) + 
  geom_line(aes(y=rollmean(wgt_avg_rvge, 3, na.pad=TRUE)), colour="blue3", size = 1) +
  labs(x=" ", y="Hospitalization Rate", fill="Age Group") +
  ggtitle("E. 45-64 years of age") +
  scale_x_date(limits = as.Date(c('2001-06-01','2016-06-01')), date_breaks = "1 year", date_labels = "%Y") +
  geom_vline(xintercept = as.numeric(as.Date("2006-07-01")), linetype="dotted") +
  theme(axis.title = element_text(colour="black",family = "Helvetica", size = rel(1)),
        axis.line = element_line(size = .5,colour = "azure4"), 
        plot.title = element_text(size=11),
        panel.background = element_rect(fill = "white"))

# by agegrp
in_wgt_avg_rvge_agegrp <- ddply(inpatient_a, .(agegrp), function(x) data.frame(wgt_avg_rvge=weighted.mean(x$rate_rota, x$py)))
write.csv(in_wgt_avg_rvge_agegrp, "H:/RA- Lopman/MarketScan/Data for Analysis/in_wgt_avg_rvge_agegrp.csv")

# by agegrp and month
in_wgt_avg_rvge_agegrp_mo <- ddply(inpatient_a, .(agegrp, month), function(x) data.frame(wgt_avg_rvge=weighted.mean(x$rate_rota, x$py)))
write.csv(in_wgt_avg_rvge_agegrp_mo, "H:/RA- Lopman/MarketScan/Data for Analysis/in_wgt_avg_rvge_agegrp_mo.csv")
# by agegrp3, month and vax status
in_wgt_avg_rvge_agegrp3_mo_vax <- ddply(inpatient_a, .(agegrp3, month, vax_status), function(x) data.frame(wgt_avg_rvge=weighted.mean(x$rate_rota, x$py)))
write.csv(in_wgt_avg_rvge_agegrp3_mo_vax, "H:/RA- Lopman/MarketScan/Data for Analysis/in_wgt_avg_rvge_agegrp3_mo_vax.csv")
# by month
in_wgt_avg_rvge_mo <- ddply(inpatient_a, .(month), function(x) data.frame(wgt_avg_rvge=weighted.mean(x$rate_rota, x$py)))
write.csv(in_wgt_avg_rvge_mo, "H:/RA- Lopman/MarketScan/Data for Analysis/in_wgt_avg_rvge_mo.csv")

# by ipostyear and agegrp
in_wgt_avg_rvge_ipostyr_agegrp <- ddply(inpatient_a, .(ipostyear, agegrp), function(x) data.frame(wgt_avg_rvge=weighted.mean(x$rate_rota, x$py)))
write.csv(in_wgt_avg_rvge_ipostyr_agegrp, "H:/RA- Lopman/MarketScan/Data for Analysis/in_wgt_avg_rvge_ipostyr_agegrp.csv")
# by ipostyear and agegrp3 and vax status
in_wgt_avg_rvge_ipostyr_agegrp3_vax <- ddply(inpatient_a, .(ipostyear, vax_status, agegrp3), function(x) data.frame(wgt_avg_rvge=weighted.mean(x$rate_rota, x$py)))
write.csv(in_wgt_avg_rvge_ipostyr_agegrp3_vax, "H:/RA- Lopman/MarketScan/Data for Analysis/in_wgt_avg_rvge_ipostyr_agegrp3_vax.csv")
# by ipostyear
in_wgt_avg_rvge_ipostyr <- ddply(inpatient_a, .(ipostyear), function(x) data.frame(wgt_avg_rvge=weighted.mean(x$rate_rota, x$py)))
write.csv(in_wgt_avg_rvge_ipostyr, "H:/RA- Lopman/MarketScan/Data for Analysis/in_wgt_avg_rvge_ipostyr.csv")

# by evenodd and agegrp
in_wgt_avg_rvge_evenodd_agegrp <- ddply(inpatient_a, .(evenodd, agegrp), function(x) data.frame(wgt_avg_rvge=weighted.mean(x$rate_rota, x$py)))
write.csv(in_wgt_avg_rvge_evenodd_agegrp, "H:/RA- Lopman/MarketScan/Data for Analysis/in_wgt_avg_rvge_evenodd_agegrp.csv")
# by iyear and agegrp3 and vax status
in_wgt_avg_rvge_evenodd_agegrp3_vax <- ddply(inpatient_a, .(evenodd, vax_status, agegrp3), function(x) data.frame(wgt_avg_rvge=weighted.mean(x$rate_rota, x$py)))
write.csv(in_wgt_avg_rvge_evenodd_agegrp3_vax, "H:/RA- Lopman/MarketScan/Data for Analysis/in_wgt_avg_rvge_evenodd_agegrp3_vax.csv")
# by iyear 
in_wgt_avg_rvge_evenodd <- ddply(inpatient_a, .(evenodd), function(x) data.frame(wgt_avg_rvge=weighted.mean(x$rate_rota, x$py)))
write.csv(in_wgt_avg_rvge_evenodd, "H:/RA- Lopman/MarketScan/Data for Analysis/in_wgt_avg_rvge_evenodd.csv")

# by prepost and agegrp3
in_wgt_avg_rvge_prepost_agegrp3 <- ddply(inpatient_a, .(prepost, agegrp3), function(x) data.frame(wgt_avg_rvge=weighted.mean(x$rate_rota, x$py)))
write.csv(in_wgt_avg_rvge_prepost_agegrp3, "H:/RA- Lopman/MarketScan/Data for Analysis/in_wgt_avg_rvge_prepost_agegrp3.csv")
# by prepost and agegrp3 and vax status
in_wgt_avg_rvge_prepost_agegrp3_vax <- ddply(inpatient_a, .(prepost, vax_status, agegrp3), function(x) data.frame(wgt_avg_rvge=weighted.mean(x$rate_rota, x$py)))
write.csv(in_wgt_avg_rvge_prepost_agegrp3_vax, "H:/RA- Lopman/MarketScan/Data for Analysis/in_wgt_avg_rvge_prepost_agegrp3_vax.csv")

write.csv(inpatient_a, "H:/RA- Lopman/MarketScan/Data for Analysis/inpatient_a.csv")


##### OUTPATIENT AGE DATA #####
###############################

# monthly timeseries by agegrp3
out_timeseries_age_agegrp3 <- ddply(outpatient_no_early_vax, .(date, agegrp3), function(x) data.frame(wgt_avg_age=weighted.mean(x$rate_age, x$py)))
write.csv(out_timeseries_age_agegrp3, "H:/RA- Lopman/MarketScan/Data for Analysis/out_timeseries_age_agegrp3.csv")
# monthly timeseries by agegrp3 and vax status
out_timeseries_age_agegrp3_vax <- ddply(outpatient_no_early_vax, .(date, vax_status, agegrp3), function(x) data.frame(wgt_avg_age=weighted.mean(x$rate_age, x$py)))
write.csv(out_timeseries_age_agegrp3_vax, "H:/RA- Lopman/MarketScan/Data for Analysis/out_timeseries_age_agegrp3_vax.csv")
# monthly timeseries by agegrp4 and vax status
out_timeseries_age_agegrp4_vax <- ddply(outpatient_no_early_vax, .(date, vax_status, agegrp4), function(x) data.frame(wgt_avg_age=weighted.mean(x$rate_age, x$py)))
write.csv(out_timeseries_age_agegrp4_vax, "H:/RA- Lopman/MarketScan/Data for Analysis/out_timeseries_age_agegrp4_vax.csv")


# plotting time series
# pulling out age groups
out_age_0_ts  <- out_timeseries_age_agegrp4_vax[ which(out_timeseries_age_agegrp4_vax$agegrp4 == "0"), ]
out_age_1_ts  <- out_timeseries_age_agegrp4_vax[ which(out_timeseries_age_agegrp4_vax$agegrp4 == "1"), ]
out_age_2_ts  <- out_timeseries_age_agegrp4_vax[ which(out_timeseries_age_agegrp4_vax$agegrp4 == "2"), ]
out_age_3_ts  <- out_timeseries_age_agegrp4_vax[ which(out_timeseries_age_agegrp4_vax$agegrp4 == "3"), ]
out_age_4_ts  <- out_timeseries_age_agegrp4_vax[ which(out_timeseries_age_agegrp4_vax$agegrp4 == "4"), ]
out_age_5to9_ts    <- out_timeseries_age_agegrp3_vax[ which(out_timeseries_age_agegrp3_vax$agegrp3 == "5-9"), ]
out_age_10to14_ts  <- out_timeseries_age_agegrp3[ which(out_timeseries_age_agegrp3$agegrp3 == "10-14"), ]
out_age_15to24_ts  <- out_timeseries_age_agegrp3[ which(out_timeseries_age_agegrp3$agegrp3 == "15-24"), ]
out_age_25to44_ts  <- out_timeseries_age_agegrp3[ which(out_timeseries_age_agegrp3$agegrp3 == "25-44"), ]
out_age_45to64_ts  <- out_timeseries_age_agegrp3[ which(out_timeseries_age_agegrp3$agegrp3 == "45-64"), ]

####### USES MOVING AVERAGE ########
### 0 year age group ###
# separating vax and unvax into separate data files
out_age_0_ts_unvax = out_age_0_ts[ which(out_age_0_ts$vax_status == 0), ]
out_age_0_ts_vax   = out_age_0_ts[ which(out_age_0_ts$vax_status == 1), ]
# calculating rolling means for the two variables
out_age_0_ts_unvax$roll_unvax = rollmean(out_age_0_ts_unvax$wgt_avg_age, 3, na.pad=TRUE)
out_age_0_ts_vax$roll_vax     = rollmean(out_age_0_ts_vax$wgt_avg_age, 3, na.pad=TRUE)
# merging files together
out_age_0_ts_separate  <- merge(out_age_0_ts_unvax, out_age_0_ts_vax, by="date", all = TRUE)
# plotting
Fig_S2a <- ggplot(out_age_0_ts_separate, aes(x = date, y = wgt_avg_age.x)) + 
  geom_line(aes(y = roll_unvax, colour="blue3"), size = 1) +
  geom_line(aes(y = roll_vax, colour="orangered"), size = 1) +
  labs(x=" ", y="Hospitalization Rate", fill="Age Group") +
  ggtitle("A. Less than 1 year of age") +
  scale_x_date(limits = as.Date(c('2001-06-01','2016-06-01')), date_breaks = "1 year", date_labels = "%Y") +
  scale_colour_manual(labels = c("Unvaccinated", "Vaccinated"), values = c("blue3", "orangered")) +
  geom_vline(xintercept = as.numeric(as.Date("2006-07-01")), linetype="dotted") +
  theme(axis.title = element_text(colour="black",family = "Helvetica", size = rel(1)),
        axis.line = element_line(size = .5,colour = "azure4"), 
        panel.background = element_rect(fill = "white"),
        axis.text.x=element_blank(),
        plot.title = element_text(size=11),
        legend.title=element_blank(),
        legend.key = element_rect(fill = "white"),
        legend.justification = c(1, 1), legend.position = c(1, 1))

### 1 year age group ###
# separating vax and unvax into separate data files
out_age_1_ts_unvax = out_age_1_ts[ which(out_age_1_ts$vax_status == 0), ]
out_age_1_ts_vax   = out_age_1_ts[ which(out_age_1_ts$vax_status == 1), ]
# calculating rolling means for the two variables
out_age_1_ts_unvax$roll_unvax = rollmean(out_age_1_ts_unvax$wgt_avg_age, 3, na.pad=TRUE)
out_age_1_ts_vax$roll_vax     = rollmean(out_age_1_ts_vax$wgt_avg_age, 3, na.pad=TRUE)
# merging files together
out_age_1_ts_separate  <- merge(out_age_1_ts_unvax, out_age_1_ts_vax, by="date", all = TRUE)
# plotting
Fig_S2b <- ggplot(out_age_1_ts_separate, aes(x = date, y = wgt_avg_age.x)) + 
  geom_line(aes(y = roll_unvax), colour="blue3", size = 1) +
  geom_line(aes(y = roll_vax), colour="orangered", size = 1) +
  labs(x=" ", y="Hospitalization Rate", fill="Age Group") +
  ggtitle("B. 1 year of age") +
  scale_x_date(limits = as.Date(c('2001-06-01','2016-06-01')), date_breaks = "1 year", date_labels = "%Y") +
  geom_vline(xintercept = as.numeric(as.Date("2006-07-01")), linetype="dotted") +
  theme(axis.title = element_text(colour="black",family = "Helvetica", size = rel(1)),
        axis.line = element_line(size = .5,colour = "azure4"),
        plot.title = element_text(size=11),
        axis.text.x=element_blank(),
        panel.background = element_rect(fill = "white"))

### 2 year age group ###
# separating vax and unvax into separate data files
out_age_2_ts_unvax = out_age_2_ts[ which(out_age_2_ts$vax_status == 0), ]
out_age_2_ts_vax   = out_age_2_ts[ which(out_age_2_ts$vax_status == 1), ]
# calculating rolling means for the two variables
out_age_2_ts_unvax$roll_unvax = rollmean(out_age_2_ts_unvax$wgt_avg_age, 3, na.pad=TRUE)
out_age_2_ts_vax$roll_vax     = rollmean(out_age_2_ts_vax$wgt_avg_age, 3, na.pad=TRUE)
# merging files together
out_age_2_ts_separate  <- merge(out_age_2_ts_unvax, out_age_2_ts_vax, by="date", all = TRUE)
# plotting
Fig_S2c <- ggplot(out_age_2_ts_separate, aes(x = date, y = wgt_avg_age.x)) + 
  geom_line(aes(y = roll_unvax), colour="blue3", size = 1) +
  geom_line(aes(y = roll_vax), colour="orangered", size = 1) +
  labs(x=" ", y="Hospitalization Rate", fill="Age Group") +
  ggtitle("C. 2 years of age") +
  scale_x_date(limits = as.Date(c('2001-06-01','2016-06-01')), date_breaks = "1 year", date_labels = "%Y") +
  geom_vline(xintercept = as.numeric(as.Date("2006-07-01")), linetype="dotted") +
  theme(axis.title = element_text(colour="black",family = "Helvetica", size = rel(1)),
        axis.line = element_line(size = .5,colour = "azure4"), 
        plot.title = element_text(size=11),
        axis.text.x=element_blank(),
        panel.background = element_rect(fill = "white"))

### 3 year age group ###
# separating vax and unvax into separate data files
out_age_3_ts_unvax = out_age_3_ts[ which(out_age_3_ts$vax_status == 0), ]
out_age_3_ts_vax   = out_age_3_ts[ which(out_age_3_ts$vax_status == 1), ]
# calculating rolling means for the two variables
out_age_3_ts_unvax$roll_unvax = rollmean(out_age_3_ts_unvax$wgt_avg_age, 3, na.pad=TRUE)
out_age_3_ts_vax$roll_vax     = rollmean(out_age_3_ts_vax$wgt_avg_age, 3, na.pad=TRUE)
# merging files together
out_age_3_ts_separate  <- merge(out_age_3_ts_unvax, out_age_3_ts_vax, by="date", all = TRUE)
# plotting
Fig_S2d <- ggplot(out_age_3_ts_separate, aes(x = date, y = wgt_avg_age.x)) + 
  geom_line(aes(y = roll_unvax), colour="blue3", size = 1) +
  geom_line(aes(y = roll_vax), colour="orangered", size = 1) +
  labs(x=" ", y="Hospitalization Rate", fill="Age Group") +
  ggtitle("D. 3 years of age") +
  scale_x_date(limits = as.Date(c('2001-06-01','2016-06-01')), date_breaks = "1 year", date_labels = "%Y") +
  geom_vline(xintercept = as.numeric(as.Date("2006-07-01")), linetype="dotted") +
  theme(axis.title = element_text(colour="black",family = "Helvetica", size = rel(1)),
        axis.line = element_line(size = .5,colour = "azure4"), 
        plot.title = element_text(size=11),
        axis.text.x=element_blank(),
        panel.background = element_rect(fill = "white"))

### 4 year age group ###
# separating vax and unvax into separate data files
out_age_4_ts_unvax = out_age_4_ts[ which(out_age_4_ts$vax_status == 0), ]
out_age_4_ts_vax   = out_age_4_ts[ which(out_age_4_ts$vax_status == 1), ]
# calculating rolling means for the two variables
out_age_4_ts_unvax$roll_unvax = rollmean(out_age_4_ts_unvax$wgt_avg_age, 3, na.pad=TRUE)
out_age_4_ts_vax$roll_vax     = rollmean(out_age_4_ts_vax$wgt_avg_age, 3, na.pad=TRUE)
# merging files together
out_age_4_ts_separate  <- merge(out_age_4_ts_unvax, out_age_4_ts_vax, by="date", all = TRUE)
# plotting
Fig_S2e <- ggplot(out_age_4_ts_separate, aes(x = date, y = wgt_avg_age.x)) + 
  geom_line(aes(y = roll_unvax), colour="blue3", size = 1) +
  geom_line(aes(y = roll_vax), colour="orangered", size = 1) +
  labs(x=" ", y="Hospitalization Rate", fill="Age Group") +
  ggtitle("E. 4 years of age") +
  scale_x_date(limits = as.Date(c('2001-06-01','2016-06-01')), date_breaks = "1 year", date_labels = "%Y") +
  geom_vline(xintercept = as.numeric(as.Date("2006-07-01")), linetype="dotted") +
  theme(axis.title = element_text(colour="black",family = "Helvetica", size = rel(1)),
        axis.line = element_line(size = .5,colour = "azure4"), 
        plot.title = element_text(size=11),
        panel.background = element_rect(fill = "white"))

g1 <- ggplotGrob(Fig_1a)
g2 <- ggplotGrob(Fig_1b)
g3 <- ggplotGrob(Fig_1c)
g4 <- ggplotGrob(Fig_1d)
g5 <- ggplotGrob(Fig_1e)
g  <- rbind(g1, g2, g3, g4, g5, size = "first")
grid.newpage()
grid.draw(g)

plots <- list(Fig_1a,Fig_1b,Fig_1c,Fig_1d, Fig_1e)
grobs = lapply(plots, ggplotGrob)
g = do.call(rbind, c(grobs, size="first"))

g$widths = do.call(unit.pmax, lapply(grobs, "[[", "widths"))
grid.newpage()
grid.draw(g)

### 5-9 age group ###
# separating vax and unvax into separate data files
out_age_5to9_ts_unvax = out_age_5to9_ts[ which(out_age_5to9_ts$vax_status == 0), ]
out_age_5to9_ts_vax   = out_age_5to9_ts[ which(out_age_5to9_ts$vax_status == 1), ]
# calculating rolling means for the two variables
out_age_5to9_ts_unvax$roll_unvax = rollmean(out_age_5to9_ts_unvax$wgt_avg_age, 3, na.pad=TRUE)
out_age_5to9_ts_vax$roll_vax     = rollmean(out_age_5to9_ts_vax$wgt_avg_age, 3, na.pad=TRUE)
# merging files together
out_age_5to9_ts_separate  <- merge(out_age_5to9_ts_unvax, out_age_5to9_ts_vax, by="date", all = TRUE)
# plotting
Fig_S3a <- ggplot(out_age_5to9_ts_separate, aes(x = date, y = wgt_avg_age.x)) + 
  geom_line(aes(y = roll_unvax, colour="blue3"), size = 1) +
  geom_line(aes(y = roll_vax, colour="orangered"), size = 1) +
  labs(x=" ", y="Hospitalization Rate", fill="Age Group") +
  ggtitle("A. 5-9 years of age") +
  scale_colour_manual(labels = c("Unvaccinated", "Vaccinated"), values = c("blue3", "orangered")) +
  geom_vline(xintercept = as.numeric(as.Date("2006-07-01")), linetype="dotted") +
  scale_x_date(limits = as.Date(c('2001-06-01','2016-06-01')), date_breaks = "1 year", date_labels = "%Y") +
  theme(axis.title = element_text(colour="black",family = "Helvetica", size = rel(1)),
        axis.line = element_line(size = .5,colour = "azure4"), 
        panel.background = element_rect(fill = "white"),
        axis.text.x=element_blank(),
        plot.title = element_text(size=11),
        legend.title=element_blank(),
        legend.key = element_rect(fill = "white"),
        legend.justification = c(0, 1), legend.position = c(0, 1))

# 10-14 age group 
ggplot(out_age_10to14_ts, aes(x = date, y = wgt_avg_age)) + 
  geom_line(aes(y=rollmean(wgt_avg_age, 3, na.pad=TRUE)), colour="blue3", size = 1) +
  labs(x=" ", y="Hospitalization Rate", fill="Age Group") +
  ggtitle("B. 10-14 years of age") +
  scale_x_date(limits = as.Date(c('2001-06-01','2016-06-01')), date_breaks = "1 year", date_labels = "%Y") +
  geom_vline(xintercept = as.numeric(as.Date("2006-07-01")), linetype="dotted") +
  theme(axis.title = element_text(colour="black",family = "Helvetica", size = rel(1)),
        axis.line = element_line(size = .5,colour = "azure4"), 
        axis.text.x=element_blank(),
        plot.title = element_text(size=11),
        panel.background = element_rect(fill = "white"))

# 15-24 age group 
ggplot(out_age_15to24_ts, aes(x = date, y = wgt_avg_age)) + 
  geom_line(aes(y=rollmean(wgt_avg_age, 3, na.pad=TRUE)), colour="blue3", size = 1) +
  labs(x=" ", y="Hospitalization Rate", fill="Age Group") +
  ggtitle("C. 15-24 years of age") +
  scale_x_date(limits = as.Date(c('2001-06-01','2016-06-01')), date_breaks = "1 year", date_labels = "%Y") +
  geom_vline(xintercept = as.numeric(as.Date("2006-07-01")), linetype="dotted") +
  theme(axis.title = element_text(colour="black",family = "Helvetica", size = rel(1)),
        axis.line = element_line(size = .5,colour = "azure4"), 
        axis.text.x=element_blank(),
        plot.title = element_text(size=11),
        panel.background = element_rect(fill = "white"))

# 25-44 age group 
ggplot(out_age_25to44_ts, aes(x = date, y = wgt_avg_age)) + 
  geom_line(aes(y=rollmean(wgt_avg_age, 3, na.pad=TRUE)), colour="blue3", size = 1) +
  labs(x=" ", y="Hospitalization Rate", fill="Age Group") +
  ggtitle("D. 25-44 years of age") +
  scale_x_date(limits = as.Date(c('2001-06-01','2016-06-01')), date_breaks = "1 year", date_labels = "%Y") +
  geom_vline(xintercept = as.numeric(as.Date("2006-07-01")), linetype="dotted") +
  theme(axis.title = element_text(colour="black",family = "Helvetica", size = rel(1)),
        axis.line = element_line(size = .5,colour = "azure4"), 
        axis.text.x=element_blank(),
        plot.title = element_text(size=11),
        panel.background = element_rect(fill = "white"))

# 45-64 age group 
ggplot(out_age_45to64_ts, aes(x = date, y = wgt_avg_age)) + 
  geom_line(aes(y=rollmean(wgt_avg_age, 3, na.pad=TRUE)), colour="blue3", size = 1) +
  labs(x=" ", y="Hospitalization Rate", fill="Age Group") +
  ggtitle("E. 45-64 years of age") +
  scale_x_date(limits = as.Date(c('2001-06-01','2016-06-01')), date_breaks = "1 year", date_labels = "%Y") +
  geom_vline(xintercept = as.numeric(as.Date("2006-07-01")), linetype="dotted") +
  theme(axis.title = element_text(colour="black",family = "Helvetica", size = rel(1)),
        axis.line = element_line(size = .5,colour = "azure4"), 
        plot.title = element_text(size=11),
        panel.background = element_rect(fill = "white"))

# by agegrp
out_wgt_avg_age_agegrp <- ddply(outpatient_a, .(agegrp), function(x) data.frame(wgt_avg_age=weighted.mean(x$rate_age, x$py)))
write.csv(out_wgt_avg_age_agegrp, "H:/RA- Lopman/MarketScan/Data for Analysis/out_wgt_avg_age_agegrp.csv")

# by agegrp and month
out_wgt_avg_age_agegrp_mo <- ddply(outpatient_a, .(agegrp, month), function(x) data.frame(wgt_avg_age=weighted.mean(x$rate_age, x$py)))
write.csv(out_wgt_avg_age_agegrp_mo, "H:/RA- Lopman/MarketScan/Data for Analysis/out_wgt_avg_age_agegrp_mo.csv")
# by agegrp3, month and vax status
out_wgt_avg_age_agegrp3_mo_vax <- ddply(outpatient_a, .(agegrp3, month, vax_status), function(x) data.frame(wgt_avg_age=weighted.mean(x$rate_age, x$py)))
write.csv(out_wgt_avg_age_agegrp3_mo_vax, "H:/RA- Lopman/MarketScan/Data for Analysis/out_wgt_avg_age_agegrp3_mo_vax.csv")
# by month
out_wgt_avg_age_mo <- ddply(outpatient_a, .(month), function(x) data.frame(wgt_avg_age=weighted.mean(x$rate_age, x$py)))
write.csv(out_wgt_avg_age_mo, "H:/RA- Lopman/MarketScan/Data for Analysis/out_wgt_avg_age_mo.csv")

# by ipostyear and agegrp
out_wgt_avg_age_ipostyr_agegrp<- ddply(outpatient_a, .(ipostyear, agegrp), function(x) data.frame(wgt_avg_age=weighted.mean(x$rate_age, x$py)))
write.csv(out_wgt_avg_age_ipostyr_agegrp, "H:/RA- Lopman/MarketScan/Data for Analysis/out_wgt_avg_age_ipostyr_agegrp.csv")
# by ipostyear and agegrp3 and vax status
out_wgt_avg_age_ipostyr_agegrp3_vax <- ddply(outpatient_a, .(ipostyear, vax_status, agegrp3), function(x) data.frame(wgt_avg_age=weighted.mean(x$rate_age, x$py)))
write.csv(out_wgt_avg_age_ipostyr_agegrp3_vax, "H:/RA- Lopman/MarketScan/Data for Analysis/out_wgt_avg_age_ipostyr_agegrp3_vax.csv")
# by ipostyear
out_wgt_avg_age_ipostyr <- ddply(outpatient_a, .(ipostyear), function(x) data.frame(wgt_avg_age=weighted.mean(x$rate_age, x$py)))
write.csv(out_wgt_avg_age_ipostyr, "H:/RA- Lopman/MarketScan/Data for Analysis/out_wgt_avg_age_ipostyr.csv")

# by post-even/odd and agegrp
out_wgt_avg_age_evenodd_agegrp <- ddply(outpatient_a, .(evenodd, agegrp), function(x) data.frame(wgt_avg_age=weighted.mean(x$rate_age, x$py)))
write.csv(out_wgt_avg_age_evenodd_agegrp, "H:/RA- Lopman/MarketScan/Data for Analysis/out_wgt_avg_age_evenodd_agegrp.csv")
# by post-even/odd and agegrp3 and vax status
out_wgt_avg_age_evenodd_agegrp3_vax <- ddply(outpatient_a, .(evenodd, vax_status, agegrp3), function(x) data.frame(wgt_avg_age=weighted.mean(x$rate_age, x$py)))
write.csv(out_wgt_avg_age_evenodd_agegrp3_vax, "H:/RA- Lopman/MarketScan/Data for Analysis/out_wgt_avg_age_evenodd_agegrp3_vax.csv")
# by post-even/odd 
out_wgt_avg_age_evenodd <- ddply(outpatient_a, .(evenodd), function(x) data.frame(wgt_avg_age=weighted.mean(x$rate_age, x$py)))
write.csv(out_wgt_avg_age_evenodd, "H:/RA- Lopman/MarketScan/Data for Analysis/out_wgt_avg_age_evenodd.csv")

# by prepost and agegrp3
out_wgt_avg_age_prepost_agegrp3 <- ddply(outpatient_a, .(prepost, agegrp3), function(x) data.frame(wgt_avg_age=weighted.mean(x$rate_age, x$py)))
write.csv(out_wgt_avg_age_prepost_agegrp3, "H:/RA- Lopman/MarketScan/Data for Analysis/out_wgt_avg_age_prepost_agegrp3.csv")
# by prepost and agegrp3 and vax status
out_wgt_avg_age_prepost_agegrp3_vax <- ddply(outpatient_a, .(prepost, vax_status, agegrp3), function(x) data.frame(wgt_avg_age=weighted.mean(x$rate_age, x$py)))
write.csv(out_wgt_avg_age_prepost_agegrp3_vax, "H:/RA- Lopman/MarketScan/Data for Analysis/out_wgt_avg_age_prepost_agegrp3_vax.csv")


##### INPATIENT AGE DATA #####
##############################

# monthly timeseries by agegrp3
in_timeseries_age_agegrp3 <- ddply(inpatient_no_early_vax, .(date, agegrp3), function(x) data.frame(wgt_avg_age=weighted.mean(x$rate_age, x$py)))
write.csv(in_timeseries_age_agegrp3, "H:/RA- Lopman/MarketScan/Data for Analysis/in_timeseries_age_agegrp3.csv")
# monthly timeseries by agegrp3 and vax status
in_timeseries_age_agegrp3_vax <- ddply(inpatient_no_early_vax, .(date, vax_status, agegrp3), function(x) data.frame(wgt_avg_age=weighted.mean(x$rate_age, x$py)))
write.csv(in_timeseries_age_agegrp3_vax, "H:/RA- Lopman/MarketScan/Data for Analysis/in_timeseries_age_agegrp3_vax.csv")
# monthly timeseries by agegrp4 and vax status
in_timeseries_age_agegrp4_vax <- ddply(inpatient_no_early_vax, .(date, vax_status, agegrp4), function(x) data.frame(wgt_avg_age=weighted.mean(x$rate_age, x$py)))
write.csv(in_timeseries_age_agegrp4_vax, "H:/RA- Lopman/MarketScan/Data for Analysis/in_timeseries_age_agegrp4_vax.csv")

# plotting time series
# pulling out age groups
in_age_0_ts  <- in_timeseries_age_agegrp4_vax[ which(in_timeseries_age_agegrp4_vax$agegrp4 == "0"), ]
in_age_1_ts  <- in_timeseries_age_agegrp4_vax[ which(in_timeseries_age_agegrp4_vax$agegrp4 == "1"), ]
in_age_2_ts  <- in_timeseries_age_agegrp4_vax[ which(in_timeseries_age_agegrp4_vax$agegrp4 == "2"), ]
in_age_3_ts  <- in_timeseries_age_agegrp4_vax[ which(in_timeseries_age_agegrp4_vax$agegrp4 == "3"), ]
in_age_4_ts  <- in_timeseries_age_agegrp4_vax[ which(in_timeseries_age_agegrp4_vax$agegrp4 == "4"), ]
in_age_5to9_ts    <- in_timeseries_age_agegrp3_vax[ which(in_timeseries_age_agegrp3_vax$agegrp3 == "5-9"), ]
in_age_10to14_ts  <- in_timeseries_age_agegrp3[ which(in_timeseries_age_agegrp3$agegrp3 == "10-14"), ]
in_age_15to24_ts  <- in_timeseries_age_agegrp3[ which(in_timeseries_age_agegrp3$agegrp3 == "15-24"), ]
in_age_25to44_ts  <- in_timeseries_age_agegrp3[ which(in_timeseries_age_agegrp3$agegrp3 == "25-44"), ]
in_age_45to64_ts  <- in_timeseries_age_agegrp3[ which(in_timeseries_age_agegrp3$agegrp3 == "45-64"), ]

####### USES MOVING AVERAGE ########
### 0 year age group ###
# separating vax and unvax into separate data files
in_age_0_ts_unvax = in_age_0_ts[ which(in_age_0_ts$vax_status == 0), ]
in_age_0_ts_vax   = in_age_0_ts[ which(in_age_0_ts$vax_status == 1), ]
# calculating rolling means for the two variables
in_age_0_ts_unvax$roll_unvax = rollmean(in_age_0_ts_unvax$wgt_avg_age, 3, na.pad=TRUE)
in_age_0_ts_vax$roll_vax     = rollmean(in_age_0_ts_vax$wgt_avg_age, 3, na.pad=TRUE)
# merging files together
in_age_0_ts_separate  <- merge(in_age_0_ts_unvax, in_age_0_ts_vax, by="date", all = TRUE)
# plotting
Fig_5a <- ggplot(in_age_0_ts_separate, aes(x = date, y = wgt_avg_age.x)) + 
  geom_line(aes(y = roll_unvax, colour="blue3"), size = 1) +
  geom_line(aes(y = roll_vax, colour="orangered"), size = 1) +
  labs(x=" ", y="Hospitalization Rate", fill="Age Group") +
  ggtitle("A. Less than 1 year of age") +
  scale_x_date(limits = as.Date(c('2001-06-01','2016-06-01')), date_breaks = "1 year", date_labels = "%Y") +
  scale_colour_manual(labels = c("Unvaccinated", "Vaccinated"), values = c("blue3", "orangered")) +
  geom_vline(xintercept = as.numeric(as.Date("2006-07-01")), linetype="dotted") +
  theme(axis.title = element_text(colour="black",family = "Helvetica", size = rel(1)),
        axis.line = element_line(size = .5,colour = "azure4"), 
        panel.background = element_rect(fill = "white"),
        axis.text.x=element_blank(),
        plot.title = element_text(size=11),
        legend.title=element_blank(),
        legend.key = element_rect(fill = "white"),
        legend.justification = c(1, 1), legend.position = c(1, 1))

### 1 year age group ###
# separating vax and unvax into separate data files
in_age_1_ts_unvax = in_age_1_ts[ which(in_age_1_ts$vax_status == 0), ]
in_age_1_ts_vax   = in_age_1_ts[ which(in_age_1_ts$vax_status == 1), ]
# calculating rolling means for the two variables
in_age_1_ts_unvax$roll_unvax = rollmean(in_age_1_ts_unvax$wgt_avg_age, 3, na.pad=TRUE)
in_age_1_ts_vax$roll_vax     = rollmean(in_age_1_ts_vax$wgt_avg_age, 3, na.pad=TRUE)
# merging files together
in_age_1_ts_separate  <- merge(in_age_1_ts_unvax, in_age_1_ts_vax, by="date", all = TRUE)
# plotting
Fig_5b <- ggplot(in_age_1_ts_separate, aes(x = date, y = wgt_avg_age.x)) + 
  geom_line(aes(y = roll_unvax), colour="blue3", size = 1) +
  geom_line(aes(y = roll_vax), colour="orangered", size = 1) +
  labs(x=" ", y="Hospitalization Rate", fill="Age Group") +
  ggtitle("B. 1 year of age") +
  scale_x_date(limits = as.Date(c('2001-06-01','2016-06-01')), date_breaks = "1 year", date_labels = "%Y") +
  geom_vline(xintercept = as.numeric(as.Date("2006-07-01")), linetype="dotted") +
  theme(axis.title = element_text(colour="black",family = "Helvetica", size = rel(1)),
        axis.line = element_line(size = .5,colour = "azure4"),
        plot.title = element_text(size=11),
        axis.text.x=element_blank(),
        panel.background = element_rect(fill = "white"))

### 2 year age group ###
# separating vax and unvax into separate data files
in_age_2_ts_unvax = in_age_2_ts[ which(in_age_2_ts$vax_status == 0), ]
in_age_2_ts_vax   = in_age_2_ts[ which(in_age_2_ts$vax_status == 1), ]
# calculating rolling means for the two variables
in_age_2_ts_unvax$roll_unvax = rollmean(in_age_2_ts_unvax$wgt_avg_age, 3, na.pad=TRUE)
in_age_2_ts_vax$roll_vax     = rollmean(in_age_2_ts_vax$wgt_avg_age, 3, na.pad=TRUE)
# merging files together
in_age_2_ts_separate  <- merge(in_age_2_ts_unvax, in_age_2_ts_vax, by="date", all = TRUE)
# plotting
Fig_5c <- ggplot(in_age_2_ts_separate, aes(x = date, y = wgt_avg_age.x)) + 
  geom_line(aes(y = roll_unvax), colour="blue3", size = 1) +
  geom_line(aes(y = roll_vax), colour="orangered", size = 1) +
  labs(x=" ", y="Hospitalization Rate", fill="Age Group") +
  ggtitle("C. 2 years of age") +
  scale_x_date(limits = as.Date(c('2001-06-01','2016-06-01')), date_breaks = "1 year", date_labels = "%Y") +
  geom_vline(xintercept = as.numeric(as.Date("2006-07-01")), linetype="dotted") +
  theme(axis.title = element_text(colour="black",family = "Helvetica", size = rel(1)),
        axis.line = element_line(size = .5,colour = "azure4"), 
        plot.title = element_text(size=11),
        axis.text.x=element_blank(),
        panel.background = element_rect(fill = "white"))

### 3 year age group ###
# separating vax and unvax into separate data files
in_age_3_ts_unvax = in_age_3_ts[ which(in_age_3_ts$vax_status == 0), ]
in_age_3_ts_vax   = in_age_3_ts[ which(in_age_3_ts$vax_status == 1), ]
# calculating rolling means for the two variables
in_age_3_ts_unvax$roll_unvax = rollmean(in_age_3_ts_unvax$wgt_avg_age, 3, na.pad=TRUE)
in_age_3_ts_vax$roll_vax     = rollmean(in_age_3_ts_vax$wgt_avg_age, 3, na.pad=TRUE)
# merging files together
in_age_3_ts_separate  <- merge(in_age_3_ts_unvax, in_age_3_ts_vax, by="date", all = TRUE)
# plotting
Fig_5d <- ggplot(in_age_3_ts_separate, aes(x = date, y = wgt_avg_age.x)) + 
  geom_line(aes(y = roll_unvax), colour="blue3", size = 1) +
  geom_line(aes(y = roll_vax), colour="orangered", size = 1) +
  labs(x=" ", y="Hospitalization Rate", fill="Age Group") +
  ggtitle("D. 3 years of age") +
  scale_x_date(limits = as.Date(c('2001-06-01','2016-06-01')), date_breaks = "1 year", date_labels = "%Y") +
  geom_vline(xintercept = as.numeric(as.Date("2006-07-01")), linetype="dotted") +
  theme(axis.title = element_text(colour="black",family = "Helvetica", size = rel(1)),
        axis.line = element_line(size = .5,colour = "azure4"), 
        plot.title = element_text(size=11),
        axis.text.x=element_blank(),
        panel.background = element_rect(fill = "white"))

### 4 year age group ###
# separating vax and unvax into separate data files
in_age_4_ts_unvax = in_age_4_ts[ which(in_age_4_ts$vax_status == 0), ]
in_age_4_ts_vax   = in_age_4_ts[ which(in_age_4_ts$vax_status == 1), ]
# calculating rolling means for the two variables
in_age_4_ts_unvax$roll_unvax = rollmean(in_age_4_ts_unvax$wgt_avg_age, 3, na.pad=TRUE)
in_age_4_ts_vax$roll_vax     = rollmean(in_age_4_ts_vax$wgt_avg_age, 3, na.pad=TRUE)
# merging files together
in_age_4_ts_separate  <- merge(in_age_4_ts_unvax, in_age_4_ts_vax, by="date", all = TRUE)
# plotting
Fig_5e <- ggplot(in_age_4_ts_separate, aes(x = date, y = wgt_avg_age.x)) + 
  geom_line(aes(y = roll_unvax), colour="blue3", size = 1) +
  geom_line(aes(y = roll_vax), colour="orangered", size = 1) +
  labs(x=" ", y="Hospitalization Rate", fill="Age Group") +
  ggtitle("E. 4 years of age") +
  scale_x_date(limits = as.Date(c('2001-06-01','2016-06-01')), date_breaks = "1 year", date_labels = "%Y") +
  geom_vline(xintercept = as.numeric(as.Date("2006-07-01")), linetype="dotted") +
  theme(axis.title = element_text(colour="black",family = "Helvetica", size = rel(1)),
        axis.line = element_line(size = .5,colour = "azure4"), 
        plot.title = element_text(size=11),
        axis.text.x=element_blank(),
        panel.background = element_rect(fill = "white"))

g1 <- ggplotGrob(Fig_1a)
g2 <- ggplotGrob(Fig_1b)
g3 <- ggplotGrob(Fig_1c)
g4 <- ggplotGrob(Fig_1d)
g5 <- ggplotGrob(Fig_1e)
g  <- rbind(g1, g2, g3, g4, g5, size = "first")
grid.newpage()
grid.draw(g)

plots <- list(Fig_1a,Fig_1b,Fig_1c,Fig_1d, Fig_1e)
grobs = lapply(plots, ggplotGrob)
g = do.call(rbind, c(grobs, size="first"))

g$widths = do.call(unit.pmax, lapply(grobs, "[[", "widths"))
grid.newpage()
grid.draw(g)

### 5-9 age group ###
# separating vax and unvax into separate data files
in_age_5to9_ts_unvax = in_age_5to9_ts[ which(in_age_5to9_ts$vax_status == 0), ]
in_age_5to9_ts_vax   = in_age_5to9_ts[ which(in_age_5to9_ts$vax_status == 1), ]
# calculating rolling means for the two variables
in_age_5to9_ts_unvax$roll_unvax = rollmean(in_age_5to9_ts_unvax$wgt_avg_age, 3, na.pad=TRUE)
in_age_5to9_ts_vax$roll_vax     = rollmean(in_age_5to9_ts_vax$wgt_avg_age, 3, na.pad=TRUE)
# merging files together
in_age_5to9_ts_separate  <- merge(in_age_5to9_ts_unvax, in_age_5to9_ts_vax, by="date", all = TRUE)
# plotting
Fig_5f <- ggplot(in_age_5to9_ts_separate, aes(x = date, y = wgt_avg_age.x)) + 
  geom_line(aes(y = roll_unvax), colour="blue3", size = 1) +
  geom_line(aes(y = roll_vax), colour="orangered", size = 1) +
  labs(x=" ", y="Hospitalization Rate", fill="Age Group") +
  ggtitle("F. 5-9 years of age") +
  scale_colour_manual(labels = c("Unvaccinated", "Vaccinated"), values = c("blue3", "orangered")) +
  scale_x_date(limits = as.Date(c('2001-06-01','2016-06-01')), date_breaks = "1 year", date_labels = "%Y") +
  geom_vline(xintercept = as.numeric(as.Date("2006-07-01")), linetype="dotted") +
  theme(axis.title = element_text(colour="black",family = "Helvetica", size = rel(1)),
        axis.line = element_line(size = .5,colour = "azure4"), 
        plot.title = element_text(size=11),
        panel.background = element_rect(fill = "white"))


# 10-14 age group 
ggplot(in_age_10to14_ts, aes(x = date, y = wgt_avg_age)) + 
  geom_line(aes(y=rollmean(wgt_avg_age, 3, na.pad=TRUE)), colour="blue3", size = 1) +
  labs(x=" ", y="Hospitalization Rate", fill="Age Group") +
  ggtitle("A. 10-14 years of age") +
  scale_x_date(limits = as.Date(c('2001-06-01','2016-06-01')), date_breaks = "1 year", date_labels = "%Y") +
  geom_vline(xintercept = as.numeric(as.Date("2006-07-01")), linetype="dotted") +
  theme(axis.title = element_text(colour="black",family = "Helvetica", size = rel(1)),
        axis.line = element_line(size = .5,colour = "azure4"), 
        axis.text.x=element_blank(),
        plot.title = element_text(size=11),
        panel.background = element_rect(fill = "white"))

# 15-24 age group 
ggplot(in_age_15to24_ts, aes(x = date, y = wgt_avg_age)) + 
  geom_line(aes(y=rollmean(wgt_avg_age, 3, na.pad=TRUE)), colour="blue3", size = 1) +
  labs(x=" ", y="Hospitalization Rate", fill="Age Group") +
  ggtitle("B. 15-24 years of age") +
  scale_x_date(limits = as.Date(c('2001-06-01','2016-06-01')), date_breaks = "1 year", date_labels = "%Y") +
  geom_vline(xintercept = as.numeric(as.Date("2006-07-01")), linetype="dotted") +
  theme(axis.title = element_text(colour="black",family = "Helvetica", size = rel(1)),
        axis.line = element_line(size = .5,colour = "azure4"), 
        axis.text.x=element_blank(),
        plot.title = element_text(size=11),
        panel.background = element_rect(fill = "white"))

# 25-44 age group 
ggplot(in_age_25to44_ts, aes(x = date, y = wgt_avg_age)) + 
  geom_line(aes(y=rollmean(wgt_avg_age, 3, na.pad=TRUE)), colour="blue3", size = 1) +
  labs(x=" ", y="Hospitalization Rate", fill="Age Group") +
  ggtitle("C. 25-44 years of age") +
  scale_x_date(limits = as.Date(c('2001-06-01','2016-06-01')), date_breaks = "1 year", date_labels = "%Y") +
  geom_vline(xintercept = as.numeric(as.Date("2006-07-01")), linetype="dotted") +
  theme(axis.title = element_text(colour="black",family = "Helvetica", size = rel(1)),
        axis.line = element_line(size = .5,colour = "azure4"), 
        axis.text.x=element_blank(),
        plot.title = element_text(size=11),
        panel.background = element_rect(fill = "white"))

# 45-64 age group 
ggplot(in_age_45to64_ts, aes(x = date, y = wgt_avg_age)) + 
  geom_line(aes(y=rollmean(wgt_avg_age, 3, na.pad=TRUE)), colour="blue3", size = 1) +
  labs(x=" ", y="Hospitalization Rate", fill="Age Group") +
  ggtitle("D. 45-64 years of age") +
  scale_x_date(limits = as.Date(c('2001-06-01','2016-06-01')), date_breaks = "1 year", date_labels = "%Y") +
  geom_vline(xintercept = as.numeric(as.Date("2006-07-01")), linetype="dotted") +
  theme(axis.title = element_text(colour="black",family = "Helvetica", size = rel(1)),
        axis.line = element_line(size = .5,colour = "azure4"), 
        plot.title = element_text(size=11),
        panel.background = element_rect(fill = "white"))

# by agegrp
in_wgt_avg_age_agegrp <- ddply(inpatient_a, .(agegrp), function(x) data.frame(wgt_avg_age=weighted.mean(x$rate_age, x$py)))
write.csv(in_wgt_avg_age_agegrp, "H:/RA- Lopman/MarketScan/Data for Analysis/in_wgt_avg_age_agegrp.csv")

# by agegrp and month
in_wgt_avg_age_agegrp_mo <- ddply(inpatient_a, .(agegrp, month), function(x) data.frame(wgt_avg_age=weighted.mean(x$rate_age, x$py)))
write.csv(in_wgt_avg_age_agegrp_mo, "H:/RA- Lopman/MarketScan/Data for Analysis/in_wgt_avg_age_agegrp_mo.csv")
# by agegrp3, month and vax status
in_wgt_avg_age_agegrp3_mo_vax <- ddply(inpatient_a, .(agegrp3, month, vax_status), function(x) data.frame(wgt_avg_age=weighted.mean(x$rate_age, x$py)))
write.csv(in_wgt_avg_age_agegrp3_mo_vax, "H:/RA- Lopman/MarketScan/Data for Analysis/in_wgt_avg_age_agegrp3_mo_vax.csv")
# by month
in_wgt_avg_age_mo <- ddply(inpatient_a, .(month), function(x) data.frame(wgt_avg_age=weighted.mean(x$rate_age, x$py)))
write.csv(in_wgt_avg_age_mo, "H:/RA- Lopman/MarketScan/Data for Analysis/in_wgt_avg_age_mo.csv")

################
# by ipostyear and agegrp
in_wgt_avg_age_ipostyr_agegrp <- ddply(inpatient_a, .(ipostyear, agegrp), function(x) data.frame(wgt_avg_age=weighted.mean(x$rate_age, x$py)))
write.csv(in_wgt_avg_age_ipostyr_agegrp, "H:/RA- Lopman/MarketScan/Data for Analysis/in_wgt_avg_age_ipostyr_agegrp.csv")
# by ipostyear and agegrp3 and vax status
in_wgt_avg_age_ipostyr_agegrp3_vax <- ddply(inpatient_a, .(ipostyear, vax_status, agegrp3), function(x) data.frame(wgt_avg_age=weighted.mean(x$rate_age, x$py)))
write.csv(in_wgt_avg_age_ipostyr_agegrp3_vax, "H:/RA- Lopman/MarketScan/Data for Analysis/in_wgt_avg_age_ipostyr_agegrp3_vax.csv")
# by ipostyear
in_wgt_avg_age_ipostyr <- ddply(inpatient_a, .(ipostyear), function(x) data.frame(wgt_avg_age=weighted.mean(x$rate_age, x$py)))
write.csv(in_wgt_avg_age_ipostyr, "H:/RA- Lopman/MarketScan/Data for Analysis/in_wgt_avg_age_ipostyr.csv")
################

# by post-even/odd and agegrp
in_wgt_avg_age_evenodd_agegrp <- ddply(inpatient_a, .(evenodd, agegrp), function(x) data.frame(wgt_avg_age=weighted.mean(x$rate_age, x$py)))
write.csv(in_wgt_avg_age_evenodd_agegrp, "H:/RA- Lopman/MarketScan/Data for Analysis/in_wgt_avg_age_evenodd_agegrp.csv")
# by  post-even/odd and agegrp3 and vax status
in_wgt_avg_age_evenodd_agegrp3_vax <- ddply(inpatient_a, .(evenodd, vax_status, agegrp3), function(x) data.frame(wgt_avg_age=weighted.mean(x$rate_age, x$py)))
write.csv(in_wgt_avg_age_evenodd_agegrp3_vax, "H:/RA- Lopman/MarketScan/Data for Analysis/in_wgt_avg_age_evenodd_agegrp3_vax.csv")
# by  post-even/odd
in_wgt_avg_age_evenodd <- ddply(inpatient_a, .(evenodd), function(x) data.frame(wgt_avg_age=weighted.mean(x$rate_age, x$py)))
write.csv(in_wgt_avg_age_evenodd, "H:/RA- Lopman/MarketScan/Data for Analysis/in_wgt_avg_age_evenodd.csv")

# by prepost and agegrp3
in_wgt_avg_age_prepost_agegrp3 <- ddply(inpatient_a, .(prepost, agegrp3), function(x) data.frame(wgt_avg_age=weighted.mean(x$rate_age, x$py)))
write.csv(in_wgt_avg_age_prepost_agegrp3, "H:/RA- Lopman/MarketScan/Data for Analysis/in_wgt_avg_age_prepost_agegrp3.csv")
# by prepost and agegrp3 and vax status
in_wgt_avg_age_prepost_agegrp3_vax <- ddply(inpatient_a, .(prepost, vax_status, agegrp3), function(x) data.frame(wgt_avg_age=weighted.mean(x$rate_age, x$py)))
write.csv(in_wgt_avg_age_prepost_agegrp3_vax, "H:/RA- Lopman/MarketScan/Data for Analysis/in_wgt_avg_age_prepost_agegrp3_vax.csv")



#####################################################################################
#####################################################################################
#                                                                                   #
#                            ROTAVIRUS (INPATIENT) ANALYSIS                         #
#                                                                                   #
#####################################################################################
#####################################################################################



#####################################################################################
#                          DIRECT EFFECTS- BY AGE/AGE GROUP                         #
#####################################################################################


##### DIRECT EFFECTS- ROTA INPATIENT, BY AGE UNDER 10 #####
###########################################################
#creating dataset to run models
in_post_age <- foreach(a=0:9) %do% {
  in_post[ which(in_post$age == a), ]
}
#running models for each age
in_rota_direct_dat = foreach(age=1:10 ,.combine=rbind) %do%{
  in_rota_direct_age_mod = glm.nb(count_rota ~ vax_status + offset(log(py)), data = in_post_age[[age]])
  significance = summary(in_rota_direct_age_mod)
  cbind(exp(coef(in_rota_direct_age_mod))) 
  CI=try(exp(confint(in_rota_direct_age_mod)),silent=T)
  CI_na=matrix(NA, nrow=2,ncol=2)
  if(class(CI)=="try-error"){
    CI2=CI_na; print('coefficient error')
  } else {
    CI2=CI
  } 
  significance$coefficients[,4]
  bla = unique(tail(in_post_age[[age]]['age'])) 
  out = cbind(cbind(exp(coef(in_rota_direct_age_mod))), CI2, significance$coefficients[,4], rep(bla, length(significance$coefficients[,4])))
}
#outputting models to csv file
write.csv(in_rota_direct_dat, 'H:/RA- Lopman/MarketScan/Data for Analysis/in_rota_direct_dat.csv')


##### DIRECT EFFECTS- ROTA INPATIENT, BY AGE GROUP #####
########################################################
#creating dataset to run models
in_post_0to4  <- in_post[ which(in_post$agegrp == "0-4"), ]
in_post_5to9  <- in_post[ which(in_post$agegrp == "5-9"), ]
#running models for each age
summary(in_rota_direct_0to4 <- glm.nb(count_rota ~ vax_status + offset(log(py)), data = in_post_0to4))
  cbind(exp(coef(in_rota_direct_0to4)))  
  cbind(exp(confint(in_rota_direct_0to4)))
summary(in_rota_direct_5to9 <- glm.nb(count_rota ~ vax_status + offset(log(py)), data = in_post_5to9))
  cbind(exp(coef(in_rota_direct_5to9)))  
  cbind(exp(confint(in_rota_direct_5to9)))


#####################################################################################
#                   DIRECT EFFECTS- OVER TIME/BY POST-VAX YEAR                      #
#####################################################################################


# DIRECT EFFECTS- ROTA INPATIENT, AGE 0-4 OVER TIME #
#####################################################
#creating dataset to run models (doing first few years individually b/c need to restrict age to those vax eligible)
in_post_2008_0to4 <- in_post_0to4_vax_status[ which(in_post_0to4_vax_status$year2 == 2008 & (in_post_0to4_vax_status$age <= 1)), ]
in_post_2009_0to4 <- in_post_0to4_vax_status[ which(in_post_0to4_vax_status$year2 == 2009 & (in_post_0to4_vax_status$age <= 2)), ]
in_post_2010_0to4 <- in_post_0to4_vax_status[ which(in_post_0to4_vax_status$year2 == 2010 & (in_post_0to4_vax_status$age <= 3)), ]
#running models for each year
summary(in_rota_direct_2008_0to4 <- glm.nb(count_rota ~ vax_status + offset(log(py)), data = in_post_2008_0to4))
  cbind(exp(coef(in_rota_direct_2008_0to4)))  
  cbind(exp(confint(in_rota_direct_2008_0to4)))  
summary(in_rota_direct_2009_0to4 <- glm.nb(count_rota ~ vax_status + offset(log(py)), data = in_post_2009_0to4))
  cbind(exp(coef(in_rota_direct_2009_0to4)))  
  cbind(exp(confint(in_rota_direct_2009_0to4)))  
summary(in_rota_direct_2010_0to4 <- glm.nb(count_rota ~ vax_status + offset(log(py)), data = in_post_2010_0to4))
  cbind(exp(coef(in_rota_direct_2010_0to4)))  
  cbind(exp(confint(in_rota_direct_2010_0to4)))  

#creating dataset to run models (use data/results from above for 2008-2010)
in_post_0to4_year <- foreach(i=2008:2016) %do% {
  in_post_0to4_vax_status[ which(in_post_0to4_vax_status$year2 == i), ]
}
#running models for each year
in_post_0to4_year_dat = foreach(year_seq=1:length(in_post_0to4_year) ,.combine=rbind) %do%{
  in_rota_direct_0to4_year_mod = glm.nb(count_rota ~ vax_status + offset(log(py)), data = in_post_0to4_year[[year_seq]])
  significance = summary(in_rota_direct_0to4_year_mod)
  cbind(exp(coef(in_rota_direct_0to4_year_mod)))  
  cbind(exp(confint(in_rota_direct_0to4_year_mod))) 
  significance$coefficients[,4]
  bla = unique(tail(in_post_0to4_year[[year_seq]]['year2'])) 
  out = cbind(cbind(exp(coef(in_rota_direct_0to4_year_mod))), cbind(exp(confint(in_rota_direct_0to4_year_mod))), significance$coefficients[,4], rep(bla, length(significance$coefficients[,4])))
}
#outputting models to csv file
write.csv(in_post_0to4_year_dat, 'H:/RA- Lopman/MarketScan/Data for Analysis/in_post_0to4_year_dat.csv')


# DIRECT EFFECTS- ROTA INPATIENT, AGE 5-9 OVER TIME #
#####################################################
# 5 year olds not vax eligible until 2012
#creating dataset to run models (doing first few years individually b/c need to restrict age to those vax eligible)
in_post_2012_5to9 <- in_post_5to9_vax_status[ which(in_post_5to9_vax_status$year2 == 2012 & (in_post_5to9_vax_status$age <= 6)), ]
in_post_2013_5to9 <- in_post_5to9_vax_status[ which(in_post_5to9_vax_status$year2 == 2013 & (in_post_5to9_vax_status$age <= 7)), ]
in_post_2014_5to9 <- in_post_5to9_vax_status[ which(in_post_5to9_vax_status$year2 == 2014 & (in_post_5to9_vax_status$age <= 8)), ]
#running models for each year
summary(in_rota_direct_2012_5to9 <- glm.nb(count_rota ~ vax_status + offset(log(py)), data = in_post_2012_5to9))
cbind(exp(coef(in_rota_direct_2012_5to9)))  
cbind(exp(confint(in_rota_direct_2012_5to9)))  
summary(in_rota_direct_2013_5to9 <- glm.nb(count_rota ~ vax_status + offset(log(py)), data = in_post_2013_5to9))
cbind(exp(coef(in_rota_direct_2013_5to9)))  
cbind(exp(confint(in_rota_direct_2013_5to9)))  
summary(in_rota_direct_2014_5to9 <- glm.nb(count_rota ~ vax_status + offset(log(py)), data = in_post_2014_5to9))
cbind(exp(coef(in_rota_direct_2014_5to9)))  
cbind(exp(confint(in_rota_direct_2014_5to9)))  

#creating dataset to run models (use data/results from above for 2008-2010)
in_post_5to9_year <- foreach(i=2008:2016) %do% {
  in_post_5to9_vax_status[ which(in_post_5to9_vax_status$year2 == i), ]
}
#running models for each year
in_post_5to9_year_dat = foreach(year_seq=1:length(in_post_5to9_year) ,.combine=rbind) %do%{
  in_rota_direct_5to9_year_mod = glm.nb(count_rota ~ vax_status + offset(log(py)), data = in_post_5to9_year[[year_seq]])
  significance = summary(in_rota_direct_5to9_year_mod)
  cbind(exp(coef(in_rota_direct_5to9_year_mod)))  
  cbind(exp(confint(in_rota_direct_5to9_year_mod))) 
  significance$coefficients[,4]
  bla = unique(tail(in_post_5to9_year[[year_seq]]['year2'])) 
  out = cbind(cbind(exp(coef(in_rota_direct_5to9_year_mod))), cbind(exp(confint(in_rota_direct_5to9_year_mod))), significance$coefficients[,4], rep(bla, length(significance$coefficients[,4])))
}
#outputting models to csv file
write.csv(in_post_5to9_year_dat, 'H:/RA- Lopman/MarketScan/Data for Analysis/in_post_5to9_year_dat.csv')


# DIRECT EFFECTS- ROTA INPATIENT, AGE 0 OVER TIME #
###################################################
#creating dataset to run models
in_post_0_year <- foreach(i=2008:2016) %do% {
  in_post_0[ which(in_post_0$year2 == i), ]
}
#running models for each year
in_post_0_year_dat = foreach(year_seq=1:length(in_post_0_year) ,.combine=rbind) %do%{
  in_rota_direct_0_year_mod = glm.nb(count_rota ~ vax_status + offset(log(py)), data = in_post_0_year[[year_seq]])
  significance = summary(in_rota_direct_0_year_mod)
  cbind(exp(coef(in_rota_direct_0_year_mod)))  
  cbind(exp(confint(in_rota_direct_0_year_mod))) 
  significance$coefficients[,4]
  bla = unique(tail(in_post_0_year[[year_seq]]['year2'])) 
  out = cbind(cbind(exp(coef(in_rota_direct_0_year_mod))), cbind(exp(confint(in_rota_direct_0_year_mod))), significance$coefficients[,4], rep(bla, length(significance$coefficients[,4])))
}
#outputting models to csv file
write.csv(in_post_0_year_dat, 'H:/RA- Lopman/MarketScan/Data for Analysis/in_post_0_year_dat.csv')


# DIRECT EFFECTS- ROTA INPATIENT, AGE 1 OVER TIME #
###################################################
#creating dataset to run models
in_post_1_year <- foreach(i=2008:2016) %do% {
  in_post_1[ which(in_post_1$year2 == i), ]
}
#running models for each year
in_post_1_year_dat = foreach(year_seq=1:length(in_post_1_year) ,.combine=rbind) %do%{
  in_rota_direct_1_year_mod = glm.nb(count_rota ~ vax_status + offset(log(py)), data = in_post_1_year[[year_seq]])
  significance = summary(in_rota_direct_1_year_mod)
  cbind(exp(coef(in_rota_direct_1_year_mod)))  
  cbind(exp(confint(in_rota_direct_1_year_mod))) 
  significance$coefficients[,4]
  bla = unique(tail(in_post_1_year[[year_seq]]['year2'])) 
  out = cbind(cbind(exp(coef(in_rota_direct_1_year_mod))), cbind(exp(confint(in_rota_direct_1_year_mod))), significance$coefficients[,4], rep(bla, length(significance$coefficients[,4])))
}
#outputting models to csv file
write.csv(in_post_1_year_dat, 'H:/RA- Lopman/MarketScan/Data for Analysis/in_post_1_year_dat.csv')


# DIRECT EFFECTS- ROTA INPATIENT, AGE 2 OVER TIME #
###################################################
##### NOT WORKING -- NO DATA FOR 2008 BUT STILL NOT WORKING WHEN UPDATED TO 2009 #####
#creating dataset to run models
in_post_2_year <- foreach(i=2009:2016) %do% {
  in_post_2[ which(in_post_2$year2 == i), ]
}
#running models for each year
in_post_2_year_dat = foreach(year_seq_2009=1:length(in_post_2_year) ,.combine=rbind) %do%{
  in_rota_direct_2_year_mod = glm.nb(count_rota ~ vax_status + offset(log(py)), data = in_post_2_year[[year_seq_2009]])
  significance = summary(in_rota_direct_2_year_mod)
  cbind(exp(coef(in_rota_direct_2_year_mod)))  
  CI=try(exp(confint(in_rota_direct_2_year_mod)),silent=T)
  CI_na=matrix(NA, nrow=2,ncol=2)
  if(class(CI)=="try-error"){
    CI2=CI_na; print('coefficient error')
  } else {
    CI2=CI
  } 
  significance$coefficients[,4]
  bla = unique(tail(in_post_2_year[[year_seq_2009]]['year2'])) 
  out = cbind(cbind(exp(coef(in_rota_direct_2_year_mod))), cbind(exp(confint(in_rota_direct_2_year_mod))), significance$coefficients[,4], rep(bla, length(significance$coefficients[,4])))
}
#outputting models to csv file
write.csv(in_post_2_year_dat, 'H:/RA- Lopman/MarketScan/Data for Analysis/in_post_2_year_dat.csv')


# DIRECT EFFECTS- ROTA INPATIENT, AGE 2 OVER TIME #
###################################################
# No data for 2008 because not vax eligible
in_post_2009_2    <- in_post_2[ which(in_post_2$year2 == 2009), ]
in_post_2010_2    <- in_post_2[ which(in_post_2$year2 == 2010), ]
in_post_2011_2    <- in_post_2[ which(in_post_2$year2 == 2011), ]
in_post_2012_2    <- in_post_2[ which(in_post_2$year2 == 2012), ]
in_post_2013_2    <- in_post_2[ which(in_post_2$year2 == 2013), ]
in_post_2014_2    <- in_post_2[ which(in_post_2$year2 == 2014), ]
in_post_2015_2    <- in_post_2[ which(in_post_2$year2 == 2015), ]
in_post_2016_2    <- in_post_2[ which(in_post_2$year2 == 2016), ]

summary(in_rota_direct_2009_2 <- glm.nb(count_rota ~ vax_status + offset(log(py)), data = in_post_2009_2))
  cbind(exp(coef(in_rota_direct_2009_2)))  
  cbind(exp(confint(in_rota_direct_2009_2))) 
summary(in_rota_direct_2010_2 <- glm.nb(count_rota ~ vax_status + offset(log(py)), data = in_post_2010_2))
  cbind(exp(coef(in_rota_direct_2010_2)))  
  cbind(exp(confint(in_rota_direct_2010_2))) 
summary(in_rota_direct_2011_2 <- glm.nb(count_rota ~ vax_status + offset(log(py)), data = in_post_2011_2))
  cbind(exp(coef(in_rota_direct_2011_2)))  
  cbind(exp(confint(in_rota_direct_2011_2))) 
summary(in_rota_direct_2012_2 <- glm.nb(count_rota ~ vax_status + offset(log(py)), data = in_post_2012_2))
  cbind(exp(coef(in_rota_direct_2012_2)))  
  cbind(exp(confint(in_rota_direct_2012_2))) 
summary(in_rota_direct_2013_2 <- glm.nb(count_rota ~ vax_status + offset(log(py)), data = in_post_2013_2))
  cbind(exp(coef(in_rota_direct_2013_2)))  
  cbind(exp(confint(in_rota_direct_2013_2))) 
summary(in_rota_direct_2014_2 <- glm.nb(count_rota ~ vax_status + offset(log(py)), data = in_post_2014_2))
  cbind(exp(coef(in_rota_direct_2014_2)))  
  cbind(exp(confint(in_rota_direct_2014_2))) 
summary(in_rota_direct_2015_2 <- glm.nb(count_rota ~ vax_status + offset(log(py)), data = in_post_2015_2))
  cbind(exp(coef(in_rota_direct_2015_2)))  
  cbind(exp(confint(in_rota_direct_2015_2))) 
summary(in_rota_direct_2016_2 <- glm.nb(count_rota ~ vax_status + offset(log(py)), data = in_post_2016_2))
  cbind(exp(coef(in_rota_direct_2016_2)))  
  cbind(exp(confint(in_rota_direct_2016_2))) 


# DIRECT EFFECTS- ROTA INPATIENT, AGE 3 OVER TIME #
###################################################
# No data for 2008, 2009 because not vax eligible
in_post_2010_3    <- in_post_3[ which(in_post_3$year2 == 2010), ]
in_post_2011_3    <- in_post_3[ which(in_post_3$year2 == 2011), ]
in_post_2012_3    <- in_post_3[ which(in_post_3$year2 == 2012), ]
in_post_2013_3    <- in_post_3[ which(in_post_3$year2 == 2013), ]
in_post_2014_3    <- in_post_3[ which(in_post_3$year2 == 2014), ]
in_post_2015_3    <- in_post_3[ which(in_post_3$year2 == 2015), ]
in_post_2016_3    <- in_post_3[ which(in_post_3$year2 == 2016), ]

summary(in_rota_direct_2010_3 <- glm.nb(count_rota ~ vax_status + offset(log(py)), data = in_post_2010_3))
  cbind(exp(coef(in_rota_direct_2010_3)))  
  cbind(exp(confint(in_rota_direct_2010_3))) 
summary(in_rota_direct_2011_3 <- glm.nb(count_rota ~ vax_status + offset(log(py)), data = in_post_2011_3))
  cbind(exp(coef(in_rota_direct_2011_3)))  
  cbind(exp(confint(in_rota_direct_2011_3))) 
summary(in_rota_direct_2012_3 <- glm.nb(count_rota ~ vax_status + offset(log(py)), data = in_post_2012_3))
  cbind(exp(coef(in_rota_direct_2012_3)))  
  cbind(exp(confint(in_rota_direct_2012_3))) 
summary(in_rota_direct_2013_3 <- glm.nb(count_rota ~ vax_status + offset(log(py)), data = in_post_2013_3))
  cbind(exp(coef(in_rota_direct_2013_3)))  
  cbind(exp(confint(in_rota_direct_2013_3))) 
summary(in_rota_direct_2014_3 <- glm.nb(count_rota ~ vax_status + offset(log(py)), data = in_post_2014_3))
  cbind(exp(coef(in_rota_direct_2014_3)))  
  cbind(exp(confint(in_rota_direct_2014_3))) 
summary(in_rota_direct_2015_3 <- glm.nb(count_rota ~ vax_status + offset(log(py)), data = in_post_2015_3))
  cbind(exp(coef(in_rota_direct_2015_3)))  
  cbind(exp(confint(in_rota_direct_2015_3))) 
summary(in_rota_direct_2016_3 <- glm.nb(count_rota ~ vax_status + offset(log(py)), data = in_post_2016_3))
  cbind(exp(coef(in_rota_direct_2016_3)))  
  cbind(exp(confint(in_rota_direct_2016_3))) 


# DIRECT EFFECTS- ROTA INPATIENT, AGE 4 OVER TIME #
###################################################
# No data for 2008-2010 because not vax eligible
in_post_2011_4    <- in_post_4[ which(in_post_4$year2 == 2011), ]
in_post_2012_4    <- in_post_4[ which(in_post_4$year2 == 2012), ]
in_post_2013_4    <- in_post_4[ which(in_post_4$year2 == 2013), ]
in_post_2014_4    <- in_post_4[ which(in_post_4$year2 == 2014), ]
in_post_2015_4    <- in_post_4[ which(in_post_4$year2 == 2015), ]
in_post_2016_4    <- in_post_4[ which(in_post_4$year2 == 2016), ]

summary(in_rota_direct_2011_4 <- glm.nb(count_rota ~ vax_status + offset(log(py)), data = in_post_2011_4))
  cbind(exp(coef(in_rota_direct_2011_4)))  
  cbind(exp(confint(in_rota_direct_2011_4))) 
summary(in_rota_direct_2012_4 <- glm.nb(count_rota ~ vax_status + offset(log(py)), data = in_post_2012_4))
  cbind(exp(coef(in_rota_direct_2012_4)))  
  cbind(exp(confint(in_rota_direct_2012_4))) 
summary(in_rota_direct_2013_4 <- glm.nb(count_rota ~ vax_status + offset(log(py)), data = in_post_2013_4))
  cbind(exp(coef(in_rota_direct_2013_4)))  
  cbind(exp(confint(in_rota_direct_2013_4))) 
summary(in_rota_direct_2014_4 <- glm.nb(count_rota ~ vax_status + offset(log(py)), data = in_post_2014_4))
  cbind(exp(coef(in_rota_direct_2014_4)))  
  cbind(exp(confint(in_rota_direct_2014_4))) 
summary(in_rota_direct_2015_4 <- glm.nb(count_rota ~ vax_status + offset(log(py)), data = in_post_2015_4))
  cbind(exp(coef(in_rota_direct_2015_4)))  
  cbind(exp(confint(in_rota_direct_2015_4))) 
summary(in_rota_direct_2016_4 <- glm.nb(count_rota ~ vax_status + offset(log(py)), data = in_post_2016_4))
  cbind(exp(coef(in_rota_direct_2016_4)))  
  cbind(exp(confint(in_rota_direct_2016_4))) 


  
#####################################################################################
#                           INDIRECT EFFECTS- BY AGE/AGE GROUP                      #
#####################################################################################


# INDIRECT EFFECTS- ROTA INPATIENT, BY AGE UNDER 10 #
#####################################################
#creating dataset to run models
in_uv_age <- foreach(a=0:9) %do% {
  in_uv[ which(in_uv$age == a), ]
}
#running models for each age
in_rota_indirect_dat = foreach(u10_seq=1:10 ,.combine=rbind) %do%{
  in_rota_indirect_age_mod = glm.nb(count_rota ~ prepost + offset(log(py)), data = in_uv_age[[u10_seq]])
  significance = summary(in_rota_indirect_age_mod)
  cbind(exp(coef(in_rota_indirect_age_mod))) 
  CI=try(exp(confint(in_rota_indirect_age_mod)),silent=T)
  CI_na=matrix(NA, nrow=2,ncol=2)
  if(class(CI)=="try-error"){
    CI2=CI_na; print('coefficient error')
  } else {
    CI2=CI
  } 
  significance$coefficients[,4]
  bla = unique(tail(in_uv_age[[u10_seq]]['age'])) 
  out = cbind(cbind(exp(coef(in_rota_indirect_age_mod))), CI2, significance$coefficients[,4], rep(bla, length(significance$coefficients[,4])))
}
#outputting models to csv file
write.csv(in_rota_indirect_dat, 'H:/RA- Lopman/MarketScan/Data for Analysis/in_rota_indirect_dat.csv')


# INDIRECT EFFECTS- ROTA INPATIENT, BY AGE GROUP #
##################################################
#creating dataset to run models
agegrp_vector=c("0-4", "5-9", "10-14", "15-24", "25-44", "45-64")
in_uv_agegrp <- foreach(ag=1:6) %do% {
  in_uv[ which(in_uv$agegrp3 == agegrp_vector[ag]), ]
}
#running models for each age
in_rota_indirect_agegrp_dat = foreach(ag_seq=1:6 ,.combine=rbind) %do%{
  in_rota_indirect_agegrp_mod = glm.nb(count_rota ~ prepost + offset(log(py)), data = in_uv_agegrp[[ag_seq]])
  significance = summary(in_rota_indirect_agegrp_mod)
  cbind(exp(coef(in_rota_indirect_agegrp_mod))) 
  CI=try(exp(confint(in_rota_indirect_agegrp_mod)),silent=T)
  CI_na=matrix(NA, nrow=2,ncol=2)
  if(class(CI)=="try-error"){
    CI2=CI_na; print('coefficient error')
  } else {
    CI2=CI
  } 
  significance$coefficients[,4]
  bla = unique(tail(in_uv_agegrp[[ag_seq]]['agegrp'])) 
  out = cbind(cbind(exp(coef(in_rota_indirect_agegrp_mod))), CI2, significance$coefficients[,4], rep(bla, length(significance$coefficients[,4])))
}
#outputting models to csv file
write.csv(in_rota_indirect_agegrp_dat, 'H:/RA- Lopman/MarketScan/Data for Analysis/in_rota_indirect_agegrp_dat.csv')


#####################################################################################
#                   INDIRECT EFFECTS- OVER TIME/BY POST-VAX YEAR                    #
#####################################################################################


# INDIRECT EFFECTS- ROTA INPATIENT, AGE 0-4 OVER TIME #
#######################################################
#creating dataset to run models (doing first few years individually b/c need to restrict age to those vax eligible)
in_1_uv_pre_2008  <- in_uv[ which((in_uv$prepost == 0 | in_uv$year2 == 2008) & (in_uv$age <= 1)), ]
in_2_uv_pre_2009  <- in_uv[ which((in_uv$prepost == 0 | in_uv$year2 == 2009) & (in_uv$age <= 2)), ]
in_3_uv_pre_2010  <- in_uv[ which((in_uv$prepost == 0 | in_uv$year2 == 2010) & (in_uv$age <= 3)), ]
#running models for each year
summary(in_rota_indirect_2008 <- glm.nb(count_rota ~ prepost + offset(log(py)), data = in_1_uv_pre_2008))
  cbind(exp(coef(in_rota_indirect_2008)))  
  cbind(exp(confint(in_rota_indirect_2008))) 
summary(in_rota_indirect_2009 <- glm.nb(count_rota ~ prepost + offset(log(py)), data = in_2_uv_pre_2009))
  cbind(exp(coef(in_rota_indirect_2009)))  
  cbind(exp(confint(in_rota_indirect_2009))) 
summary(in_rota_indirect_2010 <- glm.nb(count_rota ~ prepost + offset(log(py)), data = in_3_uv_pre_2010))
  cbind(exp(coef(in_rota_indirect_2010)))  
  cbind(exp(confint(in_rota_indirect_2010))) 

#creating dataset to run models (use data/results from above for 2008-2010)
in_0to4_uv_year <- foreach(i=2008:2016) %do% {
  in_0to4_uv[ which(in_0to4_uv$prepost == 0 | in_0to4_uv$year2 == i), ]
}
#running models for each year
in_rota_indirect_0to4_year_dat = foreach(year_seq=1:length(in_0to4_uv_year) ,.combine=rbind) %do%{
  in_rota_indirect_0to4_year_mod = glm.nb(count_rota ~ prepost + offset(log(py)), data = in_0to4_uv_year[[year_seq]])
  significance = summary(in_rota_indirect_0to4_year_mod)
  cbind(exp(coef(in_rota_indirect_0to4_year_mod)))  
  cbind(exp(confint(in_rota_indirect_0to4_year_mod))) 
  significance$coefficients[,4]
  bla = unique(tail(in_0to4_uv_year[[year_seq]]['year2'])) 
  out = cbind(cbind(exp(coef(in_rota_indirect_0to4_year_mod))),cbind(exp(confint(in_rota_indirect_0to4_year_mod))),significance$coefficients[,4], rep(bla, length(significance$coefficients[,4])))
}
#outputting models to csv file
write.csv(in_rota_indirect_0to4_year_dat, 'H:/RA- Lopman/MarketScan/Data for Analysis/in_rota_indirect_0to4_year_dat.csv')


# INDIRECT EFFECTS- ROTA INPATIENT, AGE 5-9 OVER TIME #
#######################################################
#creating dataset to run models (doing first few years individually b/c need to restrict age to those vax eligible)
# 5 year olds not age eligible for vax until 2012
in_6_uv_pre_2012  <- in_uv[ which((in_uv$prepost == 0 | in_uv$year2 == 2012) & (in_uv$age <= 6)), ]
in_7_uv_pre_2013  <- in_uv[ which((in_uv$prepost == 0 | in_uv$year2 == 2013) & (in_uv$age <= 7)), ]
in_8_uv_pre_2014  <- in_uv[ which((in_uv$prepost == 0 | in_uv$year2 == 2014) & (in_uv$age <= 8)), ]
#running models for each year
summary(in_rota_indirect_2012 <- glm.nb(count_rota ~ prepost + offset(log(py)), data = in_6_uv_pre_2012))
cbind(exp(coef(in_rota_indirect_2012)))  
cbind(exp(confint(in_rota_indirect_2012))) 
summary(in_rota_indirect_2013 <- glm.nb(count_rota ~ prepost + offset(log(py)), data = in_7_uv_pre_2013))
cbind(exp(coef(in_rota_indirect_2013)))  
cbind(exp(confint(in_rota_indirect_2013))) 
summary(in_rota_indirect_2014 <- glm.nb(count_rota ~ prepost + offset(log(py)), data = in_8_uv_pre_2014))
cbind(exp(coef(in_rota_indirect_2014)))  
cbind(exp(confint(in_rota_indirect_2014))) 

#creating dataset to run models (use data/results from above for 2008-2010)
in_5to9_uv_year <- foreach(i=2008:2016) %do% {
  in_5to9_uv[ which(in_5to9_uv$prepost == 0 | in_5to9_uv$year2 == i), ]
}
#running models for each year
in_rota_indirect_5to9_year_dat = foreach(year_seq=1:length(in_5to9_uv_year) ,.combine=rbind) %do%{
  in_rota_indirect_5to9_year_mod = glm.nb(count_rota ~ prepost + offset(log(py)), data = in_5to9_uv_year[[year_seq]])
  significance = summary(in_rota_indirect_5to9_year_mod)
  cbind(exp(coef(in_rota_indirect_5to9_year_mod)))  
  cbind(exp(confint(in_rota_indirect_5to9_year_mod))) 
  significance$coefficients[,4]
  bla = unique(tail(in_5to9_uv_year[[year_seq]]['year2'])) 
  out = cbind(cbind(exp(coef(in_rota_indirect_5to9_year_mod))),cbind(exp(confint(in_rota_indirect_5to9_year_mod))),significance$coefficients[,4], rep(bla, length(significance$coefficients[,4])))
}
#outputting models to csv file
write.csv(in_rota_indirect_5to9_year_dat, 'H:/RA- Lopman/MarketScan/Data for Analysis/in_rota_indirect_5to9_year_dat.csv')


# INDIRECT EFFECTS- ROTA INPATIENT, AGE 10-14 OVER TIME #
#########################################################
#creating dataset to run models
in_10to14_2008  <- in_10to14_a[ which(in_10to14_a$prepost == 0 | in_10to14_a$year2 == 2008), ]
in_10to14_2009  <- in_10to14_a[ which(in_10to14_a$prepost == 0 | in_10to14_a$year2 == 2009), ]
in_10to14_2010  <- in_10to14_a[ which(in_10to14_a$prepost == 0 | in_10to14_a$year2 == 2010), ]
in_10to14_2011  <- in_10to14_a[ which(in_10to14_a$prepost == 0 | in_10to14_a$year2 == 2011), ]
in_10to14_2012  <- in_10to14_a[ which(in_10to14_a$prepost == 0 | in_10to14_a$year2 == 2012), ]
in_10to14_2013  <- in_10to14_a[ which(in_10to14_a$prepost == 0 | in_10to14_a$year2 == 2013), ]
in_10to14_2014  <- in_10to14_a[ which(in_10to14_a$prepost == 0 | in_10to14_a$year2 == 2014), ]
in_10to14_2015  <- in_10to14_a[ which(in_10to14_a$prepost == 0 | in_10to14_a$year2 == 2015), ]
in_10to14_2016  <- in_10to14_a[ which(in_10to14_a$prepost == 0 | in_10to14_a$year2 == 2016), ]
#running models for each year
summary(in_rota_indirect_10to14_2008 <- glm.nb(count_rota ~ prepost + offset(log(py)), data = in_10to14_2008))
  cbind(exp(coef(in_rota_indirect_10to14_2008)))  
  cbind(exp(confint(in_rota_indirect_10to14_2008))) 
summary(in_rota_indirect_10to14_2009 <- glm.nb(count_rota ~ prepost + offset(log(py)), data = in_10to14_2009))
  cbind(exp(coef(in_rota_indirect_10to14_2009)))  
  cbind(exp(confint(in_rota_indirect_10to14_2009))) 
summary(in_rota_indirect_10to14_2010 <- glm.nb(count_rota ~ prepost + offset(log(py)), data = in_10to14_2010))
  cbind(exp(coef(in_rota_indirect_10to14_2010)))  
  cbind(exp(confint(in_rota_indirect_10to14_2010))) 
summary(in_rota_indirect_10to14_2011 <- glm.nb(count_rota ~ prepost + offset(log(py)), data = in_10to14_2011))
  cbind(exp(coef(in_rota_indirect_10to14_2011)))  
  cbind(exp(confint(in_rota_indirect_10to14_2011))) 
summary(in_rota_indirect_10to14_2012 <- glm.nb(count_rota ~ prepost + offset(log(py)), data = in_10to14_2012))
  cbind(exp(coef(in_rota_indirect_10to14_2012)))  
  cbind(exp(confint(in_rota_indirect_10to14_2012))) 
summary(in_rota_indirect_10to14_2013 <- glm.nb(count_rota ~ prepost + offset(log(py)), data = in_10to14_2013))
  cbind(exp(coef(in_rota_indirect_10to14_2013)))  
  cbind(exp(confint(in_rota_indirect_10to14_2013))) 
summary(in_rota_indirect_10to14_2014 <- glm.nb(count_rota ~ prepost + offset(log(py)), data = in_10to14_2014))
  cbind(exp(coef(in_rota_indirect_10to14_2014)))  
  cbind(exp(confint(in_rota_indirect_10to14_2014))) 
summary(in_rota_indirect_10to14_2015 <- glm.nb(count_rota ~ prepost + offset(log(py)), data = in_10to14_2015))
  cbind(exp(coef(in_rota_indirect_10to14_2015)))  
  cbind(exp(confint(in_rota_indirect_10to14_2015)))
summary(in_rota_indirect_10to14_2016 <- glm.nb(count_rota ~ prepost + offset(log(py)), data = in_10to14_2016))
  cbind(exp(coef(in_rota_indirect_10to14_2016)))  
  cbind(exp(confint(in_rota_indirect_10to14_2016))) 

## NOT WORKING SO DOING THE ABOVE BY HAND ##
in_10to14_uv_year <- foreach(i=2008:2016) %do% {
  in_10to14_a[ which(in_10to14_a$prepost == 0 | in_10to14_a$year2 == i), ]
}
#running models for each year
in_rota_indirect_10to14_year_dat = foreach(year_seq=1:length(in_10to14_uv_year) ,.combine=rbind) %do%{
  in_rota_indirect_10to14_year_mod = glm.nb(count_rota ~ prepost + offset(log(py)), data = in_10to14_uv_year[[year_seq]])
  significance = summary(in_rota_indirect_10to14_year_mod)
  cbind(exp(coef(in_rota_indirect_10to14_year_mod)))  
  cbind(exp(confint(in_rota_indirect_10to14_year_mod))) 
  significance$coefficients[,4]
  bla = unique(tail(in_10to14_uv_year[[year_seq]]['year2'])) 
  out = cbind(cbind(exp(coef(in_rota_indirect_10to14_year_mod))),cbind(exp(confint(in_rota_indirect_10to14_year_mod))),significance$coefficients[,4], rep(bla, length(significance$coefficients[,4])))
}
#outputting models to csv file
write.csv(in_rota_indirect_10to14_year_dat, 'H:/RA- Lopman/MarketScan/Data for Analysis/in_rota_indirect_10to14_year_dat.csv')


# INDIRECT EFFECTS- ROTA INPATIENT, AGE 15-24 OVER TIME #
#########################################################
## NOT WORKING SO DOING THE ABOVE BY HAND ##
in_15to24_uv_year <- foreach(i=2008:2016) %do% {
  in_15to24_a[ which(in_15to24_a$prepost == 0 | in_15to24_a$year2 == i), ]
}
#running models for each year
in_rota_indirect_15to24_year_dat = foreach(year_seq=1:length(in_15to24_uv_year) ,.combine=rbind) %do%{
  in_rota_indirect_15to24_year_mod = glm.nb(count_rota ~ prepost + offset(log(py)), data = in_15to24_uv_year[[year_seq]])
  significance = summary(in_rota_indirect_15to24_year_mod)
  cbind(exp(coef(in_rota_indirect_15to24_year_mod)))  
  cbind(exp(confint(in_rota_indirect_15to24_year_mod))) 
  significance$coefficients[,4]
  bla = unique(tail(in_15to24_uv_year[[year_seq]]['year2'])) 
  out = cbind(cbind(exp(coef(in_rota_indirect_15to24_year_mod))),cbind(exp(confint(in_rota_indirect_15to24_year_mod))),significance$coefficients[,4], rep(bla, length(significance$coefficients[,4])))
}
#outputting models to csv file
write.csv(in_rota_indirect_15to24_year_dat, 'H:/RA- Lopman/MarketScan/Data for Analysis/in_rota_indirect_15to24_year_dat.csv')


# INDIRECT EFFECTS- ROTA INPATIENT, AGE 25-44 OVER TIME #
#########################################################
in_25to44_uv_year <- foreach(i=2008:2016) %do% {
  in_25to44_a[ which(in_25to44_a$prepost == 0 | in_25to44_a$year2 == i), ]
}
#running models for each year
in_rota_indirect_25to44_year_dat = foreach(year_seq=1:length(in_25to44_uv_year) ,.combine=rbind) %do%{
  in_rota_indirect_25to44_year_mod = glm.nb(count_rota ~ prepost + offset(log(py)), data = in_25to44_uv_year[[year_seq]])
  significance = summary(in_rota_indirect_25to44_year_mod)
  cbind(exp(coef(in_rota_indirect_25to44_year_mod)))  
  cbind(exp(confint(in_rota_indirect_25to44_year_mod))) 
  significance$coefficients[,4]
  bla = unique(tail(in_25to44_uv_year[[year_seq]]['year2'])) 
  out = cbind(cbind(exp(coef(in_rota_indirect_25to44_year_mod))),cbind(exp(confint(in_rota_indirect_25to44_year_mod))),significance$coefficients[,4], rep(bla, length(significance$coefficients[,4])))
}
#outputting models to csv file
write.csv(in_rota_indirect_25to44_year_dat, 'H:/RA- Lopman/MarketScan/Data for Analysis/in_rota_indirect_25to44_year_dat.csv')


# INDIRECT EFFECTS- ROTA INPATIENT, AGE 45-64 OVER TIME #
#########################################################
in_45to64_uv_year <- foreach(i=2008:2016) %do% {
  in_45to64_a[ which(in_45to64_a$prepost == 0 | in_45to64_a$year2 == i), ]
}
#running models for each year
in_rota_indirect_45to64_year_dat = foreach(year_seq=1:length(in_45to64_uv_year) ,.combine=rbind) %do%{
  in_rota_indirect_45to64_year_mod = glm.nb(count_rota ~ prepost + offset(log(py)), data = in_45to64_uv_year[[year_seq]])
  significance = summary(in_rota_indirect_45to64_year_mod)
  cbind(exp(coef(in_rota_indirect_45to64_year_mod)))  
  cbind(exp(confint(in_rota_indirect_45to64_year_mod))) 
  significance$coefficients[,4]
  bla = unique(tail(in_45to64_uv_year[[year_seq]]['year2'])) 
  out = cbind(cbind(exp(coef(in_rota_indirect_45to64_year_mod))),cbind(exp(confint(in_rota_indirect_45to64_year_mod))),significance$coefficients[,4], rep(bla, length(significance$coefficients[,4])))
}
#outputting models to csv file
write.csv(in_rota_indirect_45to64_year_dat, 'H:/RA- Lopman/MarketScan/Data for Analysis/in_rota_indirect_45to64_year_dat.csv')


# INDIRECT EFFECTS- ROTA INPATIENT, OVER TIME BY AGE GROUP- MATRIX AND CORRELATION #
####################################################################################
# importing matrix from excel/csv file
rota_indirect_agegrp_year <- read.csv ("H:\\RA- Lopman\\MarketScan\\Data for Analysis\\RVGE Indirect Effects by Age Group Over time- Updated Aug 08 2018.csv", header = T)
  colnames(rota_indirect_agegrp_year) <- c("Age", 2008, 2009, 2010, 2011, 2012, 2013, 2014, 2015, 2016)
  rownames(rota_indirect_agegrp_year) <- c("0-4", "5-9", "10-14", "15-24", "25-44", "45-64")
  rota_indirect_agegrp_year$Age <- NULL
# converting dataframe to matrix
rota_indirect_matrix <- data.matrix(rota_indirect_agegrp_year)

# creating heatmap
rota_indirect_heatmap <- heatmap.2(rota_indirect_matrix, Rowv=NULL,Colv=NULL, 
          col = rev(heat.colors(256)), 
          scale="none",
          margins=c(4,3), # ("margin.Y", "margin.X")
          cexRow=1.4, cexCo=1.4,
          trace='none', 
          symkey=FALSE, 
          symbreaks=FALSE, 
          dendrogram='none',
          density.info="none",  
          keysize=1, 
          #( "bottom.margin", "left.margin", "top.margin", "left.margin" )
          key.par=list(mar=c(3.5,0,3,0)),
          # lmat -- added 2 lattice sections (5 and 6) for padding
          lmat=rbind(c(5, 4, 2), c(6, 1, 3)), lhei=c(2.5, 5), lwid=c(1, 10, 1))

# same heatmap, this time with direct effects among 0-4 included
# importing matrix from excel/csv file
rota_direct_indirect_agegrp_year <- read.csv ("H:\\RA- Lopman\\MarketScan\\Data for Analysis\\RVGE Direct and Indirect Effects by Age Group Over time- Updated Aug 15 2018.csv", header = T)
colnames(rota_direct_indirect_agegrp_year) <- c("Age", 2008, 2009, 2010, 2011, 2012, 2013, 2014, 2015, 2016)
rownames(rota_direct_indirect_agegrp_year) <- c("0-4 direct", "0-4 indirect","5-9", "10-14", "15-24", "25-44", "45-64")
rota_direct_indirect_agegrp_year$Age <- NULL
# converting dataframe to matrix
rota_direct_indirect_matrix <- data.matrix(rota_direct_indirect_agegrp_year)

png("H:/RA- Lopman/MarketScan/Analysis/RVGE Indirect Heat Map.png",    # create PNG for the heat map        
    width = 5,        # 5 x 300 pixels
    height = 5,
    units="in",
    res = 1000,            # 300 pixels per inch
    pointsize = 11)        # smaller font size
# creating heatmap
rota_direct_indirect_heatmap <- heatmap.2(rota_direct_indirect_matrix, Rowv=NULL,Colv=NULL, 
                                   col = rev(heat.colors(256)), 
                                   scale="none",
                                   margins=c(4,3), # ("margin.Y", "margin.X")
                                   cexRow=1.2, cexCo=1.2,
                                   trace='none', 
                                   symkey=FALSE, 
                                   symbreaks=FALSE, 
                                   dendrogram='none',
                                   density.info="none",  
                                   keysize=2, 
                                   key.xlab,
                                   #( "bottom.margin", "left.margin", "top.margin", "left.margin" )
                                   key.par=list(mar=c(4,0,3,1)),
                                   # lmat -- added 2 lattice sections (5 and 6) for padding
                                   lmat=rbind(c(5, 4, 2), c(6, 1, 3)), lhei=c(2.5, 5), lwid=c(1, 10, 1),
                                   srtCol=45)

dev.off()



# the below doesn't work yet-- just an idea


# Molly's suggested code:
# min=min(rota_indirect_matrix)
# max=max(rota_indirect_matrix)
# image.plot(rota_indirect_matrix, xlim=seq(2008,2016,1), ylim=seq(1,6,1),zlim=c(min,max)) 

# library(colorspace)
# mypalette<-colorRampPalette(c("darkorange4","darkorange2","darkorange","orange","gold","white","dodgerblue","dodgerblue2","dodgerblue4","navy","midnightblue"))(79) 

# image.plot(1:ncol(rota_indirect_matrix), 1:nrow(rota_indirect_matrix), t(rota_indirect_matrix), col = mypalette, axes = FALSE)
# axis(1, 1:ncol(rota_indirect_matrix), colnames(rota_indirect_matrix))
# axis(2, 1:nrow(rota_indirect_matrix), rownames(rota_indirect_matrix))
# for (x in 1:ncol(rota_indirect_matrix))
# for (y in 1:nrow(rota_indirect_matrix))
# text(x, y, rota_indirect_matrix[y,x])


# calculating correlation matrix, first rotating the matrix so we're looking at corr by age group (not year)
# resource: http://www.sthda.com/english/wiki/correlation-matrix-a-quick-start-guide-to-analyze-format-and-visualize-a-correlation-matrix-using-r-software
install.packages("Hmisc")
library("Hmisc")
rotate <- function(rota_indirect_matrix) t(apply(rota_indirect_matrix, 2, rev))
  rota_indirect_matrix_rotate   <- rotate(rotate(rotate(rota_indirect_matrix)))
  rota_indirect_matrix_reverse  <- apply(rota_indirect_matrix_rotate, 2, rev)
rota_indirect_correlation <- cor(rota_indirect_matrix_reverse)
  round(rota_indirect_correlation, 2)
rota_indirect_correlation_detailed <- rcorr(as.matrix(rota_indirect_matrix_reverse))
  round(rota_indirect_correlation_detailed, 2)
  symnum(rota_indirect_correlation_detailed, cutpoints = c(0.3, 0.6, 0.8, 0.9, 0.95),
         symbols = c(" ", ".", ",", "+", "*", "B"))
  
  
  
# INDIRECT EFFECTS- ROTA INPATIENT, AGE 0 OVER TIME #
#####################################################
#creating dataset to run models
in_0_uv_year <- foreach(i=2008:2016) %do% {
  in_0_uv[ which(in_0_uv$prepost == 0 | in_0_uv$year2 == i), ]
}
#running models for each year
in_rota_indirect_0_year_dat = foreach(year_seq=1:length(in_0_uv_year) ,.combine=rbind) %do%{
in_rota_indirect_0_year_mod = glm.nb(count_rota ~ prepost + offset(log(py)), data = in_0_uv_year[[year_seq]])
  significance = summary(in_rota_indirect_0_year_mod)
  cbind(exp(coef(in_rota_indirect_0_year_mod)))  
  cbind(exp(confint(in_rota_indirect_0_year_mod))) 
  significance$coefficients[,4]
  bla = unique(tail(in_0_uv_year[[year_seq]]['year2']))
  out = cbind(cbind(exp(coef(in_rota_indirect_0_year_mod))), cbind(exp(confint(in_rota_indirect_0_year_mod))), significance$coefficients[,4], rep(bla, length(significance$coefficients[,4])))
}
#outputting models to csv file
write.csv(in_rota_indirect_0_year_dat, 'H:/RA- Lopman/MarketScan/Data for Analysis/in_rota_indirect_0_year_dat.csv')


# INDIRECT EFFECTS- ROTA INPATIENT, AGE 1 OVER TIME #
#####################################################
#creating dataset to run models
in_1_uv_year <- foreach(i=2008:2016) %do% {
  in_1_uv[ which(in_1_uv$prepost == 0 | in_1_uv$year2 == i), ]
}
#running models for each year
in_rota_indirect_1_year_dat = foreach(year_seq=1:length(in_1_uv_year) ,.combine=rbind) %do%{
  in_rota_indirect_1_year_mod = glm.nb(count_rota ~ prepost + offset(log(py)), data = in_1_uv_year[[year_seq]])
  significance = summary(in_rota_indirect_1_year_mod)
  cbind(exp(coef(in_rota_indirect_1_year_mod)))  
  CI=try(exp(confint(in_rota_indirect_1_year_mod)),silent=T)
  CI_na=matrix(NA, nrow=2,ncol=2)
  if(class(CI)=="try-error"){
    CI2=CI_na; print('coefficient error')
  } else {
    CI2=CI
  } 
  significance$coefficients[,4]
  bla = unique(tail(in_1_uv_year[[year_seq]]['year2']))
  out = cbind(cbind(exp(coef(in_rota_indirect_1_year_mod))), cbind(exp(confint(in_rota_indirect_1_year_mod))), significance$coefficients[,4], rep(bla, length(significance$coefficients[,4])))
}
#outputting models to csv file
write.csv(in_rota_indirect_1_year_dat, 'H:/RA- Lopman/MarketScan/Data for Analysis/in_rota_indirect_1_year_dat.csv')


#####################################################################################
#                             TOTAL EFFECTS- BY AGE/AGE GROUP                       #
#####################################################################################


# TOTAL EFFECTS- ROTA INPATIENT, BY AGE UNDER 10 #
##################################################
#creating variable ("total") in the dataset to run models
inpatient_a$total <- ifelse(inpatient_a$prepost == 0, 0,
                            ifelse(inpatient_a$prepost == 1 & inpatient_a$vax_status == 1, 1, NA))
#creating dataset to run models
in_total_age <- foreach(a=0:9) %do% {
  inpatient_a[ which(inpatient_a$age == a), ]
}
#running models for each age
in_rota_total_dat = foreach(u10_seq=1:10 ,.combine=rbind) %do%{
  in_rota_total_age_mod = glm.nb(count_rota ~ total + offset(log(py)), data = in_total_age[[u10_seq]])
  significance = summary(in_rota_total_age_mod)
  cbind(exp(coef(in_rota_total_age_mod))) 
  CI=try(exp(confint(in_rota_total_age_mod)),silent=T)
  CI_na=matrix(NA, nrow=2,ncol=2)
  if(class(CI)=="try-error"){
    CI2=CI_na; print('coefficient error')
  } else {
    CI2=CI
  } 
  significance$coefficients[,4]
  bla = unique(tail(in_total_age[[u10_seq]]['age'])) 
  out = cbind(cbind(exp(coef(in_rota_total_age_mod))), CI2, significance$coefficients[,4], rep(bla, length(significance$coefficients[,4])))
}
#outputting models to csv file
write.csv(in_rota_total_dat, 'H:/RA- Lopman/MarketScan/Data for Analysis/in_rota_total_dat.csv')


# TOTAL EFFECTS- ROTA INPATIENT, BY AGE GROUP #
###############################################
#creating variable ("total") in the dataset to run models
in_0to4_a$total <- ifelse(in_0to4_a$prepost == 0, 0,
                   ifelse(in_0to4_a$prepost == 1 & in_0to4_a$vax_status == 1, 1, NA))
in_5to9_a$total <- ifelse(in_5to9_a$prepost == 0, 0,
                   ifelse(in_5to9_a$prepost == 1 & in_5to9_a$vax_status == 1, 1, NA))
#running models for each age group
summary(in_rota_total_0to4 <- glm.nb(count_rota ~ total + offset(log(py)), data = in_0to4_a))
  cbind(exp(coef(in_rota_total_0to4)))  
  cbind(exp(confint(in_rota_total_0to4)))
summary(in_rota_total_5to9 <- glm.nb(count_rota ~ total + offset(log(py)), data = in_5to9_a))
  cbind(exp(coef(in_rota_total_5to9)))  
  cbind(exp(confint(in_rota_total_5to9)))
  
  
#####################################################################################
#                     TOTAL EFFECTS- OVER TIME/BY POST-VAX YEAR                     #
#####################################################################################  


# TOTAL EFFECTS- ROTA INPATIENT, AGE 0-4 OVER TIME #
####################################################
#creating dataset to run models (doing first few years individually b/c need to restrict age to those vax eligible)
in_0to4_2008_total <- in_0to4_a[ which(in_0to4_a$year2 == 2008 | (in_0to4_a$prepost == 0 & in_0to4_a$age <= 1)), ]
in_0to4_2009_total <- in_0to4_a[ which(in_0to4_a$year2 == 2009 | (in_0to4_a$prepost == 0 & in_0to4_a$age <= 2)), ]
in_0to4_2010_total <- in_0to4_a[ which(in_0to4_a$year2 == 2010 | (in_0to4_a$prepost == 0 & in_0to4_a$age <= 3)), ]
#running models for each year
summary(in_rota_total_0to4_2008 <- glm.nb(count_rota ~ total + offset(log(py)), data = in_0to4_2008_total))
  cbind(exp(coef(in_rota_total_0to4_2008)))  
  cbind(exp(confint(in_rota_total_0to4_2008)))
summary(in_rota_total_0to4_2009 <- glm.nb(count_rota ~ total + offset(log(py)), data = in_0to4_2009_total))
  cbind(exp(coef(in_rota_total_0to4_2009)))  
  cbind(exp(confint(in_rota_total_0to4_2009))) 
summary(in_rota_total_0to4_2010 <- glm.nb(count_rota ~ total + offset(log(py)), data = in_0to4_2010_total))
  cbind(exp(coef(in_rota_total_0to4_2010)))  
  cbind(exp(confint(in_rota_total_0to4_2010)))

#creating dataset to run models (use data/results from above for 2008-2010)
in_0to4_a_year <- foreach(i=2008:2016) %do% {
  in_0to4_a[ which(in_0to4_a$prepost == 0 | in_0to4_a$year2 == i), ]
}
#running models for each year
in_rota_total_0to4_year_dat = foreach(year_seq=1:length(in_0to4_a_year) ,.combine=rbind) %do%{
  in_rota_total_0to4_year_mod = glm.nb(count_rota ~ total + offset(log(py)), data = in_0to4_a_year[[year_seq]])
  significance = summary(in_rota_total_0to4_year_mod)
  cbind(exp(coef(in_rota_total_0to4_year_mod)))  
  cbind(exp(confint(in_rota_total_0to4_year_mod))) 
  significance$coefficients[,4]
  bla = unique(tail(in_0to4_a_year[[year_seq]]['year2']))
  out = cbind(cbind(exp(coef(in_rota_total_0to4_year_mod))), cbind(exp(confint(in_rota_total_0to4_year_mod))), significance$coefficients[,4], rep(bla, length(significance$coefficients[,4])))
}
#outputting models to csv file
write.csv(in_rota_total_0to4_year_dat, 'H:/RA- Lopman/MarketScan/Data for Analysis/in_rota_total_0to4_year_dat.csv')


#####################################################################################
#                           OVERALL EFFECTS- BY AGE/AGE GROUP                       #
#####################################################################################


# OVERALL EFFECTS- ROTA INPATIENT, BY AGE UNDER 10 #
####################################################
#creating dataset to run models
in_overall_age <- foreach(a=0:9) %do% {
  inpatient_a[ which(inpatient_a$age == a), ]
}
#running models for each age
in_rota_overall_dat = foreach(u10_seq=1:10 ,.combine=rbind) %do%{
  in_rota_overall_age_mod = glm.nb(count_rota ~ prepost + offset(log(py)), data = in_overall_age[[u10_seq]])
  significance = summary(in_rota_overall_age_mod)
  cbind(exp(coef(in_rota_overall_age_mod))) 
  CI=try(exp(confint(in_rota_overall_age_mod)),silent=T)
  CI_na=matrix(NA, nrow=2,ncol=2)
  if(class(CI)=="try-error"){
    CI2=CI_na; print('coefficient error')
  } else {
    CI2=CI
  } 
  significance$coefficients[,4]
  bla = unique(tail(in_overall_age[[u10_seq]]['age'])) 
  out = cbind(cbind(exp(coef(in_rota_overall_age_mod))), CI2, significance$coefficients[,4], rep(bla, length(significance$coefficients[,4])))
}
#outputting models to csv file
write.csv(in_rota_overall_dat, 'H:/RA- Lopman/MarketScan/Data for Analysis/in_rota_overall_dat.csv')


# OVERALL EFFECTS- ROTA INPATIENT, BY AGE GROUP #
##################################################
#creating dataset to run models
agegrp_vector=c("0-4", "5-9", "10-14", "15-24", "25-44", "45-64")
in_overall_agegrp <- foreach(ag=1:6) %do% {
  inpatient_a[ which(inpatient_a$agegrp3 == agegrp_vector[ag]), ]
}
#running models for each age
in_rota_overall_agegrp_dat = foreach(ag_seq=1:6 ,.combine=rbind) %do%{
  in_rota_overall_agegrp_mod = glm.nb(count_rota ~ prepost + offset(log(py)), data = in_overall_agegrp[[ag_seq]])
  significance = summary(in_rota_overall_agegrp_mod)
  cbind(exp(coef(in_rota_overall_agegrp_mod))) 
  CI=try(exp(confint(in_rota_overall_agegrp_mod)),silent=T)
  CI_na=matrix(NA, nrow=2,ncol=2)
  if(class(CI)=="try-error"){
    CI2=CI_na; print('coefficient error')
  } else {
    CI2=CI
  } 
  significance$coefficients[,4]
  bla = unique(tail(in_overall_agegrp[[ag_seq]]['agegrp'])) 
  out = cbind(cbind(exp(coef(in_rota_overall_agegrp_mod))), CI2, significance$coefficients[,4], rep(bla, length(significance$coefficients[,4])))
}
#outputting models to csv file
write.csv(in_rota_overall_agegrp_dat, 'H:/RA- Lopman/MarketScan/Data for Analysis/in_rota_overall_agegrp_dat.csv')


# OVERALL EFFECTS- ROTA INPATIENT, ENTIRE POPULATION #
######################################################
summary(in_rota_overall_all <- glm.nb(count_rota ~ prepost + offset(log(py)), data = inpatient_a))
  cbind(exp(coef(in_rota_overall_all)))  
  cbind(exp(confint(in_rota_overall_all)))


#####################################################################################
#                      OVERALL EFFECTS- OVER TIME/BY POST-VAX YEAR                  #
#####################################################################################


# OVERALL EFFECTS- ROTA INPATIENT, AGE 0-4 OVER TIME #
######################################################
#creating datasets to run models (doing first few years individually b/c need to restrict age to those vax eligible)
in_rota_overall_2008 <- inpatient_a[ which((inpatient_a$prepost == 0 | inpatient_a$year2 == 2008) & inpatient_a$age <= 1), ]
in_rota_overall_2009 <- inpatient_a[ which((inpatient_a$prepost == 0 | inpatient_a$year2 == 2009) & inpatient_a$age <= 2), ]
in_rota_overall_2010 <- inpatient_a[ which((inpatient_a$prepost == 0 | inpatient_a$year2 == 2010) & inpatient_a$age <= 3), ]
#running models for each year
summary(in_rota_overall_2008 <- glm.nb(count_rota ~ prepost + offset(log(py)), data = in_rota_overall_2008))
  cbind(exp(coef(in_rota_overall_2008)))  
  cbind(exp(confint(in_rota_overall_2008)))
summary(in_rota_overall_2009 <- glm.nb(count_rota ~ prepost + offset(log(py)), data = in_rota_overall_2009))
  cbind(exp(coef(in_rota_overall_2009)))  
  cbind(exp(confint(in_rota_overall_2009)))
summary(in_rota_overall_2010 <- glm.nb(count_rota ~ prepost + offset(log(py)), data = in_rota_overall_2010))
  cbind(exp(coef(in_rota_overall_2010)))  
  cbind(exp(confint(in_rota_overall_2010)))
  
#creating dataset to run models (use data/results from above for 2008-2010)
in_0to4_overall_year <- foreach(i=2008:2016) %do% {
   in_0to4_a[ which(in_0to4_a$prepost == 0 | in_0to4_a$year2 == i), ]
}
#running models for each year
in_rota_overall_0to4_year_dat = foreach(year_seq=1:length(in_0to4_overall_year) ,.combine=rbind) %do%{
   in_rota_overall_0to4_year_mod = glm.nb(count_rota ~ prepost + offset(log(py)), data = in_0to4_overall_year[[year_seq]])
   significance = summary(in_rota_overall_0to4_year_mod)
   cbind(exp(coef(in_rota_overall_0to4_year_mod)))  
   cbind(exp(confint(in_rota_overall_0to4_year_mod))) 
   significance$coefficients[,4]
   bla = unique(tail(in_0to4_overall_year[[year_seq]]['year2']))
   out = cbind(cbind(exp(coef(in_rota_overall_0to4_year_mod))), cbind(exp(confint(in_rota_overall_0to4_year_mod))), significance$coefficients[,4], rep(bla, length(significance$coefficients[,4])))
}
#outputting models to csv file
write.csv(in_rota_overall_0to4_year_dat, 'H:/RA- Lopman/MarketScan/Data for Analysis/in_rota_overall_0to4_year_dat.csv')









#####################################################################################
#####################################################################################
#                                                                                   #
#           ACUTE GASTROENTERITIS (INPATIENT) ANALYSIS - STANDARD METHOD            #
#                                                                                   #
#####################################################################################
#####################################################################################



#####################################################################################
#                           DIRECT EFFECTS- BY AGE/AGE GROUP                        #
#####################################################################################


# DIRECT EFFECTS- AGE INPATIENT, BY AGE UNDER 10 #
##################################################
#creating dataset to run models
in_rs_post_age <- foreach(a=0:9) %do% {
  in_rs_post[ which(in_rs_post$age == a), ]
}
#running models for each age
in_age_direct_dat = foreach(a_seq=1:10 ,.combine=rbind) %do%{
  in_age_direct_age_mod = glm.nb(count_age ~ vax_status + offset(log(py)), data = in_rs_post_age[[a_seq]])
  significance = summary(in_age_direct_age_mod)
  cbind(exp(coef(in_age_direct_age_mod))) 
  CI=try(exp(confint(in_age_direct_age_mod)),silent=T)
  CI_na=matrix(NA, nrow=2,ncol=2)
  if(class(CI)=="try-error"){
    CI2=CI_na; print('coefficient error')
  } else {
    CI2=CI
  } 
  significance$coefficients[,4]
  bla = unique(tail(in_rs_post_age[[a_seq]]['age'])) 
  out = cbind(cbind(exp(coef(in_age_direct_age_mod))), CI2, significance$coefficients[,4], rep(bla, length(significance$coefficients[,4])), in_age_direct_age_mod$aic)
}
#outputting models to csv file
write.csv(in_age_direct_dat, 'H:/RA- Lopman/MarketScan/Data for Analysis/in_age_direct_dat.csv')


# DIRECT EFFECTS- AGE INPATIENT, BY AGE GROUP #
###############################################
#creating dataset to run models
in_rs_post_0to4  <- in_rs_post[ which(in_rs_post$agegrp == "0-4"), ]
in_rs_post_5to9  <- in_rs_post[ which(in_rs_post$agegrp == "5-9"), ]
#running models for each age
summary(in_age_direct_0to4 <- glm.nb(count_age ~ vax_status + offset(log(py)), data = in_rs_post_0to4))
  cbind(exp(coef(in_age_direct_0to4)))  
  cbind(exp(confint(in_age_direct_0to4)))
summary(in_age_direct_5to9 <- glm.nb(count_age ~ vax_status + offset(log(py)), data = in_rs_post_5to9))
  cbind(exp(coef(in_age_direct_5to9)))  
  cbind(exp(confint(in_age_direct_5to9)))


#####################################################################################
#                    DIRECT EFFECTS- OVER TIME/BY POST-VAX YEAR                     #
#####################################################################################


# DIRECT EFFECTS- AGE INPATIENT, AGE 0-4 OVER TIME #
####################################################
summary(in_age_direct_2008_0to4 <- glm.nb(count_age ~ vax_status + offset(log(py)), data = in_rs_post_2008_0to4))
  cbind(exp(coef(in_age_direct_2008_0to4)))  
  cbind(exp(confint(in_age_direct_2008_0to4)))  
summary(in_age_direct_2009_0to4 <- glm.nb(count_age ~ vax_status + offset(log(py)), data = in_rs_post_2009_0to4))
  cbind(exp(coef(in_age_direct_2009_0to4)))  
  cbind(exp(confint(in_age_direct_2009_0to4)))  
summary(in_age_direct_2010_0to4 <- glm.nb(count_age ~ vax_status + offset(log(py)), data = in_rs_post_2010_0to4))
  cbind(exp(coef(in_age_direct_2010_0to4)))  
  cbind(exp(confint(in_age_direct_2010_0to4)))  
summary(in_age_direct_2011_0to4 <- glm.nb(count_age ~ vax_status + offset(log(py)), data = in_rs_post_2011_0to4))
  cbind(exp(coef(in_age_direct_2011_0to4)))  
  cbind(exp(confint(in_age_direct_2011_0to4)))  
summary(in_age_direct_2012_0to4 <- glm.nb(count_age ~ vax_status + offset(log(py)), data = in_rs_post_2012_0to4))
  cbind(exp(coef(in_age_direct_2012_0to4)))  
  cbind(exp(confint(in_age_direct_2012_0to4)))  
summary(in_age_direct_2013_0to4 <- glm.nb(count_age ~ vax_status + offset(log(py)), data = in_rs_post_2013_0to4))
  cbind(exp(coef(in_age_direct_2013_0to4)))  
  cbind(exp(confint(in_age_direct_2013_0to4)))  
summary(in_age_direct_2014_0to4 <- glm.nb(count_age ~ vax_status + offset(log(py)), data = in_rs_post_2014_0to4))
  cbind(exp(coef(in_age_direct_2014_0to4)))  
  cbind(exp(confint(in_age_direct_2014_0to4)))  
summary(in_age_direct_2015_0to4 <- glm.nb(count_age ~ vax_status + offset(log(py)), data = in_rs_post_2015_0to4))
  cbind(exp(coef(in_age_direct_2015_0to4)))  
  cbind(exp(confint(in_age_direct_2015_0to4)))  
summary(in_age_direct_2016_0to4 <- glm.nb(count_age ~ vax_status + offset(log(py)), data = in_rs_post_2016_0to4))
  cbind(exp(coef(in_age_direct_2016_0to4)))  
  cbind(exp(confint(in_age_direct_2016_0to4)))  


#####################################################################################
#                         INDIRECT EFFECTS- BY AGE/AGE GROUP                        #
#####################################################################################


# INDIRECT EFFECTS- AGE INPATIENT, BY AGE #
###########################################
#creating dataset to run models
in_rs_uv_age <- foreach(a=0:9) %do% {
  in_rs_uv[ which(in_rs_uv$age == a), ]
}
#running models for each age
in_age_indirect_dat = foreach(u10_seq=1:10 ,.combine=rbind) %do%{
  in_age_indirect_age_mod = glm.nb(count_age ~ prepost + offset(log(py)), data = in_rs_uv_age[[u10_seq]])
  significance = summary(in_age_indirect_age_mod)
  cbind(exp(coef(in_age_indirect_age_mod))) 
  CI=try(exp(confint(in_age_indirect_age_mod)),silent=T)
  CI_na=matrix(NA, nrow=2,ncol=2)
  if(class(CI)=="try-error"){
    CI2=CI_na; print('coefficient error')
  } else {
    CI2=CI
  } 
  significance$coefficients[,4]
  bla = unique(tail(in_rs_uv_age[[u10_seq]]['age'])) 
  out = cbind(cbind(exp(coef(in_age_indirect_age_mod))), CI2, significance$coefficients[,4], rep(bla, length(significance$coefficients[,4])), in_age_indirect_age_mod$aic)
}
#outputting models to csv file
write.csv(in_age_indirect_dat, 'H:/RA- Lopman/MarketScan/Data for Analysis/in_age_indirect_dat.csv')



# INDIRECT EFFECTS- AGE INPATIENT, BY AGE GROUP #
#################################################
#creating dataset to run models
agegrp_vector=c("0-4", "5-9", "10-14", "15-24", "25-44", "45-64")
in_rs_uv_agegrp <- foreach(ag=1:6) %do% {
  in_rs_uv[ which(in_rs_uv$agegrp3 == agegrp_vector[ag]), ]
}
#running models for each age
in_age_indirect_agegrp_dat = foreach(ag_seq=1:6 ,.combine=rbind) %do%{
  in_age_indirect_agegrp_mod = glm.nb(count_age ~ prepost + offset(log(py)), data = in_rs_uv_agegrp[[ag_seq]])
  significance = summary(in_age_indirect_agegrp_mod)
  cbind(exp(coef(in_age_indirect_agegrp_mod))) 
  CI=try(exp(confint(in_age_indirect_agegrp_mod)),silent=T)
  CI_na=matrix(NA, nrow=2,ncol=2)
  if(class(CI)=="try-error"){
    CI2=CI_na; print('coefficient error')
  } else {
    CI2=CI
  } 
  significance$coefficients[,4]
  bla = unique(tail(in_rs_uv_agegrp[[ag_seq]]['agegrp'])) 
  out = cbind(cbind(exp(coef(in_age_indirect_agegrp_mod))), CI2, significance$coefficients[,4], rep(bla, length(significance$coefficients[,4])), in_age_indirect_agegrp_mod$aic)
}
#outputting models to csv file
write.csv(in_age_indirect_agegrp_dat, 'H:/RA- Lopman/MarketScan/Data for Analysis/in_age_indirect_agegrp_dat.csv')


#####################################################################################
#                    INDIRECT EFFECTS- OVER TIME/BY POST-VAX YEAR                   #
#####################################################################################


# INDIRECT EFFECTS- AGE INPATIENT, 0-4 OVER TIME #
##################################################
summary(in_age_indirect_2008_0to4 <- glm.nb(count_age ~ prepost + time + offset(log(py)), data = in_rs_2008_0to4_uv))
  cbind(exp(coef(in_age_indirect_2008_0to4)))  
  cbind(exp(confint(in_age_indirect_2008_0to4)))   
summary(in_age_indirect_2009_0to4 <- glm.nb(count_age ~ prepost + time + offset(log(py)), data = in_rs_2009_0to4_uv))
  cbind(exp(coef(in_age_indirect_2009_0to4)))  
  cbind(exp(confint(in_age_indirect_2009_0to4))) 
summary(in_age_indirect_2010_0to4 <- glm.nb(count_age ~ prepost + time + offset(log(py)), data = in_rs_2010_0to4_uv))
  cbind(exp(coef(in_age_indirect_2010_0to4)))  
  cbind(exp(confint(in_age_indirect_2010_0to4))) 
summary(in_age_indirect_2011_0to4 <- glm.nb(count_age ~ prepost + time + offset(log(py)), data = in_rs_2011_0to4_uv))
  cbind(exp(coef(in_age_indirect_2011_0to4)))  
  cbind(exp(confint(in_age_indirect_2011_0to4))) 
summary(in_age_indirect_2012_0to4 <- glm.nb(count_age ~ prepost + time + offset(log(py)), data = in_rs_2012_0to4_uv))
  cbind(exp(coef(in_age_indirect_2012_0to4)))  
  cbind(exp(confint(in_age_indirect_2012_0to4))) 
summary(in_age_indirect_2013_0to4 <- glm.nb(count_age ~ prepost + time + offset(log(py)), data = in_rs_2013_0to4_uv))
  cbind(exp(coef(in_age_indirect_2013_0to4)))  
  cbind(exp(confint(in_age_indirect_2013_0to4))) 
summary(in_age_indirect_2014_0to4 <- glm.nb(count_age ~ prepost + time + offset(log(py)), data = in_rs_2014_0to4_uv))
  cbind(exp(coef(in_age_indirect_2014_0to4)))  
  cbind(exp(confint(in_age_indirect_2014_0to4))) 
summary(in_age_indirect_2015_0to4 <- glm.nb(count_age ~ prepost + time + offset(log(py)), data = in_rs_2015_0to4_uv))
  cbind(exp(coef(in_age_indirect_2015_0to4)))  
  cbind(exp(confint(in_age_indirect_2015_0to4))) 
summary(in_age_indirect_2016_0to4 <- glm.nb(count_age ~ prepost + time + offset(log(py)), data = in_rs_2016_0to4_uv))
  cbind(exp(coef(in_age_indirect_2016_0to4)))  
  cbind(exp(confint(in_age_indirect_2016_0to4))) 


#####################################################################################
#                           TOTAL EFFECTS- BY AGE/AGE GROUP                         #
#####################################################################################


# TOTAL EFFECTS- AGE INPATIENT, BY AGE UNDER 10 #
#################################################
#creating variable ("total") in the dataset to run models
inpatient_rs$total  <- ifelse(inpatient_rs$prepost == 0, 0,
                       ifelse(inpatient_rs$prepost == 1 & inpatient_rs$vax_status == 1, 1, NA))
#creating dataset to run models
in_age_total_age <- foreach(a=0:9) %do% {
  inpatient_rs[ which(inpatient_rs$age == a), ]
}
#running models for each age
in_age_total_dat = foreach(u10_seq=1:10 ,.combine=rbind) %do%{
  in_age_total_age_mod = glm.nb(count_age ~ total + offset(log(py)), data = in_age_total_age[[u10_seq]])
  significance = summary(in_age_total_age_mod)
  cbind(exp(coef(in_age_total_age_mod))) 
  CI=try(exp(confint(in_age_total_age_mod)),silent=T)
  CI_na=matrix(NA, nrow=2,ncol=2)
  if(class(CI)=="try-error"){
    CI2=CI_na; print('coefficient error')
  } else {
    CI2=CI
  } 
  significance$coefficients[,4]
  bla = unique(tail(in_age_total_age[[u10_seq]]['age'])) 
  out = cbind(cbind(exp(coef(in_age_total_age_mod))), CI2, significance$coefficients[,4], rep(bla, length(significance$coefficients[,4])), in_age_total_age_mod$aic)
}
#outputting models to csv file
write.csv(in_age_total_dat, 'H:/RA- Lopman/MarketScan/Data for Analysis/in_age_total_dat.csv')


# TOTAL EFFECTS- AGE INPATIENT, BY AGE GROUP #
##############################################
#creating dataset to run models
in_0to4_rs     <- inpatient_rs[ which(inpatient_rs$agegrp3 == "0-4"), ]
in_5to9_rs     <- inpatient_rs[ which(inpatient_rs$agegrp3 == "5-9"), ]
#running models for each age group
summary(in_age_total_0to4 <- glm.nb(count_age ~ total + offset(log(py)), data = in_0to4_rs))
  cbind(exp(coef(in_age_total_0to4)))  
  cbind(exp(confint(in_age_total_0to4)))
summary(in_age_total_5to9 <- glm.nb(count_age ~ total + offset(log(py)), data = in_5to9_rs))
  cbind(exp(coef(in_age_total_5to9)))  
  cbind(exp(confint(in_age_total_5to9)))


#####################################################################################
#                         OVERALL EFFECTS- BY AGE/AGE GROUP                         #
#####################################################################################

  
# OVERALL EFFECTS- AGE INPATIENT, BY AGE UNDER 10 #
###################################################
#creating dataset to run models
in_age_overall_age <- foreach(a=0:9) %do% {
   inpatient_rs[ which(inpatient_rs$age == a), ]
}
#running models for each age
in_age_overall_dat = foreach(u10_seq=1:10 ,.combine=rbind) %do%{
  in_age_overall_age_mod = glm.nb(count_age ~ prepost + offset(log(py)), data = in_age_overall_age[[u10_seq]])
  significance = summary(in_age_overall_age_mod)
  cbind(exp(coef(in_age_overall_age_mod))) 
  CI=try(exp(confint(in_age_overall_age_mod)),silent=T)
  CI_na=matrix(NA, nrow=2,ncol=2)
  if(class(CI)=="try-error"){
  CI2=CI_na; print('coefficient error')
  } else {
   CI2=CI
  } 
  significance$coefficients[,4]
  bla = unique(tail(in_age_overall_age[[u10_seq]]['age'])) 
  out = cbind(cbind(exp(coef(in_age_overall_age_mod))), CI2, significance$coefficients[,4], rep(bla, length(significance$coefficients[,4])), in_age_overall_age_mod$aic)
}
#outputting models to csv file
write.csv(in_age_overall_dat, 'H:/RA- Lopman/MarketScan/Data for Analysis/in_age_overall_dat.csv')
  
  
# OVERALL EFFECTS- AGE INPATIENT, BY AGE GROUP #
################################################
#creating dataset to run models
agegrp_vector=c("0-4", "5-9", "10-14", "15-24", "25-44", "45-64")
in_age_overall_agegrp <- foreach(ag=1:6) %do% {
  inpatient_rs[ which(inpatient_rs$agegrp3 == agegrp_vector[ag]), ]
}
#running models for each age
in_age_overall_agegrp_dat = foreach(ag_seq=1:6 ,.combine=rbind) %do%{
  in_age_overall_agegrp_mod = glm.nb(count_age ~ prepost + offset(log(py)), data = in_age_overall_agegrp[[ag_seq]])
  significance = summary(in_age_overall_agegrp_mod)
  cbind(exp(coef(in_age_overall_agegrp_mod))) 
  CI=try(exp(confint(in_age_overall_agegrp_mod)),silent=T)
  CI_na=matrix(NA, nrow=2,ncol=2)
  if(class(CI)=="try-error"){
    CI2=CI_na; print('coefficient error')
  } else {
    CI2=CI
  } 
  significance$coefficients[,4]
  bla = unique(tail(in_age_overall_agegrp[[ag_seq]]['agegrp'])) 
  out = cbind(cbind(exp(coef(in_age_overall_agegrp_mod))), CI2, significance$coefficients[,4], rep(bla, length(significance$coefficients[,4])), in_age_overall_agegrp_mod$aic)
}
#outputting models to csv file
write.csv(in_age_overall_agegrp_dat, 'H:/RA- Lopman/MarketScan/Data for Analysis/in_age_overall_agegrp_dat.csv')


# OVERALL EFFECTS- AGE INPATIENT, ENTIRE POPULATION #
#####################################################
summary(in_age_overall_all <- glm.nb(count_age ~ prepost + offset(log(py)), data = inpatient_rs))
  cbind(exp(coef(in_age_overall_all)))  
  cbind(exp(confint(in_age_overall_all)))







#####################################################################################
#####################################################################################
#                                                                                   #
#                    ACUTE GASTROENTERITIS (OUTPATIENT) ANALYSIS                    #
#                                                                                   #
#####################################################################################
#####################################################################################


#####################################################################################
#                           DIRECT EFFECTS- BY AGE/AGE GROUP                        #
#####################################################################################


# DIRECT EFFECTS- AGE OUTPATIENT, BY AGE UNDER 10 #
###################################################
#creating dataset to run models
out_rs_post_age <- foreach(a=0:9) %do% {
  out_rs_post[ which(out_rs_post$age == a), ]
}
#running models for each age
out_age_direct_dat = foreach(a_seq=1:10 ,.combine=rbind) %do%{
  out_age_direct_age_mod = glm.nb(count_age ~ vax_status + offset(log(py)), data = out_rs_post_age[[a_seq]])
  significance = summary(out_age_direct_age_mod)
  cbind(exp(coef(out_age_direct_age_mod))) 
  CI=try(exp(confint(out_age_direct_age_mod)),silent=T)
  CI_na=matrix(NA, nrow=2,ncol=2)
  if(class(CI)=="try-error"){
    CI2=CI_na; print('coefficient error')
  } else {
    CI2=CI
  } 
  significance$coefficients[,4]
  bla = unique(tail(out_rs_post_age[[a_seq]]['age'])) 
  out = cbind(cbind(exp(coef(out_age_direct_age_mod))), CI2, significance$coefficients[,4], rep(bla, length(significance$coefficients[,4])), out_age_direct_age_mod$aic)
}
#outputting models to csv file
write.csv(out_age_direct_dat, 'H:/RA- Lopman/MarketScan/Data for Analysis/out_age_direct_dat.csv')


# DIRECT EFFECTS- AGE OUTPATIENT, BY AGE GROUP #
################################################
#creating dataset to run models
out_rs_post_0to4  <- out_rs_post[ which(out_rs_post$agegrp == "0-4"), ]
out_rs_post_5to9  <- out_rs_post[ which(out_rs_post$agegrp == "5-9"), ]
#running models for each age
summary(out_age_direct_0to4 <- glm.nb(count_age ~ vax_status + offset(log(py)), data = out_rs_post_0to4))
  cbind(exp(coef(out_age_direct_0to4)))  
  cbind(exp(confint(out_age_direct_0to4)))
summary(out_age_direct_5to9 <- glm.nb(count_age ~ vax_status + offset(log(py)), data = out_rs_post_5to9))
  cbind(exp(coef(out_age_direct_5to9)))  
  cbind(exp(confint(out_age_direct_5to9)))


#####################################################################################
#                    DIRECT EFFECTS- OVER TIME/BY POST-VAX YEAR                     #
#####################################################################################


# DIRECT EFFECTS- AGE OUTPATIENT, AGE 0-4 OVER TIME #
#####################################################
summary(out_age_direct_2008_0to4 <- glm.nb(count_age ~ vax_status + offset(log(py)), data = out_rs_post_2008_0to4))
  cbind(exp(coef(out_age_direct_2008_0to4)))  
  cbind(exp(confint(out_age_direct_2008_0to4)))  
summary(out_age_direct_2009_0to4 <- glm.nb(count_age ~ vax_status + offset(log(py)), data = out_rs_post_2009_0to4))
  cbind(exp(coef(out_age_direct_2009_0to4)))  
  cbind(exp(confint(out_age_direct_2009_0to4)))  
summary(out_age_direct_2010_0to4 <- glm.nb(count_age ~ vax_status + offset(log(py)), data = out_rs_post_2010_0to4))
  cbind(exp(coef(out_age_direct_2010_0to4)))  
  cbind(exp(confint(out_age_direct_2010_0to4)))  
summary(out_age_direct_2011_0to4 <- glm.nb(count_age ~ vax_status + offset(log(py)), data = out_rs_post_2011_0to4))
  cbind(exp(coef(out_age_direct_2011_0to4)))  
  cbind(exp(confint(out_age_direct_2011_0to4)))  
summary(out_age_direct_2012_0to4 <- glm.nb(count_age ~ vax_status + offset(log(py)), data = out_rs_post_2012_0to4))
  cbind(exp(coef(out_age_direct_2012_0to4)))  
  cbind(exp(confint(out_age_direct_2012_0to4)))  
summary(out_age_direct_2013_0to4 <- glm.nb(count_age ~ vax_status + offset(log(py)), data = out_rs_post_2013_0to4))
  cbind(exp(coef(out_age_direct_2013_0to4)))  
  cbind(exp(confint(out_age_direct_2013_0to4)))  
summary(out_age_direct_2014_0to4 <- glm.nb(count_age ~ vax_status + offset(log(py)), data = out_rs_post_2014_0to4))
  cbind(exp(coef(out_age_direct_2014_0to4)))  
  cbind(exp(confint(out_age_direct_2014_0to4)))  
summary(out_age_direct_2015_0to4 <- glm.nb(count_age ~ vax_status + offset(log(py)), data = out_rs_post_2015_0to4))
  cbind(exp(coef(out_age_direct_2015_0to4)))  
  cbind(exp(confint(out_age_direct_2015_0to4)))  
summary(out_age_direct_2016_0to4 <- glm.nb(count_age ~ vax_status + offset(log(py)), data = out_rs_post_2016_0to4))
  cbind(exp(coef(out_age_direct_2016_0to4)))  
  cbind(exp(confint(out_age_direct_2016_0to4)))  


#####################################################################################
#                         INDIRECT EFFECTS- BY AGE/AGE GROUP                        #
#####################################################################################


# INDIRECT EFFECTS- AGE OUTPATIENT, BY AGE #
############################################
#creating dataset to run models
out_rs_uv_age <- foreach(a=0:9) %do% {
  out_rs_uv[ which(out_rs_uv$age == a), ]
}
#running models for each age
out_age_indirect_dat = foreach(u10_seq=1:10 ,.combine=rbind) %do%{
  out_age_indirect_age_mod = glm.nb(count_age ~ prepost + offset(log(py)), data = out_rs_uv_age[[u10_seq]])
  significance = summary(out_age_indirect_age_mod)
  cbind(exp(coef(out_age_indirect_age_mod))) 
  CI=try(exp(confint(out_age_indirect_age_mod)),silent=T)
  CI_na=matrix(NA, nrow=2,ncol=2)
  if(class(CI)=="try-error"){
    CI2=CI_na; print('coefficient error')
  } else {
    CI2=CI
  } 
  significance$coefficients[,4]
  bla = unique(tail(out_rs_uv_age[[u10_seq]]['age'])) 
  out = cbind(cbind(exp(coef(out_age_indirect_age_mod))), CI2, significance$coefficients[,4], rep(bla, length(significance$coefficients[,4])), out_age_indirect_age_mod$aic)
}
#outputting models to csv file
write.csv(out_age_indirect_dat, 'H:/RA- Lopman/MarketScan/Data for Analysis/out_age_indirect_dat.csv')



# INDIRECT EFFECTS- AGE OUTPATIENT, BY AGE GROUP #
##################################################
#creating dataset to run models
agegrp_vector=c("0-4", "5-9", "10-14", "15-24", "25-44", "45-64")
out_rs_uv_agegrp <- foreach(ag=1:6) %do% {
  out_rs_uv[ which(out_rs_uv$agegrp3 == agegrp_vector[ag]), ]
}
#running models for each age
out_age_indirect_agegrp_dat = foreach(ag_seq=1:6 ,.combine=rbind) %do%{
  out_age_indirect_agegrp_mod = glm.nb(count_age ~ prepost + offset(log(py)), data = out_rs_uv_agegrp[[ag_seq]])
  significance = summary(out_age_indirect_agegrp_mod)
  cbind(exp(coef(out_age_indirect_agegrp_mod))) 
  CI=try(exp(confint(out_age_indirect_agegrp_mod)),silent=T)
  CI_na=matrix(NA, nrow=2,ncol=2)
  if(class(CI)=="try-error"){
    CI2=CI_na; print('coefficient error')
  } else {
    CI2=CI
  } 
  significance$coefficients[,4]
  bla = unique(tail(out_rs_uv_agegrp[[ag_seq]]['agegrp'])) 
  out = cbind(cbind(exp(coef(out_age_indirect_agegrp_mod))), CI2, significance$coefficients[,4], rep(bla, length(significance$coefficients[,4])), out_age_indirect_agegrp_mod$aic)
}
#outputting models to csv file
write.csv(out_age_indirect_agegrp_dat, 'H:/RA- Lopman/MarketScan/Data for Analysis/out_age_indirect_agegrp_dat.csv')


#####################################################################################
#                    INDIRECT EFFECTS- OVER TIME/BY POST-VAX YEAR                   #
#####################################################################################


# INDIRECT EFFECTS- AGE OUTPATIENT, 0-4 OVER TIME #
###################################################
summary(out_age_indirect_2008_0to4 <- glm.nb(count_age ~ prepost + time + offset(log(py)), data = out_rs_2008_0to4_uv))
  cbind(exp(coef(out_age_indirect_2008_0to4)))  
  cbind(exp(confint(out_age_indirect_2008_0to4)))   
summary(out_age_indirect_2009_0to4 <- glm.nb(count_age ~ prepost + time + offset(log(py)), data = out_rs_2009_0to4_uv))
  cbind(exp(coef(out_age_indirect_2009_0to4)))  
  cbind(exp(confint(out_age_indirect_2009_0to4))) 
summary(out_age_indirect_2010_0to4 <- glm.nb(count_age ~ prepost + time + offset(log(py)), data = out_rs_2010_0to4_uv))
  cbind(exp(coef(out_age_indirect_2010_0to4)))  
  cbind(exp(confint(out_age_indirect_2010_0to4))) 
summary(out_age_indirect_2011_0to4 <- glm.nb(count_age ~ prepost + time + offset(log(py)), data = out_rs_2011_0to4_uv))
  cbind(exp(coef(out_age_indirect_2011_0to4)))  
  cbind(exp(confint(out_age_indirect_2011_0to4))) 
summary(out_age_indirect_2012_0to4 <- glm.nb(count_age ~ prepost + time + offset(log(py)), data = out_rs_2012_0to4_uv))
  cbind(exp(coef(out_age_indirect_2012_0to4)))  
  cbind(exp(confint(out_age_indirect_2012_0to4))) 
summary(out_age_indirect_2013_0to4 <- glm.nb(count_age ~ prepost + time + offset(log(py)), data = out_rs_2013_0to4_uv))
  cbind(exp(coef(out_age_indirect_2013_0to4)))  
  cbind(exp(confint(out_age_indirect_2013_0to4))) 
summary(out_age_indirect_2014_0to4 <- glm.nb(count_age ~ prepost + time + offset(log(py)), data = out_rs_2014_0to4_uv))
  cbind(exp(coef(out_age_indirect_2014_0to4)))  
  cbind(exp(confint(out_age_indirect_2014_0to4))) 
summary(out_age_indirect_2015_0to4 <- glm.nb(count_age ~ prepost + time + offset(log(py)), data = out_rs_2015_0to4_uv))
  cbind(exp(coef(out_age_indirect_2015_0to4)))  
  cbind(exp(confint(out_age_indirect_2015_0to4))) 
summary(out_age_indirect_2016_0to4 <- glm.nb(count_age ~ prepost + time + offset(log(py)), data = out_rs_2016_0to4_uv))
  cbind(exp(coef(out_age_indirect_2016_0to4)))  
  cbind(exp(confint(out_age_indirect_2016_0to4))) 


#####################################################################################
#                           TOTAL EFFECTS- BY AGE/AGE GROUP                         #
#####################################################################################


# TOTAL EFFECTS- AGE OUTPATIENT, BY AGE UNDER 10 #
##################################################
#creating variable ("total") in the dataset to run models
outpatient_rs$total  <- ifelse(outpatient_rs$prepost == 0, 0,
                        ifelse(outpatient_rs$prepost == 1 & outpatient_rs$vax_status == 1, 1, NA))
#creating dataset to run models
out_age_total_age <- foreach(a=0:9) %do% {
  outpatient_rs[ which(outpatient_rs$age == a), ]
}
#running models for each age
out_age_total_dat = foreach(u10_seq=1:10 ,.combine=rbind) %do%{
  out_age_total_age_mod = glm.nb(count_age ~ total + offset(log(py)), data = out_age_total_age[[u10_seq]])
  significance = summary(out_age_total_age_mod)
  cbind(exp(coef(out_age_total_age_mod))) 
  CI=try(exp(confint(out_age_total_age_mod)),silent=T)
  CI_na=matrix(NA, nrow=2,ncol=2)
  if(class(CI)=="try-error"){
    CI2=CI_na; print('coefficient error')
  } else {
    CI2=CI
  } 
  significance$coefficients[,4]
  bla = unique(tail(out_age_total_age[[u10_seq]]['age'])) 
  out = cbind(cbind(exp(coef(out_age_total_age_mod))), CI2, significance$coefficients[,4], rep(bla, length(significance$coefficients[,4])), out_age_total_age_mod$aic)
}
#outputting models to csv file
write.csv(out_age_total_dat, 'H:/RA- Lopman/MarketScan/Data for Analysis/out_age_total_dat.csv')


# TOTAL EFFECTS- AGE OUTPATIENT, BY AGE GROUP #
###############################################
#creating dataset to run models
out_0to4_rs     <- outpatient_rs[ which(outpatient_rs$agegrp3 == "0-4"), ]
out_5to9_rs     <- outpatient_rs[ which(outpatient_rs$agegrp3 == "5-9"), ]
#running models for each age group
summary(out_age_total_0to4 <- glm.nb(count_age ~ total + offset(log(py)), data = out_0to4_rs))
  cbind(exp(coef(out_age_total_0to4)))  
  cbind(exp(confint(out_age_total_0to4)))
summary(out_age_total_5to9 <- glm.nb(count_age ~ total + offset(log(py)), data = out_5to9_rs))
  cbind(exp(coef(out_age_total_5to9)))  
  cbind(exp(confint(out_age_total_5to9)))


#####################################################################################
#                         OVERALL EFFECTS- BY AGE/AGE GROUP                         #
#####################################################################################


# OVERALL EFFECTS- AGE OUTPATIENT, BY AGE UNDER 10 #
####################################################
#creating dataset to run models
out_age_overall_age <- foreach(a=0:9) %do% {
  outpatient_rs[ which(outpatient_rs$age == a), ]
}
#running models for each age
out_age_overall_dat = foreach(u10_seq=1:10 ,.combine=rbind) %do%{
  out_age_overall_age_mod = glm.nb(count_age ~ prepost + offset(log(py)), data = out_age_overall_age[[u10_seq]])
  significance = summary(out_age_overall_age_mod)
  cbind(exp(coef(out_age_overall_age_mod))) 
  CI=try(exp(confint(out_age_overall_age_mod)),silent=T)
  CI_na=matrix(NA, nrow=2,ncol=2)
  if(class(CI)=="try-error"){
    CI2=CI_na; print('coefficient error')
  } else {
    CI2=CI
  } 
  significance$coefficients[,4]
  bla = unique(tail(out_age_overall_age[[u10_seq]]['age'])) 
  out = cbind(cbind(exp(coef(out_age_overall_age_mod))), CI2, significance$coefficients[,4], rep(bla, length(significance$coefficients[,4])), out_age_overall_age_mod$aic)
}
#outputting models to csv file
write.csv(out_age_overall_dat, 'H:/RA- Lopman/MarketScan/Data for Analysis/out_age_overall_dat.csv')


# OVERALL EFFECTS- AGE OUTPATIENT, BY AGE GROUP #
#################################################
#creating dataset to run models
agegrp_vector=c("0-4", "5-9", "10-14", "15-24", "25-44", "45-64")
out_age_overall_agegrp <- foreach(ag=1:6) %do% {
  outpatient_rs[ which(outpatient_rs$agegrp3 == agegrp_vector[ag]), ]
}
#running models for each age
out_age_overall_agegrp_dat = foreach(ag_seq=1:6 ,.combine=rbind) %do%{
  out_age_overall_agegrp_mod = glm.nb(count_age ~ prepost + offset(log(py)), data = out_age_overall_agegrp[[ag_seq]])
  significance = summary(out_age_overall_agegrp_mod)
  cbind(exp(coef(out_age_overall_agegrp_mod))) 
  CI=try(exp(confint(out_age_overall_agegrp_mod)),silent=T)
  CI_na=matrix(NA, nrow=2,ncol=2)
  if(class(CI)=="try-error"){
    CI2=CI_na; print('coefficient error')
  } else {
    CI2=CI
  } 
  significance$coefficients[,4]
  bla = unique(tail(out_age_overall_agegrp[[ag_seq]]['agegrp'])) 
  out = cbind(cbind(exp(coef(out_age_overall_agegrp_mod))), CI2, significance$coefficients[,4], rep(bla, length(significance$coefficients[,4])), out_age_overall_agegrp_mod$aic)
}
#outputting models to csv file
write.csv(out_age_overall_agegrp_dat, 'H:/RA- Lopman/MarketScan/Data for Analysis/out_age_overall_agegrp_dat.csv')


# OVERALL EFFECTS- AGE OUTPATIENT, ENTIRE POPULATION #
######################################################
summary(out_age_overall_all <- glm.nb(count_age ~ prepost + offset(log(py)), data = outpatient_rs))
  cbind(exp(coef(out_age_overall_all)))  
  cbind(exp(confint(out_age_overall_all)))






###########################################################################
#        CALCULATING VACCINE EFFECTS-- AGE INPATIENT (New Methods)         #
###########################################################################

### Predicted vs. actual for 0-4 year olds ###

# developing prediction model based on pre-vax data WITHOUT TIME included
  in_pre_0to4_model_no_time <- glm.nb(count_age ~ imonth + offset(log(py)), data = in_pre_0to4)
    summary(in_pre_0to4_model_no_time)
# applying prediction model to post-vax data
  in_post_0to4_no_time <- cbind(in_post_0to4, predict(in_pre_0to4_model_no_time, in_post_0to4, 
                                type = "link", se.fit=TRUE))
# calculating actual and predicted rates within post-vax period
  in_post_0to4_no_time        <- within(in_post_0to4_no_time, {
    rate_age_actual           <- count_age/py*10000
    rate_age_expect_no_t      <- (exp(fit))/py*10000
    rate_age_expect_LL_no_t   <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_no_t   <- (exp(fit + 1.96*se.fit))/py*10000
  })
# preparing pre and "2007" data
  in_pre_0to4$fit                       <- NA
  in_pre_0to4$se.fit                    <- NA
  in_pre_0to4$residual.scale            <- NA
  in_pre_0to4$rate_age_actual           <- in_pre_0to4$count_age/in_pre_0to4$py*10000
  in_pre_0to4$rate_age_expect_no_t      <- NA
  in_pre_0to4$rate_age_expect_LL_no_t   <- NA
  in_pre_0to4$rate_age_expect_UL_no_t   <- NA
  in_2007_0to4$fit                      <- NA
  in_2007_0to4$se.fit                   <- NA
  in_2007_0to4$residual.scale           <- NA
  in_2007_0to4$rate_age_actual          <- in_2007_0to4$count_age/in_2007_0to4$py*10000
  in_2007_0to4$rate_age_expect_no_t     <- NA
  in_2007_0to4$rate_age_expect_LL_no_t  <- NA
  in_2007_0to4$rate_age_expect_UL_no_t  <- NA
# combining pre, 2007 and post (with prediction) data
  in_0to4_predict <- rbind(in_pre_0to4, in_2007_0to4, in_post_0to4_no_time)
  
  
# developing prediction model based on pre-vax data WITH TIME included
  in_pre_0to4_model_time <- glm.nb(count_age ~ imonth + time + offset(log(py)), data = in_pre_0to4)
    summary(in_pre_0to4_model_time)
# applying prediction model to post-vax data
  in_post_0to4_time <- cbind(in_post_0to4, predict(in_pre_0to4_model_time, in_post_0to4, 
                             type = "link", se.fit=TRUE))
# calculating predicted rates within post-vax period
  in_post_0to4_time          <- within(in_post_0to4_time, {
    rate_age_expect_time     <- (exp(fit))/py*10000
    rate_age_expect_LL_time  <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_time  <- (exp(fit + 1.96*se.fit))/py*10000
  })
# combining previous model output (pre, 2007 and post without time) with new model
  in_0to4_predict <- merge(in_0to4_predict, in_post_0to4_time[ , c("date", "rate_age_expect_time", "rate_age_expect_LL_time", "rate_age_expect_UL_time" )],
                          by = "date", all = TRUE)

  
# developing prediction model based on pre-vax data WITH TIME AND TIME SQUARED included
  in_pre_0to4_model_timesq <- glm.nb(count_age ~ imonth + time + time_sq + offset(log(py)), data = in_pre_0to4)
    summary(in_pre_0to4_model_timesq)
# applying prediction model to post-vax data
  in_post_0to4_timesq <- cbind(in_post_0to4, predict(in_pre_0to4_model_timesq, in_post_0to4, 
                               type = "link", se.fit=TRUE))
# calculating predicted rates within post-vax period
  in_post_0to4_timesq          <- within(in_post_0to4_timesq, {
    rate_age_expect_timesq     <- (exp(fit))/py*10000
    rate_age_expect_LL_timesq  <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_timesq  <- (exp(fit + 1.96*se.fit))/py*10000
  })
# combining previous model outputs (pre, 2007 and post without time, post with time) with new model
  in_0to4_predict <- merge(in_0to4_predict, in_post_0to4_timesq[ , c("date", "rate_age_expect_timesq", "rate_age_expect_LL_timesq", "rate_age_expect_UL_timesq" )],
                           by = "date", all = TRUE)

  
# exporting all model results to csv file
  write.csv(in_0to4_predict, 'H:/RA- Lopman/MarketScan/Data for Analysis/in_0to4_predict.csv')


###
#ggplot2(in_post_0to4, aes(date, rate_age_expected)) +
#  geom_ribbon(aes(ymin = rate_LL, ymax = rate_UL, fill = prog), alpha = 0.25) +
#  geom_line(aes(colour = prog), size = 2) +
#  labs(x = "Date", y = "Predicted AGE Rate per 10,000")
###


### Predicted vs. actual for 5-9 year olds ###

# developing prediction model based on pre-vax data WITHOUT TIME included
  in_pre_5to9_model_no_time <- glm.nb(count_age ~ imonth + offset(log(py)), data = in_pre_5to9)
    summary(in_pre_5to9_model_no_time)
# applying prediction model to post-vax data
  in_post_5to9_no_time <- cbind(in_post_5to9, predict(in_pre_5to9_model_no_time, in_post_5to9, 
                                type = "link", se.fit=TRUE))
# calculating actual and predicted rates within post-vax period
  in_post_5to9_no_time        <- within(in_post_5to9_no_time, {
    rate_age_actual           <- count_age/py*10000
    rate_age_expect_no_t      <- (exp(fit))/py*10000
    rate_age_expect_LL_no_t   <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_no_t   <- (exp(fit + 1.96*se.fit))/py*10000
  })
# preparing pre and "2007" data
  in_pre_5to9$fit                       <- NA
  in_pre_5to9$se.fit                    <- NA
  in_pre_5to9$residual.scale            <- NA
  in_pre_5to9$rate_age_actual           <- in_pre_5to9$count_age/in_pre_5to9$py*10000
  in_pre_5to9$rate_age_expect_no_t      <- NA
  in_pre_5to9$rate_age_expect_LL_no_t   <- NA
  in_pre_5to9$rate_age_expect_UL_no_t   <- NA
  in_2007_5to9$fit                      <- NA
  in_2007_5to9$se.fit                   <- NA
  in_2007_5to9$residual.scale           <- NA
  in_2007_5to9$rate_age_actual          <- in_2007_5to9$count_age/in_2007_5to9$py*10000
  in_2007_5to9$rate_age_expect_no_t     <- NA
  in_2007_5to9$rate_age_expect_LL_no_t  <- NA
  in_2007_5to9$rate_age_expect_UL_no_t  <- NA
# combining pre, 2007 and post (with prediction) data
  in_5to9_predict <- rbind(in_pre_5to9, in_2007_5to9, in_post_5to9_no_time)
  
  
# developing prediction model based on pre-vax data WITH TIME included
  in_pre_5to9_model_time <- glm.nb(count_age ~ imonth + time + offset(log(py)), data = in_pre_5to9)
    summary(in_pre_5to9_model_time)
# applying prediction model to post-vax data
  in_post_5to9_time <- cbind(in_post_5to9, predict(in_pre_5to9_model_time, in_post_5to9, 
                             type = "link", se.fit=TRUE))
# calculating predicted rates within post-vax period
  in_post_5to9_time          <- within(in_post_5to9_time, {
    rate_age_expect_time     <- (exp(fit))/py*10000
    rate_age_expect_LL_time  <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_time  <- (exp(fit + 1.96*se.fit))/py*10000
  })
# combining previous model output (pre, 2007 and post without time) with new model
  in_5to9_predict <- merge(in_5to9_predict, in_post_5to9_time[ , c("date", "rate_age_expect_time", "rate_age_expect_LL_time", "rate_age_expect_UL_time" )],
                           by = "date", all = TRUE)
  
  
# developing prediction model based on pre-vax data WITH TIME AND TIME SQUARED included
  in_pre_5to9_model_timesq <- glm.nb(count_age ~ imonth + time + time_sq + offset(log(py)), data = in_pre_5to9)
    summary(in_pre_5to9_model_timesq)
# applying prediction model to post-vax data
  in_post_5to9_timesq <- cbind(in_post_5to9, predict(in_pre_5to9_model_timesq, in_post_5to9, 
                                                     type = "link", se.fit=TRUE))
# calculating predicted rates within post-vax period
  in_post_5to9_timesq          <- within(in_post_5to9_timesq, {
    rate_age_expect_timesq     <- (exp(fit))/py*10000
    rate_age_expect_LL_timesq  <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_timesq  <- (exp(fit + 1.96*se.fit))/py*10000
  })
# combining previous model outputs (pre, 2007 and post without time, post with time) with new model
  in_5to9_predict <- merge(in_5to9_predict, in_post_5to9_timesq[ , c("date", "rate_age_expect_timesq", "rate_age_expect_LL_timesq", "rate_age_expect_UL_timesq" )],
                           by = "date", all = TRUE)
  
  
# exporting all model results to csv file
  write.csv(in_5to9_predict, 'H:/RA- Lopman/MarketScan/Data for Analysis/in_5to9_predict.csv')



### Predicted vs. actual for 10-14 year olds ###

# developing prediction model based on pre-vax data WITHOUT TIME included
  in_pre_10to14_model_no_time <- glm.nb(count_age ~ imonth + offset(log(py)), data = in_pre_10to14)
    summary(in_pre_10to14_model_no_time)
# applying prediction model to post-vax data
  in_post_10to14_no_time <- cbind(in_post_10to14, predict(in_pre_10to14_model_no_time, in_post_10to14, 
                                                      type = "link", se.fit=TRUE))
# calculating actual and predicted rates within post-vax period
  in_post_10to14_no_time      <- within(in_post_10to14_no_time, {
    rate_age_actual           <- count_age/py*10000
    rate_age_expect_no_t      <- (exp(fit))/py*10000
    rate_age_expect_LL_no_t   <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_no_t   <- (exp(fit + 1.96*se.fit))/py*10000
  })
# preparing pre and "2007" data
  in_pre_10to14$fit                       <- NA
  in_pre_10to14$se.fit                    <- NA
  in_pre_10to14$residual.scale            <- NA
  in_pre_10to14$rate_age_actual           <- in_pre_10to14$count_age/in_pre_10to14$py*10000
  in_pre_10to14$rate_age_expect_no_t      <- NA
  in_pre_10to14$rate_age_expect_LL_no_t   <- NA
  in_pre_10to14$rate_age_expect_UL_no_t   <- NA
  in_2007_10to14$fit                      <- NA
  in_2007_10to14$se.fit                   <- NA
  in_2007_10to14$residual.scale           <- NA
  in_2007_10to14$rate_age_actual          <- in_2007_10to14$count_age/in_2007_10to14$py*10000
  in_2007_10to14$rate_age_expect_no_t     <- NA
  in_2007_10to14$rate_age_expect_LL_no_t  <- NA
  in_2007_10to14$rate_age_expect_UL_no_t  <- NA
# combining pre, 2007 and post (with prediction) data
  in_10to14_predict <- rbind(in_pre_10to14, in_2007_10to14, in_post_10to14_no_time)
  
  
# developing prediction model based on pre-vax data WITH TIME included
  in_pre_10to14_model_time <- glm.nb(count_age ~ imonth + time + offset(log(py)), data = in_pre_10to14)
    summary(in_pre_10to14_model_time)
# applying prediction model to post-vax data
  in_post_10to14_time <- cbind(in_post_10to14, predict(in_pre_10to14_model_time, in_post_10to14, 
                                                   type = "link", se.fit=TRUE))
# calculating predicted rates within post-vax period
  in_post_10to14_time        <- within(in_post_10to14_time, {
    rate_age_expect_time     <- (exp(fit))/py*10000
    rate_age_expect_LL_time  <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_time  <- (exp(fit + 1.96*se.fit))/py*10000
  })
# combining previous model output (pre, 2007 and post without time) with new model
  in_10to14_predict <- merge(in_10to14_predict, in_post_10to14_time[ , c("date", "rate_age_expect_time", "rate_age_expect_LL_time", "rate_age_expect_UL_time" )],
                           by = "date", all = TRUE)
  
  
# developing prediction model based on pre-vax data WITH TIME AND TIME SQUARED included
  in_pre_10to14_model_timesq <- glm.nb(count_age ~ imonth + time + time_sq + offset(log(py)), data = in_pre_10to14)
    summary(in_pre_10to14_model_timesq)
# applying prediction model to post-vax data
  in_post_10to14_timesq <- cbind(in_post_10to14, predict(in_pre_10to14_model_timesq, in_post_10to14, 
                                                     type = "link", se.fit=TRUE))
# calculating predicted rates within post-vax period
  in_post_10to14_timesq        <- within(in_post_10to14_timesq, {
    rate_age_expect_timesq     <- (exp(fit))/py*10000
    rate_age_expect_LL_timesq  <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_timesq  <- (exp(fit + 1.96*se.fit))/py*10000
  })
# combining previous model outputs (pre, 2007 and post without time, post with time) with new model
  in_10to14_predict <- merge(in_10to14_predict, in_post_10to14_timesq[ , c("date", "rate_age_expect_timesq", "rate_age_expect_LL_timesq", "rate_age_expect_UL_timesq" )],
                           by = "date", all = TRUE)
  
  
# exporting all model results to csv file
  write.csv(in_10to14_predict, 'H:/RA- Lopman/MarketScan/Data for Analysis/in_10to14_predict.csv')
  



### Predicted vs. actual for 15-24 year olds ###

# developing prediction model based on pre-vax data WITHOUT TIME included
  in_pre_15to24_model_no_time <- glm.nb(count_age ~ imonth + offset(log(py)), data = in_pre_15to24)
    summary(in_pre_15to24_model_no_time)
# applying prediction model to post-vax data
  in_post_15to24_no_time <- cbind(in_post_15to24, predict(in_pre_15to24_model_no_time, in_post_15to24, 
                                                          type = "link", se.fit=TRUE))
# calculating actual and predicted rates within post-vax period
  in_post_15to24_no_time      <- within(in_post_15to24_no_time, {
    rate_age_actual           <- count_age/py*10000
    rate_age_expect_no_t      <- (exp(fit))/py*10000
    rate_age_expect_LL_no_t   <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_no_t   <- (exp(fit + 1.96*se.fit))/py*10000
  })
# preparing pre and "2007" data
  in_pre_15to24$fit                       <- NA
  in_pre_15to24$se.fit                    <- NA
  in_pre_15to24$residual.scale            <- NA
  in_pre_15to24$rate_age_actual           <- in_pre_15to24$count_age/in_pre_15to24$py*10000
  in_pre_15to24$rate_age_expect_no_t      <- NA
  in_pre_15to24$rate_age_expect_LL_no_t   <- NA
  in_pre_15to24$rate_age_expect_UL_no_t   <- NA
  in_2007_15to24$fit                      <- NA
  in_2007_15to24$se.fit                   <- NA
  in_2007_15to24$residual.scale           <- NA
  in_2007_15to24$rate_age_actual          <- in_2007_15to24$count_age/in_2007_15to24$py*10000
  in_2007_15to24$rate_age_expect_no_t     <- NA
  in_2007_15to24$rate_age_expect_LL_no_t  <- NA
  in_2007_15to24$rate_age_expect_UL_no_t  <- NA
# combining pre, 2007 and post (with prediction) data
  in_15to24_predict <- rbind(in_pre_15to24, in_2007_15to24, in_post_15to24_no_time)
  
  
# developing prediction model based on pre-vax data WITH TIME included
  in_pre_15to24_model_time <- glm.nb(count_age ~ imonth + time + offset(log(py)), data = in_pre_15to24)
    summary(in_pre_15to24_model_time)
# applying prediction model to post-vax data
  in_post_15to24_time <- cbind(in_post_15to24, predict(in_pre_15to24_model_time, in_post_15to24, 
                                                       type = "link", se.fit=TRUE))
# calculating predicted rates within post-vax period
  in_post_15to24_time        <- within(in_post_15to24_time, {
    rate_age_expect_time     <- (exp(fit))/py*10000
    rate_age_expect_LL_time  <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_time  <- (exp(fit + 1.96*se.fit))/py*10000
  })
# combining previous model output (pre, 2007 and post without time) with new model
  in_15to24_predict <- merge(in_15to24_predict, in_post_15to24_time[ , c("date", "rate_age_expect_time", "rate_age_expect_LL_time", "rate_age_expect_UL_time" )],
                             by = "date", all = TRUE)
  
  
# developing prediction model based on pre-vax data WITH TIME AND TIME SQUARED included
  in_pre_15to24_model_timesq <- glm.nb(count_age ~ imonth + time + time_sq + offset(log(py)), data = in_pre_15to24)
  summary(in_pre_15to24_model_timesq)
# applying prediction model to post-vax data
  in_post_15to24_timesq <- cbind(in_post_15to24, predict(in_pre_15to24_model_timesq, in_post_15to24, 
                                                         type = "link", se.fit=TRUE))
# calculating predicted rates within post-vax period
  in_post_15to24_timesq        <- within(in_post_15to24_timesq, {
    rate_age_expect_timesq     <- (exp(fit))/py*10000
    rate_age_expect_LL_timesq  <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_timesq  <- (exp(fit + 1.96*se.fit))/py*10000
  })
# combining previous model outputs (pre, 2007 and post without time, post with time) with new model
  in_15to24_predict <- merge(in_15to24_predict, in_post_15to24_timesq[ , c("date", "rate_age_expect_timesq", "rate_age_expect_LL_timesq", "rate_age_expect_UL_timesq" )],
                             by = "date", all = TRUE)
  
  
# exporting all model results to csv file
  write.csv(in_15to24_predict, 'H:/RA- Lopman/MarketScan/Data for Analysis/in_15to24_predict.csv')



### Predicted vs. actual for 25-44 year olds ###

# developing prediction model based on pre-vax data WITHOUT TIME included
  in_pre_25to44_model_no_time <- glm.nb(count_age ~ imonth + offset(log(py)), data = in_pre_25to44)
    summary(in_pre_25to44_model_no_time)
# applying prediction model to post-vax data
  in_post_25to44_no_time <- cbind(in_post_25to44, predict(in_pre_25to44_model_no_time, in_post_25to44, 
                                                          type = "link", se.fit=TRUE))
# calculating actual and predicted rates within post-vax period
  in_post_25to44_no_time      <- within(in_post_25to44_no_time, {
    rate_age_actual           <- count_age/py*10000
    rate_age_expect_no_t      <- (exp(fit))/py*10000
    rate_age_expect_LL_no_t   <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_no_t   <- (exp(fit + 1.96*se.fit))/py*10000
  })
# preparing pre and "2007" data
  in_pre_25to44$fit                       <- NA
  in_pre_25to44$se.fit                    <- NA
  in_pre_25to44$residual.scale            <- NA
  in_pre_25to44$rate_age_actual           <- in_pre_25to44$count_age/in_pre_25to44$py*10000
  in_pre_25to44$rate_age_expect_no_t      <- NA
  in_pre_25to44$rate_age_expect_LL_no_t   <- NA
  in_pre_25to44$rate_age_expect_UL_no_t   <- NA
  in_2007_25to44$fit                      <- NA
  in_2007_25to44$se.fit                   <- NA
  in_2007_25to44$residual.scale           <- NA
  in_2007_25to44$rate_age_actual          <- in_2007_25to44$count_age/in_2007_25to44$py*10000
  in_2007_25to44$rate_age_expect_no_t     <- NA
  in_2007_25to44$rate_age_expect_LL_no_t  <- NA
  in_2007_25to44$rate_age_expect_UL_no_t  <- NA
# combining pre, 2007 and post (with prediction) data
  in_25to44_predict <- rbind(in_pre_25to44, in_2007_25to44, in_post_25to44_no_time)
  
  
# developing prediction model based on pre-vax data WITH TIME included
  in_pre_25to44_model_time <- glm.nb(count_age ~ imonth + time + offset(log(py)), data = in_pre_25to44)
    summary(in_pre_25to44_model_time)
# applying prediction model to post-vax data
  in_post_25to44_time <- cbind(in_post_25to44, predict(in_pre_25to44_model_time, in_post_25to44, 
                                                       type = "link", se.fit=TRUE))
# calculating predicted rates within post-vax period
  in_post_25to44_time        <- within(in_post_25to44_time, {
    rate_age_expect_time     <- (exp(fit))/py*10000
    rate_age_expect_LL_time  <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_time  <- (exp(fit + 1.96*se.fit))/py*10000
  })
# combining previous model output (pre, 2007 and post without time) with new model
  in_25to44_predict <- merge(in_25to44_predict, in_post_25to44_time[ , c("date", "rate_age_expect_time", "rate_age_expect_LL_time", "rate_age_expect_UL_time" )],
                             by = "date", all = TRUE)
  
  
# developing prediction model based on pre-vax data WITH TIME AND TIME SQUARED included
  in_pre_25to44_model_timesq <- glm.nb(count_age ~ imonth + time + time_sq + offset(log(py)), data = in_pre_25to44)
    summary(in_pre_25to44_model_timesq)
# applying prediction model to post-vax data
  in_post_25to44_timesq <- cbind(in_post_25to44, predict(in_pre_25to44_model_timesq, in_post_25to44, 
                                                         type = "link", se.fit=TRUE))
# calculating predicted rates within post-vax period
  in_post_25to44_timesq        <- within(in_post_25to44_timesq, {
    rate_age_expect_timesq     <- (exp(fit))/py*10000
    rate_age_expect_LL_timesq  <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_timesq  <- (exp(fit + 1.96*se.fit))/py*10000
  })
# combining previous model outputs (pre, 2007 and post without time, post with time) with new model
  in_25to44_predict <- merge(in_25to44_predict, in_post_25to44_timesq[ , c("date", "rate_age_expect_timesq", "rate_age_expect_LL_timesq", "rate_age_expect_UL_timesq" )],
                             by = "date", all = TRUE)
  
  
# exporting all model results to csv file
  write.csv(in_25to44_predict, 'H:/RA- Lopman/MarketScan/Data for Analysis/in_25to44_predict.csv')


  
### Predicted vs. actual for 45-64 year olds ###

# developing prediction model based on pre-vax data WITHOUT TIME included
  in_pre_45to64_model_no_time <- glm.nb(count_age ~ imonth + offset(log(py)), data = in_pre_45to64)
    summary(in_pre_45to64_model_no_time)
# applying prediction model to post-vax data
  in_post_45to64_no_time <- cbind(in_post_45to64, predict(in_pre_45to64_model_no_time, in_post_45to64, 
                                                          type = "link", se.fit=TRUE))
# calculating actual and predicted rates within post-vax period
  in_post_45to64_no_time      <- within(in_post_45to64_no_time, {
    rate_age_actual           <- count_age/py*10000
    rate_age_expect_no_t      <- (exp(fit))/py*10000
    rate_age_expect_LL_no_t   <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_no_t   <- (exp(fit + 1.96*se.fit))/py*10000
  })
# preparing pre and "2007" data
  in_pre_45to64$fit                       <- NA
  in_pre_45to64$se.fit                    <- NA
  in_pre_45to64$residual.scale            <- NA
  in_pre_45to64$rate_age_actual           <- in_pre_45to64$count_age/in_pre_45to64$py*10000
  in_pre_45to64$rate_age_expect_no_t      <- NA
  in_pre_45to64$rate_age_expect_LL_no_t   <- NA
  in_pre_45to64$rate_age_expect_UL_no_t   <- NA
  in_2007_45to64$fit                      <- NA
  in_2007_45to64$se.fit                   <- NA
  in_2007_45to64$residual.scale           <- NA
  in_2007_45to64$rate_age_actual          <- in_2007_45to64$count_age/in_2007_45to64$py*10000
  in_2007_45to64$rate_age_expect_no_t     <- NA
  in_2007_45to64$rate_age_expect_LL_no_t  <- NA
  in_2007_45to64$rate_age_expect_UL_no_t  <- NA
# combining pre, 2007 and post (with prediction) data
  in_45to64_predict <- rbind(in_pre_45to64, in_2007_45to64, in_post_45to64_no_time)
  
  
# developing prediction model based on pre-vax data WITH TIME included
  in_pre_45to64_model_time <- glm.nb(count_age ~ imonth + time + offset(log(py)), data = in_pre_45to64)
    summary(in_pre_45to64_model_time)
# applying prediction model to post-vax data
  in_post_45to64_time <- cbind(in_post_45to64, predict(in_pre_45to64_model_time, in_post_45to64, 
                                                       type = "link", se.fit=TRUE))
# calculating predicted rates within post-vax period
  in_post_45to64_time        <- within(in_post_45to64_time, {
    rate_age_expect_time     <- (exp(fit))/py*10000
    rate_age_expect_LL_time  <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_time  <- (exp(fit + 1.96*se.fit))/py*10000
  })
# combining previous model output (pre, 2007 and post without time) with new model
  in_45to64_predict <- merge(in_45to64_predict, in_post_45to64_time[ , c("date", "rate_age_expect_time", "rate_age_expect_LL_time", "rate_age_expect_UL_time" )],
                             by = "date", all = TRUE)
  
  
# developing prediction model based on pre-vax data WITH TIME AND TIME SQUARED included
  in_pre_45to64_model_timesq <- glm.nb(count_age ~ imonth + time + time_sq + offset(log(py)), data = in_pre_45to64)
    summary(in_pre_45to64_model_timesq)
# applying prediction model to post-vax data
  in_post_45to64_timesq <- cbind(in_post_45to64, predict(in_pre_45to64_model_timesq, in_post_45to64, 
                                                         type = "link", se.fit=TRUE))
# calculating predicted rates within post-vax period
  in_post_45to64_timesq        <- within(in_post_45to64_timesq, {
    rate_age_expect_timesq     <- (exp(fit))/py*10000
    rate_age_expect_LL_timesq  <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_timesq  <- (exp(fit + 1.96*se.fit))/py*10000
    count_age_expect         <- (exp(fit))
    count_age_LL             <- (exp(fit - 1.96*se.fit))
    count_age_UL             <- (exp(fit + 1.96*se.fit))
  })
  
# combining previous model outputs (pre, 2007 and post without time, post with time) with new model
  in_45to64_predict <- merge(in_45to64_predict, in_post_45to64_timesq[ , c("date", "rate_age_expect_timesq", "rate_age_expect_LL_timesq", "rate_age_expect_UL_timesq" )],
                             by = "date", all = TRUE)
  
# exporting all model results to csv file
  write.csv(in_45to64_predict, 'H:/RA- Lopman/MarketScan/Data for Analysis/in_45to64_predict.csv')
  
  





### INDIRECT EFFECTS- Predicted vs. actual for 0-4 year olds ###

### Predicted vs. actual for 0-4 year olds ###

# developing prediction model based on pre-vax data WITHOUT TIME included
  in_pre_0to4_model_no_time <- glm.nb(count_age ~ imonth + offset(log(py)), data = in_pre_0to4)
    summary(in_pre_0to4_model_no_time)
# applying prediction model to post-vax data
  in_post_0to4_uv_no_time <- cbind(in_post_0to4_uv, predict(in_pre_0to4_model_no_time, in_post_0to4_uv, 
                             type = "link", se.fit=TRUE))
# calculating actual and predicted rates within post-vax period
  in_post_0to4_uv_no_time     <- within(in_post_0to4_uv_no_time, {
    rate_age_actual           <- count_age/py*10000
    rate_age_expect_no_t      <- (exp(fit))/py*10000
    rate_age_expect_LL_no_t   <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_no_t   <- (exp(fit + 1.96*se.fit))/py*10000
  })
# preparing pre and "2007" data
  in_pre_0to4$fit                          <- NA
  in_pre_0to4$se.fit                       <- NA
  in_pre_0to4$residual.scale               <- NA
  in_pre_0to4$rate_age_actual              <- in_pre_0to4$count_age/in_pre_0to4$py*10000
  in_pre_0to4$rate_age_expect_no_t         <- NA
  in_pre_0to4$rate_age_expect_LL_no_t      <- NA
  in_pre_0to4$rate_age_expect_UL_no_t      <- NA
  in_2007_0to4_uv$fit                      <- NA
  in_2007_0to4_uv$se.fit                   <- NA
  in_2007_0to4_uv$residual.scale           <- NA
  in_2007_0to4_uv$rate_age_actual          <- in_2007_0to4_uv$count_age/in_2007_0to4_uv$py*10000
  in_2007_0to4_uv$rate_age_expect_no_t     <- NA
  in_2007_0to4_uv$rate_age_expect_LL_no_t  <- NA
  in_2007_0to4_uv$rate_age_expect_UL_no_t  <- NA
# combining pre, 2007 and post (with prediction) data
  in_0to4_uv_predict <- rbind(in_pre_0to4, in_2007_0to4_uv, in_post_0to4_uv_no_time)

  
# developing prediction model based on pre-vax data WITH TIME included
  in_pre_0to4_model_time <- glm.nb(count_age ~ imonth + time + offset(log(py)), data = in_pre_0to4)
    summary(in_pre_0to4_model_time)
# applying prediction model to post-vax data
  in_post_0to4_uv_time <- cbind(in_post_0to4_uv, predict(in_pre_0to4_model_time, in_post_0to4_uv, 
                                type = "link", se.fit=TRUE))
# calculating predicted rates within post-vax period
  in_post_0to4_uv_time      <- within(in_post_0to4_uv_time, {
    rate_age_expect_time    <- (exp(fit))/py*10000
    rate_age_expect_LL_time <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_time <- (exp(fit + 1.96*se.fit))/py*10000
  })
# combining previous model output (pre, 2007 and post without time) with new model
  in_0to4_uv_predict <- merge(in_0to4_uv_predict, in_post_0to4_uv_time[ , c("date", "rate_age_expect_time", "rate_age_expect_LL_time", "rate_age_expect_UL_time" )],
                        by = "date", all = TRUE)


# developing prediction model based on pre-vax data WITH TIME AND TIME SQUARED included
  in_pre_0to4_model_timesq <- glm.nb(count_age ~ imonth + time + time_sq + offset(log(py)), data = in_pre_0to4)
    summary(in_pre_0to4_model_timesq)
# applying prediction model to post-vax data
  in_post_0to4_uv_timesq <- cbind(in_post_0to4_uv, predict(in_pre_0to4_model_timesq, in_post_0to4_uv, 
                                  type = "link", se.fit=TRUE))
# calculating predicted rates within post-vax period
  in_post_0to4_uv_timesq       <- within(in_post_0to4_uv_timesq, {
    rate_age_expect_timesq     <- (exp(fit))/py*10000
    rate_age_expect_LL_timesq  <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_timesq  <- (exp(fit + 1.96*se.fit))/py*10000
  })
# combining previous model outputs (pre, 2007 and post without time, post with time) with new model
  in_0to4_uv_predict <- merge(in_0to4_uv_predict, in_post_0to4_uv_timesq[ , c("date", "rate_age_expect_timesq", "rate_age_expect_LL_timesq", "rate_age_expect_UL_timesq" )],
                              by = "date", all = TRUE)


# exporting all model results to csv file
  write.csv(in_0to4_uv_predict, 'H:/RA- Lopman/MarketScan/Data for Analysis/in_0to4_uv_predict.csv')



### INDIRECT EFFECTS- Predicted vs. actual for 5-9 year olds ###

# developing prediction model based on pre-vax data WITHOUT TIME included
  in_pre_5to9_model_no_time <- glm.nb(count_age ~ imonth + offset(log(py)), data = in_pre_5to9)
    summary(in_pre_5to9_model_no_time)
# applying prediction model to post-vax data
  in_post_5to9_uv_no_time <- cbind(in_post_5to9_uv, predict(in_pre_5to9_model_no_time, in_post_5to9_uv, 
                                                            type = "link", se.fit=TRUE))
# calculating actual and predicted rates within post-vax period
  in_post_5to9_uv_no_time     <- within(in_post_5to9_uv_no_time, {
    rate_age_actual           <- count_age/py*10000
    rate_age_expect_no_t      <- (exp(fit))/py*10000
    rate_age_expect_LL_no_t   <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_no_t   <- (exp(fit + 1.96*se.fit))/py*10000
  })
# preparing pre and "2007" data
  in_pre_5to9$fit                          <- NA
  in_pre_5to9$se.fit                       <- NA
  in_pre_5to9$residual.scale               <- NA
  in_pre_5to9$rate_age_actual              <- in_pre_5to9$count_age/in_pre_5to9$py*10000
  in_pre_5to9$rate_age_expect_no_t         <- NA
  in_pre_5to9$rate_age_expect_LL_no_t      <- NA
  in_pre_5to9$rate_age_expect_UL_no_t      <- NA
  in_2007_5to9_uv$fit                      <- NA
  in_2007_5to9_uv$se.fit                   <- NA
  in_2007_5to9_uv$residual.scale           <- NA
  in_2007_5to9_uv$rate_age_actual          <- in_2007_5to9_uv$count_age/in_2007_5to9_uv$py*10000
  in_2007_5to9_uv$rate_age_expect_no_t     <- NA
  in_2007_5to9_uv$rate_age_expect_LL_no_t  <- NA
  in_2007_5to9_uv$rate_age_expect_UL_no_t  <- NA
# combining pre, 2007 and post (with prediction) data
  in_5to9_uv_predict <- rbind(in_pre_5to9, in_2007_5to9_uv, in_post_5to9_uv_no_time)
  
  
# developing prediction model based on pre-vax data WITH TIME included
  in_pre_5to9_model_time <- glm.nb(count_age ~ imonth + time + offset(log(py)), data = in_pre_5to9)
    summary(in_pre_5to9_model_time)
# applying prediction model to post-vax data
  in_post_5to9_uv_time <- cbind(in_post_5to9_uv, predict(in_pre_5to9_model_time, in_post_5to9_uv, 
                                                         type = "link", se.fit=TRUE))
# calculating predicted rates within post-vax period
  in_post_5to9_uv_time      <- within(in_post_5to9_uv_time, {
    rate_age_expect_time    <- (exp(fit))/py*10000
    rate_age_expect_LL_time <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_time <- (exp(fit + 1.96*se.fit))/py*10000
  })
# combining previous model output (pre, 2007 and post without time) with new model
  in_5to9_uv_predict <- merge(in_5to9_uv_predict, in_post_5to9_uv_time[ , c("date", "rate_age_expect_time", "rate_age_expect_LL_time", "rate_age_expect_UL_time" )],
                              by = "date", all = TRUE)
  
  
# developing prediction model based on pre-vax data WITH TIME AND TIME SQUARED included
  in_pre_5to9_model_timesq <- glm.nb(count_age ~ imonth + time + time_sq + offset(log(py)), data = in_pre_5to9)
    summary(in_pre_5to9_model_timesq)
# applying prediction model to post-vax data
  in_post_5to9_uv_timesq <- cbind(in_post_5to9_uv, predict(in_pre_5to9_model_timesq, in_post_5to9_uv, 
                                                           type = "link", se.fit=TRUE))
# calculating predicted rates within post-vax period
  in_post_5to9_uv_timesq       <- within(in_post_5to9_uv_timesq, {
    rate_age_expect_timesq     <- (exp(fit))/py*10000
    rate_age_expect_LL_timesq  <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_timesq  <- (exp(fit + 1.96*se.fit))/py*10000
  })
# combining previous model outputs (pre, 2007 and post without time, post with time) with new model
  in_5to9_uv_predict <- merge(in_5to9_uv_predict, in_post_5to9_uv_timesq[ , c("date", "rate_age_expect_timesq", "rate_age_expect_LL_timesq", "rate_age_expect_UL_timesq" )],
                              by = "date", all = TRUE)
  
  
# exporting all model results to csv file
  write.csv(in_5to9_uv_predict, 'H:/RA- Lopman/MarketScan/Data for Analysis/in_5to9_uv_predict.csv')



###########################################################################
#        CALCULATING VACCINE EFFECTS-- AGE OUTPATIENT (New Methods)         #
###########################################################################
  
  ### Predicted vs. actual for 0-4 year olds ###
  
# developing prediction model based on pre-vax data WITHOUT TIME included
  out_pre_0to4_model_no_time <- glm.nb(count_age ~ imonth + offset(log(py)), data = out_pre_0to4)
    summary(out_pre_0to4_model_no_time)
# applying prediction model to post-vax data
  out_post_0to4_no_time <- cbind(out_post_0to4, predict(out_pre_0to4_model_no_time, out_post_0to4, 
                                                      type = "link", se.fit=TRUE))
# calculating actual and predicted rates within post-vax period
  out_post_0to4_no_time       <- within(out_post_0to4_no_time, {
    rate_age_actual           <- count_age/py*10000
    rate_age_expect_no_t      <- (exp(fit))/py*10000
    rate_age_expect_LL_no_t   <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_no_t   <- (exp(fit + 1.96*se.fit))/py*10000
  })
# preparing pre and "2007" data
  out_pre_0to4$fit                       <- NA
  out_pre_0to4$se.fit                    <- NA
  out_pre_0to4$residual.scale            <- NA
  out_pre_0to4$rate_age_actual           <- out_pre_0to4$count_age/out_pre_0to4$py*10000
  out_pre_0to4$rate_age_expect_no_t      <- NA
  out_pre_0to4$rate_age_expect_LL_no_t   <- NA
  out_pre_0to4$rate_age_expect_UL_no_t   <- NA
  out_2007_0to4$fit                      <- NA
  out_2007_0to4$se.fit                   <- NA
  out_2007_0to4$residual.scale           <- NA
  out_2007_0to4$rate_age_actual          <- out_2007_0to4$count_age/out_2007_0to4$py*10000
  out_2007_0to4$rate_age_expect_no_t     <- NA
  out_2007_0to4$rate_age_expect_LL_no_t  <- NA
  out_2007_0to4$rate_age_expect_UL_no_t  <- NA
# combining pre, 2007 and post (with prediction) data
  out_0to4_predict <- rbind(out_pre_0to4, out_2007_0to4, out_post_0to4_no_time)
  
  
# developing prediction model based on pre-vax data WITH TIME included
  out_pre_0to4_model_time <- glm.nb(count_age ~ imonth + time + offset(log(py)), data = out_pre_0to4)
    summary(out_pre_0to4_model_time)
# applying prediction model to post-vax data
  out_post_0to4_time <- cbind(out_post_0to4, predict(out_pre_0to4_model_time, out_post_0to4, 
                                                   type = "link", se.fit=TRUE))
# calculating predicted rates within post-vax period
  out_post_0to4_time         <- within(out_post_0to4_time, {
    rate_age_expect_time     <- (exp(fit))/py*10000
    rate_age_expect_LL_time  <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_time  <- (exp(fit + 1.96*se.fit))/py*10000
  })
# combining previous model output (pre, 2007 and post without time) with new model
  out_0to4_predict <- merge(out_0to4_predict, out_post_0to4_time[ , c("date", "rate_age_expect_time", "rate_age_expect_LL_time", "rate_age_expect_UL_time" )],
                           by = "date", all = TRUE)
  
  
# developing prediction model based on pre-vax data WITH TIME AND TIME SQUARED included
  out_pre_0to4_model_timesq <- glm.nb(count_age ~ imonth + time + time_sq + offset(log(py)), data = out_pre_0to4)
    summary(out_pre_0to4_model_timesq)
# applying prediction model to post-vax data
  out_post_0to4_timesq <- cbind(out_post_0to4, predict(out_pre_0to4_model_timesq, out_post_0to4, 
                                                     type = "link", se.fit=TRUE))
# calculating predicted rates within post-vax period
  out_post_0to4_timesq         <- within(out_post_0to4_timesq, {
    rate_age_expect_timesq     <- (exp(fit))/py*10000
    rate_age_expect_LL_timesq  <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_timesq  <- (exp(fit + 1.96*se.fit))/py*10000
  })
# combining previous model outputs (pre, 2007 and post without time, post with time) with new model
  out_0to4_predict <- merge(out_0to4_predict, out_post_0to4_timesq[ , c("date", "rate_age_expect_timesq", "rate_age_expect_LL_timesq", "rate_age_expect_UL_timesq" )],
                           by = "date", all = TRUE)
  
  
# exporting all model results to csv file
  write.csv(out_0to4_predict, 'H:/RA- Lopman/MarketScan/Data for Analysis/out_0to4_predict.csv')
  
  
  
### Predicted vs. actual for 5-9 year olds ###
  
# developing prediction model based on pre-vax data WITHOUT TIME included
  out_pre_5to9_model_no_time <- glm.nb(count_age ~ imonth + offset(log(py)), data = out_pre_5to9)
    summary(out_pre_5to9_model_no_time)
# applying prediction model to post-vax data
  out_post_5to9_no_time <- cbind(out_post_5to9, predict(out_pre_5to9_model_no_time, out_post_5to9, 
                                                        type = "link", se.fit=TRUE))
# calculating actual and predicted rates within post-vax period
  out_post_5to9_no_time       <- within(out_post_5to9_no_time, {
    rate_age_actual           <- count_age/py*10000
    rate_age_expect_no_t      <- (exp(fit))/py*10000
    rate_age_expect_LL_no_t   <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_no_t   <- (exp(fit + 1.96*se.fit))/py*10000
  })
# preparing pre and "2007" data
  out_pre_5to9$fit                       <- NA
  out_pre_5to9$se.fit                    <- NA
  out_pre_5to9$residual.scale            <- NA
  out_pre_5to9$rate_age_actual           <- out_pre_5to9$count_age/out_pre_5to9$py*10000
  out_pre_5to9$rate_age_expect_no_t      <- NA
  out_pre_5to9$rate_age_expect_LL_no_t   <- NA
  out_pre_5to9$rate_age_expect_UL_no_t   <- NA
  out_2007_5to9$fit                      <- NA
  out_2007_5to9$se.fit                   <- NA
  out_2007_5to9$residual.scale           <- NA
  out_2007_5to9$rate_age_actual          <- out_2007_5to9$count_age/out_2007_5to9$py*10000
  out_2007_5to9$rate_age_expect_no_t     <- NA
  out_2007_5to9$rate_age_expect_LL_no_t  <- NA
  out_2007_5to9$rate_age_expect_UL_no_t  <- NA
# combining pre, 2007 and post (with prediction) data
  out_5to9_predict <- rbind(out_pre_5to9, out_2007_5to9, out_post_5to9_no_time)
  
  
# developing prediction model based on pre-vax data WITH TIME included
  out_pre_5to9_model_time <- glm.nb(count_age ~ imonth + time + offset(log(py)), data = out_pre_5to9)
    summary(out_pre_5to9_model_time)
# applying prediction model to post-vax data
  out_post_5to9_time <- cbind(out_post_5to9, predict(out_pre_5to9_model_time, out_post_5to9, 
                                                     type = "link", se.fit=TRUE))
# calculating predicted rates within post-vax period
  out_post_5to9_time         <- within(out_post_5to9_time, {
    rate_age_expect_time     <- (exp(fit))/py*10000
    rate_age_expect_LL_time  <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_time  <- (exp(fit + 1.96*se.fit))/py*10000
  })
# combining previous model output (pre, 2007 and post without time) with new model
  out_5to9_predict <- merge(out_5to9_predict, out_post_5to9_time[ , c("date", "rate_age_expect_time", "rate_age_expect_LL_time", "rate_age_expect_UL_time" )],
                            by = "date", all = TRUE)
  
  
# developing prediction model based on pre-vax data WITH TIME AND TIME SQUARED included
  out_pre_5to9_model_timesq <- glm.nb(count_age ~ imonth + time + time_sq + offset(log(py)), data = out_pre_5to9)
    summary(out_pre_5to9_model_timesq)
# applying prediction model to post-vax data
  out_post_5to9_timesq <- cbind(out_post_5to9, predict(out_pre_5to9_model_timesq, out_post_5to9, 
                                                       type = "link", se.fit=TRUE))
# calculating predicted rates within post-vax period
  out_post_5to9_timesq         <- within(out_post_5to9_timesq, {
    rate_age_expect_timesq     <- (exp(fit))/py*10000
    rate_age_expect_LL_timesq  <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_timesq  <- (exp(fit + 1.96*se.fit))/py*10000
  })
# combining previous model outputs (pre, 2007 and post without time, post with time) with new model
  out_5to9_predict <- merge(out_5to9_predict, out_post_5to9_timesq[ , c("date", "rate_age_expect_timesq", "rate_age_expect_LL_timesq", "rate_age_expect_UL_timesq" )],
                            by = "date", all = TRUE)
  
  
# exporting all model results to csv file
  write.csv(out_5to9_predict, 'H:/RA- Lopman/MarketScan/Data for Analysis/out_5to9_predict.csv')  
  
  

### Predicted vs. actual for 10-14 year olds ###
  
# developing prediction model based on pre-vax data WITHOUT TIME included
  out_pre_10to14_model_no_time <- glm.nb(count_age ~ imonth + offset(log(py)), data = out_pre_10to14)
    summary(out_pre_10to14_model_no_time)
# applying prediction model to post-vax data
  out_post_10to14_no_time <- cbind(out_post_10to14, predict(out_pre_10to14_model_no_time, out_post_10to14, 
                                                        type = "link", se.fit=TRUE))
# calculating actual and predicted rates within post-vax period
  out_post_10to14_no_time       <- within(out_post_10to14_no_time, {
    rate_age_actual           <- count_age/py*10000
    rate_age_expect_no_t      <- (exp(fit))/py*10000
    rate_age_expect_LL_no_t   <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_no_t   <- (exp(fit + 1.96*se.fit))/py*10000
  })
# preparing pre and "2007" data
  out_pre_10to14$fit                       <- NA
  out_pre_10to14$se.fit                    <- NA
  out_pre_10to14$residual.scale            <- NA
  out_pre_10to14$rate_age_actual           <- out_pre_10to14$count_age/out_pre_10to14$py*10000
  out_pre_10to14$rate_age_expect_no_t      <- NA
  out_pre_10to14$rate_age_expect_LL_no_t   <- NA
  out_pre_10to14$rate_age_expect_UL_no_t   <- NA
  out_2007_10to14$fit                      <- NA
  out_2007_10to14$se.fit                   <- NA
  out_2007_10to14$residual.scale           <- NA
  out_2007_10to14$rate_age_actual          <- out_2007_10to14$count_age/out_2007_10to14$py*10000
  out_2007_10to14$rate_age_expect_no_t     <- NA
  out_2007_10to14$rate_age_expect_LL_no_t  <- NA
  out_2007_10to14$rate_age_expect_UL_no_t  <- NA
# combining pre, 2007 and post (with prediction) data
  out_10to14_predict <- rbind(out_pre_10to14, out_2007_10to14, out_post_10to14_no_time)
  
  
# developing prediction model based on pre-vax data WITH TIME included
  out_pre_10to14_model_time <- glm.nb(count_age ~ imonth + time + offset(log(py)), data = out_pre_10to14)
    summary(out_pre_10to14_model_time)
# applying prediction model to post-vax data
  out_post_10to14_time <- cbind(out_post_10to14, predict(out_pre_10to14_model_time, out_post_10to14, 
                                                     type = "link", se.fit=TRUE))
# calculating predicted rates within post-vax period
  out_post_10to14_time         <- within(out_post_10to14_time, {
    rate_age_expect_time     <- (exp(fit))/py*10000
    rate_age_expect_LL_time  <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_time  <- (exp(fit + 1.96*se.fit))/py*10000
  })
# combining previous model output (pre, 2007 and post without time) with new model
  out_10to14_predict <- merge(out_10to14_predict, out_post_10to14_time[ , c("date", "rate_age_expect_time", "rate_age_expect_LL_time", "rate_age_expect_UL_time" )],
                            by = "date", all = TRUE)
  
  
# developing prediction model based on pre-vax data WITH TIME AND TIME SQUARED included
  out_pre_10to14_model_timesq <- glm.nb(count_age ~ imonth + time + time_sq + offset(log(py)), data = out_pre_10to14)
    summary(out_pre_10to14_model_timesq)
# applying prediction model to post-vax data
  out_post_10to14_timesq <- cbind(out_post_10to14, predict(out_pre_10to14_model_timesq, out_post_10to14, 
                                                       type = "link", se.fit=TRUE))
# calculating predicted rates within post-vax period
  out_post_10to14_timesq         <- within(out_post_10to14_timesq, {
    rate_age_expect_timesq     <- (exp(fit))/py*10000
    rate_age_expect_LL_timesq  <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_timesq  <- (exp(fit + 1.96*se.fit))/py*10000
  })
# combining previous model outputs (pre, 2007 and post without time, post with time) with new model
  out_10to14_predict <- merge(out_10to14_predict, out_post_10to14_timesq[ , c("date", "rate_age_expect_timesq", "rate_age_expect_LL_timesq", "rate_age_expect_UL_timesq" )],
                            by = "date", all = TRUE)
  
  
# exporting all model results to csv file
  write.csv(out_10to14_predict, 'H:/RA- Lopman/MarketScan/Data for Analysis/out_10to14_predict.csv')  
  
  
  
### Predicted vs. actual for 15-24 year olds ###
  
# developing prediction model based on pre-vax data WITHOUT TIME included
  out_pre_15to24_model_no_time <- glm.nb(count_age ~ imonth + offset(log(py)), data = out_pre_15to24)
    summary(out_pre_15to24_model_no_time)
# applying prediction model to post-vax data
  out_post_15to24_no_time <- cbind(out_post_15to24, predict(out_pre_15to24_model_no_time, out_post_15to24, 
                                                            type = "link", se.fit=TRUE))
# calculating actual and predicted rates within post-vax period
  out_post_15to24_no_time     <- within(out_post_15to24_no_time, {
    rate_age_actual           <- count_age/py*10000
    rate_age_expect_no_t      <- (exp(fit))/py*10000
    rate_age_expect_LL_no_t   <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_no_t   <- (exp(fit + 1.96*se.fit))/py*10000
  })
# preparing pre and "2007" data
  out_pre_15to24$fit                       <- NA
  out_pre_15to24$se.fit                    <- NA
  out_pre_15to24$residual.scale            <- NA
  out_pre_15to24$rate_age_actual           <- out_pre_15to24$count_age/out_pre_15to24$py*10000
  out_pre_15to24$rate_age_expect_no_t      <- NA
  out_pre_15to24$rate_age_expect_LL_no_t   <- NA
  out_pre_15to24$rate_age_expect_UL_no_t   <- NA
  out_2007_15to24$fit                      <- NA
  out_2007_15to24$se.fit                   <- NA
  out_2007_15to24$residual.scale           <- NA
  out_2007_15to24$rate_age_actual          <- out_2007_15to24$count_age/out_2007_15to24$py*10000
  out_2007_15to24$rate_age_expect_no_t     <- NA
  out_2007_15to24$rate_age_expect_LL_no_t  <- NA
  out_2007_15to24$rate_age_expect_UL_no_t  <- NA
# combining pre, 2007 and post (with prediction) data
  out_15to24_predict <- rbind(out_pre_15to24, out_2007_15to24, out_post_15to24_no_time)
  
  
# developing prediction model based on pre-vax data WITH TIME included
  out_pre_15to24_model_time <- glm.nb(count_age ~ imonth + time + offset(log(py)), data = out_pre_15to24)
    summary(out_pre_15to24_model_time)
# applying prediction model to post-vax data
  out_post_15to24_time <- cbind(out_post_15to24, predict(out_pre_15to24_model_time, out_post_15to24, 
                                                         type = "link", se.fit=TRUE))
# calculating predicted rates within post-vax period
  out_post_15to24_time       <- within(out_post_15to24_time, {
    rate_age_expect_time     <- (exp(fit))/py*10000
    rate_age_expect_LL_time  <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_time  <- (exp(fit + 1.96*se.fit))/py*10000
  })
# combining previous model output (pre, 2007 and post without time) with new model
  out_15to24_predict <- merge(out_15to24_predict, out_post_15to24_time[ , c("date", "rate_age_expect_time", "rate_age_expect_LL_time", "rate_age_expect_UL_time" )],
                              by = "date", all = TRUE)
  
  
# developing prediction model based on pre-vax data WITH TIME AND TIME SQUARED included
  out_pre_15to24_model_timesq <- glm.nb(count_age ~ imonth + time + time_sq + offset(log(py)), data = out_pre_15to24)
    summary(out_pre_15to24_model_timesq)
# applying prediction model to post-vax data
  out_post_15to24_timesq <- cbind(out_post_15to24, predict(out_pre_15to24_model_timesq, out_post_15to24, 
                                                           type = "link", se.fit=TRUE))
# calculating predicted rates within post-vax period
  out_post_15to24_timesq       <- within(out_post_15to24_timesq, {
    rate_age_expect_timesq     <- (exp(fit))/py*10000
    rate_age_expect_LL_timesq  <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_timesq  <- (exp(fit + 1.96*se.fit))/py*10000
  })
# combining previous model outputs (pre, 2007 and post without time, post with time) with new model
  out_15to24_predict <- merge(out_15to24_predict, out_post_15to24_timesq[ , c("date", "rate_age_expect_timesq", "rate_age_expect_LL_timesq", "rate_age_expect_UL_timesq" )],
                              by = "date", all = TRUE)
  
  
# exporting all model results to csv file
  write.csv(out_15to24_predict, 'H:/RA- Lopman/MarketScan/Data for Analysis/out_15to24_predict.csv')  
  
  

### Predicted vs. actual for 25-44 year olds ###
  
# developing prediction model based on pre-vax data WITHOUT TIME included
  out_pre_25to44_model_no_time <- glm.nb(count_age ~ imonth + offset(log(py)), data = out_pre_25to44)
    summary(out_pre_25to44_model_no_time)
# applying prediction model to post-vax data
  out_post_25to44_no_time <- cbind(out_post_25to44, predict(out_pre_25to44_model_no_time, out_post_25to44, 
                                                            type = "link", se.fit=TRUE))
# calculating actual and predicted rates within post-vax period
  out_post_25to44_no_time     <- within(out_post_25to44_no_time, {
    rate_age_actual           <- count_age/py*10000
    rate_age_expect_no_t      <- (exp(fit))/py*10000
    rate_age_expect_LL_no_t   <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_no_t   <- (exp(fit + 1.96*se.fit))/py*10000
  })
# preparing pre and "2007" data
  out_pre_25to44$fit                       <- NA
  out_pre_25to44$se.fit                    <- NA
  out_pre_25to44$residual.scale            <- NA
  out_pre_25to44$rate_age_actual           <- out_pre_25to44$count_age/out_pre_25to44$py*10000
  out_pre_25to44$rate_age_expect_no_t      <- NA
  out_pre_25to44$rate_age_expect_LL_no_t   <- NA
  out_pre_25to44$rate_age_expect_UL_no_t   <- NA
  out_2007_25to44$fit                      <- NA
  out_2007_25to44$se.fit                   <- NA
  out_2007_25to44$residual.scale           <- NA
  out_2007_25to44$rate_age_actual          <- out_2007_25to44$count_age/out_2007_25to44$py*10000
  out_2007_25to44$rate_age_expect_no_t     <- NA
  out_2007_25to44$rate_age_expect_LL_no_t  <- NA
  out_2007_25to44$rate_age_expect_UL_no_t  <- NA
  # combining pre, 2007 and post (with prediction) data
  out_25to44_predict <- rbind(out_pre_25to44, out_2007_25to44, out_post_25to44_no_time)
  
  
# developing prediction model based on pre-vax data WITH TIME included
  out_pre_25to44_model_time <- glm.nb(count_age ~ imonth + time + offset(log(py)), data = out_pre_25to44)
    summary(out_pre_25to44_model_time)
# applying prediction model to post-vax data
  out_post_25to44_time <- cbind(out_post_25to44, predict(out_pre_25to44_model_time, out_post_25to44, 
                                                         type = "link", se.fit=TRUE))
# calculating predicted rates within post-vax period
  out_post_25to44_time       <- within(out_post_25to44_time, {
    rate_age_expect_time     <- (exp(fit))/py*10000
    rate_age_expect_LL_time  <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_time  <- (exp(fit + 1.96*se.fit))/py*10000
  })
# combining previous model output (pre, 2007 and post without time) with new model
  out_25to44_predict <- merge(out_25to44_predict, out_post_25to44_time[ , c("date", "rate_age_expect_time", "rate_age_expect_LL_time", "rate_age_expect_UL_time" )],
                              by = "date", all = TRUE)
  
  
# developing prediction model based on pre-vax data WITH TIME AND TIME SQUARED included
  out_pre_25to44_model_timesq <- glm.nb(count_age ~ imonth + time + time_sq + offset(log(py)), data = out_pre_25to44)
    summary(out_pre_25to44_model_timesq)
# applying prediction model to post-vax data
  out_post_25to44_timesq <- cbind(out_post_25to44, predict(out_pre_25to44_model_timesq, out_post_25to44, 
                                                           type = "link", se.fit=TRUE))
# calculating predicted rates within post-vax period
  out_post_25to44_timesq       <- within(out_post_25to44_timesq, {
    rate_age_expect_timesq     <- (exp(fit))/py*10000
    rate_age_expect_LL_timesq  <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_timesq  <- (exp(fit + 1.96*se.fit))/py*10000
  })
# combining previous model outputs (pre, 2007 and post without time, post with time) with new model
  out_25to44_predict <- merge(out_25to44_predict, out_post_25to44_timesq[ , c("date", "rate_age_expect_timesq", "rate_age_expect_LL_timesq", "rate_age_expect_UL_timesq" )],
                              by = "date", all = TRUE)
  
  
# exporting all model results to csv file
  write.csv(out_25to44_predict, 'H:/RA- Lopman/MarketScan/Data for Analysis/out_25to44_predict.csv')  
  

  
### Predicted vs. actual for 45-64 year olds ###
  
# developing prediction model based on pre-vax data WITHOUT TIME included
  out_pre_45to64_model_no_time <- glm.nb(count_age ~ imonth + offset(log(py)), data = out_pre_45to64)
    summary(out_pre_45to64_model_no_time)
# applying prediction model to post-vax data
  out_post_45to64_no_time <- cbind(out_post_45to64, predict(out_pre_45to64_model_no_time, out_post_45to64, 
                                                            type = "link", se.fit=TRUE))
# calculating actual and predicted rates within post-vax period
  out_post_45to64_no_time     <- within(out_post_45to64_no_time, {
    rate_age_actual           <- count_age/py*10000
    rate_age_expect_no_t      <- (exp(fit))/py*10000
    rate_age_expect_LL_no_t   <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_no_t   <- (exp(fit + 1.96*se.fit))/py*10000
  })
# preparing pre and "2007" data
  out_pre_45to64$fit                       <- NA
  out_pre_45to64$se.fit                    <- NA
  out_pre_45to64$residual.scale            <- NA
  out_pre_45to64$rate_age_actual           <- out_pre_45to64$count_age/out_pre_45to64$py*10000
  out_pre_45to64$rate_age_expect_no_t      <- NA
  out_pre_45to64$rate_age_expect_LL_no_t   <- NA
  out_pre_45to64$rate_age_expect_UL_no_t   <- NA
  out_2007_45to64$fit                      <- NA
  out_2007_45to64$se.fit                   <- NA
  out_2007_45to64$residual.scale           <- NA
  out_2007_45to64$rate_age_actual          <- out_2007_45to64$count_age/out_2007_45to64$py*10000
  out_2007_45to64$rate_age_expect_no_t     <- NA
  out_2007_45to64$rate_age_expect_LL_no_t  <- NA
  out_2007_45to64$rate_age_expect_UL_no_t  <- NA
# combining pre, 2007 and post (with prediction) data
  out_45to64_predict <- rbind(out_pre_45to64, out_2007_45to64, out_post_45to64_no_time)
  
  
# developing prediction model based on pre-vax data WITH TIME included
  out_pre_45to64_model_time <- glm.nb(count_age ~ imonth + time + offset(log(py)), data = out_pre_45to64)
    summary(out_pre_45to64_model_time)
# applying prediction model to post-vax data
  out_post_45to64_time <- cbind(out_post_45to64, predict(out_pre_45to64_model_time, out_post_45to64, 
                                                         type = "link", se.fit=TRUE))
# calculating predicted rates within post-vax period
  out_post_45to64_time       <- within(out_post_45to64_time, {
    rate_age_expect_time     <- (exp(fit))/py*10000
    rate_age_expect_LL_time  <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_time  <- (exp(fit + 1.96*se.fit))/py*10000
  })
# combining previous model output (pre, 2007 and post without time) with new model
  out_45to64_predict <- merge(out_45to64_predict, out_post_45to64_time[ , c("date", "rate_age_expect_time", "rate_age_expect_LL_time", "rate_age_expect_UL_time" )],
                              by = "date", all = TRUE)
  
  
# developing prediction model based on pre-vax data WITH TIME AND TIME SQUARED included
  out_pre_45to64_model_timesq <- glm.nb(count_age ~ imonth + time + time_sq + offset(log(py)), data = out_pre_45to64)
    summary(out_pre_45to64_model_timesq)
# applying prediction model to post-vax data
  out_post_45to64_timesq <- cbind(out_post_45to64, predict(out_pre_45to64_model_timesq, out_post_45to64, 
                                                           type = "link", se.fit=TRUE))
# calculating predicted rates within post-vax period
  out_post_45to64_timesq       <- within(out_post_45to64_timesq, {
    rate_age_expect_timesq     <- (exp(fit))/py*10000
    rate_age_expect_LL_timesq  <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_timesq  <- (exp(fit + 1.96*se.fit))/py*10000
  })
# combining previous model outputs (pre, 2007 and post without time, post with time) with new model
  out_45to64_predict <- merge(out_45to64_predict, out_post_45to64_timesq[ , c("date", "rate_age_expect_timesq", "rate_age_expect_LL_timesq", "rate_age_expect_UL_timesq" )],
                              by = "date", all = TRUE)
  
  
# exporting all model results to csv file
  write.csv(out_45to64_predict, 'H:/RA- Lopman/MarketScan/Data for Analysis/out_45to64_predict.csv')  
  
  
  
### INDIRECT EFFECTS- Predicted vs. actual for 0-4 year olds ###
  
### Predicted vs. actual for 0-4 year olds ###
  
# developing prediction model based on pre-vax data WITHOUT TIME included
  out_pre_0to4_model_no_time <- glm.nb(count_age ~ imonth + offset(log(py)), data = out_pre_0to4)
    summary(out_pre_0to4_model_no_time)
# applying prediction model to post-vax data
    out_post_0to4_uv_no_time <- cbind(out_post_0to4_uv, predict(out_pre_0to4_model_no_time, out_post_0to4_uv, 
                                                            type = "link", se.fit=TRUE))
# calculating actual and predicted rates within post-vax period
    out_post_0to4_uv_no_time  <- within(out_post_0to4_uv_no_time, {
    rate_age_actual           <- count_age/py*10000
    rate_age_expect_no_t      <- (exp(fit))/py*10000
    rate_age_expect_LL_no_t   <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_no_t   <- (exp(fit + 1.96*se.fit))/py*10000
  })
# preparing pre and "2007" data
  out_pre_0to4$fit                          <- NA
  out_pre_0to4$se.fit                       <- NA
  out_pre_0to4$residual.scale               <- NA
  out_pre_0to4$rate_age_actual              <- out_pre_0to4$count_age/out_pre_0to4$py*10000
  out_pre_0to4$rate_age_expect_no_t         <- NA
  out_pre_0to4$rate_age_expect_LL_no_t      <- NA
  out_pre_0to4$rate_age_expect_UL_no_t      <- NA
  out_2007_0to4_uv$fit                      <- NA
  out_2007_0to4_uv$se.fit                   <- NA
  out_2007_0to4_uv$residual.scale           <- NA
  out_2007_0to4_uv$rate_age_actual          <- out_2007_0to4_uv$count_age/out_2007_0to4_uv$py*10000
  out_2007_0to4_uv$rate_age_expect_no_t     <- NA
  out_2007_0to4_uv$rate_age_expect_LL_no_t  <- NA
  out_2007_0to4_uv$rate_age_expect_UL_no_t  <- NA
# combining pre, 2007 and post (with prediction) data
  out_0to4_uv_predict <- rbind(out_pre_0to4, out_2007_0to4_uv, out_post_0to4_uv_no_time)
  
  
# developing prediction model based on pre-vax data WITH TIME included
  out_pre_0to4_model_time <- glm.nb(count_age ~ imonth + time + offset(log(py)), data = out_pre_0to4)
    summary(out_pre_0to4_model_time)
# applying prediction model to post-vax data
  out_post_0to4_uv_time <- cbind(out_post_0to4_uv, predict(out_pre_0to4_model_time, out_post_0to4_uv, 
                                                         type = "link", se.fit=TRUE))
# calculating predicted rates within post-vax period
  out_post_0to4_uv_time     <- within(out_post_0to4_uv_time, {
    rate_age_expect_time    <- (exp(fit))/py*10000
    rate_age_expect_LL_time <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_time <- (exp(fit + 1.96*se.fit))/py*10000
  })
# combining previous model output (pre, 2007 and post without time) with new model
  out_0to4_uv_predict <- merge(out_0to4_uv_predict, out_post_0to4_uv_time[ , c("date", "rate_age_expect_time", "rate_age_expect_LL_time", "rate_age_expect_UL_time" )],
                              by = "date", all = TRUE)
  
  
# developing prediction model based on pre-vax data WITH TIME AND TIME SQUARED included
  out_pre_0to4_model_timesq <- glm.nb(count_age ~ imonth + time + time_sq + offset(log(py)), data = out_pre_0to4)
    summary(out_pre_0to4_model_timesq)
# applying prediction model to post-vax data
  out_post_0to4_uv_timesq <- cbind(out_post_0to4_uv, predict(out_pre_0to4_model_timesq, out_post_0to4_uv, 
                                                           type = "link", se.fit=TRUE))
# calculating predicted rates within post-vax period
  out_post_0to4_uv_timesq      <- within(out_post_0to4_uv_timesq, {
    rate_age_expect_timesq     <- (exp(fit))/py*10000
    rate_age_expect_LL_timesq  <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_timesq  <- (exp(fit + 1.96*se.fit))/py*10000
  })
# combining previous model outputs (pre, 2007 and post without time, post with time) with new model
  out_0to4_uv_predict <- merge(out_0to4_uv_predict, out_post_0to4_uv_timesq[ , c("date", "rate_age_expect_timesq", "rate_age_expect_LL_timesq", "rate_age_expect_UL_timesq" )],
                              by = "date", all = TRUE)
  
  
# exporting all model results to csv file
  write.csv(out_0to4_uv_predict, 'H:/RA- Lopman/MarketScan/Data for Analysis/out_0to4_uv_predict.csv')
  
  
  
### INDIRECT EFFECTS- Predicted vs. actual for 5-9 year olds ###
  
### Predicted vs. actual for 5-9 year olds ###
  
# developing prediction model based on pre-vax data WITHOUT TIME included
  out_pre_5to9_model_no_time <- glm.nb(count_age ~ imonth + offset(log(py)), data = out_pre_5to9)
    summary(out_pre_5to9_model_no_time)
# applying prediction model to post-vax data
  out_post_5to9_uv_no_time <- cbind(out_post_5to9_uv, predict(out_pre_5to9_model_no_time, out_post_5to9_uv, 
                                                              type = "link", se.fit=TRUE))
# calculating actual and predicted rates within post-vax period
  out_post_5to9_uv_no_time    <- within(out_post_5to9_uv_no_time, {
    rate_age_actual           <- count_age/py*10000
    rate_age_expect_no_t      <- (exp(fit))/py*10000
    rate_age_expect_LL_no_t   <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_no_t   <- (exp(fit + 1.96*se.fit))/py*10000
  })
# preparing pre and "2007" data
  out_pre_5to9$fit                          <- NA
  out_pre_5to9$se.fit                       <- NA
  out_pre_5to9$residual.scale               <- NA
  out_pre_5to9$rate_age_actual              <- out_pre_5to9$count_age/out_pre_5to9$py*10000
  out_pre_5to9$rate_age_expect_no_t         <- NA
  out_pre_5to9$rate_age_expect_LL_no_t      <- NA
  out_pre_5to9$rate_age_expect_UL_no_t      <- NA
  out_2007_5to9_uv$fit                      <- NA
  out_2007_5to9_uv$se.fit                   <- NA
  out_2007_5to9_uv$residual.scale           <- NA
  out_2007_5to9_uv$rate_age_actual          <- out_2007_5to9_uv$count_age/out_2007_5to9_uv$py*10000
  out_2007_5to9_uv$rate_age_expect_no_t     <- NA
  out_2007_5to9_uv$rate_age_expect_LL_no_t  <- NA
  out_2007_5to9_uv$rate_age_expect_UL_no_t  <- NA
# combining pre, 2007 and post (with prediction) data
  out_5to9_uv_predict <- rbind(out_pre_5to9, out_2007_5to9_uv, out_post_5to9_uv_no_time)
  
  
# developing prediction model based on pre-vax data WITH TIME included
  out_pre_5to9_model_time <- glm.nb(count_age ~ imonth + time + offset(log(py)), data = out_pre_5to9)
    summary(out_pre_5to9_model_time)
# applying prediction model to post-vax data
  out_post_5to9_uv_time <- cbind(out_post_5to9_uv, predict(out_pre_5to9_model_time, out_post_5to9_uv, 
                                                           type = "link", se.fit=TRUE))
# calculating predicted rates within post-vax period
  out_post_5to9_uv_time     <- within(out_post_5to9_uv_time, {
    rate_age_expect_time    <- (exp(fit))/py*10000
    rate_age_expect_LL_time <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_time <- (exp(fit + 1.96*se.fit))/py*10000
  })
# combining previous model output (pre, 2007 and post without time) with new model
  out_5to9_uv_predict <- merge(out_5to9_uv_predict, out_post_5to9_uv_time[ , c("date", "rate_age_expect_time", "rate_age_expect_LL_time", "rate_age_expect_UL_time" )],
                               by = "date", all = TRUE)
  
  
# developing prediction model based on pre-vax data WITH TIME AND TIME SQUARED included
  out_pre_5to9_model_timesq <- glm.nb(count_age ~ imonth + time + time_sq + offset(log(py)), data = out_pre_5to9)
    summary(out_pre_5to9_model_timesq)
# applying prediction model to post-vax data
  out_post_5to9_uv_timesq <- cbind(out_post_5to9_uv, predict(out_pre_5to9_model_timesq, out_post_5to9_uv, 
                                                             type = "link", se.fit=TRUE))
# calculating predicted rates within post-vax period
  out_post_5to9_uv_timesq      <- within(out_post_5to9_uv_timesq, {
    rate_age_expect_timesq     <- (exp(fit))/py*10000
    rate_age_expect_LL_timesq  <- (exp(fit - 1.96*se.fit))/py*10000
    rate_age_expect_UL_timesq  <- (exp(fit + 1.96*se.fit))/py*10000
  })
# combining previous model outputs (pre, 2007 and post without time, post with time) with new model
  out_5to9_uv_predict <- merge(out_5to9_uv_predict, out_post_5to9_uv_timesq[ , c("date", "rate_age_expect_timesq", "rate_age_expect_LL_timesq", "rate_age_expect_UL_timesq" )],
                               by = "date", all = TRUE)
  
  
# exporting all model results to csv file
  write.csv(out_5to9_uv_predict, 'H:/RA- Lopman/MarketScan/Data for Analysis/out_5to9_uv_predict.csv')
  
