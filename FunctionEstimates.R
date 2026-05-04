# ------------------------------------------------------------------------------
# Estimation of the distribution survival and hazard functions - B1D1 Framework
# Author: Paola Vazquez-Castillo
# building upon Baudish & Polizzi (https://github.com/polizzan/B1D1integrate) 
# Date: April 28, 2026
# Description:
#    First chunk is a adaptation of B&P function to estimate things via NRR
#    The data for the first chunk is period asfr and period asmr  
#    Second chunk is the same method but for cohort data with cohort asmr and cohort asfr
#    Third chunk is an estimation of the functions just using birth counts by cohort (no mortality data)
# ------------------------------------------------------------------------------

rm(list = ls(all = TRUE))  # Clear environment

# Load required libraries
library(tidyverse)
library(HMDHFDplus)

############
# SET User #
############

# OPTION A: If you have set credentials as environment variables
#           (e.g., in your ~/.Renviron file), they will be picked up automatically.
#           See the README for instructions on how to set this up.
#           usethis::edit_r_environ()
# OPTION B: Otherwise, replace the placeholders below with your own credentials.

# --- HFD credentials (needed for both period and cohort) ---
# If credentials are set on the system use this: 
username_hfd <- Sys.getenv("HFD_USERNAME", unset = "")
password_hfd <- Sys.getenv("HFD_PASSWORD", unset = "")

# If you dont have system credentials you can input them here
# Just make sure to remove them if you are sharing the code
if (username_hfd == "") {
  username_hfd <- "your_email@example.com"
  password_hfd <- "your_password"
}


# --- HMD credentials (needed for period estimates) ---
# If credentials are set on the system use this: 
username_hmd <- Sys.getenv("HMD_USERNAME", unset = "")
password_hmd <- Sys.getenv("HMD_PASSWORD", unset = "")

# If you dont have system credentials you can input them here
# Just make sure to remove them if you are sharing the code

if (username_hmd == "") {
  username_hmd <- "your_email@example.com"
  password_hmd <- "your_password"
}


## data set with HMD country codes
HMDcode <- getHMDcountries() %>%
  select(Name = Country, Code = CNTRY)

# Life table function for retrieving survival of the mothers
life.table <-
  function(df, radix = 1){
    
    df %>%
      mutate(
        
        Age = Age,
        mx = mx,
        px = ifelse(Age > 0, 
                    ## px = 1 - qx
                    ## qx = mx / (1 + (1 - (ax)) * mx)
                    ## for age groups > 0: ax values are assumed to be 0.5
                    1 - (mx / (1 + (1 - (0.5)) * mx)),
                    ## for age group 0: ax value is based on Table 3-2 in Andreev & Kingkade (2015)
                    ifelse(mx >= 0.06891,
                           1 - (mx / (1 + (1 - (0.31411)) * mx)),
                           ifelse(mx >= 0.01724,
                                  1 - (mx / (1 + (1 - (0.04667 + 3.88089 * mx)) * mx)),
                                  1 - (mx / (1 + (1 - (0.14903 - 2.05527 * mx)) * mx))))), 
        lx = head(cumprod(c(radix, px)), -1),
        dx = lx * (1 - px),
        Lx = ifelse(mx == 0, lx, dx / mx),
        .keep = "none"
        
      )
    
  }

# Read Human Fertility Database input for selected countries 
# Here you should filter de countries if you want a smaller set
countries<-HMDcode$Code


#####################################################################
#####################################################################
############ PART I. EMPIRICAL PERIOD ESTIMATES 
#####################################################################
#####################################################################

# reading the period asfr
data.asfr.per <- map_dfr(countries, ~{
  tryCatch({
    readHFDweb(.x, "asfrRR", username_hmd, password_hmd) %>%
      mutate(Country = .x)
  }, error = function(e) NULL)
})

# reading the period asmr
data.asmr.per <- map_dfr(countries, ~{
  tryCatch({
    readHMDweb(.x, "Mx_1x1", username_hmd, password_hmd) %>%
      mutate(Country = .x)
  }, error = function(e) NULL)
})

##### 
### Attention: here we are reading period data so we need to keep year
#####

# Clean and reshape input data
df.asfr.per <- data.asfr.per %>%
  as.data.frame() %>% 
  mutate(
    Age = as.numeric(Age),
    asfr = ASFR           
  ) %>% 
  dplyr::select(Country, Year, Age, asfr)

df.asmr.per <- data.asmr.per %>%
  as.data.frame() %>% 
  mutate(
    Age = as.numeric(Age),
    mx = Female            
  ) %>% 
  dplyr::select(Country, Year, Age, mx)


#############################################
# FIND YEARS WITH COMPLETE FERTILITY DATA # 
#############################################

## start / end ages of reproductive period
fert.ages <- c(12, 55)

fx.complete.per <- 
  df.asfr.per %>% 
  filter(!is.na(asfr)) %>% 
  mutate(min = min(Age),
         max = max(Age), .by = Year) %>% 
  filter(min <= min(fert.ages),
         max >= max(fert.ages),
         Age %in% min(fert.ages):max(fert.ages)) %>% 
  mutate(n = n(), .by = c(Country,Year)) %>% 
  filter(n == length(min(fert.ages):max(fert.ages))) %>% 
  mutate(alpha = cumsum(asfr),
         beta = rev(cumsum(rev(asfr))), .by = Year) %>% 
  filter(alpha != 0, beta != 0) %>% 
  select(Country,Year, Age, asfr)

#############################################
# FIND YEARS WITH COMPLETE MORTALITY DATA #
#############################################

mx.complete.per <-
  df.asmr.per %>% 
  filter(!is.na(mx)) %>% 
  mutate(min = min(Age),
         max = max(Age), .by = Year) %>% 
  filter(min == 0,
         max >= max(fert.ages),
         Age %in% 0:max(fert.ages)) %>% 
  mutate(n = n(), .by = c(Country,Year)) %>% 
  filter(n == length(0:max(fert.ages))) %>% 
  select(Country,Year, Age, mx)

###########################################################
# FIND YEARS WITH COMPLETE FERTILITY AND MORTALITY DATA #
###########################################################

years <-intersect(unique(fx.complete.per$Year),
                  unique(mx.complete.per$Year))

####################
# GET YEARLY ASFRS #
####################

ma.per <- 
  fx.complete.per %>% 
  filter(Year %in% years) %>% 
  select(Country,Year, Age, ma = asfr)


########################
# GET YEARLY EXPOSURES #
########################

La.per <-
  mx.complete.per %>% 
  filter(Year %in% years) %>%
  group_by(Country, Year) %>% 
  group_modify(~ {
    
    life.table(df = .x)
    
  }) %>% 
  ungroup() %>% 
  select(Country, Year, Age, La = Lx)

################################################################################
# Empirical calculation of f(a), S(a), and h(a) based on asfr and asmr
################################################################################

## born once, die once (via NRR)
estimates.NRR.per <-
  ma.per %>%
  left_join(La.per) %>% 
  mutate(NRR = sum(La * ma),
         NRRa = rev(cumsum(rev(La * ma))),
         MEA = sum((Age + 0.5) * La * ma/NRR), .by = c(Country,Year)) %>% 
  mutate(fa = (La * ma) / NRR,
         Sa = NRRa / NRR,
         ha = (La * ma) / NRRa, .by = c(Country,Year)) %>% 
  select(Country, Year, Age, ma, fa, Sa, ha, MEA)


#####################################################################
#####################################################################
############ PART II. EMPIRICAL COHORT ESTIMATES (USING RATES)
#####################################################################
#####################################################################

## Here filter for the countries you want 
## data set with HMD country codes
HMDcode.coh<-HMDcode %>% 
  filter(!Code %in% c("HRV", "KOR", "TWN"))

countries.coh<-HMDcode.coh$Code

# Read the data 
data.asfr.coh <- map_dfr(countries.coh, ~{
  tryCatch({
    readHFDweb(.x, "asfrVH", username_hfd, password_hfd) %>%
      mutate(Country = .x)
  }, error = function(e) NULL)
})

data.asmr.coh <- map_dfr(countries.coh, ~{
  tryCatch({
    readHMDweb(.x, "cMx_1x1", username_hmd, password_hmd) %>%
      mutate(Country = .x)
  }, error = function(e) NULL)
})


# Clean and reshape input data
df.asfr.coh <- data.asfr.coh %>%
  as.data.frame() %>% 
  mutate(
    Age = as.numeric(Age),
    asfr = ASFR           
  ) %>% 
  dplyr::select(Country, Cohort, Age, asfr)

df.asmr.coh <- data.asmr.coh %>%
  as.data.frame() %>% 
  mutate(
    Age = as.numeric(Age),
    mx = Female            
  ) %>% 
  dplyr::select(Country, Cohort=Year, Age, mx)

#############################################
# FIND COHORTS WITH COMPLETE FERTILITY DATA # 
#############################################

fx.complete.coh <- 
  df.asfr.coh %>% 
  filter(!is.na(asfr)) %>% 
  mutate(min = min(Age),
         max = max(Age), .by = Cohort) %>% 
  filter(min <= min(fert.ages),
         max >= max(fert.ages),
         Age %in% min(fert.ages):max(fert.ages)) %>% 
  mutate(n = n(), .by = c(Country,Cohort)) %>% 
  filter(n == length(min(fert.ages):max(fert.ages))) %>% 
  mutate(alpha = cumsum(asfr),
         beta = rev(cumsum(rev(asfr))), .by = Cohort) %>% 
  filter(alpha != 0, beta != 0) %>% 
  select(Country,Cohort, Age, asfr)

#############################################
# FIND COHORTS WITH COMPLETE MORTALITY DATA #
#############################################

mx.complete.coh <-
  df.asmr.coh %>% 
  filter(!is.na(mx)) %>% 
  mutate(min = min(Age),
         max = max(Age), .by = Cohort) %>% 
  filter(min == 0,
         max >= max(fert.ages),
         Age %in% 0:max(fert.ages)) %>% 
  mutate(n = n(), .by = c(Country,Cohort)) %>% 
  filter(n == length(0:max(fert.ages))) %>% 
  select(Country,Cohort, Age, mx)

###########################################################
# FIND COHORTS WITH COMPLETE FERTILITY AND MORTALITY DATA #
###########################################################

cohorts <-intersect(unique(fx.complete.coh$Cohort),
                    unique(mx.complete.coh$Cohort))

####################
# GET COHORT ASFRS #
####################

ma.coh <- 
  fx.complete.coh %>% 
  filter(Cohort %in% cohorts) %>% 
  select(Country,Cohort, Age, ma = asfr)


########################
# GET COHORT EXPOSURES #
########################

La.coh <-
  mx.complete.coh %>% 
  filter(Cohort %in% cohorts) %>%
  group_by(Country, Cohort) %>% 
  group_modify(~ {
    
    life.table(df = .x)
    
  }) %>% 
  ungroup() %>% 
  select(Country, Cohort, Age, La = Lx)

################################################################################
# Empirical calculation of f(a), S(a), and h(a) based on asfr and asmr
################################################################################

## born once, die once (translated)
estimates.NRR.coh <-
  ma.coh %>%
  left_join(La.coh) %>% 
  filter(!is.na(La)) %>% 
  mutate(NRR = sum(La * ma),
         NRRa = rev(cumsum(rev(La * ma))),
         MEA = sum((Age + 0.5) * La * ma/NRR), .by = c(Country,Cohort)) %>% 
  mutate(fa = (La * ma) / NRR,
         Sa = NRRa / NRR,
         ha = (La * ma) / NRRa, .by = c(Country,Cohort)) %>% 
  select(Country, Cohort, Age, ma, fa, Sa, ha, MEA)


#####################################################################
#####################################################################
############ PART III. EMPIRICAL COHORT ESTIMATES (ONLY BIRTH COUNTS)
#####################################################################
#####################################################################

# Read Human Fertility Database input births by cohort

data.births <- map_dfr(countries, ~{
  tryCatch({
    readHFDweb(.x, "birthsVH", username_hfd, password_hfd) %>%
      mutate(Country = .x)
  }, error = function(e) NULL)
})

# Clean and reshape input data
df.births.coh <- data.births %>%
  as.data.frame() %>% 
  mutate(
    Age = ifelse(Age == "12-", "12", Age),
    Age = ifelse(Age == "55+", "55", Age),
    Age = as.numeric(Age),
    b_a = Total            
  ) %>% 
  dplyr::select(Country, Cohort, Age, b_a)

# Select the years with complete data for the cohort
births.complete.coh<-
  df.births.coh %>% 
  filter(!is.na(b_a)) %>% 
  mutate(min = min(Age),
         max = max(Age), .by = Cohort) %>% 
  filter(min <= min(fert.ages),
         max >= max(fert.ages),
         Age %in% min(fert.ages):max(fert.ages)) %>% 
  mutate(n = n(), .by = c(Country,Cohort)) %>% 
  filter(n == length(min(fert.ages):max(fert.ages))) %>% 
  select(Country, Cohort, Age, b_a)

################################################################################
# Empirical calculation of f(a), S(a), and h(a) based on observed birth counts
################################################################################

estimates.births.coh <- births.complete.coh %>%
  filter(!is.na(b_a)) %>%
  group_by(Country, Cohort) %>%
  arrange(desc(Age)) %>%                     
  mutate(B_a = cumsum(b_a)) %>%              
  arrange(Country, Cohort, Age) %>%          
  mutate(
    B = sum(b_a),                            
    fa = b_a / B,                           
    Sa = B_a / B,                           
    ha = b_a / B_a,
    MEA = sum((Age + 0.5) * fa))%>% 
  ungroup() %>% 
  select(Country, Cohort, Age, ba=b_a, fa, Sa, ha, MEA) 
