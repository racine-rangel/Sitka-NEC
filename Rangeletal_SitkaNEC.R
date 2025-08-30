################################################################
#Title: Rangel et al. Net Ecosystem Calcification Data Analysis
#Created by: R. Rangel
#Created: 03/2023
#Last edited: 01/2025
################################################################
##### Packages #####
library(dplyr)
library(vegan)
library(tidyverse)
library(lme)
library(lmeTest)
library(lubridate)
library(seacarb)
library(car)


setwd("/Users/racinerangel/Desktop/Chapter 3/Manuscript Files") 
#######################################################

####################--------------------------------------------------------------
#NEC CALCULATIONS - Adapted from Fields and Silbiger et al. 2022 -https://github.com/jenniferfields - Thanks Jenn and Nyssa! 
####################--------------------------------------------------------------

Water_Meta<-read.csv("NECWaterMeta_Mussels.csv") #For pools that have mussels N=14

#Full Timepoints
Water_Meta<-filter(Water_Meta, Completed == "Y")  #No Missing Timepoints (T)
Water_Meta<-Water_Meta[!(Water_Meta$Month =="September") | !(Water_Meta$OnOff=="Off"),] 
Water_Meta<-Water_Meta %>% filter(Phosphate!="NA")


#Missing Timepoints
Water_Incomplete<-filter(Water_Incomplete, Completed == "N") #Missing T1, T2, or T3
Water_Incomplete<-Water_Incomplete[!(Water_Incomplete$Month =="September") | !(Water_Incomplete$OnOff=="Off"),]
Water_Incomplete<-Water_Incomplete %>% filter(Phosphate!="NA")
Water_Incomplete<-Water_Incomplete %>% filter(Treatment!="Ocean")

####################--------------------------------------------------------------
#All TIME POINTS TO CALCULATE NEC - need lubridate package to run
####################--------------------------------------------------------------

Water_Meta$Date_Time <- base::paste(Water_Meta$Date, Water_Meta$Time.water.collected2)
Water_Meta$Date_Time<-mdy_hms(Water_Meta$Date_Time, quiet=FALSE, tz="America/Los_Angeles", truncated=0)

Water_Meta <- Water_Meta %>%
  group_by(Month, Pool, DayNight) %>%
  arrange(Timepoint, .by_group= TRUE) %>%
  filter(Timepoint == 1 | Timepoint==3) %>%
  mutate(TADeltaTime = CorrectedTA - lag(CorrectedTA, default = first(CorrectedTA)),
         DeltaTime = (difftime(Date_Time,lag(Date_Time,default = first(Date_Time)))/3600),
         DeltaTime = ifelse(DeltaTime < 0, DeltaTime + 24, DeltaTime), #if Delta Time is less than 0 then +24 hrs
         #converted to account from time went from 23/24 to 0:00 and added 24 hrs %>%
         DeltaNN = CorrectedNN - lag(CorrectedNN, default = first(CorrectedNN)),
         DeltaNH4 = NH4 - lag(NH4, default = first (NH4)),
         DeltaPO = Phosphate - lag(Phosphate, default =first(Phosphate)),
         DeltapH = HannapH -lag(HannapH, default = first (HannapH))) %>%
  filter(TADeltaTime !=0)

#Nutrient Correct TA
Water_Meta$DeltaTA_N_Norm<-Water_Meta$TADeltaTime - (Water_Meta$DeltaNN) - (2*Water_Meta$DeltaPO) + (Water_Meta$DeltaNH4)

Water_Meta$DeltaTA_N_Norm<- -1 * Water_Meta$DeltaTA_N_Norm #to change to positive calcification and negative dissolution

Water_Meta$DeltaTime<-as.numeric(Water_Meta$DeltaTime)

#NEC CALCULATION
#NEC delta TA/2 * seawater density * (volume/ surface area) / time  Divided by 1000 so mmols m2 hr 
Water_Meta$NEC.mmol.m2.hr<- ((Water_Meta$DeltaTA_N_Norm)/2) * (1023) * (Water_Meta$DeltaVolume/Water_Meta$SA) * (1/Water_Meta$DeltaTime) * (1/1000)

plot(NEC.mmol.m2.hr~Pool, data=Water_Meta)

####################--------------------------------------------------------------
#MISSING TIMEPOINTS
####################--------------------------------------------------------------

####################--------------------------------------------------------------
#NEC Calculations between T1 and T2 - Missing T3
####################--------------------------------------------------------------
Miss_T3<-filter(Water_Incomplete, MissingT == "T3")
Miss_T3<- Miss_T3 %>% filter(!is.na(CorrectedTA))

Miss_T3$Date_Time <- base::paste(Miss_T3$Date, Miss_T3$Time.water.collected)
Miss_T3$Date_Time<-mdy_hm(Miss_T3$Date_Time, quiet=FALSE, tz="America/Los_Angeles", truncated=0)

Miss_T3 <- Miss_T3 %>%
  group_by(Month, Pool, DayNight) %>%
  arrange(Timepoint, .by_group= TRUE) %>%
  filter(Timepoint == 1 | Timepoint==2) %>%
  mutate(TADeltaTime = CorrectedTA - lag(CorrectedTA, default = first(CorrectedTA)),
         DeltaTime = (difftime(Date_Time,lag(Date_Time,default = first(Date_Time)))/3600),
         DeltaTime = ifelse(DeltaTime < 0 , DeltaTime + 24, DeltaTime), #if Delta Time is less than 0 then +24 hrs
         #converted to account from time went from 23/24 to 0:00 and added 24 hrs %>%
         DeltaNN = CorrectedNN - lag(CorrectedNN, default = first(CorrectedNN)),
         DeltaNH4 = NH4 - lag(NH4, default = first (NH4)),
         DeltaPO = Phosphate - lag(Phosphate, default =first(Phosphate)),
         DeltapH = HannapH -lag(HannapH, default = first (HannapH))) %>%
  filter(TADeltaTime !=0)

#Nutrient Correct TA
Miss_T3$DeltaTA_N_Norm<-Miss_T3$TADeltaTime - (Miss_T3$DeltaNN) - (2*Miss_T3$DeltaPO) + (Miss_T3$DeltaNH4)

Miss_T3$DeltaTA_N_Norm<- -1 * Miss_T3$DeltaTA_N_Norm #to change to positive calcification and negative dissolution

Miss_T3$DeltaTime<-as.numeric(Miss_T3$DeltaTime)

#NEC CALCULATION
#NEC delta TA/2 * seawater density * (volume/ surface area) / time  Divided by 1000 so mmols m2 hr 
Miss_T3$NEC.mmol.m2.hr<- ((Miss_T3$DeltaTA_N_Norm)/2) * (1023) * (Miss_T3$DeltaVolume/Miss_T3$SA) * (1/Miss_T3$DeltaTime) * (1/1000)

plot(NEC.mmol.m2.hr~Pool, data=Miss_T3)

####################--------------------------------------------------------------
#NEC Calculations between T1 and T3 - Missing T2
####################--------------------------------------------------------------
Miss_T2<-filter(Water_Incomplete, MissingT == "T2")
Miss_T2<- Miss_T2 %>% filter(!is.na(CorrectedTA))

Miss_T2$Date_Time <- base::paste(Miss_T2$Date, Miss_T2$Time.water.collected)
Miss_T2$Date_Time<-mdy_hm(Miss_T2$Date_Time, quiet=FALSE, tz="America/Los_Angeles", truncated=0)

Miss_T2 <- Miss_T2 %>%
  group_by(Month, Pool, DayNight) %>%
  arrange(Timepoint, .by_group= TRUE) %>%
  filter(Timepoint == 1 | Timepoint==3) %>%
  mutate(TADeltaTime = CorrectedTA - lag(CorrectedTA, default = first(CorrectedTA)),
         DeltaTime = (difftime(Date_Time,lag(Date_Time,default = first(Date_Time)))/3600),
         DeltaTime = ifelse(DeltaTime < 0 , DeltaTime + 24, DeltaTime), #if Delta Time is less than 0 then +24 hrs
         #converted to account from time went from 23/24 to 0:00 and added 24 hrs %>%
         DeltaNN = CorrectedNN - lag(CorrectedNN, default = first(CorrectedNN)),
         DeltaNH4 = NH4 - lag(NH4, default = first (NH4)),
         DeltaPO = Phosphate - lag(Phosphate, default =first(Phosphate)),
         DeltapH = HannapH -lag(HannapH, default = first (HannapH))) %>%
  filter(TADeltaTime !=0)

#Nutrient Correct TA
Miss_T2$DeltaTA_N_Norm<-Miss_T2$TADeltaTime - (Miss_T2$DeltaNN) - (2*Miss_T2$DeltaPO) + (Miss_T2$DeltaNH4)

Miss_T2$DeltaTA_N_Norm<- -1 * Miss_T2$DeltaTA_N_Norm #to change to positive calcification and negative dissolution

Miss_T2$DeltaTime<-as.numeric(Miss_T2$DeltaTime)

#NEC CALCULATION
#NEC delta TA/2 * seawater density * (volume/ surface area) / time  Divided by 1000 so mmols m2 hr 
Miss_T2$NEC.mmol.m2.hr<- ((Miss_T2$DeltaTA_N_Norm)/2) * (1023) * (Miss_T2$DeltaVolume/Miss_T2$SA) * (1/Miss_T2$DeltaTime) * (1/1000)

plot(NEC.mmol.m2.hr~Pool, data=Miss_T2)


####################--------------------------------------------------------------
#NEC Calculations between T2 and T3 - Missing T1
####################--------------------------------------------------------------
Miss_T1<-filter(Water_Incomplete, MissingT == "T1")
Miss_T1<- Miss_T1 %>% filter(!is.na(CorrectedTA))

Miss_T1$Date_Time <- base::paste(Miss_T1$Date, Miss_T1$Time.water.collected)
Miss_T1$Date_Time<-mdy_hm(Miss_T1$Date_Time, quiet=FALSE, tz="America/Los_Angeles", truncated=0)

Miss_T1 <- Miss_T1 %>%
  group_by(Month, Pool, DayNight) %>%
  arrange(Timepoint, .by_group= TRUE) %>%
  filter(Timepoint == 2 | Timepoint==3) %>%
  mutate(TADeltaTime = CorrectedTA - lag(CorrectedTA, default = first(CorrectedTA)),
         DeltaTime = (difftime(Date_Time,lag(Date_Time,default = first(Date_Time)))/3600),
         DeltaTime = ifelse(DeltaTime < 0 , DeltaTime + 24, DeltaTime), #if Delta Time is less than 0 then +24 hrs
         #converted to account from time went from 23/24 to 0:00 and added 24 hrs %>%
         DeltaNN = CorrectedNN - lag(CorrectedNN, default = first(CorrectedNN)),
         DeltaNH4 = NH4 - lag(NH4, default = first (NH4)),
         DeltaPO = Phosphate - lag(Phosphate, default =first(Phosphate)),
         DeltapH = HannapH -lag(HannapH, default = first (HannapH))) %>%
  filter(TADeltaTime !=0)

#Nutrient Correct TA
Miss_T1$DeltaTA_N_Norm<-Miss_T1$TADeltaTime - (Miss_T1$DeltaNN) - (2*Miss_T1$DeltaPO) + (Miss_T1$DeltaNH4)

Miss_T1$DeltaTA_N_Norm<- -1 * Miss_T1$DeltaTA_N_Norm #to change to positive calcification and negative dissolution

Miss_T1$DeltaTime<-as.numeric(Miss_T1$DeltaTime)

#NEC CALCULATION
#NEC delta TA/2 * seawater density * (volume/ surface area) / time  Divided by 1000 so mmols m2 hr 
Miss_T1$NEC.mmol.m2.hr<- ((Miss_T1$DeltaTA_N_Norm)/2) * (1023) * (Miss_T1$DeltaVolume/Miss_T1$SA) * (1/Miss_T1$DeltaTime) * (1/1000)

plot(NEC.mmol.m2.hr~Pool, data=Miss_T1)



####################--------------------------------------------------------------
#MERGE ALL NEC VALUES BACK TOGETHER
####################--------------------------------------------------------------
Water_Complete<-rbind(Miss_T1,Miss_T2,Miss_T3,Water_Meta)
write.csv(Water_Complete, file="NECWaterMeta_ALLRUNS-50925_Mussels.csv")



####################--------------------------------------------------------------
#CALCULATE DIC, pCO2, Aragonite, and Calcite
####################--------------------------------------------------------------
setwd("/Users/racinerangel/Desktop/Chapter 3") 
pH_Meta<- read.csv("NECWaterMeta_ALLRUNS-50925_Mussels.csv")


Day<-filter(pH_Meta, DayNight == "Day" )
Night<-filter(pH_Meta, DayNight == "Night")


####################--------------------------------------------------------------
#DayTime
####################--------------------------------------------------------------

DayPoolCO2<-carb(flag=8, Day$HannapH, Day$CorrectedTA/1000000, S=Day$Salinity, T=Day$Temp, Patm=1, P=0, 
                 Pt=Day$Phosphate/1000000, Sit=0, k1k2="x", kf="x", ks="d", pHscale="T", b="u74", gas="potential")
#TA is divided by 1000 because all calculations are in mol/kg in the seacarb package

# calculate error propagation
Dayer<-errors(flag=8, Day$HannapH, Day$CorrectedTA/1000000, 
              S=Day$Salinity,  T=Day$Temp, Patm=1, P=0, 
              Pt=Day$Phosphate/1000000, Sit=0, evar1 = 0.01, evar2 = 5e-6) 

#average error for DIC based on pH and TA
mean(Dayer$DIC*1000000)
#8.740997
sd(Dayer$DIC*1000000)/sqrt(nrow(Dayer))
#0.3745558


#convert CO2, HCO3, CO3, DIC, and Alk back to micromol for easier interpretation
DayPoolCO2[,c("CO2","HCO3","CO3","DIC","ALK")]<-DayPoolCO2[,c("CO2","HCO3","CO3","DIC","ALK")]*1000000

#combine all the data
DayCarbChem<-cbind(Day,DayPoolCO2[-c(1:5,10:13)])


write.csv(DayCarbChem, file="NECDayCarbChem_Mussel.csv")

####################--------------------------------------------------------------
#Nighttime
####################--------------------------------------------------------------

#Night Pool DIC
NightPoolCO2<-carb(flag=8, Night$HannapH, Night$CorrectedTA/1000000, S=Night$Salinity, T=Night$Temp, Patm=1, P=0, 
                   Pt=Night$Phosphate/1000000, Sit=0, k1k2="x", kf="x", ks="d", pHscale="T", b="u74", gas="potential")

# calculate error propagation
Nighter<-errors(flag=8, Night$HannapH, Night$CorrectedTA/1000000, 
                S=Night$Salinity,  T=Night$Temp, Patm=1, P=0, 
                Pt=Night$Phosphate/1000000, Sit=0, evar1 = 0.01, evar2 = 5e-6) 


#average error for DIC based on pH and TA
mean(Nighter$DIC*1000000)
# 8.214762
sd(Nighter$DIC*1000000)/sqrt(nrow(Nighter))
#0.4060273

#convert CO2, HCO3, CO3, DIC, and Alk back to micromol for easier interpretation
NightPoolCO2[,c("CO2","HCO3","CO3","DIC","ALK")]<-NightPoolCO2[,c("CO2","HCO3","CO3","DIC","ALK")]*1000000

NightCarbChem<-cbind(Night,NightPoolCO2[-c(1:5,10:13)])

write.csv(NightCarbChem, file="NECNightCarbChem_Mussel.csv")


####################--------------------------------------------------------------
#pH and Temp differences over time
####################--------------------------------------------------------------
Water_Meta<-read.csv("NECWaterMeta_Mussel.csv")

#Order treatments and Months
Water_Meta$Treatment<-factor(Water_Meta$Treatment, levels = c("Unmanipulated", "CO2","Warming", "Warming + CO2"), labels=c("Unmanipulated", "CO2 Added","Warmed", "CO2 + Warmed"))

Water_Meta$Month<-factor(Water_Meta$Month, levels = c("March", "May", "June", "July", "August", "September"), labels = c("March","May", "June", "July", "Aug.", "Sept."))


Day<-filter(Water_Meta, DayNight == "Day" ) #N=83
Night<-filter(Water_Meta, DayNight == "Night") #N=83

####################--------------------------------------------------------------
#Tide pool  for summary table S2 and S3
####################--------------------------------------------------------------
#Checking TA time in bottle across treatments and months

PhDay<- Day %>%
  group_by(Month, Treatment) %>%
  summarize(mean = round(mean(HannapH), 2),
            sd = round(sd(HannapH), 2),
            n=n())


PhNight<- Night %>%
  group_by(Month, Treatment) %>%
  summarize(mean = round(mean(HannapH), 2),
            sd = round(sd(HannapH), 2),
            n=n())

####################--------------------------------------------------------------
#DO - Dissolved Oxygen
####################--------------------------------------------------------------
DODay<- Day %>%
  group_by(Month, Treatment) %>%
  summarize(mean = round(mean(DO), 2),
            sd = round(sd(DO), 2),
            n=n())

DONight<- Night %>%
  group_by(Month, Treatment) %>%
  summarize(mean = round(mean(DO), 2),
            sd = round(sd(DO), 2),
            n=n())

####################--------------------------------------------------------------
#Salinity
####################--------------------------------------------------------------
SalDay<- Day %>%
  group_by(Month, Treatment) %>%
  summarize(mean = round(mean(Salinity), 2),
            sd = round(sd(Salinity), 2),
            n=n())

SalNight<- Night %>%
  group_by(Month, Treatment) %>%
  summarize(mean = round(mean(Salinity), 2),
            sd = round(sd(Salinity), 2),
            n=n())

####################--------------------------------------------------------------
#Temp at time of collection from YSI (same as Salinity and DO)
####################--------------------------------------------------------------
TDay<- Day %>%
  group_by(Month, Treatment) %>%
  summarize(mean = round(mean(Temp), 2),
            sd = round(sd(Temp), 2),
            n=n())

TNight<- Night %>%
  group_by(Month, Treatment) %>%
  summarize(mean = round(mean(Temp), 2),
            sd = round(sd(Temp), 2),
            n=n())


####################--------------------------------------------------------------
#Aragonite and Calcite
####################--------------------------------------------------------------
CalDay<- Day %>%
  group_by(Month, Treatment) %>%
  summarize(mean = round(mean(OmegaCalcite), 2 ),
            sd = round(sd(OmegaCalcite), 2),
            n=n())

CalNight<- Night %>%
  group_by(Month, Treatment) %>%
  summarize(mean = round(mean(Calcite), 2),
            sd = round(sd(Calcite), 2),
            n=n())


ArgDay<- Day %>%
  group_by(Month, Treatment) %>%
  summarize(mean = round(mean(Aragonite), 2),
            sd = round(sd(Aragonite), 2),
            n=n())

ArgNight<- Night %>%
  group_by(Month, Treatment) %>%
  summarize(mean = round(mean(Aragonite), 2),
            sd = round(sd(Aragonite), 2), 
            n=n())

####################--------------------------------------------------------------
#Total Alkalinity
####################--------------------------------------------------------------
TADay<- Day %>%
  group_by(Month, Treatment) %>%
  summarize(mean = round( mean(CorrectedTA), 0),
            sd = round(sd(CorrectedTA), 0),
            n=n())

TANight<- Night %>%
  group_by(Month, Treatment) %>%
  summarize(mean = round(mean(CorrectedTA), 0),
            sd = round(sd(CorrectedTA), 0),
            n=n())

####################--------------------------------------------------------------
#DIC
####################--------------------------------------------------------------

DayDIC<- Day %>%
  group_by(Month, Treatment) %>%
  summarize(mean = round(mean(DIC), 0),
            sd = round(sd(DIC), 0),
            n=n())

NightDIC<- Night %>%
  group_by(Month, Treatment) %>%
  summarize(mean = round(mean(DIC), 0),
            sd = round(sd(DIC), 0),
            n=n())


####################--------------------------------------------------------------
#PCO2
####################--------------------------------------------------------------
DaypCO2<- Day %>%
  group_by(Month, Treatment) %>%
  summarize(mean = round(mean(pCO2), 0),
            sd = round(sd(pCO2), 0),
            n=n())

NightpCO2<- Night %>%
  group_by(Month, Treatment) %>%
  summarize(mean = round(mean(pCO2), 0),
            sd = round(sd(pCO2), 0),
            n=n())


####################--------------------------------------------------------------
#NEC
####################--------------------------------------------------------------

DayNEC<- Day %>%
  group_by(Month, Treatment) %>%
  summarize(mean = round(mean(NEC.mmol.m2.hr), 2),
            sd = round(sd(NEC.mmol.m2.hr), 2),
            n=n())


NightNEC<- Night %>%
  group_by(Month, Treatment) %>%
  summarize(mean = round(mean(NEC.mmol.m2.hr), 2),
            sd = round(sd(NEC.mmol.m2.hr), 2),
            n=n())






####################--------------------------------------------------------------
#pH Data Analysis | N=14 Pools | Mussels Only
####################--------------------------------------------------------------
WaterMeta<- read.csv("MusselWater_Complete.csv") #Water parameters across all months

WaterMeta$Month<-factor(WaterMeta$Month, levels = c("March", "May", "June", "July", "August", "September"))

pH.March<-filter(WaterMeta, Month == "March")
pH.May<-filter(WaterMeta, Month == "May")
pH.June<-filter(WaterMeta, Month == "June")
pH.July<-filter(WaterMeta, Month =="July")
pH.Aug<-filter(WaterMeta, Month == "August")
pH.Sept<-filter(WaterMeta, Month =="September")



#Check initial distribution
hist(WaterMeta$HannapH)

#Full pH Model
type3 <- list(CO2 = contr.sum, Heat = contr.sum, DayNight = contr.sum, Month = contr.sum)
M.pH<-lmer(HannapH~CO2+Heat+DayNight+Heat*CO2+Heat*DayNight+CO2*DayNight+Month+(1|Pool), contrasts=type3, data=WaterMeta)

#check residuals
summary(M.pH)
plot(resid(M.pH))
qqnorm(resid(M.pH))
shapiro.test(resid(M.pH)) #Normal W = 0.9917, p-value = 0.4527
Anova(M.pH, test="F", type=3)

check_model(M.pH) #residuals look good

M.pH.post<- emmeans(M.pH, ~Month)

pH.con=contrast(M.pH.post, method='pairwise', by=NULL)
summary(pH.con, adjust="tukey")

####################--------------------------------------------------------------
#GLM with March
####################--------------------------------------------------------------
type3 <- list(CO2 = contr.sum, Heat = contr.sum, DayNight = contr.sum)
M.pH.March<-glm(HannapH~CO2+Heat+DayNight+Heat*CO2+Heat*DayNight+CO2*DayNight, contrasts = type3, data=pH.March)

summary(M.pH.March)
check_model(M.pH.March) #Residuals fit
hist(resid(M.pH.March))
shapiro.test(resid(M.pH.March))

Anova(M.pH.March, test="F", type=3)

M.phMarch.post<- emmeans(M.pH.March, ~CO2*Heat|DayNight)

March.pH=contrast(M.phMarch.post, method='pairwise', by=NULL)
summary(March.pH)

####################--------------------------------------------------------------
#GLM for May
####################--------------------------------------------------------------
type3 <- list(CO2 = contr.sum, Heat = contr.sum, DayNight = contr.sum)
M.pH.May<-glm(HannapH~CO2+Heat+DayNight+Heat*CO2+Heat*DayNight+CO2*DayNight, contrasts = type3, data=pH.May)

summary(M.pH.May)
check_model(M.pH.May) #Residuals fit
hist(resid(M.pH.May))
shapiro.test(resid(M.pH.May))
Anova(M.pH.May, test="F", type=3)


####################--------------------------------------------------------------
#GLM for June
####################--------------------------------------------------------------
type3 <- list(CO2 = contr.sum, Heat = contr.sum, DayNight = contr.sum)
M.pH.June<-glm(HannapH~CO2+Heat+DayNight+Heat*CO2+Heat*DayNight+CO2*DayNight, contrasts = type3, data=pH.June)

summary(M.pH.June)
check_model(M.pH.June) #Residuals fit mostly
hist(resid(M.pH.June))
shapiro.test(resid(M.pH.June))
Anova(M.pH.June, test="F", type=3)


M.pH.June.post<- emmeans(M.pH.June, ~CO2*Heat|DayNight)

June.pH=contrast(M.pH.June.post, method='pairwise', by=NULL)
summary(June.pH)


####################--------------------------------------------------------------
#GLM for July
####################--------------------------------------------------------------
type3 <- list(CO2 = contr.sum, Heat = contr.sum, DayNight = contr.sum)
M.pH.July<-glm(HannapH~CO2+Heat+DayNight+Heat*CO2+Heat*DayNight+CO2*DayNight, contrasts = type3, data=pH.July)

summary(M.pH.July)
check_model(M.pH.July) #Residuals fit
hist(resid(M.pH.July))
shapiro.test(resid(M.pH.July))
Anova(M.pH.July, test="F", type=3)

M.phJuly.post<- emmeans(M.pH.July, ~CO2*Heat|DayNight)

July.pH=contrast(M.phJuly.post, method='pairwise', by=NULL)
summary(July.pH)

####################--------------------------------------------------------------
#GLM for August
####################--------------------------------------------------------------
type3 <- list(CO2 = contr.sum, Heat = contr.sum, DayNight = contr.sum)
M.pH.Aug<-glm(HannapH~CO2+Heat+DayNight+Heat*CO2+Heat*DayNight+CO2*DayNight, contrasts = type3, data=pH.Aug)
summary(M.pH.Aug)

check_model(M.pH.Aug) #Residuals fit
hist(resid(M.pH.Aug))
shapiro.test(resid(M.pH.Aug))
Anova(M.pH.Aug, test="F", type=3)


check_model(M.pH.Aug) #Residuals fit 

M.phAug.post<- emmeans(M.pH.Aug, ~CO2*Heat|DayNight)

Aug.pH=contrast(M.phAug.post, method='pairwise', by=NULL)
summary(Aug.pH)


####################--------------------------------------------------------------
#GLM for September - Gamma
####################--------------------------------------------------------------
type3 <- list(CO2 = contr.sum, Heat = contr.sum, DayNight = contr.sum)
M.pH.Sept<-glm(HannapH~CO2+Heat+DayNight+Heat*CO2+Heat*DayNight+CO2*DayNight, contrasts = type3, family = Gamma(link = "log"),  data=pH.Sept)

summary(M.pH.Sept)
check_model(M.pH.Sept) #Non-Normal Residuals - Gamma used
shapiro.test(resid(M.pH.Sept))
qqnorm(resid(M.pH.Sept))
hist(resid(M.pH.Sept))
plot(M.pH.Sept$fitted.values, resid(M.pH.Sept))


Anova(M.pH.Sept, type=3, test="LR")


####################--------------------------------------------------------------
#Temp Data Analysis
####################--------------------------------------------------------------
TempMeta<- read.csv("MusselWater_Complete.csv")

TempMeta$Month<-factor(TempMeta$Month, levels = c("March", "May", "June", "July", "August", "September"))

TempD<-filter(TempMeta, DayNight == "Day")
TempN<-filter(TempMeta, DayNight == "Night")
TempMan<- TempMeta %>% filter(Month!="March") #Only when treatments on
TempManD<-filter(TempMan, DayNight == "Day") #Only treatments on + Daytime tides

#Each month alone
Temp.March<-filter(TempMeta, Month == "March")
Temp.May<-filter(TempMeta, Month == "May")
Temp.June<-filter(TempMeta, Month == "June")
Temp.July<-filter(TempMeta, Month =="July")
Temp.Aug<-filter(TempMeta, Month == "August")
Temp.Sept<-filter(TempMeta, Month =="September")


####################--------------------------------------------------------------
##Difference between warmed vs unwarmed pools
####################--------------------------------------------------------------
TempD %>%
  group_by(Heat) %>%
  summarize(mean = round(mean(DailyMaxTemp), 2),
            sd = round(sd(DailyMaxTemp), 2))

TempN %>%
  group_by(Heat) %>%
  summarize(mean = round(mean(DailyMaxTemp), 2),
            sd = round(sd(DailyMaxTemp), 2))

TempMan %>%
  group_by(Heat) %>%
  summarize(mean = round(mean(DailyMaxTemp), 2),
            sd = round(sd(DailyMaxTemp), 2))

TempManD %>%
  group_by(Heat) %>%
  summarize(mean = round(mean(DailyMaxTemp), 2),
            sd = round(sd(DailyMaxTemp), 2))


hist(TempMeta$DailyMaxTemp)
shapiro.test(TempMeta$DailyMaxTemp) #not normal p-value = 2.164e-06 gamma

####################--------------------------------------------------------------
#Determining if there are any differences in pool temperature at end of exp. Diff = Sept on vs. Sept Off
####################--------------------------------------------------------------
Temp<-read.csv("PoolDiff_Mussels.csv")
Day<-filter(Temp, DayNight == "Day" )
Night<-filter(Temp, DayNight == "Night")
t.test(Difference ~ Heat, data=Day)
t.test(Difference ~ Heat, data=Night)
t.test(Difference ~ Heat, data=Temp)
#No Sig differences.


####################--------------------------------------------------------------
##Full Temp Model
####################--------------------------------------------------------------
#Full Temp Model
type3 <- list(CO2 = contr.sum, Heat = contr.sum, DayNight = contr.sum, Month = contr.sum)
M.Temp<-lmer(DailyMaxTemp~CO2+Heat+DayNight+Heat*CO2+Heat*DayNight+CO2*DayNight+Month+ (1|Pool), contrasts = type3, data=TempMeta)

summary(M.Temp)
hist(resid(M.Temp))
qqnorm(resid(M.Temp))
check_model(M.Temp)
plot(resid(M.Temp))
shapiro.test(resid(M.Temp)) #Not heavily skewed  - histogram + qqplot looks good.
check_model(M.Temp)
Anova(M.Temp, test="F", type=3)

M.Temp.post<- emmeans(M.Temp, ~Month)

Temp.con=contrast(M.Temp.post, method='pairwise', by=NULL)
summary(Temp.con, adjust="tukey")

boxplot(DailyMaxTemp~Month, data=TempMeta)

####################--------------------------------------------------------------
#GLM for March
####################--------------------------------------------------------------
type3 <- list(CO2 = contr.sum, Heat = contr.sum, DayNight = contr.sum)
M.Temp.March<-glm(DailyMaxTemp~CO2+Heat+DayNight+Heat*CO2+Heat*DayNight+CO2*DayNight, contrasts = type3, data=Temp.March)

summary(M.Temp.March)
plot(resid(M.Temp.March))
hist(resid(M.Temp.March))
check_model(M.Temp.March) #Residuals fit
shapiro.test(resid(M.Temp.March))

Anova(M.Temp.March, test="F", type=3)


M.TempMarch.post<- emmeans(M.Temp.March, ~CO2*Heat|DayNight)

m_tukey=contrast(M.TempMarch.post, method='pairwise', by=NULL)
summary(m_tukey)

####################--------------------------------------------------------------
#GLM for May 
####################--------------------------------------------------------------
type3 <- list(CO2 = contr.sum, Heat = contr.sum, DayNight = contr.sum)
M.Temp.May<-glm(DailyMaxTemp~CO2+Heat+DayNight+Heat*CO2+Heat*DayNight+CO2*DayNight, contrasts = type3, data=Temp.May)

summary(M.Temp.May)
plot(resid(M.Temp.May))
hist(resid(M.Temp.May))
check_model(M.Temp.May) #Residuals fit
shapiro.test(resid(M.Temp.May))
Anova(M.Temp.May, test="F", type=3)


M.Temp.May.post<- emmeans(M.Temp.May, ~CO2*Heat|DayNight)

m_tukey=contrast(M.Temp.May.post, method='pairwise', by=NULL)
summary(m_tukey)


####################--------------------------------------------------------------
#GLM for June 
####################--------------------------------------------------------------
type3 <- list(CO2 = contr.sum, Heat = contr.sum, DayNight = contr.sum)
M.Temp.June<-glm(DailyMaxTemp~CO2+Heat+DayNight+Heat*CO2+Heat*DayNight+CO2*DayNight, contrasts = type3, data=Temp.June)

summary(M.Temp.June)
plot(resid(M.Temp.June))
hist(resid(M.Temp.June))
check_model(M.Temp.June) #Residuals fit
shapiro.test(resid(M.Temp.June))
Anova(M.Temp.June, test="F", type=3)
#DayNight Sig - p<0.001

check_model(M.Temp.June) #Residuals fit

M.Temp.June.post<- emmeans(M.Temp.June, ~CO2*Heat|DayNight)

m_tukey=contrast(M.Temp.June.post, method='pairwise', by=NULL)
summary(m_tukey)


####################--------------------------------------------------------------
#GLM for July
####################--------------------------------------------------------------
type3 <- list(CO2 = contr.sum, Heat = contr.sum, DayNight = contr.sum)
M.Temp.July<-glm(DailyMaxTemp~CO2+Heat+DayNight+Heat*CO2+Heat*DayNight+CO2*DayNight, contrasts = type3, data=Temp.July) 

summary(M.Temp.July)
plot(resid(M.Temp.July))
hist(resid(M.Temp.July))
check_model(M.Temp.July) #Residuals fit
shapiro.test(resid(M.Temp.July))

Anova(M.Temp.July, test="F", type=3)


check_model(M.Temp.July) #Residuals fit 

M.TempJuly.post<- emmeans(M.Temp.July, ~CO2*Heat|DayNight)

m_tukey=contrast(M.TempJuly.post, method='pairwise', by=NULL)
summary(m_tukey)

####################--------------------------------------------------------------
#GLM for August
####################--------------------------------------------------------------
type3 <- list(CO2 = contr.sum, Heat = contr.sum, DayNight = contr.sum)
M.Temp.Aug<-glm(DailyMaxTemp~CO2+Heat+DayNight+Heat*CO2+Heat*DayNight+CO2*DayNight, contrasts = type3,  data=Temp.Aug)

summary(M.Temp.Aug)
plot(resid(M.Temp.Aug))
hist(resid(M.Temp.Aug))
check_model(M.Temp.Aug) #Residuals fit
plot(M.pH.Sept$fitted.values, resid(M.Temp.Aug))
shapiro.test(resid(M.Temp.Aug))

Anova(M.Temp.Aug, test="F", type=3)


M.TempAug.post<- emmeans(M.Temp.Aug, ~CO2*Heat|DayNight)

m_tukey=contrast(M.TempAug.post, method='pairwise', by=NULL)
summary(m_tukey)



####################--------------------------------------------------------------
#GLM for September
####################--------------------------------------------------------------
type3 <- list(CO2 = contr.sum, Heat = contr.sum, DayNight = contr.sum)
M.Temp.Sept<-glm(DailyMaxTemp~CO2+Heat+DayNight+Heat*CO2+Heat*DayNight+CO2*DayNight, contrasts= type3, data=Temp.Sept)

summary(M.Temp.Sept)
plot(resid(M.Temp.Sept))
hist(resid(M.Temp.Sept))
check_model(M.Temp.Sept) #Residuals fit
shapiro.test(resid(M.Temp.Sept))

Anova(M.Temp.Sept, test="F", type=3)
#DayNight p<0.001
check_model(M.Temp.Sept) #Residuals fit 

M.TempSept.post<- emmeans(M.Temp.Sept, ~CO2*Heat|DayNight)

m_tukey=contrast(M.TempSept.post, method='pairwise', by=NULL)
summary(m_tukey)


type3 <- list(CO2 = contr.sum, Heat = contr.sum, DayNight = contr.sum)
M.Temp.Sept<-glm(DailyMaxTemp~CO2+Heat+DayNight+Heat*CO2+Heat*DayNight+CO2*DayNight, contrasts = type3,  data=Temp.Sept)

summary(M.Temp.Sept)
plot(resid(M.Temp.Sept))
plot(M.pH.Sept$fitted.values, resid(M.Temp.Sept))
hist(resid(M.Temp.Sept))
check_model(M.Temp.Sept) #Residuals fit
shapiro.test(resid(M.Temp.Sept))

Anova(M.Temp.Sept, test="F", type=3)


M.TempSept.post<- emmeans(M.Temp.Sept, ~CO2*Heat|DayNight)

m_tukey=contrast(M.TempSept.post, method='pairwise', by=NULL)
summary(m_tukey)

####################--------------------------------------------------------------
#Data Analysis - Models | NEC ~ pH + Temp + Month + DayNight
####################--------------------------------------------------------------
setwd("/Users/racinerangel/Desktop/Chapter 3/Manuscript Files")

WaterMeta<- read.csv("MusselWater_Complete.csv") #Water parameters across all months

#Structure month for easier interpretation of model output
WaterMeta$Month<-factor(WaterMeta$Month, levels = c("March", "May", "June", "July", "August", "September"))

#Transform NEC Data to aid in normality of residuals in models
WaterMeta$asinh_NEC <- asinh(WaterMeta$NEC.mmol.m2.hr)

WaterMetaDay <-filter(WaterMeta, DayNight == "Day") #All months day
WaterMetaDayMarch <-filter(WaterMetaDay, Month == "March") #March day only
WaterMetaPost <- WaterMeta %>% filter(Month!="March") #Post manipulations day

WaterMetaNight <-filter(WaterMeta, DayNight == "Night") #All months night
WaterMetaNightMarch <-filter(WaterMetaNight, Month == "March") #March night only
WaterMetaNightPost <- WaterMetaNight %>% filter(Month!="March") #Post manipulations night

#Each month alone
NEC.March<-filter(WaterMeta, Month == "March")
NEC.May<-filter(WaterMeta, Month == "May")
NEC.June<-filter(WaterMeta, Month == "June")
NEC.July<-filter(WaterMeta, Month =="July")
NEC.Aug<-filter(WaterMeta, Month == "August")
NEC.Sept<-filter(WaterMeta, Month =="September")


####################--------------------------------------------------------------
###NEC ~ pH + DayNight + Month | Full Model
####################--------------------------------------------------------------
#Removing Temperature to aid in issues with collinearity between temp and month

type3 <- list(Month = contr.sum, DayNight = contr.sum)

M1.NEC<- lmer(asinh_NEC~HannapH+DayNight+Month+Volume+(1|Pool), contrasts=type3, data=WaterMeta)

summary(M1.NEC)
plot(resid(M1.NEC))
hist(resid(M1.NEC))
qqnorm(resid(M1.NEC))
check_model(M1.NEC) #Residuals fit overall with NEC transformation
shapiro.test(resid(M1.NEC))

Anova(M1.NEC,test="F", type=3)

#Posthoc
M1.NEC.post<- emmeans(M1.NEC, ~Month)

NNEC=contrast(M1.NEC.post, method='pairwise', by=NULL)
C<-summary(NNEC, adjust="tukey")

plot(M1.NEC.post)
cld(M1.NEC.post, adjust = "tukey")

M1.NEC.post.df <- as.data.frame(M1.NEC.post)


# Back-transform emmeans and confidence limits
M1.NEC.post.transformed <- M1.NEC.post.df %>%
  mutate(
    NEC_emmean = sinh(emmean),
    NEC_lower.CL = sinh(lower.CL),
    NEC_upper.CL = sinh(upper.CL)
  )

#Plotting to see across months for NEC that is back-transformed
ggplot(M1.NEC.post.transformed, aes(x = Month, y = NEC_emmean)) +
  geom_point() +
  geom_errorbar(aes(ymin = NEC_lower.CL, ymax = NEC_upper.CL), width = 0.2, color = "blue", alpha = 0.5) +
  labs(x = "Month", y = "Estimated NEC (mmol m⁻² hr⁻¹)", title = "Estimated NEC by Month (Back-transformed)") +
  theme_minimal()




#Checking data plots
plot(asinh_NEC~HannapH, data=WaterMeta)
plot(asinh_NEC~DailyMaxTemp, data=WaterMeta)
boxplot(asinh_NEC~DayNight, data=WaterMeta)
boxplot(NEC.mmol.m2.hr~Month, data=WaterMetaDay)

library(ggplot2)

ggplot(WaterMeta, aes(x = Month, y = NEC.mmol.m2.hr, fill = DayNight)) +
  geom_boxplot(position = position_dodge(0.8)) +
  labs(y = "NEC (mmol m⁻² hr⁻¹)", x = "Month", fill = "Time of Day") +
  theme_minimal()


####################--------------------------------------------------------------
### Without March | NEC ~ pH + DayNight + Month | Full Model
####################--------------------------------------------------------------
plot(HannapH~DailyMaxTemp, data=WaterMetaDayPost)

M1.NEC.post<- glm(asinh_NEC~HannapH+Month+DayNight+Volume, contrasts=type3, data=WaterMetaPost)

summary(M1.NEC.post)
plot(resid(M1.NEC.post))
hist(resid(M1.NEC.post))
qqnorm(resid(M1.NEC.post))
check_model(M1.NEC.post) #Residuals fit overall with NEC transformation
shapiro.test(resid(M1.NEC.post)) #Few outliers (high variability between pools but are biological relevant and keeping them in)

Anova(M1.NEC.post, test="F", type=3)

####################--------------------------------------------------------------
#NEC Models by Month
####################--------------------------------------------------------------

####################--------------------------------------------------------------
#GLM for March - NEC
####################--------------------------------------------------------------
type3 <- list(DayNight = contr.sum)

M.NEC.March<-glm(asinh_NEC~HannapH+DailyMaxTemp+DayNight+Volume, contrasts = type3, data=NEC.March)

summary(M.NEC.March)
check_model(M.NEC.March)

qqnorm(resid(M.NEC.March))
plot(resid(M.NEC.March))
shapiro.test(resid(M.NEC.March))
hist(resid(M.NEC.March))
confint(M.NEC.March)

Anova(M.NEC.March, test="F", type=3)

####################--------------------------------------------------------------
#GLM for May - NEC
####################--------------------------------------------------------------

type3 <- list(DayNight = contr.sum)

M.NEC.May<-glm(asinh_NEC~HannapH+DailyMaxTemp+DayNight+Volume, contrasts = type3, data=NEC.May)

summary(M.NEC.May)
check_model(M.NEC.May)
qqnorm(resid(M.NEC.May))
plot(resid(M.NEC.May))
shapiro.test(resid(M.NEC.May))
hist(resid(M.NEC.May))
confint(M.NEC.May)

Anova(M.NEC.May, test="F", type=3)

plot(asinh_NEC~HannapH, data=NEC.May) #checking data 

####################--------------------------------------------------------------
#GLM for June - NEC 
####################--------------------------------------------------------------
type3 <- list(DayNight = contr.sum)

M.NEC.June<-glm(asinh_NEC~HannapH+DailyMaxTemp+DayNight+Volume, contrasts = type3, data=NEC.June)

summary(M.NEC.June)
check_model(M.NEC.June)
qqnorm(resid(M.NEC.June))
plot(resid(M.NEC.June))
shapiro.test(resid(M.NEC.June))
hist(resid(M.NEC.June))
confint(M.NEC.June)

Anova(M.NEC.June, test="F", type=3)

plot(asinh_NEC~HannapH, data=NEC.June) #checking data 

####################--------------------------------------------------------------
#GLM for July - NEC 
####################--------------------------------------------------------------
type3 <- list(DayNight = contr.sum)

M.NEC.July<-glm(asinh_NEC~HannapH+DailyMaxTemp+DayNight+Volume, contrasts=type3, data=NEC.July)

summary(M.NEC.July)
check_model(M.NEC.July)
qqnorm(resid(M.NEC.July))
plot(resid(M.NEC.July))
shapiro.test(resid(M.NEC.July))
hist(resid(M.NEC.July))
confint(M.NEC.July)

Anova(M.NEC.July, test="F", type=3)


####################--------------------------------------------------------------
#GLM for August - NEC 
####################--------------------------------------------------------------
type3 <- list(DayNight = contr.sum)

M.NEC.August<-glm(asinh_NEC~HannapH+DailyMaxTemp+DayNight+Volume, contrasts = type3, data=NEC.Aug)

summary(M.NEC.August)
check_model(M.NEC.August)
qqnorm(resid(M.NEC.August))
plot(resid(M.NEC.August))
shapiro.test(resid(M.NEC.August))
hist(resid(M.NEC.August))
confint(M.NEC.August)

Anova(M.NEC.August, test="F", type=3)



####################--------------------------------------------------------------
#GLM for September - NEC
####################--------------------------------------------------------------
type3 <- list(DayNight = contr.sum)

M.NEC.September<-glm(asinh_NEC~HannapH+DailyMaxTemp+DayNight+Volume, contrasts = type3, data=NEC.Sept)

summary(M.NEC.September)
check_model(M.NEC.September)
qqnorm(resid(M.NEC.September))
plot(resid(M.NEC.September))
shapiro.test(resid(M.NEC.September))
hist(resid(M.NEC.September))
confint(M.NEC.September)

plot(asinh_NEC~HannapH, data=NEC.Sept)

Anova(M.NEC.September, test="F", type=3)


####################--------------------------------------------------------------
#Mussel Abundance
####################--------------------------------------------------------------
AbunMeta<- read.csv("MusselAbundance_Complete.csv") 
AbDay<-filter(AbunMeta, DayNight == "Day")
AbNight<-filter(AbunMeta, DayNight == "Night")

#Square root to aid in normalizing residuals
AbDay$SQPercent <- sqrt(AbDay$Percent)
AbNight$SQPercent <- sqrt(AbNight$Percent)

####################--------------------------------------------------------------
# Mussel Abundance (Percent Cover) ~ pH + Month | Full Model Daytime pH
####################--------------------------------------------------------------
type3 <- list(Month = contr.sum)

M.AB.D<-lmer(SQPercent~HannapH+Month+Volume+(1|Pool), contrasts=type3, data=AbDay)

summary(M.AB.D)
check_model(M.AB.D)
qqnorm(resid(M.AB.D))
plot(resid(M.AB.D))
shapiro.test(resid(M.AB.D))
hist(resid(M.AB.D))

Anova(M.AB.D, test="F", type=3)

####################--------------------------------------------------------------
#Mussel Abundance (Percent Cover) ~ pH + Month + Volume | Full Model Nighttime pH
####################--------------------------------------------------------------
type3 <- list(Month = contr.sum)

M.AB.N<-lmer(SQPercent~HannapH+Month+Volume+(1|Pool), contrasts=type3, data=AbNight)

summary(M.AB.N)
check_model(M.AB.N)
qqnorm(resid(M.AB.N))
plot(resid(M.AB.N))
shapiro.test(resid(M.AB.N))
hist(resid(M.AB.N))

Anova(M.ABN, test="F", type=3)

####################--------------------------------------------------------------
#Mussel Abundance (Percent Cover) Per Month DayTime pH and Temperature
####################--------------------------------------------------------------

#Each month alone for daytime pH and temperature
Ab.MarchD<-filter(AbDay, Month == "March")
Ab.MayD<-filter(AbDay, Month == "May")
Ab.JuneD<-filter(AbDay, Month == "June")
Ab.JulyD<-filter(AbDay, Month =="July")
Ab.AugD<-filter(AbDay, Month == "August")
Ab.SeptD<-filter(AbDay, Month =="September")

####################--------------------------------------------------------------
#Mussel Abundance (Percent Cover) for March
####################--------------------------------------------------------------
M.AB.March.D<-glm(SQPercent~HannapH+DailyMaxTemp+Volume, data=Ab.MarchD)

summary(M.AB.March.D)
check_model(M.AB.March.D)
qqnorm(resid(M.AB.March.D))
plot(resid(M.AB.March.D))
shapiro.test(resid(M.AB.March.D))
hist(resid(M.AB.March.D))

Anova(M.AB.March.D, test="F", type=3)

plot(SQPercent~HannapH, data=Ab.March)


####################--------------------------------------------------------------
#Mussel Abundance (Percent Cover) for May
####################--------------------------------------------------------------

M.AB.May.D<-glm(SQPercent~HannapH+DailyMaxTemp+Volume, data=Ab.MayD)

summary(M.AB.May.D)
check_model(M.AB.May.D)
qqnorm(resid(M.AB.May.D))
plot(resid(M.AB.May.D))
shapiro.test(resid(M.AB.May.D))
hist(resid(M.AB.May.D))

Anova(M.AB.May.D, test="F", type=3)


####################--------------------------------------------------------------
#Mussel Abundance (Percent Cover) for June
####################--------------------------------------------------------------

M.AB.June.D<-glm(SQPercent~HannapH+DailyMaxTemp+Volume, data=Ab.JuneD)

summary(M.AB.June.D)
check_model(M.AB.June.D)
qqnorm(resid(M.AB.June.D))
plot(resid(M.AB.June.D))
shapiro.test(resid(M.AB.June.D))
hist(resid(M.AB.June.D))

Anova(M.AB.June.D, test="F", type=3)

plot(Percent~Volume, data=Ab.June)

####################--------------------------------------------------------------
#Mussel Abundance (Percent Cover) for July
####################--------------------------------------------------------------

M.AB.July.D<-glm(SQPercent~HannapH+DailyMaxTemp+Volume, data=Ab.JulyD)

summary(M.AB.July.D)
check_model(M.AB.July.D)

qqnorm(resid(M.AB.July.D))
plot(resid(M.AB.July.D))
shapiro.test(resid(M.AB.July.D))
hist(resid(M.AB.July.D))

Anova(M.AB.July.D, test="F", type=3)


####################--------------------------------------------------------------
#Mussel Abundance (Percent Cover) for August
####################--------------------------------------------------------------

M.AB.Aug.D<-glm(SQPercent~HannapH+DailyMaxTemp+Volume, data=Ab.AugD)
summary(M.AB.Aug.D)

check_model(M.AB.Aug.D)

qqnorm(resid(M.AB.Aug.D))
plot(resid(M.AB.Aug.D))
shapiro.test(resid(M.AB.Aug.D))
hist(resid(M.AB.Aug.D))

Anova(M.AB.Aug.D, test="F", type=3)

####################--------------------------------------------------------------
#Mussel Abundance (Percent Cover) for September
####################--------------------------------------------------------------

M.AB.Sept.D<-glm(SQPercent~HannapH+DailyMaxTemp+Volume, data=Ab.SeptD)

summary(M.AB.Sept.D)
check_model(M.AB.Sept.D)
qqnorm(resid(M.AB.Sept.D))
plot(resid(M.AB.Sept.D))
shapiro.test(resid(M.AB.Sept.D))
hist(resid(M.AB.Sept.D))

Anova(M.Ab.Sept, test="F", type=3)

plot(SQPercent~HannapH, data=Ab.Sept)


####################--------------------------------------------------------------
#Mussel Abundance (Percent Cover) Per Month Nighttime pH and Temperature
####################--------------------------------------------------------------

#Each month alone for daytime pH and temperature
Ab.MarchN<-filter(AbNight, Month == "March")
Ab.MayN<-filter(AbNight, Month == "May")
Ab.JuneN<-filter(AbNight, Month == "June")
Ab.JulyN<-filter(AbNight, Month =="July")
Ab.AugN<-filter(AbNight, Month == "August")
Ab.SeptN<-filter(AbNight, Month =="September")

####################--------------------------------------------------------------
#Mussel Abundance (Percent Cover) for March
####################--------------------------------------------------------------
M.AB.March.N<-glm(SQPercent~HannapH+DailyMaxTemp+Volume, data=Ab.MarchN)

summary(M.AB.March.N)
check_model(M.AB.March.N)
qqnorm(resid(M.AB.March.N))
plot(resid(M.AB.March.N))
shapiro.test(resid(M.AB.March.N))
hist(resid(M.AB.March.N))

Anova(M.AB.March.N, test="F", type=3)

plot(SQPercent~HannapH, data=Ab.March)


####################--------------------------------------------------------------
#Mussel Abundance (Percent Cover) for May
####################--------------------------------------------------------------

M.AB.May.N<-glm(SQPercent~HannapH+DailyMaxTemp+Volume, data=Ab.MayN)

summary(M.AB.May.N)
check_model(M.AB.May.N)
qqnorm(resid(M.AB.May.N))
plot(resid(M.AB.May.N))
shapiro.test(resid(M.AB.May.N))
hist(resid(M.AB.May.N))

Anova(M.AB.May.N, test="F", type=3)


####################--------------------------------------------------------------
#Mussel Abundance (Percent Cover) for June
####################--------------------------------------------------------------

M.AB.June.N<-glm(SQPercent~HannapH+DailyMaxTemp+Volume, data=Ab.JuneN)

summary(M.AB.June.N)
check_model(M.AB.June.N)
qqnorm(resid(M.AB.June.N))
plot(resid(M.AB.June.N))
shapiro.test(resid(M.AB.June.N))
hist(resid(M.AB.June.N))

Anova(M.AB.June.N, test="F", type=3)

plot(SQPercent~Volume, data=Ab.JuneN)

####################--------------------------------------------------------------
#Mussel Abundance (Percent Cover) for July
####################--------------------------------------------------------------

M.AB.July.N<-glm(SQPercent~HannapH+DailyMaxTemp+Volume, data=Ab.JulyN)

summary(M.AB.July.N)
check_model(M.AB.July.N)

qqnorm(resid(M.AB.July.N))
plot(resid(M.AB.July.N))
shapiro.test(resid(M.AB.July.N))
hist(resid(M.AB.July.N))

Anova(M.AB.July.N, test="F", type=3)


####################--------------------------------------------------------------
#Mussel Abundance (Percent Cover) for August
####################--------------------------------------------------------------

M.AB.Aug.N<-glm(SQPercent~HannapH+DailyMaxTemp+Volume, data=Ab.AugN)
summary(M.AB.Aug.N)

check_model(M.AB.Aug.N)

qqnorm(resid(M.AB.Aug.N))
plot(resid(M.AB.Aug.N))
shapiro.test(resid(M.AB.Aug.N))
hist(resid(M.AB.Aug.N))

Anova(M.AB.Aug.N, test="F", type=3)

####################--------------------------------------------------------------
#Mussel Abundance (Percent Cover) for September
####################--------------------------------------------------------------

M.AB.Sept.N<-glm(SQPercent~HannapH+DailyMaxTemp+Volume, data=Ab.SeptN)

summary(M.AB.Sept.N)
check_model(M.AB.Sept.N)
qqnorm(resid(M.AB.Sept.N))
plot(resid(M.AB.Sept.N))
shapiro.test(resid(M.AB.Sept.N))
hist(resid(M.AB.Sept.N))

Anova(M.AB.Sept.N, test="F", type=3)

plot(SQPercent~HannapH, data=Ab.SeptN)


####################--------------------------------------------------------------
#Mass-specific oxygen consumption (MO2) ~ pH + Month + Volume | Full Model 
####################--------------------------------------------------------------
MRMeta<- read.csv("MusselMR_Complete.csv") 
MO2Day<-filter(MRMeta, DayNight == "Day")
MO2Night<-filter(MRMeta, DayNight == "Night")

#Daytime pH
MO2.MarchD<-filter(MO2Day, Month == "March")
MO2.JulyD<-filter(MO2Day, Month == "July")
MO2.SeptD<-filter(MO2Day, Month == "September")

#Nighttime pH
MO2.MarchN<-filter(MO2Night, Month == "March")
MO2.JulyN<-filter(MO2Night, Month == "July")
MO2.SeptN<-filter(MO2Night, Month == "September")


####################--------------------------------------------------------------
#MO2 ~ pH+ Month+ Volume | Full Model Daytime
####################--------------------------------------------------------------
type3 <- list(Month = contr.sum)


M.MRD<-glm(MO2~HannapH+Month+Volume, contrasts=type3, data=MO2Day)
summary(M.MRD)
check_model(M.MRD)


qqnorm(resid(M.MRD))
plot(resid(M.MRD))
shapiro.test(resid(M.MRD))
hist(resid(M.MRD))

Anova(M.MRD, test="F", type=3)

####################--------------------------------------------------------------
#MO2 ~ pH+ Month+ Volume | Full Model Nighttime
####################--------------------------------------------------------------
type3 <- list(Month = contr.sum)


M.MRN<-glm(MO2~HannapH+Month+Volume, contrasts=type3, data=MO2Night)
summary(M.MRN)

check_model(M.MRN)
qqnorm(resid(M.MRN))
plot(resid(M.MRN))
shapiro.test(resid(M.MRN))
hist(resid(M.MRN))

Anova(M.MRN, test="F", type=3)

####################--------------------------------------------------------------
#MO2 for March Daytime - Removing Volume
####################--------------------------------------------------------------

M.MR.March.D<-glm(MO2~HannapH+DailyMaxTemp, data=MO2.MarchD)
summary(M.MR.March.D)

check_model(M.MR.March.D)
qqnorm(resid(M.MR.March.D))
plot(resid(M.MR.March.D))
shapiro.test(resid(M.MR.March.D))
hist(resid(M.MR.March.D))

Anova(M.MR.March.D, test="F", type=3)
confint(M.MR.March.D)

plot(MO2~HannapH, data=MO2.MarchD)
plot(MO2~DailyMaxTemp, data=MO2.MarchD)

####################--------------------------------------------------------------
#MO2 July Daytime
####################--------------------------------------------------------------

M.MR.July.D<-glm(MO2~HannapH+DailyMaxTemp, data=MO2.JulyD)

summary(M.MR.July.D)
check_model(M.MR.July.D)

qqnorm(resid(M.MR.July.D))
plot(resid(M.MR.July.D))
shapiro.test(resid(M.MR.July.D))
hist(resid(M.MR.July.D))

Anova(M.MR.July.D, test="F", type=3)
confint(M.MR.July.D)

plot(MO2~HannapH, data=MO2.JulyD)
plot(MO2~DailyMaxTemp, data=MO2.JulyD)

####################--------------------------------------------------------------
#MO2 September Daytime
####################--------------------------------------------------------------
M.MR.Sept.D<-glm(MO2~HannapH+DailyMaxTemp, data=MO2.SeptD)

summary(M.MR.Sept.D)
check_model(M.MR.Sept.D)

qqnorm(resid(M.MR.Sept.D))
plot(resid(M.MR.Sept.D))
shapiro.test(resid(M.MR.Sept.D))
hist(resid(M.MR.Sept.D))

Anova(M.MR.Sept.D, test="F", type=3)
confint(M.MR.Sept.D)

plot(MO2~HannapH, data=MO2.SeptD)
plot(MO2~DailyMaxTemp, data=MO2.SeptD)


####################--------------------------------------------------------------
#MO2 March Nighttime
####################--------------------------------------------------------------

M.MR.March.N<-glm(MO2~HannapH+DailyMaxTemp, data=MO2.MarchN)

summary(M.MR.March.N)
check_model(M.MR.March.N)


qqnorm(resid(M.MR.March.N))
plot(resid(M.MR.March.N))
shapiro.test(resid(M.MR.March.N))
hist(resid(M.MR.March.N))

Anova(M.MR.March.N, test="F", type=3)
confint(M.MR.March.N)

plot(MO2~HannapH, data=MO2.MarchN) 
plot(MO2~DailyMaxTemp, data=MO2.MarchN)

####################--------------------------------------------------------------
#MO2 July Nighttime
####################--------------------------------------------------------------

M.MR.July.N<-glm(MO2~HannapH+DailyMaxTemp, data=MO2.JulyN)

summary(M.MR.July.N)
check_model(M.MR.July.N)

qqnorm(resid(M.MR.July.N))
plot(resid(M.MR.July.N))
shapiro.test(resid(M.MR.July.N))
hist(resid(M.MR.July.N))

Anova(M.MR.July.N, test="F", type=3)
confint(M.MR.July.N)

plot(MO2~HannapH, data=MO2.JulyN)
plot(MO2~DailyMaxTemp, data=MO2.JulyN)

####################--------------------------------------------------------------
#MO2 September
####################--------------------------------------------------------------
M.MR.Sept.N<-glm(MO2~HannapH+DailyMaxTemp, data=MO2.SeptN)

summary(M.MR.Sept.N)
check_model(M.MR.Sept.N)

qqnorm(resid(M.MR.Sept.N))
plot(resid(M.MR.Sept.N))
shapiro.test(resid(M.MR.Sept.N))
hist(resid(M.MR.Sept.N))

Anova(M.MR.Sept.N, test="F", type=3)
confint(M.MR.Sept.N)

plot(MO2~HannapH, data=MO2.SeptN)
plot(MO2~DailyMaxTemp, data=MO2.SeptN)


####################--------------------------------------------------------------
#NEC ~ MO2 + pH + Temp + Daytime
####################--------------------------------------------------------------
MO2Day$asinh_NEC <- asinh(MO2Day$NEC.mmol.m2.hr)

type3 <- list(Month = contr.sum)

M.NEC.MR.D<-lmer(asinh_NEC~HannapH+MO2+Month+Volume+(1|Pool), contrasts=type3, data=MO2Day)

check_model(M.NEC.MR.D)
qqnorm(resid(M.NEC.MR.D))
plot(resid(M.NEC.MR.D))
shapiro.test(resid(M.NEC.MR.D))
hist(resid(M.NEC.MR.D))

Anova(M.NEC.MR.D, test="F", type=3)

####################--------------------------------------------------------------
#NEC ~ MO2 + pH + Month + Volume | Nighttime
####################--------------------------------------------------------------
MO2Night$asinh_NEC <- asinh(MO2Night$NEC.mmol.m2.hr)
type3 <- list(Month = contr.sum)

M.NEC.MR.N<-lmer(asinh_NEC~HannapH+MO2+Month+Volume+(1|Pool), contrasts=type3, data=MO2Night)

check_model(M.NEC.MR.N)
qqnorm(resid(M.NEC.MR.N))
plot(resid(M.NEC.MR.N))
shapiro.test(resid(M.NEC.MR.N))
hist(resid(M.NEC.MR.N))

Anova(M.NEC.MR.N, test="F", type=3)

####################--------------------------------------------------------------
#NEC ~ MO2 + pH + Temp DayTime for March
####################--------------------------------------------------------------
MO2.MarchD$asinh_NEC <- asinh(MO2.MarchD$NEC.mmol.m2.hr)

March.NEC.MR.D<-glm(asinh_NEC~MO2+HannapH+DailyMaxTemp, data=MO2.MarchD)

check_model(March.NEC.MR.D)
qqnorm(resid(March.NEC.MR.D))
plot(resid(March.NEC.MR.D))
shapiro.test(resid(March.NEC.MR.D))
hist(resid(March.NEC.MR.D))

Anova(March.NEC.MR.D, test="F", type=3)

####################--------------------------------------------------------------
#NEC ~ MO2 + pH + Temp DayTime for July
####################--------------------------------------------------------------
MO2.JulyD$asinh_NEC <- asinh(MO2.JulyD$NEC.mmol.m2.hr)

July.NEC.MR.D<-glm(asinh_NEC~MO2+HannapH+DailyMaxTemp, data=MO2.JulyD)


check_model(July.NEC.MR.D)
qqnorm(resid(July.NEC.MR.D))
plot(resid(July.NEC.MR.D))
shapiro.test(resid(July.NEC.MR.D))
hist(resid(July.NEC.MR.D))

Anova(July.NEC.MR.D, test="F", type=3)

####################--------------------------------------------------------------
#NEC ~ MO2 + pH + Temp DayTime for September
####################--------------------------------------------------------------
MO2.SeptD$asinh_NEC <- asinh(MO2.SeptD$NEC.mmol.m2.hr)

Sept.NEC.MR.D<-glm(asinh_NEC~MO2+HannapH+DailyMaxTemp, data=MO2.SeptD)


check_model(Sept.NEC.MR.D)
qqnorm(resid(Sept.NEC.MR.D))
plot(resid(Sept.NEC.MR.D))
shapiro.test(resid(Sept.NEC.MR.D))
hist(resid(Sept.NEC.MR.D))

Anova(Sept.NEC.MR.D, test="F", type=3)


####################--------------------------------------------------------------
#NEC ~ MO2 + pH + Temp Nighttime for March
####################--------------------------------------------------------------
MO2.MarchN$asinh_NEC <- asinh(MO2.MarchN$NEC.mmol.m2.hr)

March.NEC.MR.N<-glm(asinh_NEC~MO2+HannapH+DailyMaxTemp, data=MO2.MarchN)

check_model(March.NEC.MR.N)
qqnorm(resid(March.NEC.MR.N))
plot(resid(March.NEC.MR.N))
shapiro.test(resid(March.NEC.MR.N))
hist(resid(March.NEC.MR.N))

Anova(March.NEC.MR.N, test="F", type=3)

####################--------------------------------------------------------------
#NEC ~ MO2 + pH + Temp Nighttime for July
####################--------------------------------------------------------------
MO2.JulyN$asinh_NEC <- asinh(MO2.JulyN$NEC.mmol.m2.hr)

July.NEC.MR.N<-glm(asinh_NEC~MO2+HannapH+DailyMaxTemp, data=MO2.JulyN)

check_model(July.NEC.MR.N)
qqnorm(resid(July.NEC.MR.N))
plot(resid(July.NEC.MR.N))
shapiro.test(resid(July.NEC.MR.N))
hist(resid(July.NEC.MR.N))

Anova(July.NEC.MR.N, test="F", type=3)

####################--------------------------------------------------------------
#NEC ~ MO2 + pH + Temp NightTime for September
####################--------------------------------------------------------------
MO2.SeptN$asinh_NEC <- asinh(MO2.SeptN$NEC.mmol.m2.hr)

Sept.NEC.MR.N<-glm(asinh_NEC~MO2+HannapH+DailyMaxTemp, data=MO2.SeptN)

summary(Sept.NEC.MR.N)
check_model(Sept.NEC.MR.N)
qqnorm(resid(Sept.NEC.MR.N))
plot(resid(Sept.NEC.MR.N))
shapiro.test(resid(Sept.NEC.MR.N))
hist(resid(Sept.NEC.MR.N))

Anova(Sept.NEC.MR.N, test="F", type=3)

plot(asinh_NEC~MO2, data=MO2.SeptN)
plot(NEC.mmol.m2.hr~MO2, data=MO2.SeptN)


####################--------------------------------------------------------------
#NEC ~ Mussel Percent Cover + pH + Temp + Month Daytime
####################--------------------------------------------------------------
AbDay$asinh_NEC <- asinh(AbDay$NEC.mmol.m2.hr)
type3 <- list(Month = contr.sum)

M1.AB<-lmer(asinh_NEC~SQPercent+HannapH+Month+Volume+(1|Pool), data=AbDay)

check_model(M1.AB)
qqnorm(resid(M1.AB))
plot(resid(M1.AB))
shapiro.test(resid(M1.AB))
hist(resid(M1.AB))

Anova(M1.AB, test="F", type=3)


####################--------------------------------------------------------------
#NEC ~ Mussel Percent Cover + pH + Temp + Month Night
####################--------------------------------------------------------------
AbNight$asinh_NEC <- asinh(AbNight$NEC.mmol.m2.hr)
type3 <- list(Month = contr.sum)

M2.AB<-lmer(asinh_NEC~SQPercent+HannapH+Month+Volume+(1|Pool), data=AbNight)

check_model(M2.AB)
qqnorm(resid(M2.AB))
plot(resid(M2.AB))
shapiro.test(resid(M2.AB))
hist(resid(M2.AB))

Anova(M2.AB, test="F", type=3)


####################--------------------------------------------------------------
#NEC ~ Mussel Percent Cover For March Daytime
####################--------------------------------------------------------------
March.NEC.AB.D<-glm(asinh_NEC~SQPercent+HannapH+DailyMaxTemp+Volume, data=Ab.MarchD)

summary(March.NEC.AB.D)
check_model(March.NEC.AB.D)
qqnorm(resid(March.NEC.AB.D))
plot(resid(March.NEC.AB.D))
shapiro.test(resid(March.NEC.AB.D))
hist(resid(March.NEC.AB.D))

Anova(March.NEC.AB.D, test="F", type=3)


####################--------------------------------------------------------------
#NEC ~ Mussel Percent Cover For May Daytime
####################--------------------------------------------------------------
May.NEC.AB.D<-glm(asinh_NEC~SQPercent+HannapH+DailyMaxTemp+Volume, data=Ab.MayD)

summary(May.NEC.AB.D)
check_model(May.NEC.AB.D)
qqnorm(resid(May.NEC.AB.D))
plot(resid(May.NEC.AB.D))
shapiro.test(resid(May.NEC.AB.D))
hist(resid(May.NEC.AB.D))

Anova(May.NEC.AB.D, test="F", type=3)

####################--------------------------------------------------------------
#NEC ~ Mussel Percent Cover For June Daytime
####################--------------------------------------------------------------
June.NEC.AB.D<-glm(asinh_NEC~SQPercent+HannapH+DailyMaxTemp+Volume, data=Ab.JuneD)

summary(June.NEC.AB.D)
check_model(June.NEC.AB.D)
qqnorm(resid(June.NEC.AB.D))
plot(resid(June.NEC.AB.D))
shapiro.test(resid(June.NEC.AB.D))
hist(resid(June.NEC.AB.D))

Anova(June.NEC.AB.D, test="F", type=3)

####################--------------------------------------------------------------
#NEC ~ Mussel Percent Cover For July Daytime
####################--------------------------------------------------------------
July.NEC.AB.D<-glm(asinh_NEC~SQPercent+HannapH+DailyMaxTemp+Volume, data=Ab.JulyD)

summary(July.NEC.AB.D)
check_model(July.NEC.AB.D)
qqnorm(resid(July.NEC.AB.D))
plot(resid(July.NEC.AB.D))
shapiro.test(resid(July.NEC.AB.D))
hist(resid(July.NEC.AB.D))

Anova(July.NEC.AB.D, test="F", type=3)

####################--------------------------------------------------------------
#NEC ~ Mussel Percent Cover For August Daytime
####################--------------------------------------------------------------
Aug.NEC.AB.D<-glm(asinh_NEC~SQPercent+HannapH+DailyMaxTemp+Volume, data=Ab.AugD)

summary(Aug.NEC.AB.D)
check_model(Aug.NEC.AB.D)
qqnorm(resid(Aug.NEC.AB.D))
plot(resid(Aug.NEC.AB.D))
shapiro.test(resid(Aug.NEC.AB.D))
hist(resid(Aug.NEC.AB.D))

Anova(Aug.NEC.AB.D, test="F", type=3)

####################--------------------------------------------------------------
#NEC ~ Mussel Percent Cover For September Daytime
####################--------------------------------------------------------------
Sept.NEC.AB.D<-glm(asinh_NEC~SQPercent+HannapH+DailyMaxTemp+Volume, data=Ab.SeptD)

summary(Sept.NEC.AB.D)
check_model(Sept.NEC.AB.D)
qqnorm(resid(Sept.NEC.AB.D))
plot(resid(Sept.NEC.AB.D))
shapiro.test(resid(Sept.NEC.AB.D))
hist(resid(Sept.NEC.AB.D))

Anova(Sept.NEC.AB.D, test="F", type=3)


####################--------------------------------------------------------------
#NEC ~ Mussel Percent Cover For March Nighttime
####################--------------------------------------------------------------
March.NEC.AB.N<-glm(asinh_NEC~SQPercent+HannapH+DailyMaxTemp+Volume, data=Ab.MarchN)

summary(March.NEC.AB.N)
check_model(March.NEC.AB.N)
qqnorm(resid(March.NEC.AB.N))
plot(resid(March.NEC.AB.N))
shapiro.test(resid(March.NEC.AB.N))
hist(resid(March.NEC.AB.N))

Anova(March.NEC.AB.N, test="F", type=3)


####################--------------------------------------------------------------
#NEC ~ Mussel Percent Cover For May Nighttime
####################--------------------------------------------------------------
May.NEC.AB.N<-glm(asinh_NEC~SQPercent+HannapH+DailyMaxTemp+Volume, data=Ab.MayN)

summary(May.NEC.AB.N)
check_model(May.NEC.AB.N)
qqnorm(resid(May.NEC.AB.N))
plot(resid(May.NEC.AB.N))
shapiro.test(resid(May.NEC.AB.N))
hist(resid(May.NEC.AB.N))

Anova(May.NEC.AB.N, test="F", type=3)

####################--------------------------------------------------------------
#NEC ~ Mussel Percent Cover For June Nighttime
####################--------------------------------------------------------------
June.NEC.AB.N<-glm(asinh_NEC~SQPercent+HannapH+DailyMaxTemp+Volume, data=Ab.JuneN)

summary(June.NEC.AB.N)
check_model(June.NEC.AB.N)
qqnorm(resid(June.NEC.AB.N))
plot(resid(June.NEC.AB.N))
shapiro.test(resid(June.NEC.AB.N))
hist(resid(June.NEC.AB.N))

Anova(June.NEC.AB.N, test="F", type=3)

####################--------------------------------------------------------------
#NEC ~ Mussel Percent Cover For July Nighttime
####################--------------------------------------------------------------
July.NEC.AB.N<-glm(asinh_NEC~SQPercent+HannapH+DailyMaxTemp+Volume, data=Ab.JulyN)

summary(July.NEC.AB.N)
check_model(July.NEC.AB.N)
qqnorm(resid(July.NEC.AB.N))
plot(resid(July.NEC.AB.N))
shapiro.test(resid(July.NEC.AB.N))
hist(resid(July.NEC.AB.N))

Anova(July.NEC.AB.N, test="F", type=3)

####################--------------------------------------------------------------
#NEC ~ Mussel Percent Cover For August Nighttime
####################--------------------------------------------------------------
Aug.NEC.AB.N<-glm(asinh_NEC~SQPercent+HannapH+DailyMaxTemp+Volume, data=Ab.AugN)

summary(Aug.NEC.AB.N)
check_model(Aug.NEC.AB.N)
qqnorm(resid(Aug.NEC.AB.N))
plot(resid(Aug.NEC.AB.N))
shapiro.test(resid(Aug.NEC.AB.N))
hist(resid(Aug.NEC.AB.N))

Anova(Aug.NEC.AB.N, test="F", type=3)

####################--------------------------------------------------------------
#NEC ~ Mussel Percent Cover For September Nighttime
####################--------------------------------------------------------------
Sept.NEC.AB.N<-glm(asinh_NEC~SQPercent+HannapH+DailyMaxTemp+Volume, data=Ab.SeptN)

summary(Sept.NEC.AB.N)
check_model(Sept.NEC.AB.N)
qqnorm(resid(Sept.NEC.AB.N))
plot(resid(Sept.NEC.AB.N))
shapiro.test(resid(Sept.NEC.AB.N))
hist(resid(Sept.NEC.AB.N))

Anova(Sept.NEC.AB.N, test="F", type=3)

plot(asinh_NEC~SQPercent, data=Ab.SeptN)
plot(NEC.mmol.m2.hr~Percent, data=Ab.SeptN)
