################################################################
#Title: Rangel et al. Net Ecosystem Calcification Figures
#Created by: R. Rangel
#Created: 03/2023
#Last edited: 06/2025
################################################################
##### Packages #####
library(dplyr)
library(vegan)
library(tidyverse)
library(ggpubr) #need for ggarrange
library(ggplot2)
library(ggpattern)
library(factoextra) #need for PCA

setwd("/Users/racinerangel/Desktop/Chapter 3/Manuscript Files") 

#Complete Water Chem Parameters
Water_Meta<-read.csv("MusselWater_Complete.csv")

#MO2 Data
MO2_Meta <- read.csv("MusselMR_Complete.csv")

#Abundance Data
Ab_Meta <- read.csv("MusselAbundance_Complete.csv")

#Temperature Data for PCA
DayT <- read.csv("FullTempDetidedDaytime_ALL_Treatment.csv")
NightT <- read.csv("FullTempDetidedNighttime_ALL_Treatment.csv")

#Community Data for Figures in Fig 1 and Supp. Fig 2
Full_Comm_Treatment<- read.csv("Community_Meta_MonthMusselsTogetherNEC.csv") 
Full_Comm_Month<- read.csv("Community_Meta_MonthMusselsTogether_AllMonthsNEC.csv") 

####################--------------------------------------------------------------
#Organize Water Chem Data for plots
####################--------------------------------------------------------------
Water_Meta <- Water_Meta %>%
  mutate(
    fill_color = case_when(
      Treatment == "Unmanipulated" ~ "white",
      Treatment == "CO2 Addition" ~ "grey47",
      Treatment == "Warming" ~ "white",
      Treatment == "Warming + CO2" ~ "firebrick"
    ),
    outline_color = case_when(
      Treatment == "Unmanipulated" ~ "gray47",
      Treatment == "CO2 Addition" ~ "pink",
      Treatment == "Warming" ~ "firebrick",
      Treatment == "Warming + CO2" ~ "black"
    )
  )

Day<-filter(Water_Meta, DayNight == "Day" )
Night<-filter(Water_Meta, DayNight == "Night")

Day$Treatment<-factor(Day$Treatment, levels = c("Unmanipulated", "CO2 Addition", "Warming", "Warming + CO2"), labels=c("Unmanipulated", "CO2 Added", "Warmed", "CO2 Added + Warmed"))

Day$Month<-factor(Day$Month, levels = c("March","May", "June", "July", "August", "September"), labels = c("March","May", "June", "July", "Aug.", "Sept."))

Night$Treatment<-factor(Night$Treatment, levels = c("Unmanipulated", "CO2 Addition", "Warming", "Warming + CO2"), labels=c("Unmanipulated", "CO2 Added", "Warmed", "CO2 Added + Warmed"))

Night$Month<-factor(Night$Month, levels = c("March","May", "June", "July", "August", "September"), labels = c("March","May", "June", "July", "Aug.", "Sept."))

NEC.D.1<-filter(Day, Treatment== "Unmanipulated")
NEC.D.2<-filter(Day, Treatment== "CO2 Added")
NEC.D.3<-filter(Day, Treatment== "Warmed")
NEC.D.4<-filter(Day, Treatment== "CO2 Added + Warmed")

NEC.N.1<-filter(Night, Treatment== "Unmanipulated")
NEC.N.2<-filter(Night, Treatment== "CO2 Added")
NEC.N.3<-filter(Night, Treatment== "Warmed")
NEC.N.4<-filter(Night, Treatment== "CO2 Added + Warmed")

####################--------------------------------------------------------------
#Figure 1 | Community Data by treatment
####################--------------------------------------------------------------

###################--------------------------------------------------------------
#Community w bar plot by treatment
####################--------------------------------------------------------------

Full_Comm_Treatment$Treatment<-factor(Full_Comm_Treatment$Treatment, levels = c("Unmanipulated", "CO2 Added", "Warmed", "CO2 Added + Warmed"))

Full_Comm_Treatment$Species<-factor(Full_Comm_Treatment$Species, levels = c("Bare Rock","Barnacles","Dead Barnacles", "Mytilus trossulus","Dead Mussels", "Coralline Algae","Crustose Coralline", "Other Sessile Calcifying","Other Sessile Non-Calcifying", "Brown Algae","Green Algae","Red Algae"),
                                    labels =c("Bare Rock", "Barnacles", "Dead Barnacles","Mytilus trossulus","Dead Mussels","Coralline Algae","Crustose Algae", "Other Sessile Calcifying","Other Sessile Non-Calcifying", 
                                              "Brown Algae","Green Algae","Red Algae")) 

#Across Treatments
Comm.bar_treatment<- ggplot(Full_Comm_Treatment, aes(fill = Species, x=Treatment, y = mean_normalized_percent_cover)) + ylim(0,100)+
  geom_col(position="stack") +
  theme(axis.text.x = element_text(angle = 45, size = 14, color = "black", hjust=1, face= "bold"), axis.title.x = element_text(size = 16, face = "bold"), 
        axis.title.y = element_text(size = 16, face = "bold"), legend.title = element_text(size = 16, face = "bold"), 
        legend.text = element_text(size = 12, face="bold", colour = "black"), legend.text.align = 0,
        axis.text.y = element_text(colour = "black", size = 12, face = "bold"), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.background = element_blank(), axis.line = element_line(colour = "black"), plot.margin = margin(2, 0.5, 0.5, 2, "cm")) + labs(x="Treatment", y="Average Percent Cover") + 
  scale_fill_manual(values=c("gray", "#0F8299", "#7ABECC", "#3E9FB3", "#B8DEE6", "#CC7A88", "#B33E52","#99600F", "#B3823E","#CCAA7A", "#A3CC7A", "#990F26"))                                                                                                              

Comm.bar_treatment

####################--------------------------------------------------------------
#Figure 2 | Daytime + Nighttime Daily Avg. Maximum + Daytime + Nighttime pH
####################--------------------------------------------------------------

####################--------------------------------------------------------------
#Daily Avg. Maximum Tide Pool Temperature
####################--------------------------------------------------------------

#Daytime
Temp.DMax<-Day%>%
  ggplot(aes(x=Month, y=DailyMaxTemp, fill=Treatment, col=Treatment)) + labs(y="Temp") +
  geom_boxplot(position=position_dodge(0.85), pch=21, show.legend = F, width = 0.75) + ylim(0,30) +  geom_point(position=position_jitterdodge(jitter.width=0, dodge.width = 0.85), pch=21, show.legend = F) +
  scale_fill_manual(name="Treatment", values=c("white","gray47", "white", "firebrick"), 
                    labels=c("Unmanipulated",
                             "CO2 Added" = bquote(CO[2]~"Added"),
                             "Warmed",
                             "CO2 Added + Warmed" = bquote(CO[2]~"Added + Warmed"))) +
  scale_color_manual(name="Treatment", values=c("gray47", "black", "firebrick", "black"),
                     labels=c("Unmanipulated",
                              "CO2 Added" = bquote(CO[2]~"Added"),
                              "Warmed",
                              "CO2 Added + Warmed" = bquote(CO[2]~"Added + Warmed")))+
  theme_bw() +
  theme(plot.margin =  margin(0.5, 0.5, 0, .5, "cm"),
        axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(), axis.text.x  = element_text(size=16), axis.text.y  = element_text(size=16),
        axis.title.y  = element_text(size=14), legend.title  = element_text(size=16), legend.text=element_text(size=16)) +
  labs(x ="", y = "Daily Max. of Pool Temperatures (°C)",) + geom_vline(xintercept=1.5, linetype="dashed", color = "gray70")

Temp.DMax

Temp.DMax <- Temp.DMax + ggtitle("Day") + theme(plot.title=element_text(hjust=0.5, vjust=0.5, size=22))

#Nighttime
Temp.DNight<-Night%>%
  ggplot(aes(x=Month, y=DailyMaxTemp, fill=Treatment, col=Treatment)) + labs(y="Temp") +
  geom_boxplot(position=position_dodge(0.85), pch=21, show.legend = T, width = 0.75) + ylim(0,30) +  geom_point(position=position_jitterdodge(jitter.width=0, dodge.width = 0.85), pch=21, show.legend = FALSE) +
  scale_fill_manual(name="Treatment", values=c("white","gray47", "white", "firebrick"), 
                    labels=c("Unmanipulated",
                             "CO2 Added" = bquote(CO[2]~"Added"),
                             "Warmed",
                             "CO2 Added + Warmed" = bquote(CO[2]~"Added + Warmed"))) +
  scale_color_manual(name="Treatment", values=c("gray47", "black", "firebrick", "black"),
                     labels=c("Unmanipulated",
                              "CO2 Added" = bquote(CO[2]~"Added"),
                              "Warmed",
                              "CO2 Added + Warmed" = bquote(CO[2]~"Added + Warmed")))+
  theme_bw() +
  theme(plot.margin =  margin(0.5, 0.5, 0, .5, "cm"), legend.position="none",
        axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(), axis.text.x  = element_text(size=16), axis.text.y  = element_text(size=16),
        axis.title.y  = element_text(size=14), legend.title  = element_text(size=16), legend.text=element_text(size=16)) +
  labs(x ="", y = "Daily Max. of Pool Temperatures (°C)",) + geom_vline(xintercept=1.5, linetype="dashed", color = "gray70")

Temp.DNight

Temp.DNight <- Temp.DNight + ggtitle("Night") + theme(plot.title=element_text(hjust=0.5, vjust=0.5, size=22))


figure.DayNightTemp<-ggarrange(Temp.DMax, Temp.DNight,labels=c("C", "D"),
                               common.legend = FALSE, legend = "none", font.label = list(size=20), ncol=2, nrow=1)

figure.DayNightTemp<-annotate_figure(figure.DayNightTemp, bottom = text_grob("Time (Month)", size=16, hjust=1.3, vjust = 0))

#pdf("Fig2DayNightTemp_All_Updated625.pdf",height=8,width=18)
#figure.DayNightTemp
#dev.off()


####################--------------------------------------------------------------
#pH From Timepoint #3 in Tide Pools
####################--------------------------------------------------------------

#Daytime
pH.day<-Day%>%
  ggplot(aes(x=Month, y=HannapH, fill=Treatment, col=Treatment)) + labs(y="Hanna pH") +
  geom_boxplot(position=position_dodge(0.85), pch=21, width = 0.75) + ylim(0,10) +  geom_point(position=position_jitterdodge(jitter.width=0, dodge.width = 0.85), pch=21, show.legend = F) +
  scale_fill_manual(name="Treatment", values=c("white","gray47", "white", "firebrick"), 
                    labels=c("Unmanipulated",
                             "CO2 Added" = bquote(CO[2]~"Added"),
                             "Warmed",
                             "CO2 Added + Warmed" = bquote(CO[2]~"Added + Warmed"))) +
  scale_color_manual(name="Treatment", values=c("gray47", "black", "firebrick", "black"),
                     labels=c("Unmanipulated",
                              "CO2 Added" = bquote(CO[2]~"Added"),
                              "Warmed",
                              "CO2 Added + Warmed" = bquote(CO[2]~"Added + Warmed")))+
  theme_bw() +
  theme(plot.margin =  margin(.5, .5, 0, .5, "cm"), legend.position="none",
        axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(), axis.text.x  = element_text(size=16), axis.text.y  = element_text(size=16),
        axis.title  = element_text(size=16), legend.title  = element_text(size=16), legend.text=element_text(size=16)) +
  labs(x ="", y = "pH (Total Units)") + geom_vline(xintercept=1.5, linetype="dashed", color = "gray70")

pH.day

pH.day<- pH.day + ggtitle("Day") + theme(plot.title=element_text(hjust=0.5, vjust=0.5, size=22))

#Nighttime
pH.night<-Night%>%
  ggplot(aes(x=Month, y=HannapH, fill=Treatment, col=Treatment)) + labs(y="Hanna pH") +
  geom_boxplot(position=position_dodge(0.85), pch=21, show.legend = T, width = 0.75) + ylim(0,10) +  geom_point(position=position_jitterdodge(jitter.width=0, dodge.width = 0.85), pch=21, show.legend = F) +
  scale_fill_manual(name="Treatment", values=c("white","gray47", "white", "firebrick"), 
                    labels=c("Unmanipulated",
                             "CO2 Added" = bquote(CO[2]~"Added"),
                             "Warmed",
                             "CO2 Added + Warmed" = bquote(CO[2]~"Added + Warmed"))) +
  scale_color_manual(name="Treatment", values=c("gray47", "black", "firebrick", "black"),
                     labels=c("Unmanipulated",
                              "CO2 Added" = bquote(CO[2]~"Added"),
                              "Warmed",
                              "CO2 Added + Warmed" = bquote(CO[2]~"Added + Warmed")))+
  theme_bw() +
  theme(plot.margin =  margin(.5, .5, 0, .5, "cm"),  legend.position="none",
        axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(), axis.text.x  = element_text(size=16), axis.text.y  = element_text(size=16),
        axis.title  = element_text(size=16), legend.title  = element_text(size=16), legend.text=element_text(size=16)) +
  labs(x ="", y = "pH (Total Units)") + geom_vline(xintercept=1.5, linetype="dashed", color = "gray70")

pH.night 

pH.night <- pH.night + ggtitle("Night") + theme(plot.title=element_text(hjust=0.5, vjust=0.5, size=22))



figure.DayNightpH<-ggarrange(pH.day, pH.night,labels=c("A", "B"),
                             common.legend = TRUE, legend = "right", font.label = list(size=20), ncol=1, nrow=2)

figure.DayNightpH<-annotate_figure(figure.DayNightpH, bottom = text_grob("Time (Month)", size=16, hjust=1.1, vjust = 0))

#pdf("Fig1DayNightpH_All.pdf",height=8,width=8)
#figure.DayNightpH
#dev.off()


#All Temp and pH together

figure.DayNightpHTemp<-ggarrange(pH.day, pH.night,Temp.DMax, Temp.DNight, labels=c("B", "C", "D", "E"),
                                 common.legend = FALSE, legend = "none", font.label = list(size=20), ncol=2, nrow=2)

figure.DayNightpHTemp<-annotate_figure(figure.DayNightpHTemp, bottom = text_grob("Time (Month)", size=16, hjust=1.1, vjust = 0))


pdf("Fig1DayNightpH_All.pdf",height=10,width=15)
figure.DayNightpHTemp
dev.off()

quartz()
ggsave("DayNightpHTemp_Updated625.svg", figure.DayNightpHTemp, device = "svg")

####################--------------------------------------------------------------
#Figure 2 | AVERAGE NEC VALUES BROKEN DOWN BY TREATMENT | DayNight | Month
####################--------------------------------------------------------------
Avg_NEC_Day <- Day%>%
  group_by(Treatment, Month) %>%
  dplyr::summarise(mean=mean(NEC.mmol.m2.hr),
                   sd=sd(NEC.mmol.m2.hr),
                   n=n(),
                   se=sd/sqrt(n))

Avg_NEC_Day <- Avg_NEC_Day %>%
  add_column(DayNight = "Day")

Avg_NEC_Night <- Night %>%
  group_by(Treatment, Month) %>%
  dplyr::summarise(mean=mean(NEC.mmol.m2.hr),
                   sd=sd(NEC.mmol.m2.hr),
                   n=n(),
                   se=sd/sqrt(n))

Avg_NEC_Night <- Avg_NEC_Night %>%
  add_column(DayNight = "Night")

Avg_NEC_Complete<-rbind(Avg_NEC_Day, Avg_NEC_Night)

Avg_NEC_Complete$Month<-factor(Avg_NEC_Complete$Month, levels = c("March", "May", "June", "July", "Aug.", "Sept."))
Avg_NEC_Complete$Treatment<-factor(Avg_NEC_Complete$Treatment, levels = c("Unmanipulated", "CO2 Added", "Warmed", "CO2 Added + Warmed"))

####################--------------------------------------------------------------
#Figure 2 | FULL NEC FIGURE
####################--------------------------------------------------------------

Nec_Avg<-Avg_NEC_Complete%>%
  ggplot(aes(Month, mean, fill=Treatment, color=Treatment, pattern=DayNight, width=.8)) + labs(y="NEC") +
  geom_bar(stat='identity',position="dodge2")+ geom_errorbar(aes(ymin=mean+se, ymax=mean-se), width=.2, position=position_dodge(.8))+
  scale_fill_manual(name="Treatment", values=c("white","gray47", "white", "firebrick"), 
                    labels=c("Unmanipulated",
                             "CO2 Added" = bquote(CO[2]~"Added"),
                             "Warmed",
                             "CO2 Added + Warmed" = bquote(CO[2]~"Added + Warmed"))) +
  scale_color_manual(name="Treatment", values=c("gray47", "black", "firebrick", "black"),
                     labels=c("Unmanipulated",
                              "CO2 Added" = bquote(CO[2]~"Added"),
                              "Warmed",
                              "CO2 Added + Warmed" = bquote(CO[2]~"Added + Warmed")))+
  geom_col_pattern(position = position_dodge(preserve = "single"),
                   pattern_angle = 45,
                   pattern_density = 0.01,
                   pattern_spacing = 0.01,
                   pattern_key_scale_factor = 0.6) + scale_pattern_fill_manual(values=c("gray47", "black", "firebrick", "black"))+
  theme_bw() +
  theme(plot.margin =  margin(.5, 1.0, .5, 1.0, "cm"),
        axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(), axis.text.x  = element_text(size=16), axis.text.y  = element_text(size=16),
        axis.title  = element_text(size=16), legend.title  = element_text(size=16), legend.text=element_text(size=16)) +
  labs(x ="", y = "") +
  theme(plot.title = element_text(hjust = 0.5)) + ylim(-7.5,7.5) +  geom_vline(xintercept=1.5, linetype="dashed", color = "gray70")  + scale_pattern_manual(values = c(Day = "none", Night = "stripe")) +
  labs(x = "Month", y = "NEC", pattern = "DayNight") + guides(pattern = guide_legend(override.aes = list(fill = "white")), fill = guide_legend(override.aes = list(pattern = "none")))

Nec_Avg

ggsave("Nec_Avg_Updated_0625.pdf",height=7, width=14, dpi=600, device = cairo_pdf)

ggsave("NEC_Avg_Updated_0625.svg", Nec_Avg, device = "svg")


####################--------------------------------------------------------------
#Figure 3 | Organize MO2 Data for Plots
####################--------------------------------------------------------------
#Getting colors correct for plotting
MO2_Meta <- MO2_Meta %>%
  mutate(
    fill_color = case_when(
      Treatment == "Unmanipulated" ~ "white",
      Treatment == "CO2 Addition" ~ "gray47",
      Treatment == "Warming" ~ "white",
      Treatment == "Warming + CO2" ~ "firebrick"
    ),
    outline_color = case_when(
      Treatment == "Unmanipulated" ~ "gray47",
      Treatment == "CO2 Addition" ~ "black",
      Treatment == "Warming" ~ "firebrick",
      Treatment == "Warming + CO2" ~ "black"
    )
  )

MRDayMussel<-filter(MO2_Meta, DayNight == "Day" )
MRNightMussel<-filter(MO2_Meta, DayNight == "Night")


MRDayMussel$Treatment<-factor(MRDayMussel$Treatment, levels = c("Unmanipulated", "CO2 Addition","Warming", "Warming + CO2"), labels=c("Unmanipulated", "CO2 Added","Warmed", "CO2 + Warmed"))
MRDayMussel$Month<-factor(MRDayMussel$Month, levels = c("March", "July", "September"), labels=c("March", "July","September"))


MR.D.1<-filter(MRDayMussel, Treatment== "Unmanipulated")
MR.D.2<-filter(MRDayMussel, Treatment== "CO2 Added")
MR.D.3<-filter(MRDayMussel, Treatment== "Warmed")
MR.D.4<-filter(MRDayMussel, Treatment== "CO2 + Warmed")

MRNightMussel$Treatment<-factor(MRNightMussel$Treatment, levels = c("Unmanipulated", "CO2 Addition","Warming", "Warming + CO2"), labels=c("Unmanipulated", "CO2 Added","Warmed", "CO2 + Warmed"))
MRNightMussel$Month<-factor(MRNightMussel$Month, levels = c("March", "July", "September"), labels=c("March", "July","September"))


MR.N.1<-filter(MRNightMussel, Treatment== "Unmanipulated")
MR.N.2<-filter(MRNightMussel, Treatment== "CO2 Added")
MR.N.3<-filter(MRNightMussel, Treatment== "Warmed")
MR.N.4<-filter(MRNightMussel, Treatment== "CO2 + Warmed")

####################--------------------------------------------------------------
#Daytime and Nighttime MO2 by pH
####################--------------------------------------------------------------
#DAYTIME MO2 BY PH
MR.pH.day<- ggplot(MRDayMussel, aes(HannapH, MO2)) + labs(x="", y=expression(MO[2]~(mg~O[2]~g~h^{-1}))) + xlim(6.5, 10.0) +
  geom_point(size=5, aes(shape=Month), fill = MRDayMussel$fill_color, color=MRDayMussel$outline_color) + 
  ylim(0,4)+
  scale_shape_manual(values=c(21, 24, 23)) +
  theme_bw() +
  theme(plot.margin =  margin(.5, .5, 0, .5, "cm"),
        axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(), axis.text.x  = element_text(size=16), axis.text.y  = element_text(size=16),
        axis.title  = element_text(size=16), legend.title  = element_text(size=16), legend.text=element_text(size=16)) + theme(legend.position = "none")

MR.pH.day<-MR.pH.day + geom_smooth(data= MR.D.1, aes(x=HannapH, y=MO2), method="lm", formula = y~x, se=FALSE,
                                   color="gray47", linewidth= 1.0, show.legend=FALSE) +
  geom_smooth(data= MR.D.2, aes(x=HannapH, y=MO2), method="lm", formula = y~x, se=FALSE,
              color="gray47", linetype=3, linewidth= 1.0, show.legend=FALSE) +
  geom_smooth(data= MR.D.3, aes(x=HannapH, y=MO2), method="lm", formula = y~x, se=FALSE,
              color="firebrick", linewidth= 1.0, show.legend=FALSE) +
  geom_smooth(data= MR.D.4, aes(x=HannapH, y=MO2), method="lm", formula = y~x, se=FALSE,
              color="firebrick", linetype=3, linewidth= 1.0, show.legend=FALSE)

MR.pH.day <- MR.pH.day + ggtitle("Day") + theme(plot.title=element_text(hjust=0.5, vjust=0.5, size=22))

MR.pH.day

#pdf("MO2DayPH.pdf",height=5,width=7)
#MR.pH.day
#dev.off()


#NIGHTTIME MO2 BY PH
MR.pH.night<- ggplot(MRNightMussel, aes(HannapH, MO2)) + labs(x="", y="") + xlim(6.5, 10.0) +
  geom_point(size=5, aes(shape=Month), fill = MRNightMussel$fill_color, color=MRNightMussel$outline_color) + 
  ylim(0,4)+
  scale_shape_manual(values=c(21, 24, 23)) +
  theme_bw() +
  theme(plot.margin =  margin(.5, .5, 0, .5, "cm"),
        axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(), axis.text.x  = element_text(size=16), axis.text.y  = element_text(size=16),
        axis.title  = element_text(size=16), legend.title  = element_text(size=16), legend.text=element_text(size=16)) + theme(legend.position = "none")


MR.pH.night<-MR.pH.night + geom_smooth(data= MR.N.1, aes(x=HannapH, y=MO2), method="lm", formula = y~x, se=FALSE,
                                       color="gray47", linewidth= 1.0, show.legend=FALSE) +
  geom_smooth(data= MR.N.2, aes(x=HannapH, y=MO2), method="lm", formula = y~x, se=FALSE,
              color="gray47", linetype=3, linewidth= 1.0, show.legend=FALSE) +
  geom_smooth(data= MR.N.3, aes(x=HannapH, y=MO2), method="lm", formula = y~x, se=FALSE,
              color="firebrick", linewidth= 1.0, show.legend=FALSE) +
  geom_smooth(data= MR.N.4, aes(x=HannapH, y=MO2), method="lm", formula = y~x, se=FALSE,
              color="firebrick", linetype=3, linewidth= 1.0, show.legend=FALSE)

MR.pH.night <- MR.pH.night + ggtitle("Night") + theme(plot.title=element_text(hjust=0.5, vjust=0.5, size=22))

MR.pH.night


#pdf("MO2NightPH.pdf",height=5,width=7)
#MR.pH.night
#dev.off()


figure.DayNightMO2<-ggarrange(MR.pH.day, MR.pH.night,labels=c("A", "B"),
                              font.label = list(size=20), ncol=2, nrow=1)

figure.DayNightMO2<-annotate_figure(figure.DayNightMO2, bottom = text_grob("pH (Total Units)", size=16, hjust=0.35, vjust = 0))

#quartz()

#pdf("DayNightMO2_Updated625.pdf",height=5,width=14)
figure.DayNightMO2
#dev.off()

####################--------------------------------------------------------------
#Daytime and Nighttime Daily Max Temp by MO2
####################--------------------------------------------------------------

MR.Temp.day<-ggplot(MRDayMussel, aes(DailyMaxTemp, MO2)) + labs(x="", y= expression(MO[2]~(mg~O[2]~g~h^{-1}))) + xlim(5,25.5) +
  geom_point(size=5, aes(shape=Month), fill=MRDayMussel$fill_color, color=MRDayMussel$outline_color) + 
  ylim(0,4)+ scale_shape_manual(values=c(21, 24, 23)) +
  theme_bw() +
  theme(plot.margin =  margin(.5, .5, 0, .5, "cm"),
        axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(), axis.text.x  = element_text(size=16), axis.text.y  = element_text(size=16),
        axis.title  = element_text(size=16), legend.title  = element_text(size=16), legend.text=element_text(size=16)) + theme(legend.position = "none")

MR.Temp.day

MR.Temp.day<-MR.Temp.day + geom_smooth(data= MR.D.1, aes(x=DailyMaxTemp, y=MO2), method="lm", formula = y~x, se=FALSE, color="gray47", linewidth= 1.0, show.legend=FALSE) +
  geom_smooth(data= MR.D.2, aes(x=DailyMaxTemp, y=MO2), method="lm", formula = y~x, se=FALSE,
              color="gray47", linetype=3, linewidth= 1.0, show.legend=FALSE) +
  geom_smooth(data= MR.D.3, aes(x=DailyMaxTemp, y=MO2), method="lm", formula = y~x, se=FALSE,
              color="firebrick", linewidth= 1.0, show.legend=FALSE) +
  geom_smooth(data= MR.D.4, aes(x=DailyMaxTemp, y=MO2), method="lm", formula = y~x, se=FALSE,
              color="firebrick", linetype=3, linewidth= 1.0, show.legend=FALSE)

MR.Temp.day <- MR.Temp.day + ggtitle("Day") + theme(plot.title=element_text(hjust=0.5, vjust=0.5, size=22))

MR.Temp.day

#pdf("MO2DayTemp.pdf",height=5,width=7)
#MR.Temp.day
#dev.off()


MR.Temp.Night<-ggplot(MRNightMussel, aes(DailyMaxTemp, MO2)) + labs(x="", y="") + xlim(5,25.5) +
  geom_point(size=5, aes(shape=Month), fill=MRNightMussel$fill_color, color=MRNightMussel$outline_color) + 
  ylim(0,4)+ scale_shape_manual(values=c(21, 24, 23)) +
  theme_bw() +
  theme(plot.margin =  margin(.5, .5, 0, .5, "cm"),
        axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(), axis.text.x  = element_text(size=16), axis.text.y  = element_text(size=16),
        axis.title  = element_text(size=16)) + theme(legend.position = "none")

MR.Temp.Night


MR.Temp.Night<-MR.Temp.Night + geom_smooth(data= MR.N.1, aes(x=DailyMaxTemp, y=MO2), method="lm", formula = y~x, se=FALSE, color="gray47", linewidth= 1.0, show.legend=FALSE) +
  geom_smooth(data= MR.N.2, aes(x=DailyMaxTemp, y=MO2), method="lm", formula = y~x, se=FALSE,
              color="gray47", linetype=3, linewidth= 1.0, show.legend=FALSE) +
  geom_smooth(data= MR.N.3, aes(x=DailyMaxTemp, y=MO2), method="lm", formula = y~x, se=FALSE,
              color="firebrick", linewidth= 1.0, show.legend=FALSE) +
  geom_smooth(data= MR.N.4, aes(x=DailyMaxTemp, y=MO2), method="lm", formula = y~x, se=FALSE,
              color="firebrick", linetype=3, linewidth= 1.0, show.legend=FALSE)

MR.Temp.Night <- MR.Temp.Night + ggtitle("Night") + theme(plot.title=element_text(hjust=0.5, vjust=0.5, size=22))

MR.Temp.Night

#pdf("MO2NightTemp.pdf",height=5,width=7)
#MR.Temp.Night
#dev.off()

figure.DayNightMO2Temp<-ggarrange(MR.Temp.day, MR.Temp.Night, labels=c("C", "D"),
                     font.label = list(size=20), ncol=2, nrow=1)

figure.DayNightMO2Temp<-annotate_figure(figure.DayNightMO2Temp, bottom = text_grob("Daily Max. of Pool Temperatures (°C)", size=16, hjust=0.4, vjust = 0))


#pdf("DayNightMO2Temp.pdf",height=5,width=14)
figure.DayNightMO2Temp
#dev.off()

#Making the 4 panel plot
figure.DayNightMO2pHTemp<-ggarrange(figure.DayNightMO2,figure.DayNightMO2Temp,
                common.legend = TRUE, legend = "right", font.label = list(size=20), ncol=1, nrow=2)

pdf("figure.DayNightMO2pHTemp.pdf",height=10,width=12)
figure.DayNightMO2pHTemp
dev.off()


####################--------------------------------------------------------------
#Figure 4 | Organize Abundance Data for Plots
####################--------------------------------------------------------------
#Getting colors correct for plotting - have to change borders in illustrator - not enough fillable shapes in R.
Ab_Meta <- Ab_Meta %>%
  mutate(
    fill_color = case_when(
      Treatment == "Unmanipulated" ~ "white",
      Treatment == "CO2 Addition" ~ "grey47",
      Treatment == "Warming" ~ "white",
      Treatment == "Warming + CO2" ~ "firebrick"
    ),
    outline_color = case_when(
      Treatment == "Unmanipulated" ~ "gray47",
      Treatment == "CO2 Addition" ~ "pink",
      Treatment == "Warming" ~ "firebrick",
      Treatment == "Warming + CO2" ~ "black"
    )
  )

ABDay<-filter(Ab_Meta, DayNight == "Day" )
ABNight<-filter(Ab_Meta, DayNight == "Night")

ABDay$Treatment<-factor(ABDay$Treatment, levels = c("Unmanipulated", "CO2 Addition", "Warming", "Warming + CO2"), labels=c("Unmanipulated", "CO2 Added", "Warmed", "CO2 Added + Warmed"))

ABDay$Month<-factor(ABDay$Month, levels = c("March","May", "June", "July", "August", "September"), labels = c("March","May", "June", "July", "Aug.", "Sept."))

ABNight$Treatment<-factor(ABNight$Treatment, levels = c("Unmanipulated", "CO2 Addition", "Warming", "Warming + CO2"), labels=c("Unmanipulated", "CO2 Added", "Warmed", "CO2 Added + Warmed"))

ABNight$Month<-factor(ABNight$Month, levels = c("March","May", "June", "July", "August", "September"), labels = c("March","May", "June", "July", "Aug.", "Sept."))


AB.D.1<-filter(ABDay, Treatment== "Unmanipulated")
AB.D.2<-filter(ABDay, Treatment== "CO2 Added")
AB.D.3<-filter(ABDay, Treatment== "Warmed")
AB.D.4<-filter(ABDay, Treatment== "CO2 Added + Warmed")

AB.N.1<-filter(ABNight, Treatment== "Unmanipulated")
AB.N.2<-filter(ABNight, Treatment== "CO2 Added")
AB.N.3<-filter(ABNight, Treatment== "Warmed")
AB.N.4<-filter(ABNight, Treatment== "CO2 Added + Warmed")

####################--------------------------------------------------------------
#Daytime and Nighttime Abundance by pH
####################--------------------------------------------------------------
AB.pH.day <- ggplot(ABDay, aes(HannapH, Percent)) + labs(x="", y="Mussel Cover (%)") + xlim(6.0,10) +
  geom_point(size=5, aes(shape=Month), fill=ABDay$fill_color, color=ABDay$outline_color) + ylim(0,85)+
  scale_shape_manual(values=c(21, 25, 7, 24, 22 , 23)) +
  theme_bw() +
  theme(plot.margin =  margin(.5, .5, 0, .5, "cm"),
        axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(), axis.text.x  = element_text(size=16), axis.text.y  = element_text(size=16), axis.title  = element_text(size=16)) + theme(legend.position = "none")


AB.pH.day<-AB.pH.day + geom_smooth(data= AB.D.1, aes(x=HannapH, y=Percent), method="lm", formula = y~x, se=FALSE,
                                   color="gray47", size= 1.0, show.legend=FALSE) +
  geom_smooth(data= AB.D.2, aes(x=HannapH, y=Percent), method="lm", formula = y~x, se=FALSE,
              color="gray47",linetype=3, size= 1.0, show.legend=FALSE) +
  geom_smooth(data= AB.D.3, aes(x=HannapH, y=Percent), method="lm", formula = y~x, se=FALSE,
              color="firebrick", size= 1.0, show.legend=FALSE) +
  geom_smooth(data= AB.D.4, aes(x=HannapH, y=Percent), method="lm", formula = y~x, se=FALSE,
              color="firebrick", linetype=3, size= 1.0, show.legend=FALSE)

AB.pH.day <- AB.pH.day + ggtitle("Day") + theme(plot.title=element_text(hjust=0.5, vjust=0.5, size=22))

AB.pH.day


#Nighttime
AB.pH.night <- ggplot(ABNight, aes(HannapH, Percent)) + labs(x="", y="") + xlim(6.0,10) +
  geom_point(size=5, aes(shape=Month), fill=ABNight$fill_color, color=ABNight$outline_color) + ylim(0,85)+
  scale_shape_manual(values=c(21, 25, 7, 24, 22 , 23)) +
  theme_bw() +
  theme(plot.margin =  margin(.5, .5, 0, .5, "cm"),
        axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(), axis.text.x  = element_text(size=16), axis.text.y  = element_text(size=16), axis.title  = element_text(size=16)) + theme(legend.position = "none")


#Nighttime
AB.pH.night<-AB.pH.night + geom_smooth(data= AB.N.1, aes(x=HannapH, y=Percent), method="lm", formula = y~x, se=FALSE,
                                   color="gray47", size= 1.0, show.legend=FALSE) +
  geom_smooth(data= AB.N.2, aes(x=HannapH, y=Percent), method="lm", formula = y~x, se=FALSE,
              color="gray47",linetype=3, size= 1.0, show.legend=FALSE) +
  geom_smooth(data= AB.N.3, aes(x=HannapH, y=Percent), method="lm", formula = y~x, se=FALSE,
              color="firebrick", size= 1.0, show.legend=FALSE) +
  geom_smooth(data= AB.N.4, aes(x=HannapH, y=Percent), method="lm", formula = y~x, se=FALSE,
              color="firebrick", linetype=3, size= 1.0, show.legend=FALSE)

AB.pH.night <- AB.pH.night + ggtitle("Night") + theme(plot.title=element_text(hjust=0.5, vjust=0.5, size=22))

AB.pH.night


figure.DayNightABpH<-ggarrange(AB.pH.day, AB.pH.night,labels=c("A", "B"),
                              font.label = list(size=20), ncol=2, nrow=1)

figure.DayNightABpH<-annotate_figure(figure.DayNightABpH, bottom = text_grob("pH (Total Units)", size=16, hjust=0.35, vjust = 0))

#Check
figure.DayNightABpH
#dev.off()


####################--------------------------------------------------------------
#Daytime and Nighttime Daily Max Temp by Abundance
####################--------------------------------------------------------------
AB.Temp.day <- ggplot(ABDay, aes(DailyMaxTemp, Percent)) + labs(x="", y="Mussel Cover (%)") + xlim(5,26) +
  geom_point(size=5, aes(shape=Month), fill=ABDay$fill_color, color=ABDay$outline_color) + ylim(0,85)+
  scale_shape_manual(values=c(21, 25, 7, 24, 22 , 23)) +
  theme_bw() +
  theme(plot.margin =  margin(.5, .5, 0, .5, "cm"),
        axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(), axis.text.x  = element_text(size=16), axis.text.y  = element_text(size=16), axis.title  = element_text(size=16)) + theme(legend.position = "none")


AB.Temp.day<-AB.Temp.day + geom_smooth(data= AB.D.1, aes(x=DailyMaxTemp, y=Percent), method="lm", formula = y~x, se=FALSE,
                                   color="gray47", size= 1.0, show.legend=FALSE) +
  geom_smooth(data= AB.D.2, aes(x=DailyMaxTemp, y=Percent), method="lm", formula = y~x, se=FALSE,
              color="gray47",linetype=3, size= 1.0, show.legend=FALSE) +
  geom_smooth(data= AB.D.3, aes(x=DailyMaxTemp, y=Percent), method="lm", formula = y~x, se=FALSE,
              color="firebrick", size= 1.0, show.legend=FALSE) +
  geom_smooth(data= AB.D.4, aes(x=DailyMaxTemp, y=Percent), method="lm", formula = y~x, se=FALSE,
              color="firebrick", linetype=3, size= 1.0, show.legend=FALSE)

AB.Temp.day <- AB.Temp.day + ggtitle("Day") + theme(plot.title=element_text(hjust=0.5, vjust=0.5, size=22))

AB.Temp.day


#Nighttime
AB.Temp.night <- ggplot(ABNight, aes(DailyMaxTemp, Percent)) + labs(x="", y="") + xlim(5,26) +
  geom_point(size=5, aes(shape=Month), fill=ABNight$fill_color, color=ABNight$outline_color) + ylim(0,85)+
  scale_shape_manual(values=c(21, 25, 7, 24, 22 , 23)) +
  theme_bw() +
  theme(plot.margin =  margin(.5, .5, 0, .5, "cm"),
        axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(), axis.text.x  = element_text(size=16), axis.text.y  = element_text(size=16), axis.title  = element_text(size=16)) + theme(legend.position = "none")


#Nighttime
AB.Temp.night<-AB.Temp.night + geom_smooth(data= AB.N.1, aes(x=DailyMaxTemp, y=Percent), method="lm", formula = y~x, se=FALSE, color="gray47", size= 1.0, show.legend=FALSE) +
  geom_smooth(data= AB.N.2, aes(x=DailyMaxTemp, y=Percent), method="lm", formula = y~x, se=FALSE,
              color="gray47",linetype=3, size= 1.0, show.legend=FALSE) +
  geom_smooth(data= AB.N.3, aes(x=DailyMaxTemp, y=Percent), method="lm", formula = y~x, se=FALSE,
              color="firebrick", size= 1.0, show.legend=FALSE) +
  geom_smooth(data= AB.N.4, aes(x=DailyMaxTemp, y=Percent), method="lm", formula = y~x, se=FALSE,
              color="firebrick", linetype=3, size= 1.0, show.legend=FALSE)

AB.Temp.night <- AB.Temp.night + ggtitle("Night") + theme(plot.title=element_text(hjust=0.5, vjust=0.5, size=22))

AB.Temp.night


figure.DayNightABTemp<-ggarrange(AB.Temp.day, AB.Temp.night,labels=c("C", "D"),
                               font.label = list(size=20), ncol=2, nrow=1)

figure.DayNightABTemp<-annotate_figure(figure.DayNightABTemp, bottom = text_grob("Daily Max. of Pool Temperatures (°C)", size=16, hjust=0.40, vjust = 0))

#Check
figure.DayNightABTemp
#dev.off()


#Making the 4 panel plot
figure.DayNightABpHTemp<-ggarrange(figure.DayNightABpH,figure.DayNightABTemp,
                                    common.legend = TRUE, legend = "right", font.label = list(size=20), ncol=1, nrow=2)

pdf("figure.DayNightABpHTemp.pdf",height=10,width=12)
figure.DayNightABpHTemp
dev.off()


####################--------------------------------------------------------------
#Figure 5 | Organize NEC Data for Plots
####################--------------------------------------------------------------
#Use MO2 Meta for MO2 plots and Abundance Meta for Abundance plots

#Getting colors correct for plotting
MO2_Meta <- MO2_Meta %>%
  mutate(
    fill_color = case_when(
      Treatment == "Unmanipulated" ~ "white",
      Treatment == "CO2 Addition" ~ "gray47",
      Treatment == "Warming" ~ "white",
      Treatment == "Warming + CO2" ~ "firebrick"
    ),
    outline_color = case_when(
      Treatment == "Unmanipulated" ~ "gray47",
      Treatment == "CO2 Addition" ~ "black",
      Treatment == "Warming" ~ "firebrick",
      Treatment == "Warming + CO2" ~ "black"
    )
  )

MRDayMussel<-filter(MO2_Meta, DayNight == "Day" )
MRNightMussel<-filter(MO2_Meta, DayNight == "Night")


MRDayMussel$Treatment<-factor(MRDayMussel$Treatment, levels = c("Unmanipulated", "CO2 Addition","Warming", "Warming + CO2"), labels=c("Unmanipulated", "CO2 Added","Warmed", "CO2 + Warmed"))
MRDayMussel$Month<-factor(MRDayMussel$Month, levels = c("March", "July", "September"), labels=c("March", "July","September"))


MR.D.1<-filter(MRDayMussel, Treatment== "Unmanipulated")
MR.D.2<-filter(MRDayMussel, Treatment== "CO2 Added")
MR.D.3<-filter(MRDayMussel, Treatment== "Warmed")
MR.D.4<-filter(MRDayMussel, Treatment== "CO2 + Warmed")

MRNightMussel$Treatment<-factor(MRNightMussel$Treatment, levels = c("Unmanipulated", "CO2 Addition","Warming", "Warming + CO2"), labels=c("Unmanipulated", "CO2 Added","Warmed", "CO2 + Warmed"))
MRNightMussel$Month<-factor(MRNightMussel$Month, levels = c("March", "July", "September"), labels=c("March", "July","September"))


MR.N.1<-filter(MRNightMussel, Treatment== "Unmanipulated")
MR.N.2<-filter(MRNightMussel, Treatment== "CO2 Added")
MR.N.3<-filter(MRNightMussel, Treatment== "Warmed")
MR.N.4<-filter(MRNightMussel, Treatment== "CO2 + Warmed")


#Getting colors correct for plotting - have to change borders in illustrator - not enough fillable shapes in R.
Ab_Meta <- Ab_Meta %>%
  mutate(
    fill_color = case_when(
      Treatment == "Unmanipulated" ~ "white",
      Treatment == "CO2 Addition" ~ "grey47",
      Treatment == "Warming" ~ "white",
      Treatment == "Warming + CO2" ~ "firebrick"
    ),
    outline_color = case_when(
      Treatment == "Unmanipulated" ~ "gray47",
      Treatment == "CO2 Addition" ~ "pink",
      Treatment == "Warming" ~ "firebrick",
      Treatment == "Warming + CO2" ~ "black"
    )
  )

ABDay<-filter(Ab_Meta, DayNight == "Day" )
ABNight<-filter(Ab_Meta, DayNight == "Night")

ABDay$Treatment<-factor(ABDay$Treatment, levels = c("Unmanipulated", "CO2 Addition", "Warming", "Warming + CO2"), labels=c("Unmanipulated", "CO2 Added", "Warmed", "CO2 Added + Warmed"))

ABDay$Month<-factor(ABDay$Month, levels = c("March","May", "June", "July", "August", "September"), labels = c("March","May", "June", "July", "Aug.", "Sept."))

ABNight$Treatment<-factor(ABNight$Treatment, levels = c("Unmanipulated", "CO2 Addition", "Warming", "Warming + CO2"), labels=c("Unmanipulated", "CO2 Added", "Warmed", "CO2 Added + Warmed"))

ABNight$Month<-factor(ABNight$Month, levels = c("March","May", "June", "July", "August", "September"), labels = c("March","May", "June", "July", "Aug.", "Sept."))


AB.D.1<-filter(ABDay, Treatment== "Unmanipulated")
AB.D.2<-filter(ABDay, Treatment== "CO2 Added")
AB.D.3<-filter(ABDay, Treatment== "Warmed")
AB.D.4<-filter(ABDay, Treatment== "CO2 Added + Warmed")

AB.N.1<-filter(ABNight, Treatment== "Unmanipulated")
AB.N.2<-filter(ABNight, Treatment== "CO2 Added")
AB.N.3<-filter(ABNight, Treatment== "Warmed")
AB.N.4<-filter(ABNight, Treatment== "CO2 Added + Warmed")

####################--------------------------------------------------------------
#Daytime and Nighttime NEC by MO2
####################--------------------------------------------------------------

#DAYTIME NEC BY MO2
MR.NEC.day<- ggplot(MRDayMussel, aes(MO2, NEC.mmol.m2.hr)) + labs(x="", y= expression(NEC~(mmol~CaCO[3]~m^{-2}~h^{-1}))) + xlim(0.5,4) + ylim(-6.0,9.5) +
  geom_point(size=5, aes(shape=Month), fill = MRDayMussel$fill_color, color=MRDayMussel$outline_color) + 
  scale_shape_manual(values=c(21, 24, 23)) +
  theme_bw() +
  theme(plot.margin =  margin(.5, .5, 0, .5, "cm"),
        axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(), axis.text.x  = element_text(size=16), axis.text.y  = element_text(size=16),
        axis.title  = element_text(size=16), legend.title  = element_text(size=16), legend.text=element_text(size=16)) + theme(legend.position = "none")

MR.NEC.day<-MR.NEC.day + geom_smooth(data= MR.D.1, aes(x=MO2, y=NEC.mmol.m2.hr), method="lm", formula = y~x, se=FALSE, color="gray47", linewidth= 1.0, show.legend=FALSE) +
  geom_smooth(data= MR.D.2, aes(x=MO2, y=NEC.mmol.m2.hr), method="lm", formula = y~x, se=FALSE,
              color="gray47", linetype=3, linewidth= 1.0, show.legend=FALSE) +
  geom_smooth(data= MR.D.3, aes(x=MO2, y=NEC.mmol.m2.hr), method="lm", formula = y~x, se=FALSE,
              color="firebrick", linewidth= 1.0, show.legend=FALSE) +
  geom_smooth(data= MR.D.4, aes(x=MO2, y=NEC.mmol.m2.hr), method="lm", formula = y~x, se=FALSE,
              color="firebrick", linetype=3, linewidth= 1.0, show.legend=FALSE)

MR.NEC.day <- MR.NEC.day + ggtitle("Day") + theme(plot.title=element_text(hjust=0.5, vjust=0.5, size=22))

MR.NEC.day


#NIGHTTIME NEC BY MO2
MR.NEC.night<- ggplot(MRNightMussel, aes(MO2, NEC.mmol.m2.hr)) + labs(x="", y="") + xlim(0.5,4) + ylim(-6.0,9.5) +
  geom_point(size=5, aes(shape=Month), fill = MRNightMussel$fill_color, color=MRNightMussel$outline_color) + 
  scale_shape_manual(values=c(21, 24, 23)) +
  theme_bw() +
  theme(plot.margin =  margin(.5, .5, 0, .5, "cm"),
        axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(), axis.text.x  = element_text(size=16), axis.text.y  = element_text(size=16),
        axis.title  = element_text(size=16), legend.title  = element_text(size=16), legend.text=element_text(size=16)) + theme(legend.position = "none")

MR.NEC.night<-MR.NEC.night + geom_smooth(data= MR.N.1, aes(x=MO2, y=NEC.mmol.m2.hr), method="lm", formula = y~x, se=FALSE, color="gray47", linewidth= 1.0, show.legend=FALSE) +
  geom_smooth(data= MR.N.2, aes(x=MO2, y=NEC.mmol.m2.hr), method="lm", formula = y~x, se=FALSE,
              color="gray47", linetype=3, linewidth= 1.0, show.legend=FALSE) +
  geom_smooth(data= MR.N.3, aes(x=MO2, y=NEC.mmol.m2.hr), method="lm", formula = y~x, se=FALSE,
              color="firebrick", linewidth= 1.0, show.legend=FALSE) +
  geom_smooth(data= MR.N.4, aes(x=MO2, y=NEC.mmol.m2.hr), method="lm", formula = y~x, se=FALSE,
              color="firebrick", linetype=3, linewidth= 1.0, show.legend=FALSE)

MR.NEC.night <- MR.NEC.night + ggtitle("Night") + theme(plot.title=element_text(hjust=0.5, vjust=0.5, size=22))

MR.NEC.night


figure.DayNightNECMO2<-ggarrange(MR.NEC.day, MR.NEC.night,labels=c("A", "B"),
                              font.label = list(size=20), ncol=2, nrow=1)

figure.DayNightNECMO2<-annotate_figure(figure.DayNightNECMO2, bottom = grid::textGrob(
                                label = expression(MO[2]~(mg~O[2]~g~h^{-1})),
                                 gp = grid::gpar(fontsize = 16), hjust=0.35, vjust = 0))

#quartz()
figure.DayNightNECMO2
#dev.off()

####################--------------------------------------------------------------
#Daytime and Nighttime NEC by Mussel Abundance
####################--------------------------------------------------------------
#Daytime NEC by Mussel Abundance
AB.NEC.day <- ggplot(ABDay, aes(Percent, NEC.mmol.m2.hr)) + labs(x="", y= expression(NEC~(mmol~CaCO[3]~m^{-2}~h^{-1}))) + xlim(0,85) + ylim(-6.0,9.5) +
  geom_point(size=5, aes(shape=Month), fill=ABDay$fill_color, color=ABDay$outline_color)  +
  scale_shape_manual(values=c(21, 25, 7, 24, 22 , 23)) +
  theme_bw() +
  theme(plot.margin =  margin(.5, .5, 0, .5, "cm"),
        axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(), axis.text.x  = element_text(size=16), axis.text.y  = element_text(size=16), axis.title  = element_text(size=16)) + theme(legend.position = "none")


AB.NEC.day<-AB.NEC.day + geom_smooth(data= AB.D.1, aes(x=Percent, y=NEC.mmol.m2.hr), method="lm", formula = y~x, se=FALSE, color="gray47", size= 1.0, show.legend=FALSE) +
  geom_smooth(data= AB.D.2, aes(x=Percent, y=NEC.mmol.m2.hr), method="lm", formula = y~x, se=FALSE,
              color="gray47",linetype=3, size= 1.0, show.legend=FALSE) +
  geom_smooth(data= AB.D.3, aes(x=Percent, y=NEC.mmol.m2.hr), method="lm", formula = y~x, se=FALSE,
              color="firebrick", size= 1.0, show.legend=FALSE) +
  geom_smooth(data= AB.D.4, aes(x=Percent, y=NEC.mmol.m2.hr), method="lm", formula = y~x, se=FALSE,
              color="firebrick", linetype=3, size= 1.0, show.legend=FALSE)

AB.NEC.day <- AB.NEC.day + ggtitle("Day") + theme(plot.title=element_text(hjust=0.5, vjust=0.5, size=22))

AB.NEC.day


#Nighttime NEC by Mussel Abundance
AB.NEC.night <- ggplot(ABNight, aes(Percent,NEC.mmol.m2.hr)) + labs(x="", y="") + xlim(0,85) + ylim(-6.0,9.5) +
  geom_point(size=5, aes(shape=Month), fill=ABNight$fill_color, color=ABNight$outline_color) +
  scale_shape_manual(values=c(21, 25, 7, 24, 22 , 23)) +
  theme_bw() +
  theme(plot.margin =  margin(.5, .5, 0, .5, "cm"),
        axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(), axis.text.x  = element_text(size=16), axis.text.y  = element_text(size=16), axis.title  = element_text(size=16)) + theme(legend.position = "none")


#Nighttime
AB.NEC.night<-AB.NEC.night + geom_smooth(data= AB.N.1, aes(x=Percent, y=NEC.mmol.m2.hr), method="lm", formula = y~x, se=FALSE, color="gray47", size= 1.0, show.legend=FALSE) +
  geom_smooth(data= AB.N.2, aes(x=Percent, y=NEC.mmol.m2.hr), method="lm", formula = y~x, se=FALSE,
              color="gray47",linetype=3, size= 1.0, show.legend=FALSE) +
  geom_smooth(data= AB.N.3, aes(x=Percent, y=NEC.mmol.m2.hr), method="lm", formula = y~x, se=FALSE,
              color="firebrick", size= 1.0, show.legend=FALSE) +
  geom_smooth(data= AB.N.4, aes(x=Percent, y=NEC.mmol.m2.hr), method="lm", formula = y~x, se=FALSE,
              color="firebrick", linetype=3, size= 1.0, show.legend=FALSE)

AB.NEC.night <- AB.NEC.night + ggtitle("Night") + theme(plot.title=element_text(hjust=0.5, vjust=0.5, size=22))

AB.night

#Combining plots together
figure.DayNightNECAB<-ggarrange(AB.NEC.day, AB.NEC.night,labels=c("C", "D"),
                               font.label = list(size=20), ncol=2, nrow=1)

figure.DayNightNECAB<-annotate_figure(figure.DayNightNECAB, bottom = text_grob("Mussel Percent Cover (%)", size=16, hjust=0.40, vjust = 0))

#Check
figure.DayNightNECAB
#dev.off()


#Making the 4 panel plot
figure.DayNightNECMO2AB<-ggarrange(figure.DayNightNECMO2,figure.DayNightNECAB,
                                  font.label = list(size=20), ncol=1, nrow=2)

pdf("figure.DayNightNECMO2AB.pdf",height=10,width=12)
figure.DayNightNECMO2AB
dev.off()


####################--------------------------------------------------------------
#Supplementary Figure 1 | Average Abundance Across Months and Pools
####################--------------------------------------------------------------

Full_Comm_Month$Month<-factor(Full_Comm_Month$Month, levels = c("March", "May", "June", "July", "August", "September"))

Full_Comm_Month$Treatment<-factor(Full_Comm_Month$Treatment, levels = c("Unmanipulated", "CO2 Added", "Warmed", "CO2 Added + Warmed"))

Full_Comm_Month$Species<-factor(Full_Comm_Month$Species, levels = c("Bare Rock","Barnacles","Dead Barnacles", "Mytilus trossulus","Dead Mussels", "Coralline Algae","Crustose Coralline", "Other Sessile Calcifying","Other Sessile Non-Calcifying", "Brown Algae","Green Algae","Red Algae"),
                                labels =c("Bare Rock", "Barnacles", "Dead Barnacles","Mytilus trossulus","Dead Mussels","Coralline Algae","Crustose Algae", "Other Sessile Calcifying","Other Sessile Non-Calcifying", 
                                          "Brown Algae","Green Algae","Red Algae")) 
Full_Comm_Month$Treatment = factor(Full_Comm_Month$Treatment, labels=c(
  "Unmanipulated",
  "CO[2]~Added",
  "Warmed",
  "CO[2]~Added + Warmed"))

#Figure by month sectioned by month
Comm.bar_Month<- ggplot(Full_Comm_Month, aes(fill = Species, x=Month, y = avg_percent_cover)) + ylim(0,135)+
  geom_col(position="stack", width=0.7) + 
  theme(axis.text.x = element_text(angle = 45, size = 14, color = "black", hjust=1, face= "bold"), axis.title.x = element_text(size = 16, face = "bold"), 
        axis.title.y = element_text(size = 16, face = "bold"), legend.title = element_text(size = 16, face = "bold"), 
        legend.text = element_text(size = 12, face="bold", colour = "black"), legend.text.align = 0,
        axis.text.y = element_text(colour = "black", size = 12, face = "bold"), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.background = element_blank(), axis.line = element_line(colour = "black"), plot.margin = margin(2, 0.5, 0.5, 2, "cm")) + labs(x="Month", y="Average Percent Cover") +
  scale_fill_manual(values=c("gray", "#0F8299", "#7ABECC", "#3E9FB3", "#B8DEE6", "#CC7A88", "#B33E52","#99600F", "#B3823E","#CCAA7A", "#A3CC7A", "#990F26")) + facet_grid(~ Treatment, labeller = label_parsed) + theme(strip.text = element_text(size=16))                                                                                                                      

Comm.bar_Month

####################--------------------------------------------------------------
#Supplementary Figure 2 | Organize Temperature Data for PCA of Thermal Metrics
####################--------------------------------------------------------------
#DO NOT FORGET***************Reorder treatments
DayT$Treatment<-factor(DayT$Treatment, levels = c("Unmanipulated", "Warming", "CO2 Addition", "Warming + CO2"))
NightT$Treatment<-factor(NightT$Treatment, levels = c("Unmanipulated", "Warming", "CO2 Addition", "Warming + CO2"))

#Make the PCA
DayPCA <- prcomp(DayT[,c(5:22)], scale = TRUE, center = TRUE)
NightPCA <- prcomp(NightT[,c(5:22)], scale = TRUE, center = TRUE)

# Proportion of data explained by each axis
summary(DayPCA) #80.0% PC1 and 18.0% PC2
summary(NightPCA) #76.7% PC1 and 18.4% PC2


#Daytime PCA on Temperature metrics
DayPCA<- fviz_pca_biplot(DayPCA, xlab = "PC1 (80.0%)", ylab = "PC2 (18.0%)", geom.ind="point", pointsize=2.5, col.var="black", title="Daytime Tide Pool Temperatures", repel=TRUE, col.ind=DayT$Treatment, legend.title="Treatment") +
  scale_shape_manual(values=c(1, 1, 16, 16), labels=c("Unmanipulated",
                                                      "Warming",
                                                      "CO2 Addition" = bquote(CO[2]~"Addition"),
                                                      "Warming + CO2" = bquote("Warming + CO" [2])))+  
  scale_color_manual(values=c("gray47", "firebrick", "gray47", "firebrick"), labels=c("Unmanipulated",
                                                                                      "Warming",
                                                                                      "CO2 Addition" = bquote(CO[2]~"Addition"),
                                                                                      "Warming + CO2" = bquote("Warming + CO" [2]))) +  theme(plot.margin =  margin(.5, .5, .5, .5, "cm"), axis.line = element_line(colour = "black"), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border = element_blank(), panel.background = element_blank(), axis.text.x  = element_text(size=16), axis.text.y  = element_text(size=16), axis.title  = element_text(size=16), legend.title  = element_text(size=16), legend.text=element_text(size=14), plot.title=element_text(size=16, face="bold")) 

DayPCA


#Nighttime PCA on Temperature metrics
NightPCA<- fviz_pca_biplot(NightPCA, xlab = "PC1 (76.7%)", ylab = "PC2 (18.4%)", geom.ind="point", pointsize=2.5, col.var="black", title="Nighttime Tide Pool Temperatures", repel=TRUE, col.ind=NightT$Treatment, legend.title="Treatment") +
  scale_shape_manual(values=c(1, 1, 16, 16), labels=c("Unmanipulated",
                                                      "Warming",
                                                      "CO2 Addition" = bquote(CO[2]~"Addition"),
                                                      "Warming + CO2" = bquote("Warming + CO" [2])))+  
  scale_color_manual(values=c("gray47", "firebrick", "gray47", "firebrick"), labels=c("Unmanipulated",
                                                                                      "Warming",
                                                                                      "CO2 Addition" = bquote(CO[2]~"Addition"),
                                                                                      "Warming + CO2" = bquote("Warming + CO" [2]))) + theme(plot.margin =  margin(.5, 1, .5, .5, "cm"), axis.line = element_line(colour = "black"), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border = element_blank(), panel.background = element_blank(), axis.text.x  = element_text(size=16), axis.text.y  = element_text(size=16), axis.title  = element_text(size=16), legend.title  = element_text(size=16), legend.text=element_text(size=14), plot.title=element_text(size=16, face="bold"))

NightPCA


figure.DayNight.PCA<-ggarrange(DayPCA, NightPCA, labels=c("A", "B"),
                               common.legend = TRUE, legend = "top", font.label = list(size=20), ncol=1, nrow=2)


pdf("SuppFigTempPCA.pdf",height=11,width=8)
figure.DayNight.PCA
dev.off()


####################--------------------------------------------------------------
#Supplementary Figure 3 | Daytime and Nighttime NEC by pH and Daily Max. Temp
####################--------------------------------------------------------------
####################--------------------------------------------------------------
#Daytime and Nighttime Abundance by pH
####################--------------------------------------------------------------
#Daytime NEC by pH
NEC.pH.day <- ggplot(Day, aes(HannapH,  NEC.mmol.m2.hr)) + labs(x="", y=expression(NEC~(mmol~CaCO[3]~m^{-2}~h^{-1}))) + xlim(6.0,10) + ylim(-9.5,9.5) +
  geom_point(size=5, aes(shape=Month), fill=Day$fill_color, color=Day$outline_color) + 
  scale_shape_manual(values=c(21, 25, 7, 24, 22 , 23)) +
  theme_bw() +
  theme(plot.margin =  margin(.5, .5, 0, .5, "cm"),
        axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(), axis.text.x  = element_text(size=16), axis.text.y  = element_text(size=16), axis.title  = element_text(size=16)) + theme(legend.position = "none")


NEC.pH.day<-NEC.pH.day + geom_smooth(data= NEC.D.1, aes(x=HannapH, y=NEC.mmol.m2.hr), method="lm", formula = y~x, se=FALSE, color="gray47", size= 1.0, show.legend=FALSE) +
  geom_smooth(data= NEC.D.2, aes(x=HannapH, y=NEC.mmol.m2.hr), method="lm", formula = y~x, se=FALSE,
              color="gray47",linetype=3, size= 1.0, show.legend=FALSE) +
  geom_smooth(data= NEC.D.3, aes(x=HannapH, y=NEC.mmol.m2.hr), method="lm", formula = y~x, se=FALSE,
              color="firebrick", size= 1.0, show.legend=FALSE) +
  geom_smooth(data= NEC.D.4, aes(x=HannapH, y=NEC.mmol.m2.hr), method="lm", formula = y~x, se=FALSE,
              color="firebrick", linetype=3, size= 1.0, show.legend=FALSE)

NEC.pH.day <- NEC.pH.day + ggtitle("Day") + theme(plot.title=element_text(hjust=0.5, vjust=0.5, size=22))

NEC.pH.day


#Nighttime NEC by pH
NEC.pH.night <- ggplot(Night, aes(HannapH,  NEC.mmol.m2.hr)) + labs(x="", y="") + xlim(6.0,10) + ylim(-9.5,9.5) +
  geom_point(size=5, aes(shape=Month), fill=Night$fill_color, color=Night$outline_color) + 
  scale_shape_manual(values=c(21, 25, 7, 24, 22 , 23)) +
  theme_bw() +
  theme(plot.margin =  margin(.5, .5, 0, .5, "cm"),
        axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(), axis.text.x  = element_text(size=16), axis.text.y  = element_text(size=16), axis.title  = element_text(size=16)) + theme(legend.position = "none")


NEC.pH.night<-NEC.pH.night + geom_smooth(data= NEC.N.1, aes(x=HannapH, y=NEC.mmol.m2.hr), method="lm", formula = y~x, se=FALSE, color="gray47", size= 1.0, show.legend=FALSE) +
  geom_smooth(data= NEC.N.2, aes(x=HannapH, y=NEC.mmol.m2.hr), method="lm", formula = y~x, se=FALSE,
              color="gray47",linetype=3, size= 1.0, show.legend=FALSE) +
  geom_smooth(data= NEC.N.3, aes(x=HannapH, y=NEC.mmol.m2.hr), method="lm", formula = y~x, se=FALSE,
              color="firebrick", size= 1.0, show.legend=FALSE) +
  geom_smooth(data= NEC.N.4, aes(x=HannapH, y=NEC.mmol.m2.hr), method="lm", formula = y~x, se=FALSE,
              color="firebrick", linetype=3, size= 1.0, show.legend=FALSE)

NEC.pH.night <- NEC.pH.night + ggtitle("Night") + theme(plot.title=element_text(hjust=0.5, vjust=0.5, size=22))

NEC.pH.night


figure.DayNightNECpH<-ggarrange(NEC.pH.day, NEC.pH.night, labels=c("A", "B"),
                                  font.label = list(size=20), ncol=2, nrow=1)

figure.DayNightNECpH<-annotate_figure(figure.DayNightNECpH, bottom = text_grob("pH (Total Units)", size=16, hjust=0.4, vjust = 0))


figure.DayNightNECpH


####################--------------------------------------------------------------
#Daytime and Nighttime NEC by Daily Max. Temp
####################--------------------------------------------------------------

#Daytime NEC by Max Temp
NEC.Temp.day <- ggplot(Day, aes(DailyMaxTemp,  NEC.mmol.m2.hr)) + labs(x="", y=expression(NEC~(mmol~CaCO[3]~m^{-2}~h^{-1}))) + xlim(5,26) + ylim(-9.5,9.5) +
  geom_point(size=5, aes(shape=Month), fill=Day$fill_color, color=Day$outline_color) + 
  scale_shape_manual(values=c(21, 25, 7, 24, 22 , 23)) +
  theme_bw() +
  theme(plot.margin =  margin(.5, .5, 0, .5, "cm"),
        axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(), axis.text.x  = element_text(size=16), axis.text.y  = element_text(size=16), axis.title  = element_text(size=16)) + theme(legend.position = "none")


NEC.Temp.day<-NEC.Temp.day + geom_smooth(data= NEC.D.1, aes(x=DailyMaxTemp, y=NEC.mmol.m2.hr), method="lm", formula = y~x, se=FALSE, color="gray47", size= 1.0, show.legend=FALSE) +
  geom_smooth(data= NEC.D.2, aes(x=DailyMaxTemp, y=NEC.mmol.m2.hr), method="lm", formula = y~x, se=FALSE,
              color="gray47",linetype=3, size= 1.0, show.legend=FALSE) +
  geom_smooth(data= NEC.D.3, aes(x=DailyMaxTemp, y=NEC.mmol.m2.hr), method="lm", formula = y~x, se=FALSE,
              color="firebrick", size= 1.0, show.legend=FALSE) +
  geom_smooth(data= NEC.D.4, aes(x=DailyMaxTemp, y=NEC.mmol.m2.hr), method="lm", formula = y~x, se=FALSE,
              color="firebrick", linetype=3, size= 1.0, show.legend=FALSE)

NEC.Temp.day <- NEC.Temp.day + ggtitle("Day") + theme(plot.title=element_text(hjust=0.5, vjust=0.5, size=22))

NEC.Temp.day


#Nighttime NEC by Max Temp
NEC.Temp.night <- ggplot(Night, aes(DailyMaxTemp,  NEC.mmol.m2.hr)) + labs(x="", y="") + xlim(5,26) + ylim(-9.5,9.5) +
  geom_point(size=5, aes(shape=Month), fill=Night$fill_color, color=Night$outline_color) + 
  scale_shape_manual(values=c(21, 25, 7, 24, 22 , 23)) +
  theme_bw() +
  theme(plot.margin =  margin(.5, .5, 0, .5, "cm"),
        axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(), axis.text.x  = element_text(size=16), axis.text.y  = element_text(size=16), axis.title  = element_text(size=16)) + theme(legend.position = "none")


NEC.Temp.night<-NEC.Temp.night + geom_smooth(data= NEC.N.1, aes(x=DailyMaxTemp, y=NEC.mmol.m2.hr), method="lm", formula = y~x, se=FALSE, color="gray47", size= 1.0, show.legend=FALSE) +
  geom_smooth(data= NEC.N.2, aes(x=DailyMaxTemp, y=NEC.mmol.m2.hr), method="lm", formula = y~x, se=FALSE,
              color="gray47",linetype=3, size= 1.0, show.legend=FALSE) +
  geom_smooth(data= NEC.N.3, aes(x=DailyMaxTemp, y=NEC.mmol.m2.hr), method="lm", formula = y~x, se=FALSE,
              color="firebrick", size= 1.0, show.legend=FALSE) +
  geom_smooth(data= NEC.N.4, aes(x=DailyMaxTemp, y=NEC.mmol.m2.hr), method="lm", formula = y~x, se=FALSE,
              color="firebrick", linetype=3, size= 1.0, show.legend=FALSE)

NEC.Temp.night <- NEC.Temp.night + ggtitle("Night") + theme(plot.title=element_text(hjust=0.5, vjust=0.5, size=22))

NEC.Temp.night


figure.DayNightNECTemp<-ggarrange(NEC.Temp.day, NEC.Temp.night, labels=c("C", "D"),
                                font.label = list(size=20), ncol=2, nrow=1)

figure.DayNightNECTemp<-annotate_figure(figure.DayNightNECTemp, bottom = text_grob("Daily Max. of Pool Temperatures (°C) ", size=16, hjust=0.4, vjust = 0))


figure.DayNightNECTemp


#Making the 4 panel plot
figure.DayNightNECphTemp<-ggarrange(figure.DayNightNECpH,figure.DayNightNECTemp,
                  common.legend = TRUE, legend = "right", font.label = list(size=20), ncol=1, nrow=2)

pdf("figure.DayNightNECphTemp.pdf",height=10,width=12)
figure.DayNightNECphTemp
dev.off()


####################--------------------------------------------------------------
#Supplementary Figure 4 | Saturation of Aragonite and Calcite
####################--------------------------------------------------------------
####################--------------------------------------------------------------
#Day Aragonite by MONTH
####################--------------------------------------------------------------

Arg.day<-Day%>%
  ggplot(aes(x=Month, y=OmegaAragonite, fill=Treatment, col=Treatment)) + labs(x="",y=expression(Omega["Aragonite"])) + ylim(0, 11.5) +
  geom_boxplot(position=position_dodge(0.85), pch=21, width = 0.75)  + geom_point(position=position_jitterdodge(jitter.width=0, dodge.width = 0.85), pch=21, show.legend = F) +
  scale_fill_manual(name="Treatment", values=c("white","gray47", "white", "firebrick"), 
                    labels=c("Unmanipulated",
                             "CO2 Added" = bquote(CO[2]~"Added"),
                             "Warmed",
                             "CO2 Added + Warmed" = bquote(CO[2]~"Added + Warmed"))) +
  scale_color_manual(name="Treatment", values=c("gray47", "black", "firebrick", "black"),
                     labels=c("Unmanipulated",
                              "CO2 Added" = bquote(CO[2]~"Added"),
                              "Warmed",
                              "CO2 Added + Warmed" = bquote(CO[2]~"Added + Warmed")))+
  theme_bw() +
  theme(plot.margin =  margin(.5, .5, 0, .5, "cm"),
        axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(), axis.text.x  = element_text(size=16), axis.text.y  = element_text(size=16),
        axis.title  = element_text(size=16)) + theme(legend.position = "top")+ geom_vline(xintercept=1.5, linetype="dashed", color = "gray70")

Arg.day

Arg.day<- Arg.day + ggtitle("Day") + theme(plot.title=element_text(hjust=0.5, vjust=0.5, size=24))



####################--------------------------------------------------------------
##Night Aragonite by MONTH
####################--------------------------------------------------------------

Arg.night<-Night%>%
  ggplot(aes(x=Month, y=OmegaAragonite, fill=Treatment, col=Treatment)) + labs(x="",y="") + ylim(0, 11.5) +
  geom_boxplot(position=position_dodge(0.85), pch=21, width = 0.75) + geom_point(position=position_jitterdodge(jitter.width=0, dodge.width = 0.85), pch=21, show.legend = F) +
  scale_fill_manual(name="Treatment", values=c("white","gray47", "white", "firebrick"), 
                    labels=c("Unmanipulated",
                             "CO2 Added" = bquote(CO[2]~"Added"),
                             "Warmed",
                             "CO2 Added + Warmed" = bquote(CO[2]~"Added + Warmed"))) +
  scale_color_manual(name="Treatment", values=c("gray47", "black", "firebrick", "black"),
                     labels=c("Unmanipulated",
                              "CO2 Added" = bquote(CO[2]~"Added"),
                              "Warmed",
                              "CO2 Added + Warmed" = bquote(CO[2]~"Added + Warmed")))+
  theme_bw() +
  theme(plot.margin =  margin(.5, .5, 0, .5, "cm"),
        axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(), axis.text.x  = element_text(size=16), axis.text.y  = element_text(size=16),
        axis.title  = element_text(size=16)) + theme(legend.position = "top") +
  labs(x ="", y = "") + geom_vline(xintercept=1.5, linetype="dashed", color = "gray70") 

Arg.night 

Arg.night <- Arg.night + ggtitle("Night") + theme(plot.title=element_text(hjust=0.5, vjust=0.5, size=24))



#Both together
figure.DayNight.Arg<-ggarrange(Arg.day,Arg.night, labels=c("A","B"), common.legend = TRUE,legend = "top",
                               font.label = list(size=20), ncol=2, nrow=1)

figure.DayNight.Arg<-annotate_figure(figure.DayNight.Arg, bottom = text_grob("", size=16, hjust=0.8, vjust = -1.3))

#pdf("ArgDayNight.pdf",height=4,width=12)
figure.DayNight.Arg
#dev.off()

####################--------------------------------------------------------------
#Day Calcite by MONTH
####################--------------------------------------------------------------

Cal.day<-Day%>%
  ggplot(aes(x=Month, y=OmegaCalcite, fill=Treatment, col=Treatment)) + labs(x="",y=expression(Omega["Calcite"])) +
  geom_boxplot(position=position_dodge(0.85), pch=21, width = 0.75) + ylim(0,11.5) +  geom_point(position=position_jitterdodge(jitter.width=0, dodge.width = 0.85), pch=21, show.legend = F) +
  scale_fill_manual(name="Treatment", values=c("white","gray47", "white", "firebrick"), 
                    labels=c("Unmanipulated",
                             "CO2 Added" = bquote(CO[2]~"Added"),
                             "Warmed",
                             "CO2 Added + Warmed" = bquote(CO[2]~"Added + Warmed"))) +
  scale_color_manual(name="Treatment", values=c("gray47", "black", "firebrick", "black"),
                     labels=c("Unmanipulated",
                              "CO2 Added" = bquote(CO[2]~"Added"),
                              "Warmed",
                              "CO2 Added + Warmed" = bquote(CO[2]~"Added + Warmed")))+
  theme_bw() +
  theme(plot.margin =  margin(.5, .5, 0, .5, "cm"),
        axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(), axis.text.x  = element_text(size=16), axis.text.y  = element_text(size=16),
        axis.title  = element_text(size=16)) + theme(legend.position = "none") + geom_vline(xintercept=1.5, linetype="dashed", color = "gray70")

Cal.day

Cal.day<- Cal.day + ggtitle("Day") + theme(plot.title=element_text(hjust=0.5, vjust=0.5, size=24))



####################--------------------------------------------------------------
##Night Calcite by MONTH
####################--------------------------------------------------------------

Cal.night<-Night%>%
  ggplot(aes(x=Month, y=OmegaCalcite, fill=Treatment, col=Treatment)) + labs(x="",y="") +
  geom_boxplot(position=position_dodge(0.85), pch=21, show.legend = T, width = 0.75) + ylim(0,11.5) +  geom_point(position=position_jitterdodge(jitter.width=0, dodge.width = 0.85), pch=21, show.legend = F) +
  scale_fill_manual(name="Treatment", values=c("white","gray47", "white", "firebrick"), 
                    labels=c("Unmanipulated",
                             "CO2 Added" = bquote(CO[2]~"Added"),
                             "Warmed",
                             "CO2 Added + Warmed" = bquote(CO[2]~"Added + Warmed"))) +
  scale_color_manual(name="Treatment", values=c("gray47", "black", "firebrick", "black"),
                     labels=c("Unmanipulated",
                              "CO2 Added" = bquote(CO[2]~"Added"),
                              "Warmed",
                              "CO2 Added + Warmed" = bquote(CO[2]~"Added + Warmed")))+
  theme_bw() +
  theme(plot.margin =  margin(.5, .5, 0, .5, "cm"),
        axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(), axis.text.x  = element_text(size=16)) + theme(legend.position = "none")  + geom_vline(xintercept=1.5, linetype="dashed", color = "gray70")

Cal.night 

Cal.night <- Cal.night + ggtitle("Night") + theme(plot.title=element_text(hjust=0.5, vjust=0.5, size=24))



#Both Calcite together
figure.DayNight.Cal<-ggarrange(Cal.day, Cal.night,labels=c("C","D"),
                               font.label = list(size=20), ncol=2, nrow=1)


figure.DayNight.Cal<-annotate_figure(figure.DayNight.Cal, bottom = text_grob("Time (Month)", size=16, hjust=1.4, vjust = -1.1))

pdf("CalDayNight.pdf",height=4,width=12)

figure.DayNight.Cal

dev.off()


#Making the 4 panel plot
figure.DayNightArgCal<-ggarrange(figure.DayNight.Arg,figure.DayNight.Cal, common.legend=TRUE, legend="top",
                                   font.label = list(size=20), ncol=1, nrow=2)

pdf("figure.DayNightArgCal.pdf",height=10,width=12)
figure.DayNightArgCal
dev.off()

