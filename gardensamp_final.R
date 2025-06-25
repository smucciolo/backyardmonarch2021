#Monarch presence in suburban gardens on 3 milkweed species
#Germeroth & Mucciolo et al.
  #GLMM statistics & figures
  #Updated 6.24.2025

#load libraries
library(tidyverse)
library(glmmTMB)
library(DHARMa)
library(deeptime)
library(ggpubr)

#grab raw data
raw<-read.csv("https://raw.githubusercontent.com/lmgermeroth/Garden-sampling-SU21/main/backyard_3.9.23.csv")

# Data Cleaning ####

#replace "FLOWERING " with "FLOWERING"
raw[which(raw$PHENOLOGY == "FLOWERING "), "PHENOLOGY"] <- "FLOWERING"
#check to see if it is fixed
unique(raw$PHENOLOGY)

#changing variable types AND standardizing continuous variables 
clean <- raw  %>% 
  dplyr::mutate(
    PHENOLOGY = as.factor(PHENOLOGY),
    LOCATION = as.factor(LOCATION),
    FLOW_PLANT_CAT = as.factor(FLOW_PLANT_CAT),
    FOREST = as.factor(FOREST),
    SPECIES = as.factor(SPECIES),
    WEEK = as.factor(WEEK),
    HEIGHT.std = as.numeric(scale(HEIGHT)),
    PRED_WOUT_ANT_TOT.std = as.numeric(scale(PRED_WOUT_ANT_TOT)),
    ANT_TOT.std = as.numeric(scale(ANT_TOT)),
    APH_NER.std = as.numeric(scale(APH_NER)),
    MYZ_ASC.std = as.numeric(scale(MYZ_ASC))
  )

#new dataset with only peak monarch season included (weeks 4-10)
clean$WEEK <- as.numeric(clean$WEEK) #change to number to filter
peak <- clean %>%
  filter(between(WEEK, 3, 12))
unique(peak$WEEK)
clean$WEEK<-as.factor(clean$WEEK)
peak$WEEK<-as.factor(peak$WEEK)
#changing back to factor in both datasets

#simplifying phenology categories
peak$SIMPLE_PHEN<-peak$PHENOLOGY
peak <- peak %>% 
  mutate(SIMPLE_PHEN = str_replace_all(SIMPLE_PHEN, "FLOW_DEV", "PRE_FLOW"),
         SIMPLE_PHEN=str_replace_all(SIMPLE_PHEN, "VEG","PRE_FLOW"),
         SIMPLE_PHEN=str_replace_all(SIMPLE_PHEN, "FRUIT_DEV","POST_FLOW"),
         SIMPLE_PHEN=str_replace_all(SIMPLE_PHEN, "FRUIT_MATURE","PRE_FLOW"))
unique(peak$SIMPLE_PHEN)

#are there any NA/missing values? 
sapply(
  peak[, c(
    "EGG_TOT", 
    "SPECIES", "HEIGHT.std", "SIMPLE_PHEN",
    "PRED_WOUT_ANT_TOT.std", "ANT_TOT.std", "APH_NER.std","MYZ_ASC.std"
  )], 
  function(x) sum(is.na(x))
)
#yes, height is missing 4 values - remove them
peak.noNA<-filter(peak,peak$HEIGHT.std !="NA")


#Summary statistics ####

#how many eggs found on each species?
raw %>% count(SPECIES, EGG_TOT)
#INCARNATA
(68*1)+(25*2)+(22*3)+(10*4)+(9*5)+(4*6)+(2*7)+(3*8)+(2*9)+(10*1)+(14*2)
  #387
#SYRIACA, eggs
95+(43*2)+(16*3)+(4*4)+(5*5)+(4*6)+(7*1)+(9*2)
  #319
#TUBEROSA, eggs
19+(8*2)+3
  #38

#how may larvae found on each species?
raw %>% count(SPECIES, LARV_TOT)
#INCARNATA, larvae
47+(10*2)+3+(4*5)
  #90
#SYRIACA, larvae
74+(18*2)+(3*9)+4+5
  #146
#TUBEROSA, larvae
18+10+6
  #34

#General notes about models ####

#for both eggs and larvae, made 3 models:
  #global: all the predictors of interest
  #plant: focus on plant characteristics (species, height, phenology)
  #community: focus on arthropod interactions

#all of the following models used peak season data only

#mean<var for both response variables --> negative binomial distribution
mean(peak.noNA$EGG_TOT)
var(peak.noNA$EGG_TOT)
mean(peak.noNA$LARV_TOT)
var(peak.noNA$LARV_TOT)

#glmmTMB has multiple negative binomial families: 
  #nbinom1 & nbinom2
  #will check which is a better fit in the following code

#random effects: week and location
  #we expect these to impact monarch presence, and want to account for that 

#Egg global model ####
egg.global.nb1<-glmmTMB(EGG_TOT~SPECIES+HEIGHT.std+SIMPLE_PHEN+
                               (PRED_WOUT_ANT_TOT.std+ANT_TOT.std+
                                  APH_NER.std+MYZ_ASC.std)*SPECIES+
                               (1|LOCATION)+
                               (1|WEEK),
                             data=peak.noNA,
                             family=nbinom1)
summary(egg.global.nb1)

#which family is best? 
  #graph fitted values vs squared residuals
plot(fitted(egg.global.nb1),(residuals(egg.global.nb1))^2)
  #quadratic relationship --> nbinom2 is better! 
  #note: this plot looks essentially the same whether the model uses nbinom1 or nbinom2

#compare between models to double check
#make model with nb2
egg.global.nb2<-glmmTMB(EGG_TOT~SPECIES+HEIGHT.std+SIMPLE_PHEN+
                          (PRED_WOUT_ANT_TOT.std+ANT_TOT.std+
                             APH_NER.std+MYZ_ASC.std)*SPECIES+
                          (1|LOCATION)+
                          (1|WEEK),
                        data=peak.noNA,
                        family=nbinom2)

#check fit between the two
AIC(egg.global.nb1,egg.global.nb2)
logLik(egg.global.nb1)
logLik(egg.global.nb2)
  #very minimal difference between the two, so going to choose nb2 due to quadratic appearance
  #(difference suggests nb2 fits better anyway)

#model diagnostics
egg.global.output <- simulateResiduals(egg.global.nb2)
plot(egg.global.output)
  #no overdispersion or residual patterns
  #some outliers present (red asterisk), but outlier test n.s.

#Egg community model ####
egg.community.nb1<-glmmTMB(EGG_TOT~(PRED_WOUT_ANT_TOT.std+ANT_TOT.std+
                                      APH_NER.std+MYZ_ASC.std)*SPECIES+
                             (1|LOCATION)+
                             (1|WEEK),
                           data=peak.noNA,
                           family=nbinom1)
summary(egg.community.nb1)

#which family is best? 
plot(fitted(egg.community.nb1),(residuals(egg.community.nb1))^2)
  #still quadratic --> nbinom2

#compare between models to double check
#make model with nb2
egg.community.nb2<-glmmTMB(EGG_TOT~(PRED_WOUT_ANT_TOT.std+ANT_TOT.std+
                                      APH_NER.std+MYZ_ASC.std)*SPECIES+
                             (1|LOCATION)+
                             (1|WEEK),
                           data=peak.noNA,
                           family=nbinom2)

#check fit between the two
AIC(egg.community.nb1,egg.community.nb2)
logLik(egg.community.nb1)
logLik(egg.community.nb2)
  #suggests nb2 fits better too

#model diagnostics
egg.comm.output <- simulateResiduals(egg.community.nb2)
plot(egg.comm.output)
#not overdispersed, no residual pattern, no significant outliers

#Egg plant model ####
egg.plant.nb1<-glmmTMB(EGG_TOT~SPECIES*(HEIGHT.std)+SIMPLE_PHEN+(1|LOCATION)+(1|WEEK),
                       data=peak.noNA,
                       family=nbinom1)
summary(egg.plant.nb1)

#which family is best? 
plot(fitted(egg.plant.nb1),(residuals(egg.plant.nb1))^2)
#still (very slightly) quadratic --> nbinom2

#compare between models to check
egg.plant.nb2<-glmmTMB(EGG_TOT~SPECIES*(HEIGHT.std)+SIMPLE_PHEN+(1|LOCATION)+(1|WEEK),
                       data=peak.noNA,
                       family=nbinom2)

#check fit between the two
AIC(egg.plant.nb1,egg.plant.nb2)
logLik(egg.plant.nb1)
logLik(egg.plant.nb2)
  #suggests nb2 still better

#model diagnostics 
egg.plant.output <- simulateResiduals(egg.plant.nb2)
plot(egg.plant.output)
  #no overdispersion, outliers, or significant pattern in residuals

#Egg model comparison ####
AIC(egg.global.nb2,egg.community.nb2,egg.plant.nb2)
  #community model has lowest AIC, so will be used as final model

summary(egg.community.nb2)

#Larvae global model ####
larv.global.nb1<-glmmTMB(LARV_TOT~SPECIES+HEIGHT.std+SIMPLE_PHEN+
                               (PRED_WOUT_ANT_TOT.std+ANT_TOT.std+
                                  APH_NER.std+MYZ_ASC.std)*SPECIES+
                               (1|LOCATION)+
                               (1|WEEK),
                             data=peak.noNA,
                             family=nbinom1)
summary(larv.global.nb1)

#which family is best? 
plot(fitted(larv.global.nb1),(residuals(larv.global.nb1))^2)
#still quadratic...

#compare between models: does nbinom2 seem to fit better?
  #create model with nb2
larv.global.nb2<-glmmTMB(LARV_TOT~SPECIES+HEIGHT.std+SIMPLE_PHEN+
                       (PRED_WOUT_ANT_TOT.std+ANT_TOT.std+
                          APH_NER.std+MYZ_ASC.std)*SPECIES+
                       (1|LOCATION)+
                       (1|WEEK),
                     data=peak.noNA,
                     family=nbinom2)
summary(larv.global.nb2)

#compare AIC
AIC(larv.global.nb1,larv.global.nb2)
logLik(larv.global.nb1)
logLik(larv.global.nb2)
  #AIC is much lower and logLik is higher using nb1
  #despite quadratic apperance, suggests the nb1 fits better --> move forward with nb1

#model diagnostics
larv.global.output <- simulateResiduals(larv.global.nb1)
plot(larv.global.output)
  #not overdispersed, no residual pattern
  #some outliers but outlier test doesn't show major problems

#Larvae community model ####
larv.community.nb1<-glmmTMB(LARV_TOT~(PRED_WOUT_ANT_TOT.std+ANT_TOT.std+
                                            APH_NER.std)*SPECIES+
                                  (1|LOCATION)+
                                  (1|WEEK),
                                data=peak.noNA,
                                family=nbinom1)
summary(larv.community.nb1)

#which family is best? 
plot(fitted(larv.community.nb1),(residuals(larv.community.nb1))^2)
#still a bit quadratic...

#compare between models: does nbinom2 seem to fit better?
#create model with nb2
larv.community.nb2<-glmmTMB(LARV_TOT~(PRED_WOUT_ANT_TOT.std+ANT_TOT.std+
                                        APH_NER.std)*SPECIES+
                              (1|LOCATION)+
                              (1|WEEK),
                            data=peak.noNA,
                            family=nbinom2)

#compare AIC
AIC(larv.community.nb1,larv.community.nb2)
logLik(larv.community.nb1)
logLik(larv.community.nb2)
  #nb1 fits a LOT better
  #going to use that instead despite slight quadratic appearance

#model diagnostics
larv.comm.output <- simulateResiduals(larv.community.nb1)
plot(larv.comm.output)
  #no overdispersion, residual patterns, or significant outliers

#Larvae plant model ####
larv.plant.nb1<-glmmTMB(LARV_TOT~SPECIES*(HEIGHT.std)+SIMPLE_PHEN+(1|LOCATION)+(1|WEEK),
                            data=peak.noNA,
                            family=nbinom1)
summary(larv.plant.nb1)

#which family is best? 
plot(fitted(larv.plant.nb1),(residuals(larv.plant.nb1))^2)
#still a bit quadratic...

#compare between models: does nbinom2 seem to fit better?
#create model with nb2
larv.plant.nb2<-glmmTMB(LARV_TOT~SPECIES*(HEIGHT.std)+SIMPLE_PHEN+(1|LOCATION)+(1|WEEK),
                            data=peak.noNA,
                            family=nbinom2)

#compare AIC
AIC(larv.plant.nb1,larv.plant.nb2)
logLik(larv.plant.nb1)
logLik(larv.plant.nb2)
  #nb1 fits much better here, too - same decision as above 

#model diagnostics
larv.plant.output <- simulateResiduals(larv.plant.nb1)
plot(larv.plant.output)
  #looks good!

#Larvae model comparison ####
AIC(larv.global.nb1,larv.community.nb1,larv.plant.nb1)
  #global and plant models +/- 2 AIC of each other
  #choosing plant as final model b/c fewer terms

#Final models ####
summary(larv.plant.nb1)
summary(egg.community.nb2)
AIC(egg.community.nb2)

#Making tables ####
library(sjPlot)
install.packages("sjPlot")

#larvae 
backyard.larv.confint.df<-data.frame(confint(larv.plant.nb1))
## make an output
tab_model(larv.plant.nb1,
          transform = NULL,
          show.se = TRUE,
          show.zeroinf = F,
          show.r2 = F,
          show.icc = F,
          show.re.var = F,
          show.ngroups = FALSE,
          show.obs = F,
          pred.labels = c("(Intercept)",
                          "A. syriaca",
                          "A. tuberosa",
                          "Milkweed height",
                          "Phenology — post-flowering",
                          "Phenology — pre-flowering",
                          "A. syriaca x Milkweed height",
                          "A. tuberosa x Milkweed height"),
          dv.labels = " ",
          string.est = "Estimate",
          string.se = "SE",
          string.p = "p-value",
          string.ci = "95% CI"
)

#eggs 
tab_model(egg.community.nb2,
          transform = NULL,
          show.se = TRUE,
          show.zeroinf = F,
          show.r2 = F,
          show.icc = F,
          show.re.var = F,
          show.ngroups = FALSE,
          show.obs = F,
          pred.labels = c("(Intercept)",
                          "Predator total",
                          "Ant total",
                          "Aphis nerii",
                          "Myzocallis asclepiadis",
                          "A. syriaca",
                          "A. tuberosa",
                          "Predator total x A. syriaca",
                          "Predator total x A. tuberosa",
                          "Ant total x A. syriaca",
                          "Ant total x A. tuberosa",
                          "Aphis nerii x A. syriaca",
                          "Aphis nerii x A. tuberosa",
                          "Myzocallis asclepiadis x A. syriaca",
                          "Myzocallis asclepiadis x A. tuberosa"),
          dv.labels = " ",
          string.est = "Estimate",
          string.se = "SE",
          string.p = "p-value",
          string.ci = "95% CI"
)







#Making graphs ####

#monarch total by milkweed species, per plant
raw %>% ggplot(aes(x=SPECIES))+
  stat_summary(aes(y=EGG_TOT,fill="Egg"),
               geom="col",
               width=0.4,
               position=position_nudge(-0.2))+
  stat_summary(aes(y=LARV_TOT,fill="Larvae"),
               geom="col",
               width=0.4,
               position=position_nudge(0.2))+
  scale_x_discrete(labels=c("A. incarnata","A. syriaca","A. tuberosa"))+
  scale_fill_manual(name="Monarch life stage",
                    values=c("#D55E00","#E69F00"),
                    labels=c("Egg","Larvae"))+
  labs(x="Milkweed Species",
       y="Average number per plant")+
  scale_y_continuous(expand=c(0,0))+
  theme(legend.position="bottom",
        panel.grid=element_blank(),
        panel.background=element_rect(fill="white"),
        axis.line=element_line(color="black"),
        text=element_text(family="Helvetica"),
        axis.title=element_text(size=20),
        axis.text=element_text(size=15),
        legend.title=element_text(size=20),
        legend.text=element_text(size=15),
        axis.text.x=element_text(face="italic"))

##monarch & aphid presence over the season
raw$DATE<-as.Date(raw$DATE,format="%m/%d/%Y")
#monarchs over time first
monarchs<-raw %>% ggplot(aes(x=DATE))+
  stat_summary(aes(y=EGG_TOT,fill="Egg"),
               geom="col",
               width=2.5,
               position=position_nudge(x=-2.5))+
  stat_summary(aes(y=LARV_TOT,fill="Larvae"),
               geom="col",
               width=2.5)+
  labs(x="Date",
       y="Average monarchs per plant")+
  scale_fill_manual(name="Monarch life stage",
                    values=c("#D55E00","#E69F00"),
                    labels=c("Egg","Larvae"))+
  theme(panel.grid=element_blank(),
        panel.background=element_rect(fill="white"),
        axis.line=element_line(color="black"),
        legend.position="right",
        text=element_text(family="Helvetica"),
        axis.title.y=element_blank(),
        axis.title=element_text(size=20),
        axis.text=element_text(size=15),
        legend.title=element_text(size=20),
        legend.text=element_text(size=15))+
  scale_y_continuous(expand=c(0,0))+
  scale_x_date(date_breaks="2 weeks",
               date_labels="%b %d")
monarchs

#aphids over time (average # per stem)
aphids<-raw %>% ggplot(aes(x=DATE))+
  stat_summary(aes(y=MYZ_ASC,fill="M. asclepiadis"),
               geom="col",
               width=2.5,
               position=position_nudge(x=-2.5))+
  stat_summary(aes(y=APH_NER,fill="A. nerii"),
               geom="col",
               width=2.5)+
  scale_fill_manual(name="Aphid species",
                    values=c("#0072B2","#56B4E9"),
                    labels=c("A. nerii","M. asclepiadis"))+
  labs(x="Date",
       y="Average aphids per plant")+
  theme(axis.title.x=element_blank(),
        axis.text.x=element_blank(),
        axis.title.y=element_blank(),
        panel.grid=element_blank(),
        panel.background=element_rect(fill="white"),
        axis.line=element_line(color="black"),
        legend.position="right",
        text=element_text(family="Helvetica"),
        axis.title=element_text(size=20),
        axis.text=element_text(size=15),
        legend.title=element_text(size=20),
        legend.text=element_text(size=15,face="italic"))+
  scale_y_continuous(expand=c(0,0))+
  scale_x_date(date_breaks="2 weeks")
aphids

#put the panels together
panel<-ggarrange2(aphids,monarchs)

#add final touches
final<-annotate_figure(panel,left=text_grob("Average number per plant",
                                            rot=90,
                                            vjust=1,
                                            family="Helvetica",
                                            size=20))
final 
