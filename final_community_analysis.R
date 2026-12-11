#2021 backyard gardens: communuity analysis
  #permanovas and diversity indices

library(tidyverse)
library(vegan)
library(iNEXT)

full<-read.csv("https://raw.githubusercontent.com/smucciolo/backyardmonarch2021/refs/heads/main/for_perm_and_diversity.csv")

#splitting dataset by taxa type ####
#pulling out metadata/site data
meta <- full[,c(1:7)]

#making herbivore dataset
herb_full<-full %>% dplyr::select(contains("Herbivore"))
herb_full <- cbind(meta, herb_full)
colnames(herb_full)<-herb_full[1,]

#making pollinator dataset
poll_full <- full %>% dplyr::select(contains("Pollinator"))
poll_full <- cbind(meta,poll_full)
colnames(poll_full)<-poll_full[1,]

#making predator dataset
pred_full <- full %>% dplyr::select(contains("Predator"))
pred_full <- cbind(meta,pred_full)
colnames(pred_full)<-pred_full[1,]

#prepping datasets for permanovas ####
  #don't need family names

#full
full_perm<-full
colnames(full_perm)<-full_perm[2,]
full_perm<-full_perm[-c(1,2),]
#duplicate GRYLLIDAE columns: can't mutate them into numeric while there are duplicates 
duplicated(colnames(full_perm))
  #105,106 are duplicates
#change names so not duplicated
colnames(full_perm)[105]<-"GRYLLIDAE.1"
colnames(full_perm)[106]<-"GRYLLIDAE.2"
#correct type
full_perm<-full_perm %>% mutate(across(c(8:121),as.numeric),
                                across(c(1:3),as.factor))


#herbivore
herb_perm <- herb_full 
colnames(herb_perm)<-herb_perm[2,]
herb_perm<-herb_perm[-c(1:2),]
herb_perm<-herb_perm %>% mutate(across(c(6:50),as.numeric),
                                across(c(1:3),as.factor))

#pollinator
poll_perm <- poll_full 
colnames(poll_perm)<-poll_perm[2,]
poll_perm<-poll_perm[-c(1:2),]
poll_perm<-poll_perm %>% mutate(across(c(6:22),as.numeric),
                                across(c(1:3),as.factor))

#predator
pred_perm <- pred_full 
colnames(pred_perm)<-pred_perm[2,]
pred_perm<-pred_perm[-c(1:2),]

#duplicate GRYLLIDAE columns: can't mutate them into numeric while there are duplicates 
duplicated(colnames(pred_perm))
  #47,48,49 are duplicates

#change names so not duplicated
colnames(pred_perm)[47]<-"GRYLLIDAE.1"
colnames(pred_perm)[48]<-"GRYLLIDAE.2"

#change variable types
pred_perm<-pred_perm %>% mutate(across(c(6:63),as.numeric),
                                across(c(1:3),as.factor))

#herbivore permanova ####
#matrix with taxa only
herb.matrix<-as.matrix(herb_perm[,8:50])

#remove rows with no arthropod observations
herb.row_totals<-rowSums(herb.matrix)
herb.keep_rows <- herb.row_totals > 0
herb.matrix <- herb.matrix[herb.keep_rows, ]
herb_perm <- herb_perm[herb.keep_rows, ] 
#Update metadata to match filtered matrix (so species and observation rows match)
  #removed ~800 observations 

#make dissimilarity matrix
herb.dist<-vegdist(herb.matrix, data="bray",na.rm=TRUE)

herb.jaccard.dist<-vegdist(herb.matrix, data="hellinger",na.rm=TRUE)

#do permanova
herb.perm<-adonis2(herb.matrix~SPECIES,data=herb_perm, method="bray")
print(herb.perm)
#significant difference in herbivore community between species
  #p<0.001

#Are the centroids different, or is the dispersion driving the permanova significance? 
herb_betadisper<-betadisper(herb.dist,group=herb_perm$SPECIES)
anova(herb_betadisper)
  #significant difference in variance between groups
TukeyHSD(herb_betadisper)
  #difference in variance is being driven by syriaca

#unequal variance - need to transform data
  #log transform matrix then use bray curtis and see if that helps
log.herb.matrix<-log(herb.matrix+1)

herb.log.perm<-adonis2(log.herb.matrix~SPECIES,data=herb_perm, method="bray")
print(herb.log.perm)

herb.log.dist<-vegdist(log.herb.matrix, data="bray",na.rm=TRUE)

herb.log.betadisper<-betadisper(herb.log.dist,group=herb_perm$SPECIES)
anova(herb.log.betadisper)

#herbivore permanova, no aphids — will that fix variance problem? ####
#what if i got rid of the aphids? 
herb_perm_noaphids<-herb_perm %>% dplyr::select(-c(8:14))

#make matrix
herb.noa.matrix<-as.matrix(herb_perm_noaphids[,8:43])

#remove rows with no arthropod observations
herb.noa.row_totals<-rowSums(herb.noa.matrix)
herb.noa.keep_rows <- herb.noa.row_totals > 0
herb.noa.matrix <- herb.noa.matrix[herb.noa.keep_rows, ]
herb_perm_noaphids <- herb_perm_noaphids[herb.noa.keep_rows, ] 
#Update metadata to match filtered matrix (so species and observation rows match)

#make dissimilarity matrix
herb.noa.dist<-vegdist(herb.noa.matrix, data="bray",na.rm=TRUE)

#do permanova
herb.noa.perm<-adonis2(herb.noa.matrix~SPECIES,data=herb_perm_noaphids, method="bray")
print(herb.noa.perm)
#significant difference in herbivore community between species
#p<0.001

#Are the centroids different, or is the dispersion driving the permanova significance? 
herb_noa_betadisper<-betadisper(herb.noa.dist,group=herb_perm_noaphids$SPECIES)
anova(herb_noa_betadisper)
  #non significant difference in variance — leaving aphids out of this too

#pollinator permanova ####
#matrix with taxa only
poll.matrix<-as.matrix(poll_perm[,8:22])

#remove rows with no arthropod observations
poll.row_totals<-rowSums(poll.matrix)
poll.keep_rows <- poll.row_totals > 0
poll.matrix <- poll.matrix[poll.keep_rows, ]
poll_perm <- poll_perm[poll.keep_rows, ] 
#Update metadata to match filtered matrix (so species and observation rows match)
  #removed most observvations (81/1725 left)

#make dissimilarity matrix
poll.dist<-vegdist(poll.matrix, data="bray",na.rm=TRUE)

#do permanova
poll.perm<-adonis2(poll.matrix~SPECIES,data=poll_perm, method="bray")
print(poll.perm)
#significant difference in pollinator community between species
  #p=0.011

#Are the centroids different, or is the dispersion driving the permanova significance? 
poll_betadisper<-betadisper(poll.dist,group=poll_perm$SPECIES)
anova(poll_betadisper)
  #no significant difference in pollinator variance/dispersion

#permanova driven by centroid difference

#predator permanova ####
#matrix with taxa only
pred.matrix<-as.matrix(pred_perm[,8:63])

#remove rows with no arthropod observations
pred.row_totals<-rowSums(pred.matrix)
pred.keep_rows <- pred.row_totals > 0
pred.matrix <- pred.matrix[pred.keep_rows, ]
pred_perm <- pred_perm[pred.keep_rows, ] 
#Update metadata to match filtered matrix (so species and observation rows match)
  #removed ~1000 observations

#make dissimilarity matrix
pred.dist<-vegdist(pred.matrix, data="bray",na.rm=TRUE)

#do permanova
pred.perm<-adonis2(pred.matrix~SPECIES,data=pred_perm, method="bray")
print(pred.perm)
#significant difference in predator community between species
  #p=0.001

#Are the centroids different, or is the dispersion driving the permanova significance? 
pred_betadisper<-betadisper(pred.dist,group=pred_perm$SPECIES)
anova(pred_betadisper)
  #no significant difference in predator variance/dispersion

#so, centroid difference is driving significant predator community difference

#full permanova ####
full.matrix<-as.matrix(full_perm[,8:121])

#remove rows with no arthropod observations
full.row_totals<-rowSums(full.matrix)
full.keep_rows <- full.row_totals > 0
full.matrix <- full.matrix[full.keep_rows, ]
full_perm <- full_perm[full.keep_rows, ] 
#Update metadata to match filtered matrix (so species and observation rows match)
#removed ~1000 observations

#make dissimilarity matrix
full.dist<-vegdist(full.matrix, data="bray",na.rm=TRUE)

#do permanova
full.perm<-adonis2(full.matrix~SPECIES,data=full_perm, method="bray")
print(full.perm)
  #significant difference in predator community between species
  #p=0.001

#Are the centroids different, or is the dispersion driving the permanova significance? 
full_betadisper<-betadisper(full.dist,group=full_perm$SPECIES)
anova(full_betadisper)
  #significant difference in full community dispersion between species

#herbivore diversity ####
herb_div <- herb_full
  #keeping important col names
colnames(herb_div)[2]<-"location"
colnames(herb_div)[3]<-"species"
  #getting rid of extra rows
herb_div<-herb_div[-c(1:2),]
  #getting rid of extra cols
herb_div<-herb_div[,-1]
herb_div<-herb_div[,-c(3:6)]

#make them numeric
herb_div<-herb_div %>% mutate(across(c(3:45),as.numeric),
                              across(c(1:2),as.factor))
  
#add up columns that have matching names... how to do this? 

#manually summing
herb_div$APHIDIDAE_sum<-herb_div %>% dplyr::select(contains("Aphididae")) %>% rowSums()
herb_div$MIRIDAE_sum<-herb_div %>% dplyr::select(contains("Miridae")) %>% rowSums()
herb_div$LYGAEIDAE_sum<-herb_div %>% dplyr::select(contains("Lygaeidae")) %>% rowSums()
herb_div$CERAMBYCIDAE_sum<-herb_div %>% dplyr::select(contains("Cerambycidae")) %>% rowSums()
herb_div$CHRYSOMELIDAE_sum<-herb_div %>% dplyr::select(contains("Chrysomelidae")) %>% rowSums()
herb_div$TETRANYCHIDAE_sum<-herb_div %>% dplyr::select(contains("Tetranychidae")) %>% rowSums()

#now deleting everything but the sums
herb_div <- dplyr::select(herb_div, -contains(c("Aphididae",
                                         "Miridae",
                                         "Cerambycidae",
                                         "Chrysomelidae",
                                         "Tetranychidae",
                                         "Lygaeidae"),ignore.case=FALSE))

#make just a matrix of families
herb_family<-herb_div[-c(1:2)]

#get rid of rows with no observations
herb.div.row_totals<-rowSums(herb_family)
herb.div.keep_rows <- herb.div.row_totals > 0
herb_family <- herb_family[herb.div.keep_rows, ]
herb_div <- herb_div[herb.div.keep_rows, ] 
#Update metadata to match filtered matrix (so species and observation rows match)

#calculating Hill diversity
#function has no built in grouping mechanism, so need to pool by group before calculating numbers
#scales outputs different numbers: 0 (species richness), 1 (hill-shannon), 2 (hill-simpson)

# # GROUPING BY SPECIES
#make grouped df
herb_iNEXT_data <- t(as.data.frame(rowsum(herb_family,group=herb_div$species)))

#run iNEXT
herb_iNEXT <- iNEXT(herb_iNEXT_data, q=c(0,1,2), datatype="abundance")

#pull out estimates
herb_coverage_estimates <- herb_iNEXT[["iNextEst"]][["coverage_based"]]

#what is the minimum coverage level?
herb_iNEXT[["DataInfo"]][["SC"]]
#0.9994

#pulling final subset
herb_final_subset <- herb_coverage_estimates %>% group_by(Assemblage, Order.q) %>% 
  slice_min(abs(SC - min(herb_iNEXT[["DataInfo"]][["SC"]])),
            n=1,
            with_ties = FALSE)

# # GROUPING BY LOCATION
herb_site_iNEXT_data <- t(as.data.frame(rowsum(herb_family,group=herb_div$location)))
herb_site_iNEXT <- iNEXT(herb_site_iNEXT_data, q=c(0,1,2), datatype="abundance")
herb_site_coverage_estimates <- herb_site_iNEXT[["iNextEst"]][["coverage_based"]]
min(herb_site_iNEXT[["DataInfo"]][["SC"]])
#0.9942 minimum

herb_site_final_subset <- herb_site_coverage_estimates %>% group_by(Assemblage, Order.q) %>% 
  slice_min(abs(SC - min(herb_site_iNEXT[["DataInfo"]][["SC"]])),
            n=1,
            with_ties = FALSE)
#pollinator diversity ####
poll_div <- poll_full
  
#keeping important col names
colnames(poll_div)[2]<-"location"
colnames(poll_div)[3]<-"species"

#getting rid of extra rows
poll_div<-poll_div[-c(1:2),]

#getting rid of extra cols
poll_div<-poll_div[,-1]
poll_div<-poll_div[,-c(3:6)]

#make things the right variable type
#make them numeric
poll_div<-poll_div %>% mutate(across(c(3:17),as.numeric),
                              across(c(1:2),as.factor))

#manually summing
poll_div$EREBIDAE_sum<-poll_div %>% dplyr::select(contains("Erebidae")) %>% rowSums()
poll_div$APIDAE_sum<-poll_div %>% dplyr::select(contains("Apidae")) %>% rowSums()

#now deleting everything but the sums
poll_div <- dplyr::select(poll_div, -contains(c("Erebidae",
                                         "Apidae"),ignore.case=FALSE))

#matrix
poll_family<-poll_div[-c(1:2)]

# # GROUPING BY SPECIES
poll_iNEXT_data <- t(as.data.frame(rowsum(poll_family,group=poll_div$species)))
poll_iNEXT <- iNEXT(poll_iNEXT_data, q=c(0,1,2), datatype="abundance")
poll_coverage_estimates <- poll_iNEXT[["iNextEst"]][["coverage_based"]]
min(poll_iNEXT[["DataInfo"]][["SC"]])
#lowest coverage so far, 0.8278

poll_final_subset <- poll_coverage_estimates %>% group_by(Assemblage, Order.q) %>% 
  slice_min(abs(SC - min(poll_iNEXT[["DataInfo"]][["SC"]])),
            n=1,
            with_ties = FALSE)

# # GROUPING BY LOCATION
poll_site_iNEXT_data <- t(as.data.frame(rowsum(poll_family,group=poll_div$location)))
poll_site_iNEXT <- iNEXT(poll_site_iNEXT_data, q=c(0,1,2), datatype="abundance")
poll_site_coverage_estimates <- poll_site_iNEXT[["iNextEst"]][["coverage_based"]]
min(poll_site_iNEXT[["DataInfo"]][["SC"]])
#even lower: 0.625

poll_site_final_subset <- poll_site_coverage_estimates %>% group_by(Assemblage, Order.q) %>% 
  slice_min(abs(SC - min(poll_site_iNEXT[["DataInfo"]][["SC"]])),
            n=1,
            with_ties = FALSE)

#predator diversity ####
pred_div <- pred_full

#keeping important col names
colnames(pred_div)[2]<-"location"
colnames(pred_div)[3]<-"species"

#get rid of rows with nothing in them


#getting rid of extra rows
pred_div<-pred_div[-c(1:2),]

#getting rid of extra cols
pred_div<-pred_div[,-c(1,4:7)]

#make things the right variable type
pred_div<-pred_div %>% mutate(across(c(3:58),as.numeric),
                              across(c(1:2),as.factor))

#9 duplicate families
pred_div$FORMICIDAE_sum<-pred_div %>% dplyr::select(contains("Formicidae")) %>% rowSums()
pred_div$REDUVIIDAE_sum<-pred_div %>% dplyr::select(contains("Reduviidae")) %>% rowSums()
pred_div$PENTATOMIDAE_sum<-pred_div %>% dplyr::select(contains("Pentatomidae")) %>% rowSums()
pred_div$COCCINELLIDAE_sum<-pred_div %>% dplyr::select(contains("Coccinellidae")) %>% rowSums()
pred_div$PARASITOID_sum<-pred_div %>% dplyr::select(contains("Parasitoid")) %>% rowSums()
pred_div$GRYLLIDAE_sum<-pred_div %>% dplyr::select(contains("Gryllidae")) %>% rowSums()
pred_div$CHRYSOPIDAE_sum<-pred_div %>% dplyr::select(contains("Chrysopidae")) %>% rowSums()
pred_div$VESPIDAE_sum<-pred_div %>% dplyr::select(contains("Vespidae")) %>% rowSums()

#remove individual rows, keep sums
pred_div <- dplyr::select(pred_div, -contains(c("Formicidae",
                                         "Reduviidae",
                                         "Pentatomidae",
                                         "Coccinellidae",
                                         "Parasitoid",
                                         "Gryllidae",
                                         "Chrysopidae",
                                         "Vespidae"),ignore.case=FALSE))

#create matrix
pred_family<-pred_div[-c(1:2)]

# # GROUPING BY SPECIES
#make grouped df
pred_iNEXT_data <- t(as.data.frame(rowsum(pred_family,group=pred_div$species)))

#run iNEXT
pred_iNEXT <- iNEXT(pred_iNEXT_data, q=c(0,1,2), datatype="abundance")

#pull out estimates
pred_coverage_estimates <- pred_iNEXT[["iNextEst"]][["coverage_based"]]

#what is the minimum coverage level?
pred_iNEXT[["DataInfo"]][["SC"]]
#0.9787

#pulling final subset
pred_final_subset <- pred_coverage_estimates %>% group_by(Assemblage, Order.q) %>% 
  slice_min(abs(SC - min(pred_iNEXT[["DataInfo"]][["SC"]])),
            n=1,
            with_ties = FALSE)

# # GROUPING BY LOCATION
pred_site_iNEXT_data <- t(as.data.frame(rowsum(pred_family,group=pred_div$location)))
pred_site_iNEXT <- iNEXT(pred_site_iNEXT_data, q=c(0,1,2), datatype="abundance")
pred_site_coverage_estimates <- pred_site_iNEXT[["iNextEst"]][["coverage_based"]]
min(pred_site_iNEXT[["DataInfo"]][["SC"]])
#0.9336

pred_site_final_subset <- pred_site_coverage_estimates %>% group_by(Assemblage, Order.q) %>% 
  slice_min(abs(SC - min(pred_site_iNEXT[["DataInfo"]][["SC"]])),
            n=1,
            with_ties = FALSE)


#full diversity ####

full_div <- full

#keeping important col names
colnames(full_div)<-full_div[1,]
colnames(full_div)[2]<-"location"
colnames(full_div)[3]<-"species"

#getting rid of extra rows
full_div<-full_div[-c(1:2),]
#getting rid of extra cols
full_div<-full_div[,-c(1,4:7)]

#make them numeric
full_div<-full_div %>% mutate(across(c(3:116),as.numeric),
                              across(c(1:2),as.factor))

#add up columns that have matching names... 
#manually summing
full_div$APHIDIDAE_sum<-full_div %>% dplyr::select(contains("Aphididae")) %>% rowSums()
full_div$MIRIDAE_sum<-full_div %>% dplyr::select(contains("Miridae")) %>% rowSums()
full_div$LYGAEIDAE_sum<-full_div %>% dplyr::select(contains("Lygaeidae")) %>% rowSums()
full_div$CERAMBYCIDAE_sum<-full_div %>% dplyr::select(contains("Cerambycidae")) %>% rowSums()
full_div$CHRYSOMELIDAE_sum<-full_div %>% dplyr::select(contains("Chrysomelidae")) %>% rowSums()
full_div$TETRANYCHIDAE_sum<-full_div %>% dplyr::select(contains("Tetranychidae")) %>% rowSums()
full_div$FORMICIDAE_sum<-full_div %>% dplyr::select(contains("Formicidae")) %>% rowSums()
full_div$REDUVIIDAE_sum<-full_div %>% dplyr::select(contains("Reduviidae")) %>% rowSums()
full_div$PENTATOMIDAE_sum<-full_div %>% dplyr::select(contains("Pentatomidae")) %>% rowSums()
full_div$COCCINELLIDAE_sum<-full_div %>% dplyr::select(contains("Coccinellidae")) %>% rowSums()
full_div$PARASITOID_sum<-full_div %>% dplyr::select(contains("Parasitoid")) %>% rowSums()
full_div$GRYLLIDAE_sum<-full_div %>% dplyr::select(contains("Gryllidae")) %>% rowSums()
full_div$CHRYSOPIDAE_sum<-full_div %>% dplyr::select(contains("Chrysopidae")) %>% rowSums()
full_div$VESPIDAE_sum<-full_div %>% dplyr::select(contains("Vespidae")) %>% rowSums()
full_div$CHRYSOMELIDAE_sum<-full_div %>% dplyr::select(contains("Chrysomelidae")) %>% rowSums()
full_div$APIDAE_sum<-full_div %>% dplyr::select(contains("Apidae")) %>% rowSums()
full_div$EREBIDAE_sum<-full_div %>% dplyr::select(contains("Erebidae")) %>% rowSums()
full_div$SYRPHIDAE_sum<-full_div %>% dplyr::select(contains("Syrphidae")) %>% rowSums()
full_div$GEOMETRIDAE_sum<-full_div %>% dplyr::select(contains("Geometridae")) %>% rowSums()
full_div$THYSANOPTERA_sum<-full_div %>% dplyr::select(contains("Thysanoptera")) %>% rowSums()

#remove individual rows, keep sums
full_div <- dplyr::select(full_div, -contains(c("Formicidae",
                                         "Reduviidae",
                                         "Pentatomidae",
                                         "Coccinellidae",
                                         "Parasitoid",
                                         "Gryllidae",
                                         "Chrysopidae",
                                         "Vespidae",
                                         "Aphididae",
                                         "Miridae",
                                         "Cerambycidae",
                                         "Tetranychidae",
                                         "Chrysomelidae",
                                         "Apidae",
                                         "Erebidae",
                                         "Syrphidae",
                                         "Geometridae",
                                         "Thysanoptera",
                                         "Lygaeidae"),ignore.case=FALSE))

#make just a matrix of families
full_family<-full_div[-c(1:2)]

#iNEXT expects species as rows and sites as columns, so I need to pivot the data
  #so, should be 3 variables (INC, SYR, TUB) and ~57 observations

full_iNEXT_data <- t(as.data.frame(rowsum(full_family,group=full_div$species)))
full_iNEXT <- iNEXT(full_iNEXT_data, q=c(0,1,2), datatype="abundance")

#pulling cover_based estimates
full_coverage_estimates <- full_iNEXT[["iNextEst"]][["coverage_based"]]

#Observed (not rarefaction or extrapolation) is == to output from renyi function
  #that is, not standardized by coverage at all
view(full_coverage_estimates %>% filter(Method == "Observed"))

#OK: my plan is to find the minimum coverage level between my three groups
  #then, pull that row from the coverage based estimates matrix
  #report estimates, CI, and m required for each species at each of q=0,1,2

#what is the minimum coverage level between my groups?
min(full_iNEXT[["DataInfo"]][["SC"]])
  #minimum coverage is 0.9990
  #overall, very high sample coverage; this makes sense because we are aggregating data at the family level

#pulling row from each group at each q that is closest to minimum coverage
full_final_subset <- full_coverage_estimates %>% group_by(Assemblage, Order.q) %>% 
  slice_min(abs(SC - min(full_iNEXT[["DataInfo"]][["SC"]])),
            n=1,
            with_ties = FALSE)

# # GROUPING BY LOCATION
full_site_iNEXT_data <- t(as.data.frame(rowsum(full_family,group=full_div$location)))
full_site_iNEXT <- iNEXT(full_site_iNEXT_data, q=c(0,1,2), datatype="abundance")
full_site_coverage_estimates <- full_site_iNEXT[["iNextEst"]][["coverage_based"]]
min(full_site_iNEXT[["DataInfo"]][["SC"]])

#pulling final subset closest to minimum sample coverage
full_site_final_subset <- full_site_coverage_estimates %>% group_by(Assemblage, Order.q) %>% 
  slice_min(abs(SC - min(full_site_iNEXT[["DataInfo"]][["SC"]])),
            n=1,
            with_ties = FALSE)

#diversity analysis summaries ####
print(full_final_subset)
print(full_site_final_subset,n=30)
print(herb_final_subset, digits=3)
print(herb_site_final_subset,n=30)
print(pred_final_subset)
print(pred_site_final_subset,n=30)
print(poll_final_subset)
print(poll_site_final_subset,n=30)
  #things to change: update methods (left aphids in, update stats about hill number choices & justication)
    #update tables including estimate, m, and confidence intervals
    #put location tables in supplemental because they are beefy!!
    #come up with some summary stats about sampling coverage: most groups well sampled, how much did coverage vary between milkweed and sites?


#permanova summaries ####
print(full.perm)
print(herb.perm)
print(pred.perm)
print(poll.perm)

#summary stats — how many of each group did we find? ####
herb_div %>% summarize(across(where(is.numeric), ~ sum(., na.rm = TRUE)))
  #top 5: aphids, milkweed bugs, erebidae (for paper = pred, 367), tetranychidae, cicadellidae, cerambycidae

pred_div %>% summarize(across(where(is.numeric), ~ sum(., na.rm = TRUE)))
  #top 5, NOT including milkweed tussock moths: ants, parasitoid, linyphiidae, ladybugs, anthocoridae

poll_div %>% summarize(across(where(is.numeric), ~ sum(., na.rm = TRUE)))
  #top 5: apidae (maybe split out into bombus & apis), andrenidae, syrphidae


