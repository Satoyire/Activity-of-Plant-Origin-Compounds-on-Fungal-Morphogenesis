

library(tidyverse)
library(readxl)
library(dplyr)
library(ggplot2)
library(gridExtra)
library(GGally)
library(kableExtra)
library(glmtoolbox)
library(emmeans)



# Load the data and rename some of the variables to use shorter names
Aloedata <- read.csv("LeeDataFungalMorphogenesis.csv")
Aloedata.rev <- Aloedata %>% 
  rename(Treatment = Pos..Control..No.Rx...A..A.SA..B..B.SB..combination.of.A.and.B..combination.of.SA.and.SB,
         No_Hypha = Response..No.change.in.morphology..No.GT..PH.or.buds.,
         GT = Response..GT..germtubes..only,
         PH = Response..Pseudohypha..PH..only,
         Buds = Response..Buds.only,
         GT_PH = Response..GT...PH,
         GT_Buds = Response..GT...Buds,
         PH_Buds = Response..PH...Buds,
         Multi_Hypha = Response...1.GTs.multiple.GTs.) %>% 
  mutate(Treatment = case_when(
    Treatment == "No Treatment (positive control)" ~ "Control",
    Treatment == "Whole Aloe arborescens Extract" ~ "Whole A",
    Treatment == "compound 'A' isolated from Aloe arborescens" ~ "A",
    Treatment == "compound 'A-SA' from Sigma Aldrich" ~ "A-SA",
    Treatment == "compound 'B' isolated from Aloe arborescens" ~ "B",
    Treatment == "compound 'B-SA' from Sigma Aldrich" ~ "B-SA ",
    Treatment == "combination of A and B" ~ "A+B",
    Treatment == "combination of A-SA and B-SA" ~ "SA+SB"
  ))


# Combine all observations with hypha formation to form a single variable
# and select the variables we need.
Aloedata.rev <- Aloedata.rev %>%
  mutate(GT = GT+GT_PH+GT_Buds+Multi_Hypha) %>% 
  select(Treatment, Replicate, No_Hypha, GT, Buds, PH, PH_Buds)%>%
  mutate(sample = 200) # create a new column for the sample size


# Compute and tabulate the mean and standard deviations for the number of 
# hyphae, buds, pseudohyphae and no hypha observed.
Aloedata.rev %>% 
  select(Treatment, No_Hypha, GT, PH, Buds, PH_Buds) %>%
  group_by(Treatment) %>%
  summarize(
    Mean_No_Hypha = round(mean(No_Hypha, na.rm = TRUE),2),
    SD_No_Hypha = round(sd(No_Hypha, na.rm = TRUE),2),
    Mean_GT = round(mean(GT, na.rm = TRUE),2), 
    SD_GT = round(sd(GT, na.rm = TRUE),2),
    Mean_PH = round(mean(PH, na.rm = TRUE),2), 
    SD_PH = round(sd(PH, na.rm = TRUE),2),
    Mean_Buds = round(mean(Buds, na.rm = TRUE),2), 
    SD_Buds = round(sd(Buds, na.rm = TRUE),2),
    Mean_PH_Buds = round(mean(PH_Buds, na.rm = TRUE),2), 
    SD_PH_Buds = round(sd(PH_Buds, na.rm = TRUE),2)
  ) 


# Check if the mean and variance of the number of hyphae formed for each treatment
# are equal. 
Aloedata.rev %>% 
  select(Treatment, No_Hypha, GT, PH, Buds, PH_Buds) %>%
  group_by(Treatment) %>%
  summarize(
    Mean_GT = mean(GT, na.rm = TRUE), 
    SD_GT = sd(GT, na.rm = TRUE),
    Var_GT = var(GT, na.rm = TRUE),
    Mean.Var.Ratio = Var_GT/Mean_GT
  ) %>%
  kable() %>%
  kable_styling("striped", full_width = TRUE, font_size = 10)



#### Hypothesis Testing


# fit quasipoisson glm with an offset of log(200)
FungModel <- glm(GT ~ Treatment,
                 family=quasipoisson, 
                 offset = log(sample),
                 data = Aloedata.rev)

# Create effect means
FungModelmeans <- emmeans(FungModel, "Treatment", type="response")

kable(FungModelmeans) %>%
  kable_styling("striped", full_width = TRUE, font_size = 10)



### Hypothesis 1: Perform Dunnet's test to evaluate hypothesis 1

# Specify contrasts
A <- c(1,0,0,0,0,0,0,0)
ASA <- c(0,1,0,0,0,0,0,0)
AB <- c(0,0,1,0,0,0,0,0)
B <- c(0,0,0,1,0,0,0,0)
BSA <- c(0,0,0,0,1,0,0,0)
C <- c(0,0,0,0,0,1,0,0)
SASB <- c(0,0,0,0,0,0,1,0)
WholeA <- c(0,0,0,0,0,0,0,1)


# Perform the Dunnett test (assuming 'Control' is the name of the control group)
Hyp.1 <- contrast(regrid(FungModelmeans), 
                  method= list(
                    "A_C" = A-C,
                    "ASA_C" = ASA-C,
                    "AB_C" = AB-C,
                    "B_C" = B-C,
                    "BSA_C" = BSA-C,
                    "SASB_C" = SASB-C,
                    "WholeA_C" = WholeA-C
                  ), 
                  adjust = "dunnet")  
kable(Hyp.1, digits = 4) %>%
  kable_styling("striped", full_width = TRUE, font_size = 10)



### Hypothesis 2

# Select specific treatments for Boferonni's test
Hyp.2 <- contrast(regrid(FungModelmeans), 
                  method = list("A-B" = A - B,
                                "A-BSA" = A - BSA,
                                "ASA-B" = ASA - B,
                                "ASA-BSA" = ASA - BSA,
                                "A-ASA" = A - ASA),
                  adjust = "holm")

kable(Hyp.2, digits = 4) %>%
  kable_styling("striped", full_width = TRUE, font_size = 10)


### Hypothesis 3

# Select specific treatments for Dunnet's test
Hyp.3 <- (contrast(regrid(FungModelmeans), 
                   method = list("A-WholeA" = A-WholeA,
                                 "ASA-WholeA" = ASA-WholeA,
                                 "AB-WholeA" = AB-WholeA,
                                 "B-WholeA" = B-WholeA,
                                 "BSA-WholeA" = BSA-WholeA,
                                 "SASB-WholeA" = SASB-WholeA),
                   adjust = "Dunnet"))

kable(Hyp.3, digits = 4) %>%
  kable_styling("striped", full_width = TRUE, font_size = 10)