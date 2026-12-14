rm(list = ls())

library(dplyr)
library(lme4)
library(readxl)
library(tidyr)

did <- read_excel("Results_sentencecompletion_willdid_results.xlsx", sheet = "DID")
will <- read_excel("Results_sentencecompletion_willdid_results.xlsx", sheet = "WILL")

will <- will[will$item!="10",]

will <- will[will$`Matrix Verb` != "NA", ]
did <- did[did$`Matrix Verb` != "NA", ]


did1 <- did %>% filter(condition == "b") %>%
  mutate(`Matrix Verb` = replace_na(`Matrix Verb`, 'NA'))
will1 <- will %>% filter(condition == "a") %>%
  mutate(`Matrix Verb` = replace_na(`Matrix Verb`, 'NA'))

# count verb occurrence
did_verbs <- did1 %>% group_by(`Matrix Verb`) %>% summarise(n = n()) %>% arrange(-n)
will_verbs <- will1 %>% group_by(`Matrix Verb`) %>% summarise(n = n()) %>% arrange(-n)

# (including NA) There are 14 unique verbs for WILL, and 26 unique verbs for DID.


# for stats: combine did and will
wd <- rbind(did1 %>% select(`...2`, condition, item, completion, `Matrix Verb`) %>%
              rename(participant = `...2`), 
            will1 %>% select(`x...2`, condition, item, completion, `Matrix Verb`) %>%
              rename(participant = `x...2`)
            )

# did = b, will = a

wd <- wd %>% 
  mutate(is_most_freq_verb = ifelse((condition == "a" & `Matrix Verb` == 'be') |
                                      (condition == "b" & `Matrix Verb` == 'seem'),
                                    1, 0))

wd %>% group_by(condition) %>% summarise(m = mean(is_most_freq_verb))



wd$condition = factor(wd$condition, levels=c('a', 'b'))
contrasts(wd$condition) <- contr.sum(2)

summary(m <- glmer(is_most_freq_verb ~ condition+ (1|participant) ,
                   data = wd, family = "binomial"))

