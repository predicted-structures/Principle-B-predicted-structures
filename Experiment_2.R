library(plyr)
library(dplyr)

d <- read.table("Experiment2_datafile.txt",col.names=c("Subj","Condition","ItemCode","WNum","Word","Corr","FirstPass"),fill=T)
d <- d[d$FirstPass < 3200 & d$FirstPass > 80,] 

d$Subj = as.factor(d$Subj)
d$ItemCode = as.factor(d$ItemCode)
d$Corr <- as.numeric(as.character(d$Corr))
d$WNum <- as.factor(as.factor(d$WNum))

#comprehension
comp <- unique(d[c("Subj","Condition", "ItemCode", "Corr")])
mean(comp$Corr)
totalaccuracy <- ddply(comp, .(Subj), summarise, accuracy=mean(Corr))
totalaccuracy = totalaccuracy[order(totalaccuracy$accuracy),]
lowsubjects = subset(totalaccuracy, accuracy > .72)$Subj
d2<- subset(d, Subj %in% lowsubjects )
length(unique(d2$Subj)) 

comp <- d %>%
  dplyr::group_by(Subj, Condition, ItemCode) %>%
  dplyr::summarise(Corr = mean(Corr, na.rm = TRUE), .groups = "drop")

mean(comp$Corr, na.rm = TRUE) * 100

##critical region: 8, spillover region : 9, second spillover region: 10
itemIDs <- data.frame(Condition = c("a","b","c","d"),
                      was =    c(T,  T,  F,  F),
                      match=c(F,  T,  F,  T),
                      RegionOfInterest = c(10,10,10,10) )
d4 <- full_join(itemIDs, d2)

d4 <- subset(d4, (WNum==10) &  (RegionOfInterest==10))
d4$FirstPassLog <- log(d4$FirstPass)
tapply(d5$FirstPass,d5$Condition,function(x){c(M = mean(x),se = sd(x)/sqrt(length(x)))})



d5 <- d4 %>%
  # For each Subject, 
  group_by(Condition, RegionOfInterest) %>%
  mutate(ConditionRT = mean(FirstPass[WNum == RegionOfInterest]), 
         ConditionRTSD = sd(FirstPass[WNum == RegionOfInterest])) %>%
  
  # For Each trial within a subject, calculate the average (log) looking time
  #group_by(Subj, ItemCode) %>%
  #mutate(TrialRT = mean(FirstPass[WNum == SecondRegionOfInterest]) ) %>%
  ungroup() %>%
  
  # From the Condition LookingTimes, calculate the Z-Score
  mutate(zscorebycondition = (FirstPass - ConditionRT)/ConditionRTSD,
         #         SubjZ = scores(SubjRT, type = "z"), 
         #        TrialZ = scores(TrialRT, type = "z"), 
         #       Outlier = abs(SubjZ) > 2.5 | abs(TrialZ) > 2.5,
         Outlier2 = abs(zscorebycondition) > 2.5) %>%
  # filter out outliers
  filter(Outlier2 == FALSE)


##statistics
d5$wasCode = ifelse(d5$was == "TRUE", .5, -.5)
d5$matchCode = ifelse(d5$match == "TRUE", -.5, .5)
d5$FirstPassLog <- log(d5$FirstPass)

##Bayesian analysis

library(bayestestR)  ## <-- to get bayes stats
library(brms)   ## <-- this is the package for bayesian stats
library(coda)   ## <-- to get HPD (Highest Posterior Density intervals)
library(dplyr)
library(ggplot2)
library(lme4)
library(tidyr)

# set weakly informative priors for comparison of Bayes' factors 
priors <- c(set_prior("normal(0, 10)", class = "Intercept"),
            set_prior("normal(0, 1)", class = "b"),
            set_prior("cauchy(0, 1)", class = "sd"),
            set_prior("lkj(2)", class = "cor")
)
n_iter <- 5000
n_warmup <- 2000
n_chains <- 4
n_cores <- 4

##
region = 10
d4.pos5 <- d5 %>% filter(WNum %in% c(region))


# bayes
region5.bf <- brm(FirstPassLog~ wasCode * matchCode + 
                    (1+wasCode * matchCode |Subj) + (1+wasCode * matchCode  |ItemCode), 
                  data = d4.pos5, 
                  prior = priors,
                  iter = n_iter, warmup = n_warmup,
                  chains = n_chains, cores = n_cores, 
                  save_pars = save_pars(all = TRUE), 
                  control = list(adapt_delta = 0.99))
summary(region5.bf)


##further bayesian analysis
priors <- c(set_prior("normal(0, 10)", class = "Intercept"),
            set_prior("normal(0, 1)", class = "b"),
            set_prior("cauchy(0, 1)", class = "sd"),
            set_prior("lkj(2)", class = "cor"))


region5.bf.so <- brm(FirstPassLog ~ matchCode +
                       (1+matchCode|Subj) + (1+matchCode|ItemCode),
                     data = d4.pos5 %>% filter(was == TRUE),
                     prior = priors,
                     iter = n_iter, warmup = n_warmup,
                     chains = n_chains, cores = n_cores,
                     save_pars = save_pars(all = TRUE),
                     control = list(adapt_delta = 0.99))
summary(region5.bf.so)
library(bayestestR)

describe_posterior(region5.bf.so, effects = "fixed", ci = 0.95)
describe_posterior(region5.bf, effects = "fixed", ci = 0.95)

dr <- as_draws_df(region5.bf)

mean(dr$b_wasCode > 0)               # Aux Type
mean(dr$b_matchCode > 0)             # Gender
mean(dr$`b_wasCode:matchCode` > 0)   # Aux Type × Gender




library(tidyverse)


d4_all <- full_join(itemIDs, d2)

d_plot <- d4_all %>%
  group_by(Condition, WNum) %>%
  mutate(ConditionRT   = mean(FirstPass),
         ConditionRTSD = sd(FirstPass)) %>%
  ungroup() %>%
  mutate(zscorebycondition = (FirstPass - ConditionRT)/ConditionRTSD,
         Outlier2 = abs(zscorebycondition) > 2.5) %>%
  filter(Outlier2 == FALSE)

d_plot$FirstPassLog <- log(d_plot$FirstPass)
d_plot$wasCode   <- ifelse(d_plot$was   == TRUE, .5, -.5)
d_plot$matchCode <- ifelse(d_plot$match == TRUE, -.5, .5)

df <- as_tibble(d_plot) %>%
  select(wasCode, matchCode, FirstPassLog, WNum)




###df <- as_tibble(d5) %>% 
## select(wasCode, matchCode, FirstPassLog, WNum)

plot_df <- df %>% 
  mutate(
    wasCode = ifelse(wasCode == -.5, "did", "was"),
    matchCode = ifelse(matchCode == -.5, "match", "mismatch")
  ) %>% 
  group_by(wasCode, matchCode, WNum) %>% 
  summarize_all(list(mean = mean, se = ~ sd(.x)/sqrt(length(.x)))) %>% 
  ungroup() %>% 
  mutate(
    Condition = paste0(wasCode, '-', matchCode),
    WNum = as.integer(WNum)
  )

# 
unique(plot_df$Condition)

annot_text <- tibble(
  wasCode = "did",
  x = 9.15,
  y = mean(range(plot_df$mean)) + 0.06,
  label = "Critical region"
)

annot_seg <- tibble(
  wasCode = "did",
  x = 9.0, xend = 9.0,
  y = mean(range(plot_df$mean)) + 0.055,
  yend = mean(range(plot_df$mean)) + 0.02
)

plot_df %>%
  ggplot(aes(x = WNum, y = mean)) +
  geom_rect(
    aes(xmin = 8.5, xmax = 11.5, ymin = -Inf, ymax = Inf),
    fill = 'grey80', alpha = 0.9, color = NA
  ) +
  geom_line(
    aes(group = Condition, color = Condition, linetype = Condition),
    size = 1.1, position = position_dodge(width = .5)
  ) +
  geom_errorbar(
    aes(group = Condition, ymin = mean - se, ymax = mean + se, color = Condition),
    position = position_dodge(width = .5), width = .7, show.legend = FALSE
  ) +
  geom_point(
    aes(group = Condition, fill = Condition, shape = Condition, color = Condition),
    size = 4.5, position = position_dodge(width = .5), stroke = 1.1
  ) +
  scale_shape_manual(
    values = c("did-match" = 24, "did-mismatch" = 24,
               "was-match" = 22, "was-mismatch" = 22)
  ) +
  scale_fill_manual(
    values = c("did-match" = "#8E063B", "did-mismatch" = "white",
               "was-match" = "#002F70", "was-mismatch" = "white")
  ) +
  scale_color_manual(
    values = c("did-match" = "#8E063B", "did-mismatch" = "#8E063B",
               "was-match" = "#002F70", "was-mismatch" = "#002F70")
  ) +
  scale_linetype_manual(
    values = c("did-match" = "solid", "did-mismatch" = "22",
               "was-match" = "solid", "was-mismatch" = "22")
  ) +
  guides(
    color = guide_legend(
      title = NULL, nrow = 1,
      override.aes = list(size = 1.3, linewidth = 1.3,
                          shape = c(24, 24, 22, 22),
                          fill = c("#8E063B", "white", "#002F70", "white"))
    ),
    fill = "none",
    shape = "none",
    linetype = "none"
  ) +
  facet_wrap(
    ~ wasCode, ncol = 1,
    labeller = as_labeller(c(did = "DID", was = "WAS"))
  ) +
  theme_classic(base_size = 14) +
  scale_x_continuous(
    breaks = 1:16,
    labels = c("How", "impressed", "with", "her/him", "was/did", "the", "tall", "friendly", "salesman",
               "from", "California", "say/ing", "that", "Amanda's", "bosses", "were?"),
    expand = expansion(add = 0.3)
  ) +
  labs(
    title = "Word-by-Word reading times",
    y = "Log Reading Time",
    x = NULL
  ) +
  theme(
    legend.text = element_text(size = 16),
    legend.title = element_blank(),
    legend.position = "top",
    legend.direction = "horizontal",
    legend.key.size = unit(1.3, "cm"),
    legend.spacing.x = unit(0.6, "cm"),
    legend.margin = margin(b = 10),
    axis.text = element_text(color = "black"),
    axis.text.x = element_text(size = 12, face = "bold", color = "black"),
    axis.title.y = element_text(size = 15, face = "bold"),
    plot.title = element_text(size = 16, face = 'bold'),
    plot.title.position = 'plot',
    strip.text = element_text(face = 'bold', size = 14)
  ) +
  geom_text(
    data = annot_text,
    aes(x = x, y = y, label = label),
    size = 6, fontface = "bold", color = "#006400",
    inherit.aes = FALSE
  ) +
  geom_segment(
    data = annot_seg,
    aes(x = x, xend = xend, y = y, yend = yend),
    arrow = arrow(length = unit(0.2, "cm")),
    size = 0.6, color = "#006400",
    inherit.aes = FALSE
  )

ggsave("Figure1.tiff",
       dpi = 600,
       width = 13.5,
       height = 8.5,
       units = "in",
       compression = "lzw")




# interaction plot - critical region 
plot_df_w8_was <- as_tibble(d5) %>%
  filter(WNum == 8) %>%
  select(wasCode, matchCode, FirstPassLog) %>%
  mutate(
    wasCode   = ifelse(wasCode == -.5, "did", "was"),
    matchCode = ifelse(matchCode == -.5, "match", "mismatch")
  ) %>%
  group_by(wasCode, matchCode) %>%
  summarise(mean = mean(FirstPassLog),
            se   = sd(FirstPassLog) / sqrt(n()),
            .groups = "drop")

# 
p2 <- ggplot(plot_df_w8_was, aes(x = wasCode, y = mean, group = matchCode)) +
  geom_line(aes(color = matchCode), linewidth = 1) +
  geom_point(aes(color = matchCode, shape = matchCode), size = 4) +
  geom_errorbar(
    aes(ymin = mean - se, ymax = mean + se, color = matchCode),
    width = 0.1, linewidth = 1
  ) +
  scale_color_manual(
    values = c(match = "#003580", mismatch = "#E8430A"),
    breaks = c("match", "mismatch")
  ) +
  scale_shape_manual(
    values = c(match = 22, mismatch = 24),
    breaks = c("match", "mismatch")
  ) +
  scale_x_discrete(limits = c("did", "was")) +
  annotate(
    "rect",
    xmin = 0.92, xmax = 1.08,
    ymin = plot_df_w8_was %>% filter(wasCode == "did") %>% pull(mean) %>% min() - 0.02,
    ymax = plot_df_w8_was %>% filter(wasCode == "did") %>% pull(mean) %>% max() + 0.02,
    fill = NA, color = "#39FF14", linewidth = 0.4
  ) +
  annotate(
    "text", x = 1,
    y = plot_df_w8_was %>% filter(wasCode == "did") %>% pull(mean) %>% max() + 0.022,
    label = "GMME", color = "#39FF14", fontface = "bold", size = 4
  ) +
  theme_classic(base_size = 12) +
  theme(legend.position = c(0.15, 0.85),
        plot.title = element_text(size = 12)) +
  labs(x = "Aux Type", y = "Mean Log-Transformed Reading Time",
       color = NULL, shape = NULL,
       title = "Interaction plot (Critical region)")

p2  

ggsave("Figure2.tiff", plot = p2, dpi = 600,
       width = 9, height = 6, units = "in", compression = "lzw")




# interaction plot - first spill-over 
plot_df_w8_was <- as_tibble(d5) %>%
  filter(WNum == 9) %>%
  select(wasCode, matchCode, FirstPassLog) %>%
  mutate(
    wasCode   = ifelse(wasCode == -.5, "did", "was"),
    matchCode = ifelse(matchCode == -.5, "match", "mismatch")
  ) %>%
  group_by(wasCode, matchCode) %>%
  summarise(mean = mean(FirstPassLog),
            se   = sd(FirstPassLog) / sqrt(n()),
            .groups = "drop")

# 
p3 <- ggplot(plot_df_w8_was, aes(x = wasCode, y = mean, group = matchCode)) +
  geom_line(aes(color = matchCode), linewidth = 1) +
  geom_point(aes(color = matchCode, shape = matchCode), size = 4) +
  geom_errorbar(
    aes(ymin = mean - se, ymax = mean + se, color = matchCode),
    width = 0.1, linewidth = 1
  ) +
  scale_color_manual(
    values = c(match = "#003580", mismatch = "#E8430A"),
    breaks = c("match", "mismatch")
  ) +
  scale_shape_manual(
    values = c(match = 22, mismatch = 24),
    breaks = c("match", "mismatch")
  ) +
  scale_x_discrete(limits = c("did", "was")) +
  annotate(
    "rect",
    xmin = 0.92, xmax = 1.08,
    ymin = plot_df_w8_was %>% filter(wasCode == "did") %>% pull(mean) %>% min() - 0.02,
    ymax = plot_df_w8_was %>% filter(wasCode == "did") %>% pull(mean) %>% max() + 0.02,
    fill = NA, color = "#39FF14", linewidth = 0.4
  ) +
  annotate(
    "text", x = 1,
    y = plot_df_w8_was %>% filter(wasCode == "did") %>% pull(mean) %>% max() + 0.022,
    label = "GMME", color = "#39FF14", fontface = "bold", size = 4
  ) +
  theme_classic(base_size = 12) +
  theme(legend.position = c(0.15, 0.85),
        plot.title = element_text(size = 12)) +
  labs(x = "Aux Type", y = "Mean Log-Transformed Reading Time",
       color = NULL, shape = NULL,
       title = "Interaction plot (First spill-over region)")

p3   

ggsave("Figure3.tiff", plot = p3, dpi = 600,
       width = 9, height = 6, units = "in", compression = "lzw")



# interaction plot - second spill-over 
plot_df_w8_was <- as_tibble(d5) %>%
  filter(WNum == 10) %>%
  select(wasCode, matchCode, FirstPassLog) %>%
  mutate(
    wasCode   = ifelse(wasCode == -.5, "did", "was"),
    matchCode = ifelse(matchCode == -.5, "match", "mismatch")
  ) %>%
  group_by(wasCode, matchCode) %>%
  summarise(mean = mean(FirstPassLog),
            se   = sd(FirstPassLog) / sqrt(n()),
            .groups = "drop")

# 플롯
p4 <- ggplot(plot_df_w8_was, aes(x = wasCode, y = mean, group = matchCode)) +
  geom_line(aes(color = matchCode), linewidth = 1) +
  geom_point(aes(color = matchCode, shape = matchCode), size = 4) +
  geom_errorbar(
    aes(ymin = mean - se, ymax = mean + se, color = matchCode),
    width = 0.1, linewidth = 1
  ) +
  scale_color_manual(
    values = c(match = "#003580", mismatch = "#E8430A"),
    breaks = c("match", "mismatch")
  ) +
  scale_shape_manual(
    values = c(match = 22, mismatch = 24),
    breaks = c("match", "mismatch")
  ) +
  scale_x_discrete(limits = c("did", "was")) +
  annotate(
    "rect",
    xmin = 0.92, xmax = 1.08,
    ymin = plot_df_w8_was %>% filter(wasCode == "did") %>% pull(mean) %>% min() - 0.02,
    ymax = plot_df_w8_was %>% filter(wasCode == "did") %>% pull(mean) %>% max() + 0.02,
    fill = NA, color = "#39FF14", linewidth = 0.4
  ) +
  annotate(
    "text", x = 1,
    y = plot_df_w8_was %>% filter(wasCode == "did") %>% pull(mean) %>% max() + 0.022,
    label = "GMME", color = "#39FF14", fontface = "bold", size = 4
  ) +
  theme_classic(base_size = 12) +
  theme(legend.position = c(0.15, 0.85),
        plot.title = element_text(size = 12)) +
  labs(x = "Aux Type", y = "Mean Log-Transformed Reading Time",
       color = NULL, shape = NULL,
       title = "Interaction plot (Second spill-over region)")

p4  

ggsave("Figure4.tiff", plot = p4, dpi = 600,
       width = 9, height = 6, units = "in", compression = "lzw")



ggsave("Figure2.tiff", plot = p2, dpi = 600,
       width = 9, height = 6, units = "in", compression = "lzw")

ggsave("Figure3.tiff",
       dpi = 600,
       width = 13.5,
       height = 8.5,
       units = "in",
       compression = "lzw")

ggsave("Figure4.tiff",
       dpi = 600,
       width = 13.5,
       height = 8.5,
       units = "in",
       compression = "lzw")
