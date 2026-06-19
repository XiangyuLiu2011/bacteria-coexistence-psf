##scripts/01_bacterial_effects_on_plant_biomass.R
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpattern)
library(lme4)
library(lmerTest)
library(emmeans)
library(multcomp)
library(multcompView)
library(car)
library(ggpubr)
library(corrplot)
library(Rmisc)
library(patchwork)
biomass_data<-read.csv("data/biomass_workdata.csv")
head(biomass_data)
str(biomass_data)

##Add a new column with descriptive names based on Treatment
biomass_data <- biomass_data %>%
  mutate(Treatment_D = case_when(
    Treatment == "R" ~ "Control",
    Treatment == "Y" ~ "Serratia",
    Treatment == "G" ~ "Pseudomonas"
  ))
biomass_data$Treatment_D<-factor(biomass_data$Treatment_D, levels=c("Control","Serratia","Pseudomonas"))    

biomass_data <- biomass_data %>%
  mutate(Competitor.num = case_when(
    Neighbor.sp == "None" ~ "0",
    Neighbor.sp != "None" ~ "1"#either inter- or intraspecific competition is N=1
  ))

biomass_data <- biomass_data %>%
  mutate(Neighbor.sp = case_when(
    Neighbor.sp == "None" ~ "0",
    TRUE ~ as.character(Neighbor.sp)
  ))
  
biomass_data$Planting<-factor(biomass_data$Planting)
biomass_data$Combination<-factor(biomass_data$Combination)
biomass_data$Focal.sp<-factor(biomass_data$Focal.sp)
biomass_data$Neighbor.sp<-factor(biomass_data$Neighbor.sp)

##first check the alone data, whether bacteria affect plant growth when growing in alone?
biomass.alone<-subset(biomass_data, Planting=="Alone")
dim(biomass.alone)
table(biomass.alone$Focal.sp, biomass.alone$Treatment_D)#For Pseudomonas, 7 other species only have 4 replicates due to the limitation of bacterial inoculation (details in Materials and methods)

#####
##Figure. 2. Bacterial effects on plant growth (Ln(total dry biomass with bacteria/total dry biomass in the control) across alone and monoculture 
species_order <- c("JV", "PL", "TM", "AM", "HL", "AC", "AO", "TD", "LC", "TR")

biomass_effect <- biomass_data %>%  
  filter(Planting %in% c("Alone", "Mono")) %>%
  filter(Treatment_D %in% c("Control", "Serratia", "Pseudomonas")) %>%
  group_by(Planting, Focal.sp, Treatment_D) %>%
  summarise(
    mean_biomass = mean(Total.dry.mass, na.rm = TRUE),
    se_biomass = sd(Total.dry.mass, na.rm = TRUE) / sqrt(sum(!is.na(Total.dry.mass))),
    n = sum(!is.na(Total.dry.mass)),
    .groups = "drop"
  ) %>%
  pivot_wider(
    names_from = Treatment_D,
    values_from = c(mean_biomass, se_biomass, n)
  ) %>%
  mutate(
    LRR_Serratia = log(mean_biomass_Serratia / mean_biomass_Control),
    LRR_Pseudomonas = log(mean_biomass_Pseudomonas / mean_biomass_Control),
    
    # approximate SE of log response ratio
    se_LRR_Serratia = sqrt(
      (se_biomass_Serratia / mean_biomass_Serratia)^2 +
        (se_biomass_Control / mean_biomass_Control)^2
    ),
    se_LRR_Pseudomonas = sqrt(
      (se_biomass_Pseudomonas / mean_biomass_Pseudomonas)^2 +
        (se_biomass_Control / mean_biomass_Control)^2
    )
  ) %>%
  pivot_longer(
    cols = c(LRR_Serratia, LRR_Pseudomonas,
             se_LRR_Serratia, se_LRR_Pseudomonas),
    names_to = c(".value", "Inoculum"),
    names_pattern = "(LRR|se_LRR)_(.*)"
  ) %>%
  mutate(
    Inoculum = factor(Inoculum, levels = c("Pseudomonas", "Serratia")),
    Focal.sp = factor(Focal.sp, levels = rev(species_order)),
    Planting = dplyr::recode(
      as.character(Planting),
      "Alone" = "No competition",
      "Mono"  = "Intraspecific competition"
    ),
    Planting = factor(Planting, levels = c("No competition", "Intraspecific competition")
    )
  )
head(biomass_effect)

biomass_effect_plot <- biomass_effect %>%
  mutate(
    lower.CL = LRR - 1.96 * se_LRR,
    upper.CL = LRR + 1.96 * se_LRR,
    sig_zero = lower.CL > 0 | upper.CL < 0
  )

pd <- position_dodge(width = 0.55)

Fig2_LRR <- ggplot(biomass_effect_plot,
  aes(x = LRR, y = Focal.sp, colour = Inoculum, group = Inoculum)) +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.5) +
  geom_errorbarh(
    aes(xmin = lower.CL, xmax = upper.CL),
    position = pd,
    height = 0,
    linewidth = 0.55,
    alpha = 0.8) + geom_point(aes(shape = sig_zero), position = pd, size = 3, alpha = 0.85) +
  facet_wrap(~ Planting, nrow = 1) +
  scale_colour_manual(
    values = c("Serratia" = "#DDCC77", "Pseudomonas" = "#1f78b4" ),
    labels = c(
      "Serratia" = expression(italic("S. plymuthica")),
      "Pseudomonas" = expression(italic("P. brassicacearum"))
    ) ) +
  scale_shape_manual(
    values = c(`TRUE` = 16, `FALSE` = 1)  ) + guides(shape = "none") +
  theme_classic() +
  labs(x = "ln(Biomass exposured to bacterial inoculation / control)",
    y = NULL, colour = "Bacterial inoculation",
    shape = NULL) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(size = 12,colour = "black"),
    axis.title = element_text(size = 12,colour = "black"),
    axis.text = element_text(size = 11,colour = "black"),
    legend.position = "right",
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.8),
    axis.line = element_line(colour = "black", linewidth = 0.5),
    axis.ticks = element_line(colour = "black", linewidth = 0.5)
  )

Fig2_LRR
ggsave("output/Figure2.pdf", Fig2_LRR, width = 7, height = 6, dpi = 300)

m_LRR1 <- lmer(LRR ~ Inoculum + (1 | Focal.sp), data = subset(biomass_effect, Planting=="No competition"))
summary(m_LRR1)
car::Anova(m_LRR1, type = 2)#across species there is no overall difference between to bacterial inoculum

m_LRR2 <- lmer(LRR ~ Inoculum + (1 | Focal.sp), data = subset(biomass_effect, Planting=="Intraspecific competition"))
summary(m_LRR2)
car::Anova(m_LRR2, type = 2)#across species there is no overall difference between to bacterial inoculum

biomass_effect %>% group_by(Planting, Inoculum) %>%
  summarise(mean_LRR = mean(LRR, na.rm = TRUE),
    se_LRR = sd(LRR, na.rm = TRUE) / sqrt(sum(!is.na(LRR))),
    t_test = list(t.test(LRR, mu = 0)),
    .groups = "drop"
  ) %>%
  mutate(
    p_value = sapply(t_test, function(x) x$p.value),
    statistic = sapply(t_test, function(x) x$statistic),
    df = sapply(t_test, function(x) x$parameter)
  ) %>% dplyr::select(-t_test)#across species LnRR does not significantly differ than zero

##Figure.S1 in the manuscript
#Total biomass of alone growing plants under different bacterial inoculum
biomass.alone$Focal.sp<-factor(biomass.alone$Focal.sp, levels=c("JV","PL","TM","AM","HL","AC","AO","TD","LC","TR"))

Figure.S1 <- ggplot(data = biomass.alone, aes(y=Total.dry.mass, x=Treatment_D, col=Treatment_D)) +
  #geom_point() +
  stat_summary(position=position_dodge2(width=0.5)) +
  #geom_boxplot(alpha=0) +
  facet_wrap(~Focal.sp, nrow=2, scales="free_y") +
  scale_x_discrete(name="") +
  scale_y_continuous(name="Total dry mass (g)") +  scale_x_discrete(name = "", labels = c(
      "Sterilized" = "Control", "Serratia" = expression(italic("S. plymuthica")),"Pseudomonas" = expression(italic("P. brassicacearum"))) ) +
  scale_color_manual(values = c("Sterilized" = "black", "Serratia" = "#DDCC77", "Pseudomonas" = "#1f78b4")) +
  theme_bw() +
  theme(panel.grid.minor = element_blank(),
        axis.text.x = element_text(angle=60, hjust=1, size=10),
        legend.position = "null",
        strip.text = element_text(size = 11,colour = "black"),
        axis.title = element_text(size = 11,colour = "black"),
        axis.text = element_text(size = 11,colour = "black"))
ggsave("output/Figure.S1.pdf", Figure.S1, width = 8, height = 5, dpi = 300)

##test for each species: loop over Focal.sp
biomass.alone %>% group_by(Focal.sp) %>%
  group_map(~ {
    fit <- aov(Total.dry.mass ~ Treatment_D, data = .x)# fit ANOVA
    anova_res <- summary(fit)# ANOVA table
    tukey_res <- TukeyHSD(fit, "Treatment_D")# Tukey post-hoc test
    list(
      species = .y$Focal.sp,
      anova = anova_res,
      tukey = tukey_res
    )
  })

results_alone_biomass_test <- biomass.alone %>%
  group_by(Focal.sp) %>%
  group_map(~ {
    fit <- aov(Total.dry.mass ~ Treatment_D, data = .x)
    tukey <- glht(fit, linfct = mcp(Treatment_D = "Tukey"))
    cld_res <- cld(tukey)
    # Extract Tukey letters
    letters <- cld_res$mcletters$Letters
    # Compute means per treatment
    means <- tapply(.x$Total.dry.mass, .x$Treatment_D, mean, na.rm = TRUE)
    # Sort treatments by descending mean
    ord <- names(sort(means, decreasing = TRUE))
    # Map old letters to new letters so that highest mean = "a"
    unique_letters <- unique(letters[ord])
    new_labels <- setNames(letters[1:length(unique_letters)], unique_letters)
    new_letters <- new_labels[letters]
    tibble(
      species = .y$Focal.sp,
      Treatment_D = names(letters),
      group = new_letters
    )
  }) %>% bind_rows()
View(results_alone_biomass_test)#letters were added mannually to the Fig1_new on Adobe software

##Overall analysis across species
mod_total_alone<-lm(sqrt(Total.dry.mass)~Treatment_D*Focal.sp, data=biomass.alone)
summary(mod_total_alone)
Anova(mod_total_alone, type=3)
ggqqplot(residuals(mod_total_alone))
summary(glht(mod_total_alone, linfct = mcp(Treatment_D = "Tukey")))#overall, Serratia increased total dry mass when plant grown alone

emm1 <- emmeans(mod_total_alone, ~ Treatment_D | Focal.sp)
contrast_vs_control1 <- contrast(
  emm1, method = "trt.vs.ctrl",
  ref = "Control", adjust = "none")
summary(contrast_vs_control1, adjust = "fdr")#Results matched with letters

#####
##Figure.S2 visualization of total dry mass under intraspecific competition
data.mono.mass<-subset(biomass_data, Planting=="Mono")
data.mono.mass$Focal.sp<-factor(data.mono.mass$Focal.sp, levels=c("JV","PL","TM","AM","HL","AC","AO","TD","LC","TR"))
Figure.S2 <- ggplot(data = data.mono.mass, aes(y=Total.dry.mass, x=Treatment_D, col=Treatment_D)) +
  #geom_point() +
  stat_summary(position=position_dodge2(width=0.5)) +
  #geom_boxplot(alpha=0) +
  facet_wrap(~Focal.sp, nrow=2, scales="free_y") +
  scale_x_discrete(name="") +
  scale_y_continuous(name="Total dry mass (g)") +  scale_x_discrete(name = "", labels = c(
    "Sterilized" = "Control", "Serratia" = expression(italic("S. plymuthica")),"Pseudomonas" = expression(italic("P. brassicacearum"))) ) +
  scale_color_manual(values = c("Sterilized" = "black", "Serratia" = "#DDCC77", "Pseudomonas" = "#1f78b4")) +
  theme_bw() +
  theme(panel.grid.minor = element_blank(),
        axis.text.x = element_text(angle=60, hjust=1, size=10),
        legend.position = "null",
        strip.text = element_text(size = 11,colour = "black"),
        axis.title = element_text(size = 11,colour = "black"),
        axis.text = element_text(size = 11,colour = "black"))
ggsave("output/Figure.S2.pdf", Figure.S2, width = 8, height = 5, dpi = 300)

data.mono.mass %>% group_by(Focal.sp) %>%
  group_map(~ {
    fit <- aov(Total.dry.mass ~ Treatment_D, data = .x)# fit ANOVA
    anova_res <- summary(fit)# ANOVA table
    tukey_res <- TukeyHSD(fit, "Treatment_D")# Tukey post-hoc test
    list(
      species = .y$Focal.sp,
      anova = anova_res,
      tukey = tukey_res
    )
  })
  
results_mono_biomass_test <-data.mono.mass %>% group_by(Focal.sp) %>%
    group_map(~ {
    fit <- aov(Total.dry.mass ~ Treatment_D, data = .x)
    tukey <- glht(fit, linfct = mcp(Treatment_D = "Tukey"))
    cld_res <- cld(tukey)
    
    # Extract Tukey letters
    letters <- cld_res$mcletters$Letters
    
    # Compute means per treatment
    means <- tapply(.x$Total.dry.mass, .x$Treatment_D, mean, na.rm = TRUE)
    
    # Sort treatments by descending mean
    ord <- names(sort(means, decreasing = TRUE))
    
    # Map old letters to new letters so that highest mean = "a"
    unique_letters <- unique(letters[ord])
    new_labels <- setNames(letters[1:length(unique_letters)], unique_letters)
    new_letters <- new_labels[letters]
    tibble(
      species = .y$Focal.sp,
      Treatment_D = names(letters),
      group = new_letters
    )
  }) %>%  bind_rows()  
View(results_mono_biomass_test)#same as before that I added letters manually to the figure

##Overall analysis across species
mod_total_mono<-lm(sqrt(Total.dry.mass)~Treatment_D*Focal.sp, data=data.mono.mass)
summary(mod_total_mono)
Anova(mod_total_mono, type=3)
ggqqplot(residuals(mod_total_mono))
summary(glht(mod_total_mono, linfct = mcp(Treatment_D = "Tukey")))

emm2 <- emmeans(mod_total_mono, ~ Treatment_D | Focal.sp)
contrast_vs_control2 <- contrast(
  emm2, method = "trt.vs.ctrl",
  ref = "Control", adjust = "none")
summary(contrast_vs_control2, adjust = "fdr")#

###Current Figure.3
##visualization of interspecific competition
data.mix.mass<-subset(biomass_data, Planting=="Mix")
data.mix.mass$Focal.sp<-factor(data.mix.mass$Focal.sp, levels=c("JV","PL","TM","AM","HL","AC","AO","TD","LC","TR"))
data.mix.mass <- data.mix.mass %>%
  mutate( facet_var = paste(Combination, Focal.sp, sep = "_")  )

data.mix.mass$facet_var <- factor(data.mix.mass$facet_var, levels=c("JV.PL_JV", "JV.TM_JV", "JV.AM_JV",  "JV.HL_JV", "JV.AC_JV", "JV.AO_JV", "JV.TD_JV", "JV.LC_JV", "JV.TR_JV",
                                                                    "JV.PL_PL", "JV.TM_TM", "JV.AM_AM",  "JV.HL_HL", "JV.AC_AC", "JV.AO_AO", "JV.TD_TD", "JV.LC_LC", "JV.TR_TR") )
  
Figure.3 <- ggplot(data = data.mix.mass, aes(y=Total.dry.mass, x=Treatment_D, col=Treatment_D)) +
  #geom_point() +
  stat_summary(position=position_dodge2(width=0.5)) +
  #geom_boxplot(alpha=0) +
  facet_wrap(~facet_var, nrow=2, scales="free_y") +
  scale_x_discrete(name="") +
  scale_y_continuous(name="Total dry mass (g)") +  scale_x_discrete(name = "", labels = c(
    "Sterilized" = "Control", "Serratia" = expression(italic("S. plymuthica")),"Pseudomonas" = expression(italic("P. brassicacearum"))) ) +
  scale_color_manual(values = c("Sterilized" = "black", "Serratia" = "#DDCC77", "Pseudomonas" = "#1f78b4")) +
  theme_bw() +
  theme(panel.grid.minor = element_blank(),
        axis.text.x = element_text(angle=60, hjust=1, size=10),
        legend.position = "null",
        strip.text = element_text(size = 11,colour = "black"),
        axis.title = element_text(size = 11,colour = "black"),
        axis.text = element_text(size = 11,colour = "black"))
ggsave("output/Figure.3.pdf", Figure.3, width = 12, height = 5, dpi = 300)#Figure.3 was reorganized in Adobe Illustrator

data.mix.mass %>% group_by(facet_var) %>%
  group_map(~ {
    fit <- aov(Total.dry.mass ~ Treatment_D, data = .x)# fit ANOVA
    anova_res <- summary(fit)# ANOVA table
    tukey_res <- TukeyHSD(fit, "Treatment_D")# Tukey post-hoc test
    list(
      species = .y$facet_var,
      anova = anova_res,
      tukey = tukey_res
    )
  })

results_mix_biomass_test <-data.mix.mass %>% group_by(facet_var) %>%
  group_map(~ {
    fit <- aov(Total.dry.mass ~ Treatment_D, data = .x)
    tukey <- glht(fit, linfct = mcp(Treatment_D = "Tukey"))
    cld_res <- cld(tukey) 
    letters <- cld_res$mcletters$Letters
    tibble(
      species = .y$facet_var,
      Treatment_D = names(letters),
      group = letters
    )
  }) %>% bind_rows()
View(results_mix_biomass_test)

##JV growth in intra- and interspecific competition
data.JV.mass<-subset(biomass_data, Focal.sp=="JV" & Planting!="Alone")
data.JV.mass$Combination<-factor(data.JV.mass$Combination, levels=c("JV.JV","JV.PL","JV.AM","JV.TM","JV.HL","JV.AC","JV.AO","JV.TD","JV.LC","JV.TR"))

mod_total_JV<-lm(sqrt(Total.dry.mass)~Treatment_D*Combination, data=data.JV.mass)
Anova(mod_total_JV, type=3)

data.others.mass<-subset(data.mix.mass, Focal.sp!="JV")
mod_total_others<-lm(sqrt(Total.dry.mass)~Focal.sp*Treatment_D, data=data.others.mass)
Anova(mod_total_others, type=3)

####analysis on root traits of J. vulgaris
##root traits workdata
root.traits.data<-read.csv("data/root.traits.csv")
head(root.traits.data)#155 rows
table(root.traits.data$Combination)
root.traits.data$Treatment<-factor(root.traits.data$Treatment, levels=c("R","Y","G"))
root.traits.data$Planting<-factor(root.traits.data$Planting)
root.traits.data$Combination<-factor(root.traits.data$Combination)
root.traits.data$Position.in.mono<-factor(root.traits.data$Position.in.mono)
root.traits.data$Neighbor.sp<-factor(root.traits.data$Neighbor.sp)

##merge root traits with JV biomass
#take the JV.JV monoculture and average it per treatment per replicates
## Aggregate to calculate the mean for multiple columns
root.traits.JV.mono <- aggregate(cbind(Length.cm., SurfArea.cm2., RootVolume.cm3., Tips, Forks, Crossings, AvgDiam.mm.) ~ Treatment + Replicate, 
                                     data = subset(root.traits.data, Combination=="JV.JV"), 
                                     FUN = function(x)  mean(x, na.rm = TRUE),  # Custom NA handling
                                     na.action = na.pass) # Prevent dropping of NA rows
root.traits.JV.mono$Combination <- c(rep("JV.JV",15))
root.traits.JV.mono$Planting <- c(rep("Mono",15))
root.traits.JV.mono$Neighbor.sp <- c(rep("JV",15))
root.traits.JV.mono <- root.traits.JV.mono[,c("Combination", "Replicate", "Treatment", "Planting", "Neighbor.sp",
                                              "Length.cm.", "SurfArea.cm2.", "RootVolume.cm3.", "Tips",
                                              "Forks", "Crossings", "AvgDiam.mm.")]

root.traits.JV <- subset(root.traits.data, Combination!="JV.JV")[,-c(1, 7)]
root.traits <- rbind(root.traits.JV,root.traits.JV.mono)
#now merge it with biomass of JV
JV.biomass<-subset(biomass_data, Focal.sp=="JV")

JV.root.traits <- merge(JV.biomass, root.traits, by=c("Treatment", "Planting", "Combination", "Replicate"), all=T)
JV.root.traits <- JV.root.traits[-which(is.na(JV.root.traits)),]
JV.root.traits$SRL <- JV.root.traits$Length.cm.*0.01/JV.root.traits$Root.dry.mass#unit: m/g
#Seems there are two outliers, they need to be excluded
JV.root.traits <- subset(JV.root.traits, SRL < 200)
hist(JV.root.traits$SRL)
hist(JV.root.traits$AvgDiam.mm.)
hist(JV.root.traits$Crossings)#consider to exclude
hist(JV.root.traits$SurfArea.cm2.)
hist(JV.root.traits$Length.cm.)

#check the correlation
corrs1<-cor(JV.root.traits[,c(13:20)], use = "pairwise.complete.obs")
corrplot(corrs1, order="AOE")#highly correlated among root traits, analysis of diameter and SRL are enough

JV.root.traits$Combination<-as.factor(JV.root.traits$Combination)
JV.root.traits1<-subset(JV.root.traits, Combination!="JV")
##I think it is more fair run model without JV alone SRL, but in the figure do visualize it.
mod_JV_SRL<-lm(SRL ~ Treatment_D*Combination, data=JV.root.traits1)
Anova(mod_JV_SRL, type=3)#Combination is significant
summary(glht(mod_JV_SRL, linfct = mcp(Combination = "Tukey")))##
em1 <- emmeans(mod_JV_SRL, ~ Combination)
pairwise_contrasts1 <- pairs(em1, adjust = "tukey")
summary_df1 <- as.data.frame(summary(pairwise_contrasts1))
subset(summary_df1, p.value < 0.05)
summary(glht(mod_JV_SRL, linfct = mcp(Treatment_D = "Tukey")))##

JV.root.traits$Treatment.combination <- interaction(JV.root.traits$Treatment_D, JV.root.traits$Combination)
m_SRL<-lm(SRL ~ Treatment.combination, data=JV.root.traits)
Anova(m_SRL)#
##summary(glht(m_SRL, linfct = mcp(Treatment.combination = "Tukey")))##too slow
em <- emmeans(m_SRL, ~ Treatment.combination)
pairwise_contrasts <- pairs(em, adjust = "tukey")
summary_df <- as.data.frame(summary(pairwise_contrasts))

JV.root.traits.avg = summarySE(JV.root.traits, na.rm=TRUE,
                              measurevar="SRL",
                              groupvars=c("Combination", "Treatment_D"))

JV.root.traits.avg$Combination <- factor(JV.root.traits.avg$Combination, levels=c("JV", "JV.JV","JV.PL","JV.AM","JV.TM","JV.HL","JV.AC","JV.AO","JV.TD","JV.LC","JV.TR"))

treatment_cols <- c("Control" = "grey85","Serratia"    = "#DDCC77", "Pseudomonas" = "#1f78b4")
JV.roots.figS1a<-ggplot(JV.root.traits.avg, aes(fill=Treatment_D, y=SRL, x=Combination, width=.85)) + 
  geom_bar(stat="identity", position=position_dodge(.95), alpha = 0.8,  color = "black")+ 
  geom_errorbar(aes(ymin=SRL-se, ymax=SRL+se), width=.2,
  position=position_dodge(.95)) + ggtitle("") + 
  scale_y_continuous(breaks = seq(from = 0, to = 120, by = 20))+
  scale_fill_manual(
    values = treatment_cols,
    labels = c(
      "Control" = "Control",
      "Serratia" = expression(italic("S. plymuthica")),
      "Pseudomonas" = expression(italic("P. brassicacearum"))
    )
  ) + xlab("") + ylab("Specific root length of J. vulgaris (m/g)")+ theme_bw()+ scale_colour_manual(values = treatment_cols,aesthetics = c("colour", "fill")) + 
  theme(legend.position = "")

##
mod_JV_dia<-lm(AvgDiam.mm. ~ Treatment_D*Combination, data=JV.root.traits1)
Anova(mod_JV_dia, type=3)#Combination is significant
summary(glht(mod_JV_dia, linfct = mcp(Combination = "Tukey")))##
em2 <- emmeans(mod_JV_dia, ~ Combination)
pairwise_contrasts2 <- pairs(em2, adjust = "tukey")
summary_df2 <- as.data.frame(summary(pairwise_contrasts2))
subset(summary_df2, p.value < 0.05)

JV.root.diameter.avg = summarySE(JV.root.traits, na.rm=TRUE,
                               measurevar="AvgDiam.mm.",
                               groupvars=c("Combination", "Treatment_D"))

JV.root.diameter.avg$Combination <- factor(JV.root.traits.avg$Combination, levels=c("JV", "JV.JV","JV.PL","JV.AM","JV.TM","JV.HL","JV.AC","JV.AO","JV.TD","JV.LC","JV.TR"))

JV.roots.figS1b<-ggplot(JV.root.diameter.avg, aes(fill=Treatment_D, y=AvgDiam.mm., x=Combination, width=.85)) + 
  geom_bar(stat="identity", position=position_dodge(.95), alpha = 0.8, color = "black")+ 
  geom_errorbar(aes(ymin=AvgDiam.mm.-se, ymax=AvgDiam.mm.+se), width=.2,
  position=position_dodge(.95)) + ggtitle("") + 
  scale_y_continuous(breaks = seq(from = 0, to = 1, by = 0.2))+
  scale_fill_manual(
    values = treatment_cols,
    labels = c(
      "Control" = "Control",
      "Serratia" = expression(italic("S. plymuthica")),
      "Pseudomonas" = expression(italic("P. brassicacearum"))
    )
  ) +  xlab("Combination") + ylab("Average diameter of J. vulgaris' roots (cm)")+ theme_bw()+ 
  theme(legend.position = "bottom")

root_trait_fig <- (JV.roots.figS1a  + labs(title = "(a)"))  / (JV.roots.figS1b + labs(title = "(a)") )
ggsave("output/Figure.S3.pdf", root_trait_fig, width = 10, height = 10, dpi = 300)
##This is Figure.S3, Asterisks added in Adobe Illustrator
