##scripts/03_interacting_plant_on_subsequent_plant_biomass.R
library(dplyr)
library(purrr)
library(readr)
library(tibble)
library(Rmisc)
library(car)
library(multcomp)
library(ggplot2)
library(MuMIn)
library(performance)
library(partR2)
library(patchwork)

mct.method2<-read.csv("intermediate_results/metrics.all.csv")
str(mct.method2)
head(mct.method2)

plant_group_key <- tibble(
  pairs = c("AC", "AM", "AO", "HL", "LC", "PL", "TD", "TM", "TR"),
  plant.group = c(
    "grass",   # AC = Agrostis capillaris
    "forb",    # AM = Achillea millefolium
    "grass",   # AO = Anthoxanthum odoratum
    "grass",   # HL = Holcus lanatus
    "legume",  # LC = Lotus corniculatus
    "forb",    # PL = Plantago lanceolata
    "legume",  # TD = Trifolium dubium
    "forb",    # TM = Tripleurospermum maritimum
    "legume"   # TR = Trifolium repens
  )
)
neighbor_species <- plant_group_key$pairs
mct.method2_1 <- map_dfr(neighbor_species, function(sp) {
  
  mct.method2 %>%
    transmute(
      pairs = sp,
      treatment = treatment,
      replicate = parse_number(as.character(replicate)),
      
      # coexistence metrics
      niche.difference = .data[[paste0("ND_", sp, "_JV")]],
      fitness.difference = .data[[paste0("FD.JV.", sp)]],
      
      # alpha coefficients, always with JV above neighbour
      alpha.JV.nei = .data[[paste0("a.JV.", sp)]],
      alpha.nei.JV = .data[[paste0("a.", sp, ".JV")]],
      alpha.nei.nei = .data[[paste0("a.", sp, ".", sp)]]
    )
}) %>%
  left_join(plant_group_key, by = "pairs") %>%
  relocate(plant.group, .after = treatment) %>%
  arrange(pairs, replicate, treatment)

head(mct.method2_1)
names(mct.method2_1)[c(2,4)] <- c("Treatment", "Replicate")

biomass_second.phase<-read.csv("data/work.data.phase2.csv")
head(biomass_second.phase)#biomass unit is mg for subsequent J. vulgaris

biomass_second.phase$Treatment<-as.factor(biomass_second.phase$Treatment)
biomass_second.phase$Conditioning.plant<-as.factor(biomass_second.phase$Conditioning.plant)
biomass_second.phase$Planting<-as.factor(biomass_second.phase$Planting)

data.phase2.mix<-subset(biomass_second.phase , Planting=="Mix")
data.phase2.mix$pairs <- c(rep("AC",5) , rep("AM",5), rep("AO",5), rep("HL",5) , rep("LC",5), rep("PL",5),rep("TD",5) , rep("TM",5), rep("TR",5),
                           rep("AC",4) , rep("AM",4), rep("AO",4), rep("HL",4) , rep("LC",3), rep("PL",5),rep("TD",4) , rep("TM",5), rep("TR",4),
                           rep("AC",5) , rep("AM",5), rep("AO",5), rep("HL",5) , rep("LC",5), rep("PL",5),rep("TD",5) , rep("TM",5), rep("TR",5))

data.phase2.mix$Conditioning.plant<-factor(data.phase2.mix$Conditioning.plant, levels=c("JV_PL","JV_AM","JV_TM","JV_HL","JV_AC","JV_AO","JV_TD","JV_LC","JV_TR"))
head(data.phase2.mix)

data.phase2.mix$Treatment <- c(rep("Control",45) , rep("Pseudomonas",37), rep("Serratia",45) )
merged_df <- merge(data.phase2.mix, mct.method2_1, by=c("Treatment", "pairs", "Replicate"))

work.data.JV.prop <- read.csv("data/work.data.JV.prop.csv")
head(work.data.JV.prop)
work.data.JV.prop$Treatment<-as.factor(work.data.JV.prop$Treatment)
work.data.JV.prop$Conditioning.plant<-as.factor(work.data.JV.prop$Conditioning.plant)
work.data.JV.prop$Planting<-as.factor(work.data.JV.prop$Planting)

work.data.JV.prop.mix <- subset(work.data.JV.prop, Planting=="Mix")
work.data.JV.prop.mix$Treatment <- dplyr::recode(
  work.data.JV.prop.mix$Treatment,
  "PS" = "Pseudomonas",
  "SE" = "Serratia",
  "Control" = "Control"
)
merged_df2 <- merge(merged_df, work.data.JV.prop.mix[,c(1:4,9:14)], by=c("Treatment", "Conditioning.plant", "Replicate") )

m5_1 <- lmer(sqrt(Total.dry.mass) ~ Proportion.of.JV.by.root+ (1|Treatment/pairs), data = merged_df2)
summary(m5_1)#p<0.5, negative effects
r.squaredGLMM(m5_1)#R2=0.04

m6_1 <- lmer(sqrt(Total.dry.mass) ~ Phase1.root.JV + (1|Treatment/pairs), data = merged_df2)
summary(m6_1)#ns
r.squaredGLMM(m6_1)#

FigS5.a <-ggplot(data = merged_df2, aes(x = Proportion.of.JV.by.root, y = Total.dry.mass, color = Treatment)) +
  geom_point(size = 3, shape=16, alpha = 0.8, position = position_dodge(width = 0.5)) +
  geom_smooth(method = "lm", se = TRUE, size = 1, alpha = 0.2, color = "black" ) + 
  scale_color_manual(values = c("Control" = "darkgrey", "Serratia" = "#DDCC77", "Pseudomonas" = "#1f78b4"), labels = c(
    "Sterilized" = "Control", "Serratia" = expression(italic("S. plymuthica")),"Pseudomonas" = expression(italic("P. brassicacearum")))) +  
  labs(x = "Proportion of J. vulgaris's\nroot dry mass", y = "Total dry mass (mg)", color = "Treatment") +
  theme_minimal() + theme(strip.text = element_text(size = 11, color = "black"),
                          strip.background = element_blank(),
                          axis.title = element_text(size = 11, color = "black"),
                          axis.text = element_text(size = 11, color = "black"),
                          panel.grid = element_blank(),
                          legend.position = "",  # remove legend, or adjust as needed
                          panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
                          axis.line = element_line(color = "black", linewidth = 0.5),
                          axis.ticks = element_line(color = "black", linewidth = 0.5)) 

FigS5.b <-ggplot(data = merged_df2, aes(x = Phase1.root.JV, y = Total.dry.mass, color = Treatment)) +
  geom_point(size = 3, shape=16, alpha = 0.8, position = position_dodge(width = 0.5)) +
  #geom_smooth(method = "lm", se = TRUE, size = 1, alpha = 0.2, color = "black" ) + 
  scale_color_manual(values = c("Control" = "darkgrey", "Serratia" = "#DDCC77", "Pseudomonas" = "#1f78b4"), labels = c(
    "Sterilized" = "Control", "Serratia" = expression(italic("S. plymuthica")),"Pseudomonas" = expression(italic("P. brassicacearum")))) +  
  labs(x = "Root dry mass (g) of J. vulgaris\nin interspecific competition", y = "", color = "Treatment") +
  theme_minimal() + theme(strip.text = element_text(size = 11, color = "black"),
                          strip.background = element_blank(),
                          axis.title = element_text(size = 11, color = "black"),
                          axis.text = element_text(size = 11, color = "black"),
                          panel.grid = element_blank(),
                          legend.position = "right",  # remove legend, or adjust as needed
                          panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
                          axis.line = element_line(color = "black", linewidth = 0.5),
                          axis.ticks = element_line(color = "black", linewidth = 0.5)) 
Figure.S5 <-(FigS5.a + labs(title = "(a)") + FigS5.b  + labs(title = "(b)"))
ggsave("output/FigS5.pdf", Figure.S5, width = 7.5, height = 5, dpi = 300)

##calculate the shifts in niche and fitness differences and shifts in subsequent plant growth
dat_change0 <- merged_df2 %>%
  mutate(Treatment = factor(Treatment,
                       levels = c("Control", "Pseudomonas", "Serratia")),
    pairs = factor(pairs),
    Replicate = factor(Replicate)
  ) %>%
  dplyr::select(
    Treatment, pairs, Replicate, 
    niche.difference, fitness.difference,
    Total.dry.mass, Shoot.dry.mass.unit.mg, Root.dry.mass.unit.mg
  )

dat_wide <- dat_change0 %>%
  pivot_wider(
    id_cols = c(pairs, Replicate),
    names_from = Treatment,
    values_from = c(
      niche.difference, fitness.difference,
      Total.dry.mass, Shoot.dry.mass.unit.mg, Root.dry.mass.unit.mg
    ),
    values_fn = mean
  )

change_dat <- bind_rows(
  dat_wide %>%
    transmute(
      pairs, Replicate, 
      Inoculum = "Pseudomonas",
      ND_control = niche.difference_Control,
      ND_bacteria = niche.difference_Pseudomonas,
      FD_control = fitness.difference_Control,
      FD_bacteria = fitness.difference_Pseudomonas,
      delta_ND = niche.difference_Pseudomonas - niche.difference_Control,
      delta_FD = fitness.difference_Pseudomonas - fitness.difference_Control,
      delta_total_biomass = Total.dry.mass_Pseudomonas - Total.dry.mass_Control
    ),
  
  dat_wide %>%
    transmute(
      pairs, Replicate, 
      Inoculum = "Serratia",
      ND_control = niche.difference_Control,
      ND_bacteria = niche.difference_Serratia,
      FD_control = fitness.difference_Control,
      FD_bacteria = fitness.difference_Serratia,
      delta_ND = niche.difference_Serratia - niche.difference_Control,
      delta_FD = fitness.difference_Serratia - fitness.difference_Control,
      delta_total_biomass = Total.dry.mass_Serratia - Total.dry.mass_Control
    )
) %>%
  mutate(
    Inoculum = factor(Inoculum, levels = c("Pseudomonas", "Serratia"))
    ) %>%
  filter(!is.na(delta_ND), !is.na(delta_FD) )

head(change_dat)
summary(change_dat)
table(change_dat$Inoculum)
vars_model <- all.vars(formula(m_delta_biomass_pedo))
dat_pseudo_clean <- change_dat %>% filter(Inoculum == "Pseudomonas") %>%
  filter(if_all(all_of(vars_model), ~ !is.na(.x))) %>% droplevels()

m_delta_biomass_pedo <- lmer(delta_total_biomass ~ delta_ND + delta_FD + (1 | pairs), data = dat_pseudo_clean )
summary(m_delta_biomass_pedo)
car::Anova(m_delta_biomass_pedo, test="F", type = 2)

performance::r2(m_delta_biomass_pedo)
r2_delta_FD <- partR2(
  m_delta_biomass_pedo,
  partvars = c("delta_ND", "delta_FD"),
  data = dat_pseudo_clean,
  nboot = 1000,
  CI = 0.95
)
print(r2_delta_FD)

dat_Serr_clean <- change_dat %>% filter(Inoculum == "Serratia") %>%
  filter(if_all(all_of(vars_model), ~ !is.na(.x))) %>% droplevels()

m_delta_biomass_serr <- lmer(delta_total_biomass ~ delta_ND + delta_FD + (1 | pairs),data = dat_Serr_clean)
summary(m_delta_biomass_serr)
car::Anova(m_delta_biomass_serr,  test="F",type = 2)

r2_delta_FD_2 <- partR2(
  m_delta_biomass_serr,
  partvars = c("delta_ND", "delta_FD"),
  data = subset(change_dat, Inoculum == "Serratia"),
  nboot = 1000,
  CI = 0.95
)
print(r2_delta_FD_2)

##Figure.5 in the manuscript
Fig5a <- ggplot(
  data = subset(change_dat, Inoculum == "Pseudomonas"),
  aes(x = delta_FD, y = delta_total_biomass, color = Inoculum)
) +
  geom_hline(yintercept = 0, linetype = 2, linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.4) +
  geom_point(size = 3, shape = 16, alpha = 0.6) +
  geom_smooth(method = "lm", se = TRUE, alpha = 0.2, color = "black") +
  scale_color_manual(values = c("Pseudomonas" = "#1f78b4")) +
  labs(
    title = expression(italic("P. brassicacearum")),
    x = expression(Delta * " fitness difference"),
    y = expression(Delta * " total dry mass of " * italic("J. vulgaris"))
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 12, face = "italic", hjust = 0.5),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 12),
    panel.grid = element_blank(),
    legend.position = "none",
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    axis.line = element_line(color = "black", linewidth = 0.5),
    axis.ticks = element_line(color = "black", linewidth = 0.5)
  )

Fig5b <- ggplot(
  data = subset(change_dat, Inoculum == "Serratia"),
  aes(x = delta_FD, y = delta_total_biomass, color = Inoculum)
) +
  geom_hline(yintercept = 0, linetype = 2, linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.4) +
  geom_point(size = 3, shape = 16, alpha = 0.6) +
  # geom_smooth(method = "lm", se = TRUE, alpha = 0.2, color = "black") +
  scale_color_manual(values = c("Serratia" = "#DDCC77")) +
  labs(
    title = expression(italic("S. plymuthica")),
    x = expression(Delta * " fitness difference"),
    y = NULL
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 12, face = "italic", hjust = 0.5),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 12),
    panel.grid = element_blank(),
    legend.position = "none",
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    axis.line = element_line(color = "black", linewidth = 0.5),
    axis.ticks = element_line(color = "black", linewidth = 0.5)
  )

Figure5 <- Fig5a + Fig5b + plot_layout(nrow = 1) + plot_annotation(tag_levels = "a")
Figure5
ggsave("output/Figure5.pdf", Figure5, width = 8, height = 5, dpi = 300)
#ggsave("output/Figure5.tiff", Figure5, width = 8, height = 5, dpi = 300)

##run models check treatment effects on ND and FD
hist(mct.method2_1$niche.difference)
m_ND <- lmer(niche.difference ~ Treatment + (1|pairs/Replicate), data = mct.method2_1)
summary(m_ND)
Anova(m_ND, test="F")

hist(mct.method2_1$fitness.difference)
m_FD <- lmer(fitness.difference ~ Treatment + (1|pairs/Replicate), data = mct.method2_1)
summary(m_FD)
Anova(m_FD, test="F")

m_alpha.JV.nei <- lmer(alpha.JV.nei ~ Treatment + (1|pairs/Replicate), data = mct.method2_1)
summary(m_alpha.JV.nei)#ns
Anova(m_alpha.JV.nei)

hist(mct.method2_1$alpha.nei.JV)
m_alpha.nei.JV <- lmer(alpha.nei.JV ~ Treatment + (1|pairs/Replicate), data = mct.method2_1)
summary(m_alpha.nei.JV)#ns
Anova(m_alpha.nei.JV)

hist(mct.method2_1$alpha.nei.nei)
m_alpha.nei.nei <- lmer(alpha.nei.nei ~ Treatment + (1|pairs), data = mct.method2_1)
summary(m_alpha.nei.nei)#ns
Anova(m_alpha.nei.nei)
