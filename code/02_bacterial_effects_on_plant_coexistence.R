##scripts/02_bacterial_effects_on_plant_coexistence.R
library(dplyr)
library(ggplot2)
library(tidyr)
library(grid)
library(gridExtra)
library(ggthemes)
library(lme4)
library(lmerTest)
library(cowplot)
library(nlme)
library(ggeffects)
library(MetBrewer)
library(ggeffects)
library(sjPlot)
library(readxl)
library(readr)
library(ggrepel)
library(stringr)
library(ggrepel)

set.seed(123)
head(biomass_data)#use the same biomass data that loaded from script.01

#####there are some functions used in this study
##Using this function to get average biomass and alpha (competitive coefficients), originated from Willing et al. 2024 NEE paper doi:10.1038/s41559-024-02526-1 
get.averages <- function(data) {
  averages <- data %>% 
    # Remove any NA biomasses
    dplyr::filter(!is.na(biomass)) %>%
    # One mean for species x competitor x soil treatment x density combo
    dplyr::group_by(focal.sp, competitor.sp, treatment, competitor.num) %>%
    dplyr::summarise(biomass.mean=mean(biomass), observations=n(),
              biomass.se=sd(biomass)/sqrt(dplyr::n())) %>% 
    # Drop the grouping to prevent problems later on
    ungroup()
  return(averages)
}
#a function to change facilitation (positive alpha) to very low competition in a competition matrix
rm_facilitation<- function (all) {
  seq<-runif(n= length(all[all>0]), min = min(abs(all))/2, max = min(abs(all))/1.5)
  seq<- -(seq)
  all[all>0]<-seq
  return(all)
}

get.alphas <- function(averages, deltaN=NA, wide=T) {
  # Extract reference biomasses: for each focal species, this is simply the
  # biomass when growing alone in sterile/control soil
  refs.long <- averages %>% 
    filter(competitor.num==0,  treatment=='Control') %>%
    dplyr::select(focal.sp, biomass.ref=biomass.mean, biomass.ref.se=biomass.se)
  # Perform alpha calculation
  alphas.long <- averages %>% 
    # Select the necessary density treatments
    filter(is.na(deltaN) | competitor.num == deltaN, competitor.num > 0) %>% 
    transmute(treatment, focal.sp, competitor.sp, deltaN=competitor.num,
              biomass=biomass.mean, biomass.se) %>%
    # Add the appropriate reference treatment
    left_join(refs.long, by='focal.sp') %>%
    # The actual formula for alpha, as given in Ke and Wan (2020)
    mutate(alpha=(biomass-biomass.ref)/(deltaN*biomass.ref))
  
  # Apply rm_facilitation function to replace positive alpha values with low negative values
    alphas.long <- alphas.long %>% mutate(alpha = rm_facilitation(alpha))   
  # If the wide data frame is not needed, simply return the result
  if (!wide) return(alphas.long)
  
  # Reformat the data frame into wide format (one row per treatment/deltaN combo)
  alphas.wide <- alphas.long %>% 
    # Set the name of each alpha; use 'a.' to save some typing later
    mutate(key=paste('a', focal.sp, competitor.sp, sep='.')) %>%
    # Spread the data from the alpha column into multipl columns
    dplyr::select(treatment, deltaN, key, value=alpha) %>%
    spread(key, value)
  # Do the same with reference biomass
  refs.wide <- refs.long %>%
    # Set the name; reference is only specific to focal species
    mutate(key=paste('ref', focal.sp, sep='.')) %>%
    dplyr::select(key, value=biomass.ref) %>%
    spread(key, value)
  # Combine the alphas and reference biomasses
  result <- alphas.wide %>%
    # Add a dummy column to join by (so all rows in alphas.wide are joined with the same row in refs.wide)
    mutate(dummy=T) %>%
    left_join(mutate(refs.wide, dummy=T), by='dummy') %>%
    # Drop the dummy column
    dplyr::select(-dummy)
  # Return the completed data frame
  return(result)
}

##keep the positive alphas
get.alphas2 <- function(averages, deltaN = NA, wide = TRUE) {
  # Extract reference biomasses
  refs.long <- averages %>% 
    filter(competitor.num == 0, treatment == 'Control') %>%
    dplyr::select(focal.sp, biomass.ref = biomass.mean, biomass.ref.se = biomass.se)
  
  # Perform alpha calculation
  alphas.long <- averages %>% 
    filter(is.na(deltaN) | competitor.num == deltaN, competitor.num > 0) %>% 
    transmute(treatment, focal.sp, competitor.sp, deltaN = competitor.num,
              biomass = biomass.mean, biomass.se) %>%
    left_join(refs.long, by = 'focal.sp') %>%
    mutate(alpha = (biomass - biomass.ref) / (deltaN * biomass.ref))
  
  # Return the long format if wide = FALSE
  if (!wide) return(alphas.long)
  
  # Reformat to wide format
  alphas.wide <- alphas.long %>% 
    mutate(key = paste('a', focal.sp, competitor.sp, sep = '.')) %>%
    dplyr::select(treatment, deltaN, key, value = alpha) %>%
    spread(key, value)
  
  # Reference biomass in wide format
  refs.wide <- refs.long %>%
    mutate(key = paste('ref', focal.sp, sep = '.')) %>%
    dplyr::select(key, value = biomass.ref) %>%
    spread(key, value)
  
  # Combine alphas and reference biomass
  result <- alphas.wide %>%
    mutate(dummy = TRUE) %>%
    left_join(mutate(refs.wide, dummy = TRUE), by = 'dummy') %>%
    dplyr::select(-dummy)
  
  return(result)
}

##A modified function for each replicates
get.alphas3 <- function(averages, deltaN=NA, wide=T) {
  # Extract reference biomasses: for each focal species, this is simply the
  # biomass when growing alone in sterile/control soil
  refs.long <- averages %>% 
    filter(competitor.num==0,  treatment=='Control') %>%
    dplyr::select(focal.sp, biomass.ref = biomass)
  # Perform alpha calculation
  alphas.long <- averages %>% 
    # Select the necessary density treatments
    filter(is.na(deltaN) | competitor.num == deltaN, competitor.num > 0) %>% 
    transmute(treatment, focal.sp, competitor.sp, delta_N=competitor.num,
              biomass=biomass) %>%
    # Add the appropriate reference treatment
    left_join(refs.long, by='focal.sp') %>%
    # The actual formula for alpha, as given in Ke and Wan (2020)
    mutate(alpha=(biomass-biomass.ref)/(deltaN*biomass.ref))
  
  # Apply rm_facilitation function to replace positive alpha values with low negative values
  alphas.long <- alphas.long %>% mutate(alpha = rm_facilitation(alpha))   
  # If the wide data frame is not needed, simply return the result
  if (!wide) return(alphas.long)
  
  # Reformat the data frame into wide format (one row per treatment/deltaN combo)
  alphas.wide <- alphas.long %>% 
    # Set the name of each alpha; use 'a.' to save some typing later
    mutate(key=paste('a', focal.sp, competitor.sp, sep='.')) %>%
    # Spread the data from the alpha column into multipl columns
    dplyr::select(treatment, deltaN, key, value=alpha) %>%
    spread(key, value)
  # Do the same with reference biomass
  refs.wide <- refs.long %>%
    # Set the name; reference is only specific to focal species
    mutate(key=paste('ref', focal.sp, sep='.')) %>%
    dplyr::select(key, value=biomass.ref) %>%
    spread(key, value)
  # Combine the alphas and reference biomasses
  result <- alphas.wide %>%
    # Add a dummy column to join by (so all rows in alphas.wide are joined with the same row in refs.wide)
    mutate(dummy=T) %>%
    left_join(mutate(refs.wide, dummy=T), by='dummy') %>%
    # Drop the dummy column
    dplyr::select(-dummy)
  # Return the completed data frame
  return(result)
}

# logged version of MCT calculations, as in Johnson, Dutt & Levine (2022)
# keep: If T (default), keep the original columns in the data frame
get.metrics.log <- function(alphas, keep=T) {
  # Logic for keeping/dropping columns: mutate() keeps, while transmute() drops
  if (keep) my_function <- mutate
  else my_function <- transmute
  
  # Perform calculations
  result <- alphas %>% my_function(treatment, deltaN,
                                   ND_AC_JV = -log(sqrt(a.AC.JV * a.JV.AC / (a.AC.AC * a.JV.JV))),# = log(1/rho)
                                   ND_AM_JV = -log(sqrt(a.AM.JV * a.JV.AM / (a.AM.AM * a.JV.JV))),
                                   ND_AO_JV = -log(sqrt(a.AO.JV * a.JV.AO / (a.AO.AO * a.JV.JV))),
                                   ND_HL_JV = -log(sqrt(a.HL.JV * a.JV.HL / (a.HL.HL * a.JV.JV))),
                                   ND_LC_JV = -log(sqrt(a.LC.JV * a.JV.LC / (a.LC.LC * a.JV.JV))),
                                   ND_PL_JV = -log(sqrt(a.PL.JV * a.JV.PL / (a.PL.PL * a.JV.JV))),
                                   ND_TD_JV = -log(sqrt(a.TD.JV * a.JV.TD / (a.TD.TD * a.JV.JV))),
                                   ND_TR_JV = -log(sqrt(a.TR.JV * a.JV.TR / (a.TR.TR * a.JV.JV))),
                                   ND_TM_JV = -log(sqrt(a.TM.JV * a.JV.TM / (a.TM.TM * a.JV.JV))),
                                   # Repeat this format for all pairs you need
                                   FD.AC.JV = log(sqrt(a.JV.JV * a.JV.AC / (a.AC.AC * a.AC.JV))),# = log(f.Bi.f.Ba)
                                   FD.JV.AC = log(sqrt(a.AC.AC * a.AC.JV / (a.JV.JV * a.JV.AC))),# = log(f.Ba.f.Bi)
                                   FD.AM.JV = log(sqrt(a.JV.JV * a.JV.AM / (a.AM.AM * a.AM.JV))),
                                   FD.JV.AM = log(sqrt(a.AM.AM * a.AM.JV / (a.JV.JV * a.JV.AM))),
                                   FD.AO.JV = log(sqrt(a.JV.JV * a.JV.AO / (a.AO.AO * a.AO.JV))),
                                   FD.JV.AO = log(sqrt(a.AO.AO * a.AO.JV / (a.JV.JV * a.JV.AO))),
                                   FD.HL.JV = log(sqrt(a.JV.JV * a.JV.HL / (a.HL.HL * a.HL.JV))),
                                   FD.JV.HL = log(sqrt(a.HL.HL * a.HL.JV / (a.JV.JV * a.JV.HL))),
                                   FD.LC.JV = log(sqrt(a.JV.JV * a.JV.LC / (a.LC.LC * a.LC.JV))),
                                   FD.JV.LC = log(sqrt(a.LC.LC * a.LC.JV / (a.JV.JV * a.JV.LC))),
                                   FD.PL.JV = log(sqrt(a.JV.JV * a.JV.PL / (a.PL.PL * a.PL.JV))),
                                   FD.JV.PL = log(sqrt(a.PL.PL * a.PL.JV / (a.JV.JV * a.JV.PL))),
                                   FD.TD.JV = log(sqrt(a.JV.JV * a.JV.TD / (a.TD.TD * a.TD.JV))),
                                   FD.JV.TD = log(sqrt(a.TD.TD * a.TD.JV / (a.JV.JV * a.JV.TD))),
                                   FD.TM.JV = log(sqrt(a.JV.JV * a.JV.TM / (a.TM.TM * a.TM.JV))),
                                   FD.JV.TM = log(sqrt(a.TM.TM * a.TM.JV / (a.JV.JV * a.JV.TM))),
                                   FD.TR.JV = log(sqrt(a.JV.JV * a.JV.TR / (a.TR.TR * a.TR.JV))),
                                   FD.JV.TR = log(sqrt(a.TR.TR * a.TR.JV / (a.JV.JV * a.JV.TR))))
                                  
  return(result)
}

##
mct.data_total.mass <- biomass_data %>%
  transmute(focal.sp=Focal.sp, competitor.sp=Neighbor.sp,
            treatment=Treatment_D, replicate=Replicate, competitor.num=Competitor.num,
            biomass=Total.dry.mass) %>% filter(!is.na(biomass))
##mean total dry mass
mct.averages.total.mass<-get.averages(mct.data_total.mass)
mct.averages.total.mass$competitor.num<-as.numeric(mct.averages.total.mass$competitor.num)
mct.alphas.total.mass <- get.alphas(mct.averages.total.mass, 1, wide=T)
mct.alphas.total.mass <- as.data.frame(mct.alphas.total.mass)

mct.alphas.total.mass2 <- get.alphas2(mct.averages.total.mass, 1, wide=T)
mct.alphas.total.mass2 <- as.data.frame(mct.alphas.total.mass2)#TableS2 in the supplementary of manuscript

##To include the uncertainty, it would be better to calculate per replicate without averaging, see Terry & Armitage 2024 Methods in Ecology and Evolution
alphas.list <- lapply(1:5, function(rep_i) {
  get.alphas3(
    subset(mct.data_total.mass, replicate == rep_i),
    deltaN = 1,
    wide = FALSE
  )
})

names(alphas.list) <- paste0("rep", 1:5)
alphas.all <- bind_rows(alphas.list, .id = "replicate")
alphas.mean <- alphas.all %>%
  dplyr::group_by(treatment, focal.sp, competitor.sp, delta_N) %>%
  dplyr::summarise(
    alpha.mean = mean(alpha, na.rm = TRUE),
    alpha.se   = sd(alpha, na.rm = TRUE) / sqrt(sum(!is.na(alpha))),
    .groups = "drop"
  )
#write.csv(alphas.all, "intermediate_results/alphas.all.csv")
alphas.wide.mean <- alphas.mean %>%
  mutate(key = paste0("a.", focal.sp, ".", competitor.sp)) %>%
  dplyr::select(treatment, delta_N, key, value = alpha.mean) %>%
  tidyr::pivot_wider(names_from = key, values_from = value)
alphas.wide.se <- alphas.mean %>%
  mutate(key = paste0("a.", focal.sp, ".", competitor.sp)) %>%
  dplyr::select(treatment, delta_N, key, value = alpha.se) %>%
  tidyr::pivot_wider(names_from = key, values_from = value)
names(alphas.wide.mean)[2] <- "deltaN"

metrics.list2 <- lapply(alphas.list, function(df) {
  df.wide <- df %>% dplyr::rename(deltaN = delta_N) %>%
    mutate(key = paste0("a.", focal.sp, ".", competitor.sp)) %>%
    dplyr::select(treatment, deltaN, key, value = alpha) %>%
    tidyr::pivot_wider(names_from = key, values_from = value)
    get.metrics.log(df.wide, keep = TRUE)
})#NaNs are due to missing values
metrics.all2 <- bind_rows(metrics.list2, .id = "replicate")
#write.csv(metrics.all2, "intermediate_results/metrics.all.csv")
##reorganize the data
species <- c("AC", "AM", "AO", "HL", "LC", "PL", "TD", "TM", "TR")

alpha_long <- lapply(species, function(sp) {
  
  metrics.all2 %>%
    transmute(
      replicate = replicate,
      Treatment = treatment,
      deltaN = deltaN,
      neighbor = sp,
      
      alpha_JV_JV = a.JV.JV,
      alpha_nei_nei = .data[[paste0("a.", sp, ".", sp)]],
      
      # Check direction carefully
      alpha_nei_JV = .data[[paste0("a.", sp, ".JV")]],  # effect of JV on neighbour?
      alpha_JV_nei = .data[[paste0("a.JV.", sp)]],      # effect of neighbour on JV?
      
      ND = .data[[paste0("ND_", sp, "_JV")]],
      FD_JV = .data[[paste0("FD.JV.", sp)]]
    )
}) %>%
  bind_rows() %>%
  mutate(
    Treatment = factor(Treatment),
    neighbor = factor(neighbor),
    pair = factor(paste0("JV_", neighbor))
  )
head(alpha_long)
summary(alpha_long)

alpha_long2 <- alpha_long %>%
  mutate(
    mean_intra_alpha = rowMeans(
      cbind(alpha_JV_JV, alpha_nei_nei),
      na.rm = TRUE
    ),
    mean_inter_alpha = rowMeans(
      cbind(alpha_JV_nei, alpha_nei_JV),
      na.rm = TRUE
    ),
    alpha_balance = mean_intra_alpha - mean_inter_alpha
  )

metrics.summary2 <- metrics.all2 %>%
  group_by(treatment, deltaN) %>%
  dplyr::summarise(
    across(starts_with("ND_"), list(mean = ~mean(.x, na.rm = TRUE),
                                     se = ~sd(.x, na.rm = TRUE) / sqrt(sum(!is.na(.x))))),
    across(starts_with("FD."),   list(mean = ~mean(.x, na.rm = TRUE),
                                     se = ~sd(.x, na.rm = TRUE) / sqrt(sum(!is.na(.x))))),
    .groups = "drop"
  )

##Current Figure 4 in the manuscript
# First, create separate long tables for ND and FD metrics
mct_long <- data.frame()
# List of species codes
species_codes <- c("AC", "AM", "AO", "HL", "LC", "PL", "TD", "TM", "TR")
# Extract data for each species
for(species in species_codes) {
  species_data <- metrics.summary2 %>%
    dplyr::select(treatment, deltaN,
           ND_mean = paste0("ND_", species, "_JV_mean"),
           ND_se = paste0("ND_", species, "_JV_se"),
           FD_mean = paste0("FD.JV.", species, "_mean"), 
           FD_se = paste0("FD.JV.", species, "_se")) %>%
    mutate(species = species)
  
  mct_long <- bind_rows(mct_long, species_data)
}

mct_long <- mct_long %>%
  mutate(
    functional_group = case_when(
      species %in% c("AC", "AO", "HL") ~ "grass",
      species %in% c("AM", "PL", "TM") ~ "forb", 
      species %in% c("LC", "TD", "TR") ~ "legume"
    ),
    species = factor(species, levels = c("AC", "AO", "HL", "AM", "PL", "TM", "LC", "TD", "TR"))
  )
head(mct_long)

mct_long1 <- subset(mct_long, treatment != "Serratia")
mct_long2 <- subset(mct_long, treatment != "Pseudomonas")

# Define boundary data
boundary_data <- data.frame(ND = seq(-4, 3.5, by = 0.05)) %>%
  mutate(
    coex.upr = case_when(ND > 0 ~ ND),
    coex.lwr = case_when(ND > 0 ~ -ND),
    ass.upr = case_when(ND < 0 ~ -ND),
    ass.lwr = case_when(ND < 0 ~ ND)
  )

fig4_new2_a2 <- ggplot(boundary_data, aes(x = ND)) +
  # Background ribbons
  geom_ribbon(aes(ymin = coex.lwr, ymax = coex.upr), alpha = 0.4) +
  geom_ribbon(aes(ymin = ass.lwr, ymax = ass.upr), alpha = 0.2) +
  geom_errorbarh(data = mct_long1,
    aes(x = ND_mean, y = FD_mean, xmin = ND_mean - ND_se, xmax = ND_mean + ND_se), color = "gray70", height = 0.05, alpha = 0.6, linewidth = 0.8
  ) +
  geom_errorbar(
    data = mct_long1,
    aes(x = ND_mean, y = FD_mean, ymin = FD_mean - FD_se, ymax = FD_mean + FD_se),
    color = "gray70", width = 0.05, alpha = 0.6, linewidth = 0.8
  ) +
  
  # black lines connecting points of the same species
  #geom_line(data = mct_long1, aes(x = ND_mean, y = FD_mean, group = species), color = "black", linetype = "solid" ) + 
  # Species labels centered in the white points
  # Larger white background points
  geom_point(
    data = mct_long1, 
    aes(x = ND_mean, y = FD_mean, color = treatment, shape = functional_group), 
    fill = "white", shape = 22, size = 5, stroke = 0.5
  ) +  geom_text(
    data = mct_long1, 
    aes(x = ND_mean, y = FD_mean, label = species), 
    size = 2.5, color = "black") +

  scale_shape_manual(values = c("grass" = 21, "forb" = 22, "legume" = 24)) +
  #scale_fill_manual(values = c("Control" = "black", "Seratia" = "#DDCC77", "Pseudomonas" = "#1f78b4")) +
  scale_color_manual(values = c("Control" = "black", "Seratia" = "#DDCC77", "Pseudomonas" = "#1f78b4")) +
  
  # Custom theme
  theme_classic() + 
  geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
  theme(
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  ) + 
  labs(x = "", y = "Fitness difference (log(fJacobaea/fneighbor))") +
  annotate("text", x = 0, y = 5, label = "Jacobaea wins", size = 3) +
  annotate("text", x = 0, y = -3.5, label = "Neighbor wins", size = 3) +
  annotate("text", x = -2.5, y = 0, label = "Priority effect", size = 3) +
  annotate("text", x = 2, y = 0, label = "Coexistence", size = 3)

fig4_new2_b2 <- ggplot(boundary_data, aes(x = ND)) +
  # Background ribbons
  geom_ribbon(aes(ymin = coex.lwr, ymax = coex.upr), alpha = 0.4) +
  geom_ribbon(aes(ymin = ass.lwr, ymax = ass.upr), alpha = 0.2) +
  
  # Error bars (behind everything)
  geom_errorbarh(
    data = mct_long2,
    aes(x = ND_mean, y = FD_mean, xmin = ND_mean - ND_se, xmax = ND_mean + ND_se),
    color = "gray70", height = 0.05, alpha = 0.6, linewidth = 0.8
  ) +
  geom_errorbar(
    data = mct_long2,
    aes(x = ND_mean, y = FD_mean, ymin = FD_mean - FD_se, ymax = FD_mean + FD_se),
    color = "gray70", width = 0.05, alpha = 0.6, linewidth = 0.8
  ) +
  
  # black lines connecting points of the same species
  #geom_line(data = mct_long1, aes(x = ND_mean, y = FD_mean, group = species), color = "black", linetype = "solid" ) + 
  
  # Larger white background points
  geom_point(
    data = mct_long2, 
    aes(x = ND_mean, y = FD_mean, color = treatment, shape = functional_group), 
    fill = "white", shape = 22, size = 5, stroke = 0.5
  ) +
  
  # Species labels centered in the white points
  geom_text(
    data = mct_long2, 
    aes(x = ND_mean, y = FD_mean, label = species), 
    size = 2.5, color = "black" ) +
  
  scale_shape_manual(values = c("grass" = 21, "forb" = 22, "legume" = 24)) +
  #scale_fill_manual(values = c("Control" = "black", "Serratia" = "#DDCC77", "Pseudomonas" = "#1f78b4")) +
  scale_color_manual(values = c("Control" = "black", "Serratia" = "#DDCC77", "Pseudomonas" = "#1f78b4")) +
  
  # Custom theme
  theme_classic() + 
  geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
  theme(
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  ) + 
  labs(x = "Niche difference (-log(ρ))", y = "Fitness difference (log(fJacobaea/fneighbor))") +
  annotate("text", x = 0, y = 5, label = "Jacobaea wins", size = 3) +
  annotate("text", x = 0, y = -3.5, label = "Neighbor wins", size = 3) +
  annotate("text", x = -2.8, y = 0, label = "Priority effect", size = 3) +
  annotate("text", x = 2, y = 0, label = "Coexistence", size = 3)

Fig4_with.error.bar <- (fig4_new2_a2 + labs(title = "(a)") ) / (fig4_new2_b2 + labs(title = "(b)") )
ggsave("output/Figure4.pdf", Fig4_with.error.bar, width = 6, height = 10, dpi = 300)

##mct.alphas.total.mass is the mean competition coefficients calculated by mean total dry biomass across replicates
mct.metrics <- mct.alphas.total.mass %>% get.metrics.log()
# Reshape `mct.metrics` to long format and add functional group
mct_long <- mct.metrics %>%
  pivot_longer(
    cols = starts_with("ND_"),  
    names_to = "species", 
    values_to = "ND_value"
  ) %>%
  mutate(
    FD_value = case_when(
      species == "ND_AC_JV" ~ FD.JV.AC,
      species == "ND_AO_JV" ~ FD.JV.AO,
      species == "ND_HL_JV" ~ FD.JV.HL,
      species == "ND_AM_JV" ~ FD.JV.AM,
      species == "ND_PL_JV" ~ FD.JV.PL,
      species == "ND_TM_JV" ~ FD.JV.TM,
      species == "ND_LC_JV" ~ FD.JV.LC,
      species == "ND_TD_JV" ~ FD.JV.TD,
      species == "ND_TR_JV" ~ FD.JV.TR
    ),
    species = gsub("ND_|_JV", "", species),  # Clean species names
    functional_group = case_when(
      species %in% c("AC", "AO", "HL") ~ "grass",
      species %in% c("AM", "PL", "TM") ~ "forb",
      species %in% c("LC", "TD", "TR") ~ "legume"
    ),
    species = factor(species, levels = c("AC", "AO", "HL", "AM", "PL", "TM", "LC", "TD", "TR"))  # Order species
  )

# Create a new dataset where Control points are duplicated for both panels
mct_long_panels <- mct_long %>%
  # Create all combinations needed
  tidyr::expand(treatment, nesting(species, ND_value, FD_value, functional_group)) %>%
  # Filter to get the correct points for each panel
  filter(
    (treatment %in% c("Control", "Serratia")) |
      (treatment %in% c("Control", "Pseudomonas"))
  ) %>%
  mutate(panel = case_when(
    treatment %in% c("Control", "Serratia") ~ "a) Control + S. plymuthica",
    treatment %in% c("Control", "Pseudomonas") ~ "b) Control + P. brassicacearum"
  ))

# Alternative simpler approach - duplicate Control points explicitly
mct_long_panels <- bind_rows(
  # Panel a: Control + Seratia
  mct_long %>% 
    filter(treatment %in% c("Control", "Serratia")) %>%
    mutate(panel = "a) Control + S. plymuthica"),
  
  # Panel b: Control + Pseudomonas  
  mct_long %>% 
    filter(treatment %in% c("Control", "Pseudomonas")) %>%
    mutate(panel = "b) Control + P. brassicacearum")
)

##Figure.S4
figS4_new <- ggplot(boundary_data, aes(x = ND)) +
  # Background ribbons - need to duplicate for both panels too
  geom_ribbon(
    data = bind_rows(
      boundary_data %>% mutate(panel = "a) Control + S. plymuthica"),
      boundary_data %>% mutate(panel = "b) Control + P. brassicacearum")
    ),
    aes(ymin = coex.lwr, ymax = coex.upr), alpha = 0.4
  ) +
  geom_ribbon(
    data = bind_rows(
      boundary_data %>% mutate(panel = "a) Control + S. plymuthica"),
      boundary_data %>% mutate(panel = "b) Control + P. brassicacearum")
    ),
    aes(ymin = ass.lwr, ymax = ass.upr), alpha = 0.2
  ) +
  
  # Grey lines connecting points of the same species
  geom_line(
    data = mct_long_panels, 
    aes(x = ND_value, y = FD_value, group = species), 
    color = "black", linetype = "solid" 
  ) + 
  geom_point(
    data = mct_long_panels, 
    aes(x = ND_value, y = FD_value, fill = treatment, color = treatment, shape = functional_group), 
    size = 3
  ) + 
  geom_text_repel(
    data = mct_long_panels %>% filter(treatment == "Control"), 
    aes(x = ND_value-0.05, y = FD_value, label = species), 
    size = 4, box.padding = 0.5, point.padding = 0.3
  ) + 
  scale_shape_manual(values = c("grass" = 21, "forb" = 22, "legume" = 24)) +
  scale_fill_manual(values = c("Control" = "black", "Serratia" = "#DDCC77", "Pseudomonas" = "#1f78b4")) +
  scale_color_manual(values = c("Control" = "black", "Serratia" = "#DDCC77", "Pseudomonas" = "#1f78b4")) +
  theme_classic() + 
  geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
  theme(
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  ) + 
  labs(x = "Niche difference (-log(ρ))", y = "Fitness difference (log(fJacobaea/fneighbor))") +
  
  # Annotations - also need to duplicate for both panels
  annotate("text", x = 0, y = 5.5, label = "Jacobaea wins", size = 5) +
  annotate("text", x = 0, y = -3.5, label = "Neighbor wins", size = 5) +
  annotate("text", x = -2.5, y = 0, label = "Priority effect", size = 5) +
  annotate("text", x = 2, y = 0, label = "Coexistence", size = 5) +
  
  # Facet by the panel variable
  facet_wrap(~ panel, nrow = 2)

print(figS4_new)
ggsave("output/figure.S4.pdf", figS4_new, width = 6, height = 8, dpi = 300)
