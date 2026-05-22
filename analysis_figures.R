# Make figures for the paper

# Upload packages
library(data.table)
library(ggplot2)
library(dplyr)
library(grid)
library(gridExtra)
library(lme4)
library(xtable)
library(car)

# Function for making a forest plot
forest_plot <- function(df, y, EFR = T, colour = NULL, alpha = NULL, title = NULL, colours = NULL, alphas = NULL, 
                        leg_name = NULL, leg_rows = 1, leg_top = FALSE, leg_labels = NULL, hide_legend = FALSE){
  
  # EFR - expected fertility rate
  if(EFR){
    
    # Prepare data: exponentiated estimates and CI
    df <- df %>%
      mutate(
        lower = estimate - 1.96 * SE,
        upper = estimate + 1.96 * SE,
        est_exp = exp(estimate),
        lower_exp = exp(lower),
        upper_exp = exp(upper),
        stars = case_when(
          p_value < 0.001 ~ "***",
          p_value < 0.01  ~ "**",
          p_value < 0.05  ~ "*",
          TRUE            ~ ""
        ),
        star_x = upper_exp * 1.002
      )
    
    xint = 1
    labx = "EFR"
    
    # Axis limits and star position
    x_min <- min(df$lower_exp)
    x_max <- max(df$upper_exp)*1.1 - x_min*0.1
    if(x_min > 0.99){
      x_min <- 0.99
    }
    if(x_max < 1.01){
      x_max <- 1.01
    }
    
  } else{
    
    # Prepare data: exponentiated estimates and CI
    df <- df %>%
      mutate(
        lower = estimate - 1.96 * SE,
        upper = estimate + 1.96 * SE,
        est_exp = estimate,
        lower_exp = lower,
        upper_exp = upper,
        stars = case_when(
          p_value < 0.001 ~ "***",
          p_value < 0.01  ~ "**",
          p_value < 0.05  ~ "*",
          TRUE            ~ ""
        ),
        star_x = upper_exp * 1.027
      )
    
    xint = 0
    labx = substitute(italic(beta))
    
    # Axis limits and star position
    x_min <- min(df$lower_exp)
    x_max <- max(df$upper_exp)*1.11 - x_min*0.11
    if(x_min > -0.01){
      x_min <- -0.01
    }
    if(x_max < 0.01){
      x_max <- 0.01
    }
    
  }
  
  pd <- position_dodge(width = 0.6)
  
  # Tidy-eval handling
  y_quo      <- rlang::enquo(y)
  colour_quo <- rlang::enquo(colour)
  alpha_quo <- rlang::enquo(alpha)
  
  if(leg_top){
    legtitle_hj <- 0.5
    legtitle_pos <- "top"
  } else{
    legtitle_hj <- 0
    legtitle_pos <- "left"
  }
  
  plot <- ggplot(df, aes(x = est_exp, y = !!y_quo))
  if (!rlang::quo_is_null(colour_quo)) {
    plot <- plot + aes(colour = !!colour_quo)
  }
  if (!rlang::quo_is_null(alpha_quo)) {
    plot <- plot + aes(alpha = !!alpha_quo)
    if(is.null(alphas)){
      alphas <- c(1, 0.5)
    }
  }
  
  # legend items
  if (is.null(leg_labels)) {
    col <- rlang::as_name(rlang::ensym(colour))
    leg_labels <- levels(df[[col]])
  }
  
  # Forest plot
  plot <- plot +
    geom_vline(xintercept = xint, linetype = "dashed", color = "grey50") +
    
    geom_errorbarh(
      aes(xmin = lower_exp, xmax = upper_exp),
      height = 0.2,
      position = pd
    ) +
    
    geom_point(
      size = 2,
      position = pd
    ) +
    
    geom_text(
      aes(x = star_x, label = stars),
      position = pd,
      hjust = 0,
      size = 4,
      show.legend = FALSE
    ) +
    
    labs(
      x = labx,
      y = NULL,
      title = title, 
      
    ) +
    
    coord_cartesian(xlim = c(x_min, x_max)) +
    
    theme_bw() +
    theme(
      plot.title = element_text(hjust = 0.5),
      text = element_text(size = 10),
      legend.text = element_text(size = 8),
      legend.title = element_text(size = 9, hjust = legtitle_hj),
      legend.position = "bottom",
      legend.title.position = legtitle_pos,
      legend.spacing.x = unit(3, "pt"),
      legend.spacing.y = unit(2, "pt"),
      legend.key.height = unit(10, "pt"),
      legend.key.width  = unit(12, "pt")
    ) + 
    scale_colour_discrete(guide = guide_legend(reverse = TRUE, nrow = leg_rows, byrow  = TRUE, order = 1), 
                          type = colours, name = leg_name, labels = leg_labels)
  
  if (!rlang::quo_is_null(alpha_quo)) {
    plot <- plot +
      aes(alpha = !!alpha_quo, group  = !!colour_quo) +
      scale_alpha_manual(
        values = alphas,
        guide = guide_legend(nrow = leg_rows, order = 2)#,
        # guide = "none"
      )
  }
  
  if (hide_legend) {
    plot <- plot + theme(legend.position = "none")
  }
  
  return(plot)
  
}

make_table <- function(df, EFR = T, cnames = c()){
  
  
  if(EFR){
    
    # Prepare data: exponentiated estimates and CI
    df <- df %>%
      mutate(
        lower = estimate - 1.96 * SE,
        upper = estimate + 1.96 * SE,
        est_exp = exp(estimate),
        lower_exp = exp(lower),
        upper_exp = exp(upper),
        CI = paste0("$[", round(lower_exp, 3), ",", round(upper_exp, 3), "]$")
      )
    
    df <- as.data.table(df)
    df <- df[, `:=`(lower=NULL, upper=NULL, lower_exp=NULL, upper_exp=NULL)]
    
    fixed_end <- c("est_exp", "CI", "p_value", "estimate", "SE")
    group_cols <- setdiff(colnames(df), fixed_end)
    setcolorder(df, c(group_cols, fixed_end))
    
    colnames(df) <- c(cnames, "EFR", "95% CI", "p-value", "beta", "se")
    
  } else{
    
    # Prepare data: linear estimates and CI
    df <- df %>%
      mutate(
        lower = estimate - 1.96 * SE,
        upper = estimate + 1.96 * SE,
        CI = paste0("$[", round(lower, 3), ",", round(upper, 3), "]$")
      )
    
    df <- as.data.table(df)
    df <- df[, `:=`(lower=NULL, upper=NULL)]
    
    fixed_end <- c("estimate", "SE", "CI", "p_value")
    group_cols <- setdiff(colnames(df), fixed_end)
    setcolorder(df, c(group_cols, fixed_end))
    
    colnames(df) <- c(cnames, "beta", "se", "95% CI", "p-value")
    
  }
  
  df[, `p-value` := format(`p-value`, scientific=T, digits = 2)]
  
  return(df)
  
}

infer_siblings <- function(ebb, kinship_file){
  
  k <- fread(kinship_file)
  k <- k[InfType=="FS" & Kinship > 0.177 & Kinship < 0.354 & ID1 %in% ebb[, vkood] & ID2 %in% ebb[, vkood], .(ID1, ID2)]
  
  mult_sib <- names(table(c(k$ID1, k$ID2)))[table(c(k$ID1, k$ID2))>1]
  
  # create families of several siblings
  k$FID <- 1:nrow(k)
  fid_excl <- c()
  # if somebody from the pair has more than one sibling
  for(i in 2:nrow(k)){
    if(k[i, ID1] %in% mult_sib | k[i, ID2] %in% mult_sib){
      # keep all the rows with them (and their siblings) from the rows above to a table
      k_tmp <- k[1:(i-1),][ID1 %in% k$ID1[i] | ID1 %in% k$ID2[i] | ID2 %in% k$ID1[i] | ID2 %in% k$ID2[i], ]
      # if there are some
      if(nrow(k_tmp)>0){
        # if some of that families have different FIDs
        if(length(unique(k_tmp$FID))>1){
          # this should be useful when first two parts of the family appears independently
          # for example data.table(ID1=c(1,3,1,3,1,2), ID2=c(2,4,4,2,3,4), FID=1:6)
          # but the procedure should be changed
          # currently, this family would be deleted completely
          # luckly, king orders the relatives in a good way and we don't have such cases
          print(k_tmp)
          fid_excl <- c(fid_excl, unique(k_tmp$FID))
        }
        k[i, FID := k_tmp[1, FID]]
      }
    }
  }
  k <- k[!(FID %in% fid_excl),]
  # k <- merge(k, fids, by.x="ID1", by.y="vkood")
  
  kN <- k[, .(.N), by=FID]
  kN <- kN[N %in% c(1, 3, 6, 10, 15, 21), ]
  k <- k[FID %in% kN$FID,]
  
  tr <- k[FID %in% names(table(k[, FID]))[as.vector(table(k[, FID]))>1], ]
  famsize <- data.table(n=c(3,4,5,6,7), edgeN=c(3,6,10,15,21))
  for(f in unique(tr$FID)){
    tr_tmp <- tr[FID==f, ]
    expected_N <- famsize[edgeN == nrow(tr_tmp), n]
    fam_ids <- unique(c(tr_tmp$ID1, tr_tmp$ID2))
    real_N <- length(fam_ids)
    if(real_N != expected_N){
      print(fam_ids)
      k <- k[FID != f,]
    }
  }
  
  k <- rbind(k[, .(ID1, FID)], k[, .(ID2, FID)], use.names=FALSE)
  k <- unique(k)
  
  ebb_sib <- merge(ebb, k, by.x = "vkood", by.y = "ID1")
  ebb_sib <- ebb_sib[, `:=`(PGI_EA_mean_sib=mean(PGI_EA), 
                            PGI_EA_cog_mean_sib=mean(PGI_EA_cog), 
                            PGI_EA_noncog_mean_sib=mean(PGI_EA_noncog)), by = FID]
  ebb_sib[,  `:=`(PGI_EA_sib_deviation = PGI_EA - PGI_EA_mean_sib,
                  PGI_EA_cog_sib_deviation = PGI_EA_cog - PGI_EA_cog_mean_sib,
                  PGI_EA_noncog_sib_deviation = PGI_EA_noncog - PGI_EA_noncog_mean_sib)]
  
  
  return(ebb_sib)
  
}

parental_PGI_glm_processing <- function(ebb, trait, am_adj_coef, model= "quasipoisson"){
  
  # Within family effects of PGI_EA_proband and parental PGIs
  fam <- glm(as.formula(paste0(trait, " ~ PGI_EA_proband + PGI_EA_maternal + PGI_EA_paternal + YoBcat + PoB + wave +", pc_cov)), 
             family = model, data = ebb[!is.na(PGI_EA_proband), ])
  # Extract PGI estimates
  coef_fam <- summary(fam)$coefficients[2:4,]
  
  # Calculate average parental effect (NTC)
  aver_fam_coef <- c((coef_fam[2,1] + coef_fam[3,1])/2,
                     sqrt(coef_fam[2,2]^2 + coef_fam[3,2]^2)/2)
  aver_fam_coef <- c(aver_fam_coef, aver_fam_coef[1]/aver_fam_coef[2])
  aver_fam_coef <- c(aver_fam_coef, pnorm(-abs(aver_fam_coef[3])))
  names(aver_fam_coef) <- c("Estimate","Std. Error", "t value", "Pr(>|t|)")
  
  # Adjust for assortative mating
  aver_fam_coef_adj <- aver_fam_coef
  aver_fam_coef_adj[1:2] <- aver_fam_coef_adj[1:2]/am_adj_coef
  
  # Maternal minus paternal effects
  fam_difpar <- glm(as.formula(paste0(trait, " ~ PGI_EA_proband + PGI_EA_maternal + PGI_EA_paternal + YoBcat + PoB + wave +", pc_cov)), 
                    family = gaussian, data = ebb[!is.na(PGI_EA_proband) & PGI_mat_equal_pat == FALSE, ])
  coef_fam_difpar <- summary(fam_difpar)$coefficients[2:4,]
  
  dif_fam_coef_difpar <- c((coef_fam_difpar[2,1] - coef_fam_difpar[3,1]),
                           sqrt(coef_fam_difpar[2,2]^2 + coef_fam_difpar[3,2]^2))
  dif_fam_coef_difpar <- c(dif_fam_coef_difpar, dif_fam_coef_difpar[1]/dif_fam_coef_difpar[2])
  dif_fam_coef_difpar <- c(dif_fam_coef_difpar, pnorm(-abs(dif_fam_coef_difpar[3])))
  names(dif_fam_coef_difpar) <- c("Estimate","Std. Error", "t value", "Pr(>|t|)")
  
  merge_list <- list(as.data.frame(coef_fam), 
                     aver_fam_coef,
                     aver_fam_coef_adj, 
                     dif_fam_coef_difpar)
  
  coef_fam_merged <- dplyr::bind_rows(merge_list)
  rownames(coef_fam_merged)[4:6] <- c("PGI_EA_parental_average", "PGI_EA_parental_average_adj", "PGI_EA_parental_difference")
  
  return(coef_fam_merged)
  
}



####################
### Prepare data ###
### start ##########
####################

# Upload and merge the preprocessed dataset with phenotype data and principal genetic components (PCs)
ebb <- fread("~/EA_selection/contemporary_data/data/preprocessedData.tsv")

# EA PGSs from PGI repository
pgi_ea <-  fread("/hidden_path/SSGAC_PGI_Repository_v2_EstBB.txt", 
                 select = c("IID", "FATHER_ID", "MOTHER_ID", "PGI_EA", "PGI_EA_proband", "PGI_EA_paternal", "PGI_EA_maternal"))
colnames(pgi_ea)[1] <- "vkood"

# Cog and NonCog EA PGSs
pgi_cog <-  fread("~/EA_heritability/cog_noncog/PRS_Cognitive_noEBB_N.chrALL.sscore")
pgi_noncog <-  fread("~/EA_heritability/cog_noncog/PRS_Noncognitive_noEBB_N.chrALL.sscore")
pgi <- merge(pgi_cog, pgi_noncog, by = "#IID")
colnames(pgi) <- c("vkood", "PGI_EA_cog", "PGI_EA_noncog")

# Merge all data
pgi <- merge(pgi, pgi_ea, by = "vkood")
ebb <- merge(ebb, pgi, by = "vkood")

ebb[, PGI_mat_equal_pat := (PGI_EA_maternal == PGI_EA_paternal)]

# Scale PGSs
ebb[, `:=`(PGI_EA_cog=scale(PGI_EA_cog), PGI_EA_noncog=scale(PGI_EA_noncog), PGI_EA=scale(PGI_EA),
           PGI_EA_proband=scale(PGI_EA_proband), PGI_EA_maternal=scale(PGI_EA_maternal), PGI_EA_paternal=scale(PGI_EA_paternal))]
ebb[, YoB_scale := scale(YoB)]

# Turn EA phenotype into numbers
ebb[EduGroupCode == "B", EA_category := 0]
ebb[EduGroupCode == "I", EA_category := 1]
ebb[EduGroupCode == "A", EA_category := 2]

# Turn empty EA and region of birth (PoB) data into NA
ebb[EduGroupCode == "", EA_category := NA]
ebb[EduGroupCode == "", EduGroupCode := NA]
ebb[EduCode == "", EduCode := NA]
ebb[PoB == "", PoB := NA]

# We will include first 10 PCs as covariates in a population regression model in an independent sample
pc_cov <- paste("PC", 1:10, sep = "", collapse = " + ")

# add YoB as categorical variable
ebb[, YoBcat := paste0("cat", YoB)]
ebb[, wave := fifelse(YoB + AgeAtAgr > 2016, 1L, 0L)]


####################
### Prepare data ###
### stop ###########
####################


########################################################
### N and PGS correlation table for unrelated sample ###
### start ##############################################
########################################################

n_and_cor <- function(ebb){
  
  result <- c(
    nrow(ebb),
    nrow(ebb[!is.na(PGI_EA_proband),]),
    ebb[!is.na(EA_category), cor(EA_category, PGI_EA)],
    ebb[!is.na(EA_category) & !is.na(PGI_EA_proband), cor(EA_category, PGI_EA_proband)],
    ebb[!is.na(EA_category), cor(EA_category, PGI_EA_cog)],
    ebb[!is.na(EA_category), cor(EA_category, PGI_EA_noncog)],
    ebb[!is.na(AFP), cor(AFP, PGI_EA)],
    ebb[!is.na(AFP) & !is.na(PGI_EA_proband), cor(AFP, PGI_EA_proband)],
    ebb[!is.na(AFP), cor(AFP, PGI_EA_cog)],
    ebb[!is.na(AFP), cor(AFP, PGI_EA_noncog)],
    ebb[!is.na(PGI_EA_proband), cor(PGI_EA, PGI_EA_proband)],
    ebb[, cor(PGI_EA, PGI_EA_cog)],
    ebb[, cor(PGI_EA, PGI_EA_noncog)],
    ebb[, cor(PGI_EA_cog, PGI_EA_noncog)]
  )
  
  return(round(result, digits = 3))
  
}

values_vector <- c("N", "N_proband", "EAvsPGI_EA", "EAvsPGI_EA_proband", "EAvsPGI_EA_cog", "EAvsPGI_EA_noncog", 
                   "AFPvsPGI_EA", "AFPvsPGI_EA_proband", "AFPvsPGI_EA_cog", "AFPvsPGI_EA_noncog", 
                   "PGI_EAvsPGI_EA_proband", "PGI_EAvsPGI_EA_cog", "PGI_EAvsPGI_EA_noncog", "PGI_EA_cogvsPGI_EA_noncog")
# All
n_and_cor_all <- n_and_cor(ebb[unrel == TRUE, ])
# Female
n_and_cor_female <- n_and_cor(ebb[female_unrel == TRUE, ])
# Male
n_and_cor_male <- n_and_cor(ebb[male_unrel == TRUE, ])

# Save
n_and_cor_table <- data.table(Variable=values_vector, all=n_and_cor_all, female=n_and_cor_female, male=n_and_cor_male)
write.table(n_and_cor_table, "~/EA_selection/contemporary_data/figures/article/n_and_cor_unrel.tsv", 
            row.names = F, quote = F, sep = "\t")

values_vector <- c("$N$", "$N_{proband}$", "$cor(EA,PGS_{EA})$", "$cor(EA,PGS_{EA,proband})$", "$cor(EA,PGS_{Cog})$", "$cor(EA, PGS_{NonCog})$",
                   "$cor(AFP,PGS_{EA})$", "$cor(AFP,PGS_{EA,proband})$", "$cor(AFP,PGS_{Cog})$", "$cor(AFP, PGS_{NonCog})$",
                   "$cor(PGS_{EA},PGS_{EA,proband})$", "$cor(PGS_{EA},PGS_{Cog})$", "$cor(PGS_{EA}, PGS_{NonCog})$", "$cor(PGS_{Cog}, PGS_{NonCog})$")
n_and_cor_table[, Variable := values_vector]
print(
  xtable(n_and_cor_table),
  file = "~/EA_selection/contemporary_data/figures/article/n_and_cor_unrel.tex",
  type = "latex",
  include.rownames = FALSE,
  sanitize.text.function = identity
)


########################################################
### N and PGS correlation table for unrelated sample ###
### stop ###############################################
########################################################


#######################################
### Figure 1 ##########################
### Effects of PGI_EA, cog, non-cog ###
### start #############################
#######################################

# PGI_EA ~ n_children

ebb[female_unrel == T, PGI_EA_sexscaled := scale(PGI_EA)]
ebb[male_unrel == T, PGI_EA_sexscaled := scale(PGI_EA)]

ebb_meanpgs <- ebb[female_unrel == T | male_unrel == T, .(meanPGS = mean(PGI_EA_sexscaled), sePGS = sd(PGI_EA_sexscaled)/sqrt(.N), N = .N), by = c("Sex", "children")]
ebb_meanpgs <- ebb_meanpgs[order(ebb_meanpgs$children), ][N > 10,]

bar_f <- ggplot(ebb_meanpgs[Sex == 2, ], aes(x = children, y = meanPGS)) + 
  geom_bar(stat = "identity", fill = "#CC79A7") +     
  geom_errorbar(aes(ymin = meanPGS - 1.96*sePGS, ymax = meanPGS + 1.96*sePGS), width = 0.5, linewidth = 0.4) +
  theme_bw() + ylim(c(-1.61, 0.20)) + theme(text = element_text(size = 10)) +
  xlab("Number of children") + ylab(expression(Mean ~ italic(PGS[EA])))

bar_m <- ggplot(ebb_meanpgs[Sex == 1, ], aes(x = children, y = meanPGS)) + 
  geom_bar(stat = "identity", fill = "#0072B2") +     
  geom_errorbar(aes(ymin = meanPGS - 1.96*sePGS, ymax = meanPGS + 1.96*sePGS),width = 0.5, linewidth = 0.4) +
  theme_bw() + ylim(c(-1.61, 0.20)) + theme(text = element_text(size = 10)) +
  xlab("Number of children") + ylab(expression(Mean ~ italic(PGS[EA])))



# Quasipoisson regression with adjusted for the mean number of children within a year-of-berth 3 years window

# EA PGI as the main predictor, PCs as covariates
pop_all <- glm(as.formula(paste0("children ~ PGI_EA + YoBcat + ", pc_cov)), family = quasipoisson, data = ebb[unrel == TRUE, ])
pop_female <- glm(as.formula(paste0("children ~ PGI_EA + YoBcat + ", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE, ])
pop_male <- glm(as.formula(paste0("children ~ PGI_EA + YoBcat + ", pc_cov)), family = quasipoisson, data = ebb[male_unrel == TRUE, ])
# Extract PGI_EA estimates
coef_pop_all <- summary(pop_all)$coefficients[2,]
coef_pop_female <- summary(pop_female)$coefficients[2,]
coef_pop_male <- summary(pop_male)$coefficients[2,]

## Sensitivity analysis with PoB - smaller sample size
pop_all_pob <- glm(as.formula(paste0("children ~ PGI_EA + YoBcat + PoB + ", pc_cov)), family = quasipoisson, data = ebb[unrel == TRUE, ])
pop_female_pob <- glm(as.formula(paste0("children ~ PGI_EA + YoBcat + PoB + ", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE, ])
pop_male_pob <- glm(as.formula(paste0("children ~ PGI_EA + YoBcat + PoB + ", pc_cov)), family = quasipoisson, data = ebb[male_unrel == TRUE, ])
# Extract PGI_EA estimates
coef_pop_all_pob <- summary(pop_all_pob)$coefficients[2,]
coef_pop_female_pob <- summary(pop_female_pob)$coefficients[2,]
coef_pop_male_pob <- summary(pop_male_pob)$coefficients[2,]

## Sensitivity analysis with PoB - smaller sample size
pop_all_wave <- glm(as.formula(paste0("children ~ PGI_EA + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[unrel == TRUE, ])
pop_female_wave <- glm(as.formula(paste0("children ~ PGI_EA + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE, ])
pop_male_wave <- glm(as.formula(paste0("children ~ PGI_EA + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[male_unrel == TRUE, ])
# Extract PGI_EA estimates
coef_pop_all_wave <- summary(pop_all_wave)$coefficients[2,]
coef_pop_female_wave <- summary(pop_female_wave)$coefficients[2,]
coef_pop_male_wave <- summary(pop_male_wave)$coefficients[2,]

# Table with the regression results
df_fig1a <- data.frame(
  category = factor(rep(c("All", "Female", "Male"), 3), levels = rev(c("All", "Female", "Male"))),
  model = factor(rep(c("No", "CoB", "CoB+Wave"), each = 3),
                 levels = rev(c("No", "CoB", "CoB+Wave"))),
  estimate = c(coef_pop_all[1], coef_pop_female[1], coef_pop_male[1], coef_pop_all_pob[1], coef_pop_female_pob[1], coef_pop_male_pob[1],
               coef_pop_all_wave[1], coef_pop_female_wave[1], coef_pop_male_wave[1]),
  SE = c(coef_pop_all[2], coef_pop_female[2], coef_pop_male[2], coef_pop_all_pob[2], coef_pop_female_pob[2], coef_pop_male_pob[2],
         coef_pop_all_wave[2], coef_pop_female_wave[2], coef_pop_male_wave[2]),
  p_value = c(coef_pop_all[4], coef_pop_female[4], coef_pop_male[4], coef_pop_all_pob[4], coef_pop_female_pob[4], coef_pop_male_pob[4],
              coef_pop_all_wave[4], coef_pop_female_wave[4], coef_pop_male_wave[4])
)

# Make figure 1a
fig1a_sm <- forest_plot(df_fig1a, y = category, colour = model, colours = rev(c("#000000", "#D55E00", "#009E73")), leg_name = "Covariates")

# Make figure 1a
fig1a <- forest_plot(as.data.table(df_fig1a)[model == "CoB+Wave", ], 
                     y = category, colour = model, colours = rev(c("#000000", "#D55E00", "#009E73")), hide_legend = TRUE)

st_fig1a <- make_table(df = df_fig1a, EFR = T, cnames = c("Sex", "Covariates"))
st_fig1a[, Covariates := rep(c("$YoB+10PCs$", "$YoB+10PCs+CoB$", "$YoB+10PCs+CoB+Wave$"), each = 3)]
print(
  xtable(st_fig1a, digits = c(0,0,0,3,0,-2,3,3), label = "st_fig1a"),
  file = "~/EA_selection/contemporary_data/figures/article/st_fig1a.tex",
  type = "latex",
  include.rownames = FALSE,
  sanitize.text.function = identity
)



# EA PGI cognitive and non-cognitive
pop_all_cnc <- glm(as.formula(paste0("children ~ PGI_EA_cog + PGI_EA_noncog + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[unrel == TRUE, ])
pop_female_cnc <- glm(as.formula(paste0("children ~ PGI_EA_cog + PGI_EA_noncog + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE, ])
pop_male_cnc <- glm(as.formula(paste0("children ~ PGI_EA_cog + PGI_EA_noncog + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[male_unrel == TRUE, ])
# Extract PGI_EA estimate
coef_pop_all_cnc <- summary(pop_all_cnc)$coefficients[2:3,]
coef_pop_female_cnc <- summary(pop_female_cnc)$coefficients[2:3,]
coef_pop_male_cnc <- summary(pop_male_cnc)$coefficients[2:3,]

# Wald test
linearHypothesis(pop_female_cnc, "PGI_EA_noncog = PGI_EA_cog")
# equal to 2*pnorm(-abs(beta1-beta2), 0, sqrt(se1^2+se2^2 - 2*cov(beta1, beta2)))

# Table with the regression results
df_fig1b <- data.frame(
  category = factor(rep(c("All", "Female", "Male"), 2), levels = rev(c("All", "Female", "Male"))),
  model = factor(rep(c("Cognitive", "Non-cognitive"), each = 3),
                 levels = rev(c("Cognitive", "Non-cognitive"))),
  estimate = c(coef_pop_all_cnc[1,1], coef_pop_female_cnc[1,1], coef_pop_male_cnc[1,1], coef_pop_all_cnc[2,1], coef_pop_female_cnc[2,1], coef_pop_male_cnc[2,1]),
  SE = c(coef_pop_all_cnc[1,2], coef_pop_female_cnc[1,2], coef_pop_male_cnc[1,2], coef_pop_all_cnc[2,2], coef_pop_female_cnc[2,2], coef_pop_male_cnc[2,2]),
  p_value = c(coef_pop_all_cnc[1,4], coef_pop_female_cnc[1,4], coef_pop_male_cnc[1,4], coef_pop_all_cnc[2,4], coef_pop_female_cnc[2,4], coef_pop_male_cnc[2,4])
)

# Make figure 1b
fig1b <- forest_plot(df_fig1b, y = category, colour = model, colours = rev(c("#0072B2", "#E69F00")), leg_name = "Predictor",
                     leg_labels = rev(c(expression(italic(PGS[Cog])), expression(italic(PGS[NonCog])))))

st_fig1b <- make_table(df = df_fig1b, EFR = T, cnames = c("Sex", "PGS"))
st_fig1b[, PGS := rep(c("$Cog$", "$NonCog$"), each = 3)]
print(
  xtable(st_fig1b, digits = c(0,0,0,3,0,-2,3,3), label = "st_fig1b"),
  file = "~/EA_selection/contemporary_data/figures/article/st_fig1b.tex",
  type = "latex",
  include.rownames = FALSE,
  sanitize.text.function = identity
)


fig1 <- list(bar_f, bar_m, fig1a, fig1b)

pdf("~/EA_selection/contemporary_data/figures/article/figure1.pdf", width=6, height=6)

print(
  grid.arrange(
    grobs = fig1,
    layout_matrix = matrix(c(1,1,2,
                             3,4,4,
                             5,4,4), nrow = 3, byrow = T),
    heights = c(1, 1, 0.175),
    widths = c(0.8, 0.2, 0.6)
  )
)

grid.text("a", x = 0.02, y = 0.98, gp = gpar(fontsize=12, fontface = "bold"))
grid.text("b", x = 0.645, y = 0.98, gp = gpar(fontsize=12, fontface = "bold"))
grid.text("c", x = 0.02, y = 0.52, gp = gpar(fontsize=12, fontface = "bold"))
grid.text("d", x = 0.52, y = 0.52, gp = gpar(fontsize=12, fontface = "bold"))

dev.off()


pdf("~/EA_selection/contemporary_data/figures/article/figure1a_SM.pdf", width=3, height=3)

print(fig1a_sm)

dev.off()


#######################################
### Figure 1 ##########################
### Effects of PGI_EA, cog, non-cog ###
### stop ##############################
#######################################



######################################
### Interactions with wave and era ###
### start ############################
######################################

# PGIxEra
#Two thresholds for soviet-post-soviet split: 18 or 25 years old in 1991
#All men are too old to be included in the "post-Soviet" era with 18-years cutoff
pop_female_gxera_18 <- glm(as.formula(paste0("children ~ PGI_EA + I(YoB>1973) + I(PGI_EA*(YoB>1973)) + YoBcat + PoB + wave + ", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE, ])
pop_female_gxera_25 <- glm(as.formula(paste0("children ~ PGI_EA + I(YoB>1966) + I(PGI_EA*(YoB>1966)) + YoBcat + PoB + wave + ", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE, ])
pop_male_gxera_25 <- glm(as.formula(paste0("children ~ PGI_EA + I(YoB>1966) + I(PGI_EA*(YoB>1966)) + YoBcat + PoB + wave + ", pc_cov)), family = quasipoisson, data = ebb[male_unrel == TRUE, ])
pop_female_gxera_18_ea <- glm(as.formula(paste0("children ~ PGI_EA + I(YoB>1973) + I(PGI_EA*(YoB>1973)) + EA_category*PGI_EA + YoBcat + PoB + wave + ", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE, ])
pop_female_gxera_25_ea <- glm(as.formula(paste0("children ~ PGI_EA + I(YoB>1966) + I(PGI_EA*(YoB>1966)) + EA_category*PGI_EA + YoBcat + PoB + wave + ", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE, ])
pop_male_gxera_25_ea <- glm(as.formula(paste0("children ~ PGI_EA + I(YoB>1966) + I(PGI_EA*(YoB>1966)) + EA_category*PGI_EA + YoBcat + PoB + wave + ", pc_cov)), family = quasipoisson, data = ebb[male_unrel == TRUE, ])
# Extract PGIxEra estimates
coef_pop_female_gxera_18 <- summary(pop_female_gxera_18)$coefficients[2:4, c(1,2,4)]
coef_pop_female_gxera_25 <- summary(pop_female_gxera_25)$coefficients[2:4, c(1,2,4)]
coef_pop_male_gxera_25 <- summary(pop_male_gxera_25)$coefficients[2:4, c(1,2,4)]
coef_pop_female_gxera_18_ea <- summary(pop_female_gxera_18_ea)$coefficients[2:4, c(1,2,4)]
coef_pop_female_gxera_25_ea <- summary(pop_female_gxera_25_ea)$coefficients[2:4, c(1,2,4)]
coef_pop_male_gxera_25_ea <- summary(pop_male_gxera_25_ea)$coefficients[2:4, c(1,2,4)]

coef_pop_gxera <- data.table(Env="Era",
                             Sex  = rep(rep(c("Female", "Female", "Male"), each=3), 2), 
                             EA = rep(c("No", "Adj."), each = 9),
                             Age = rep(rep(c("18", "25", "25"), each = 3), 2),
                             Predictor=rep(c("$PGS_{EA}$", "Env", "$PGS_{EA}\\times Env$"), 6),
                             rbind(coef_pop_female_gxera_18, coef_pop_female_gxera_25, coef_pop_male_gxera_25,
                                   coef_pop_female_gxera_18_ea, coef_pop_female_gxera_25_ea, coef_pop_male_gxera_25_ea))

# PGIxWave of participation
pop_male_gxwave <- glm(as.formula(paste0("children ~ PGI_EA + wave + I(PGI_EA*wave) + YoBcat + PoB + ", pc_cov)), family = quasipoisson, data = ebb[male_unrel == TRUE, ])
pop_female_gxwave <- glm(as.formula(paste0("children ~ PGI_EA + wave + I(PGI_EA*wave) + YoBcat + PoB + ", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE, ])
pop_male_gxwave_ea <- glm(as.formula(paste0("children ~ PGI_EA + wave + I(PGI_EA*wave) + EA_category*PGI_EA + YoBcat + PoB + ", pc_cov)), family = quasipoisson, data = ebb[male_unrel == TRUE, ])
pop_female_gxwave_ea <- glm(as.formula(paste0("children ~ PGI_EA + wave + I(PGI_EA*wave) + EA_category*PGI_EA + YoBcat + PoB + ", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE, ])
# Extract PGIxWave estimates
coef_pop_female_gxwave <- summary(pop_female_gxwave)$coefficients[2:4, c(1,2,4)]
coef_pop_male_gxwave <- summary(pop_male_gxwave)$coefficients[2:4, c(1,2,4)]
coef_pop_female_gxwave_ea <- summary(pop_female_gxwave_ea)$coefficients[2:4, c(1,2,4)]
coef_pop_male_gxwave_ea <- summary(pop_male_gxwave_ea)$coefficients[2:4, c(1,2,4)]

coef_pop_gxwave <- data.table(Env = "Wave",
                              Sex = rep(rep(c("Female", "Male"), each=3), 2), 
                              EA = rep(c("No", "Adj."), each = 6),
                              Age = "--",
                              Predictor = rep(c("$PGS_{EA}$", "Env", "$PGS_{EA}\\times Env$"), 4),
                              rbind(coef_pop_female_gxwave, coef_pop_male_gxwave,
                                    coef_pop_female_gxwave_ea, coef_pop_male_gxwave_ea))

# Merge Wave and Era results
coef_wave_era <- rbind(coef_pop_gxwave, coef_pop_gxera)
colnames(coef_wave_era) <- c("Env", "Sex", "EA", "Age", "Predictor", "beta", "SE", "p-value")
coef_wave_era[, `:=`(beta=round(beta, 3), SE=round(SE, 3), `p-value`=format(`p-value`, scientific=T, digits = 2))]
write.table(coef_wave_era, "~/EA_selection/contemporary_data/figures/article/PGIxWave_Era.tsv", 
            row.names = F, quote = F, sep = "\t")
print(
  xtable(coef_wave_era, digits = c(1,1,1,1,1,1,3,3,-2)),
  file = "~/EA_selection/contemporary_data/figures/article/wave_era_interactions.tex",
  type = "latex",
  include.rownames = FALSE,
  sanitize.text.function = identity
)

######################################
### Interactions with wave and era ###
### stop #############################
######################################




##########################################
### Figure 2 #############################
### Mediator and moderator roles of EA ###
### start ################################
##########################################

## EA as a covariate, population estimates
# EA phenotype as a categorical covariate, coded as 11 levels of education
# The reference category includes only two individuals so all the coefficients for the categories are not significant
pop_male_ea <- glm(as.formula(paste0("children ~ PGI_EA + EduCode + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[male_unrel == TRUE, ])
pop_female_ea <- glm(as.formula(paste0("children ~ PGI_EA + EduCode + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE, ])
# Extract PGI_EA estimates
coef_pop_female_ea <- summary(pop_female_ea)$coefficients[2,]
coef_pop_male_ea <- summary(pop_male_ea)$coefficients[2,]

# EA phenotype as a ordinal (quantitative) covariate, coded as three values: 0, 1, 3
pop_female_eacat <- glm(as.formula(paste0("children ~ PGI_EA + EA_category + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE, ])
pop_male_eacat <- glm(as.formula(paste0("children ~ PGI_EA + EA_category + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[male_unrel == TRUE, ])
# Extract PGI_EA and EA estimates
coef_pop_female_eacat <- summary(pop_female_eacat)$coefficients[2:3,]
coef_pop_male_eacat <- summary(pop_male_eacat)$coefficients[2:3,]

# EA adjusted
df_fig2a <- data.frame(
  category = factor(rep(c("Female", "Male"), 4), levels = rev(c("Female", "Male"))),
  model = factor(rep(c("PGS", "PGS adj. EA(11)", "PGS adj. EA(3)", "EA(3)"), each = 2),
                 levels = rev(c("PGS", "PGS adj. EA(11)", "PGS adj. EA(3)", "EA(3)"))),
  estimate = c(coef_pop_female_wave[1], coef_pop_male_wave[1], coef_pop_female_ea[1], coef_pop_male_ea[1], coef_pop_female_eacat[1,1], coef_pop_male_eacat[1,1], coef_pop_female_eacat[2,1], coef_pop_male_eacat[2,1]),
  SE = c(coef_pop_female_wave[2], coef_pop_male_wave[2], coef_pop_female_ea[2], coef_pop_male_ea[2], coef_pop_female_eacat[1,2], coef_pop_male_eacat[1,2], coef_pop_female_eacat[2,2], coef_pop_male_eacat[2,2]),
  p_value = c(coef_pop_female_wave[4], coef_pop_male_wave[4], coef_pop_female_ea[4], coef_pop_male_ea[4], coef_pop_female_eacat[1,4], coef_pop_male_eacat[1,4], coef_pop_female_eacat[2,4], coef_pop_male_eacat[2,4])
)

# Make figure 2a
fig2a <- forest_plot(df_fig2a, y = category, colour = model, colours = rev(c("#009E73", "#D55E00", "#F0E442", "#000000")), 
                     leg_name = "Predictor", leg_rows = 2, leg_top = T, 
                     leg_labels = rev(c(expression(italic(PGS[EA])), expression(paste(italic(PGS[EA]), ' adj. EA(11)')),
                                        expression(paste(italic(PGS[EA]), ' adj. EA(3)')), "EA(3)")))

st_fig2a <- make_table(df = df_fig2a, EFR = T, cnames = c("Sex", "Predictor"))
st_fig2a <- st_fig2a[Predictor != "PGS", ]
st_fig2a[, Predictor := rep(c("$PGS_{EA} adj. EA(11)$", "$PGS_{EA} adj. EA(3)$", "EA(3)"), each = 2)]
print(
  xtable(st_fig2a, digits = c(0,0,0,3,0,-2,3,3), label = "st_fig2a"),
  file = "~/EA_selection/contemporary_data/figures/article/st_fig2a.tex",
  type = "latex",
  include.rownames = FALSE,
  sanitize.text.function = identity
)


# Cognitive and non-cognitive
pop_female_cnc_eacat <- glm(as.formula(paste0("children ~ PGI_EA_cog + PGI_EA_noncog + EA_category + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE, ])
pop_male_cnc_eacat <- glm(as.formula(paste0("children ~ PGI_EA_cog + PGI_EA_noncog + EA_category + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[male_unrel == TRUE, ])
# Extract PGI_EA and EA estimates
coef_pop_female_cnc_eacat <- summary(pop_female_cnc_eacat)$coefficients[2:4,]
coef_pop_male_cnc_eacat <- summary(pop_male_cnc_eacat)$coefficients[2:4,]

# EA adjusted, cog - non-cog
df_fig2b <- data.frame(
  category = factor(rep(c("Female", "Male"), 4), levels = rev(c("Female", "Male"))),
  model = factor(rep(c("Cog", "Cog adj.", "NonCog", "NonCog adj."), each = 2),
                 levels = rev(c("Cog", "Cog adj.", "NonCog", "NonCog adj."))),
  estimate = c(coef_pop_female_cnc[1,1], coef_pop_male_cnc[1,1], coef_pop_female_cnc_eacat[1,1], coef_pop_male_cnc_eacat[1,1], 
               coef_pop_female_cnc[2,1], coef_pop_male_cnc[2,1], coef_pop_female_cnc_eacat[2,1], coef_pop_male_cnc_eacat[2,1]),
  SE = c(coef_pop_female_cnc[1,2], coef_pop_male_cnc[1,2], coef_pop_female_cnc_eacat[1,2], coef_pop_male_cnc_eacat[1,2], 
         coef_pop_female_cnc[2,2], coef_pop_male_cnc[2,2], coef_pop_female_cnc_eacat[2,2], coef_pop_male_cnc_eacat[2,2]),
  p_value = c(coef_pop_female_cnc[1,4], coef_pop_male_cnc[1,4], coef_pop_female_cnc_eacat[1,4], coef_pop_male_cnc_eacat[1,4], 
              coef_pop_female_cnc[2,4], coef_pop_male_cnc[2,4], coef_pop_female_cnc_eacat[2,4], coef_pop_male_cnc_eacat[2,4])
)

# Make figure 2b
fig2b <- forest_plot(df_fig2b, y = category, colour = model, colours = rev(c("#0072B2", "#56B4E9", "#E69F00", "#F0E442")), 
                     leg_name = "Predictor", leg_rows = 2, , leg_top = T,
                     leg_labels = rev(c(expression(italic(PGS[Cog])), expression(paste(italic(PGS[Cog]), ' adj.')),
                                        expression(italic(PGS[NonCog])), expression(paste(italic(PGS[NonCog]), ' adj.')))))

st_fig2b <- make_table(df = df_fig2b, EFR = T, cnames = c("Sex", "Predictor"))
st_fig2b <- st_fig2b[!(Predictor %in% c("Cog", "NonCog"))]
st_fig2b[, Predictor := rep(c("$PGS_{Cog} adj.$", "$PGS_{NonCog} adj.$"), each = 2)]
print(
  xtable(st_fig2b, digits = c(0,0,0,3,0,-2,3,3), label = "st_fig2b"),
  file = "~/EA_selection/contemporary_data/figures/article/st_fig2b.tex",
  type = "latex",
  include.rownames = FALSE,
  sanitize.text.function = identity
)




# Remake 2a and 2b similar to 3a !!!!!!!!
# fig2b <- forest_plot(df_fig2b, y = category, colour = predictor, alpha = model, 
#                      colours = rev(c("#009E73", "#0072B2", "#E69F00", "#000000")), leg_name = "Predictor", leg_rows = 3, , leg_top = T, alphas = c(1, 0.4))
# !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!




# Interactions
## PGIxEA
pop_female_gxea <- glm(as.formula(paste0("children ~ PGI_EA + EA_category + I(PGI_EA*EA_category) + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE, ])
pop_male_gxea <- glm(as.formula(paste0("children ~ PGI_EA + EA_category + I(PGI_EA*EA_category) + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[male_unrel == TRUE, ])
# Extract PGIxEA estimates
coef_pop_female_gxea <- summary(pop_female_gxea)$coefficients[2:4, c(1,2,4)]
coef_pop_male_gxea <- summary(pop_male_gxea)$coefficients[2:4, c(1,2,4)]
coef_pop_gxea <- data.table(rep(c("Female", "Male"), each=3), rep(rownames(coef_pop_female_gxea), 2), rbind(coef_pop_female_gxea, coef_pop_male_gxea))
colnames(coef_pop_gxea) <- c("Sex", "Predictor", "beta", "SE", "p-value")
coef_pop_gxea[, `:=`(beta=round(beta, 3), SE=round(SE, 3), `p-value`=format(`p-value`, scientific=T, digits = 2))]
write.table(coef_pop_gxea, "~/EA_selection/contemporary_data/figures/article/PGIxEA.tsv", 
            row.names = F, quote = F, sep = "\t")


# PGI effect, stratified by EA
# For women as there is significant interaction
pop_female_eaB <- glm(as.formula(paste0("children ~ PGI_EA + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE & EA_category == 0, ])
pop_female_eaI <- glm(as.formula(paste0("children ~ PGI_EA + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE & EA_category == 1, ])
pop_female_eaA <- glm(as.formula(paste0("children ~ PGI_EA + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE & EA_category == 2, ])
# Extract PGI_EA estimates
coef_pop_female_eaB <- summary(pop_female_eaB)$coefficients[2,]
coef_pop_female_eaI <- summary(pop_female_eaI)$coefficients[2,]
coef_pop_female_eaA <- summary(pop_female_eaA)$coefficients[2,]

# For men as null effect in them can be caused by participation bias, and in general, the effect can be null on average but significant for some categories
pop_male_eaB <- glm(as.formula(paste0("children ~ PGI_EA + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[male_unrel == TRUE & EA_category == 0, ])
pop_male_eaI <- glm(as.formula(paste0("children ~ PGI_EA + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[male_unrel == TRUE & EA_category == 1, ])
pop_male_eaA <- glm(as.formula(paste0("children ~ PGI_EA + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[male_unrel == TRUE & EA_category == 2, ])
# Extract PGI_EA estimates
coef_pop_male_eaB <- summary(pop_male_eaB)$coefficients[2,]
coef_pop_male_eaI <- summary(pop_male_eaI)$coefficients[2,]
coef_pop_male_eaA <- summary(pop_male_eaA)$coefficients[2,]


# Table with the regression results
df_fig2c <- data.frame(
  category = factor(rep(c("All", "Basic", "Intermediate", "Advanced"), 2), levels = rev(c("All", "Basic", "Intermediate", "Advanced"))),
  sex = factor(rep(c("Female", "Male"), each = 4), levels = rev(c("Female", "Male"))),
  estimate = c(coef_pop_female_wave[1], coef_pop_female_eaB[1], coef_pop_female_eaI[1], coef_pop_female_eaA[1],
               coef_pop_male_wave[1], coef_pop_male_eaB[1], coef_pop_male_eaI[1], coef_pop_male_eaA[1]),
  SE = c(coef_pop_female_wave[2], coef_pop_female_eaB[2], coef_pop_female_eaI[2], coef_pop_female_eaA[2],
         coef_pop_male_wave[2], coef_pop_male_eaB[2], coef_pop_male_eaI[2], coef_pop_male_eaA[2]),
  p_value = c(coef_pop_female_wave[4], coef_pop_female_eaB[4], coef_pop_female_eaI[4], coef_pop_female_eaA[4],
              coef_pop_male_wave[4], coef_pop_male_eaB[4], coef_pop_male_eaI[4], coef_pop_male_eaA[4])
)

# Make figure 2c
fig2c <- forest_plot(df_fig2c, y = category, colour = sex, colours = rev(c("#CC79A7","#0072B2")), leg_name = "Sex")

st_fig2c <- make_table(df = df_fig2c, EFR = T, cnames = c("EA", "Sex"))
print(
  xtable(st_fig2c, digits = c(0,0,0,3,0,-2,3,3), label = "st_fig2c"),
  file = "~/EA_selection/contemporary_data/figures/article/st_fig2c.tex",
  type = "latex",
  include.rownames = FALSE,
  sanitize.text.function = identity
)


# EA effect, stratified by PGS
# For women as there is significant interaction
pop_female_ea_pgiall <- glm(as.formula(paste0("children ~ EA_category + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE, ])
pop_female_ea_pgi1 <- glm(as.formula(paste0("children ~ EA_category + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE &                  PGI_EA < -1.5, ])
pop_female_ea_pgi2 <- glm(as.formula(paste0("children ~ EA_category + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE & -1.5 <= PGI_EA & PGI_EA < -0.5, ])
pop_female_ea_pgi3 <- glm(as.formula(paste0("children ~ EA_category + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE & -0.5 <= PGI_EA & PGI_EA <  0.5, ])
pop_female_ea_pgi4 <- glm(as.formula(paste0("children ~ EA_category + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE &  0.5 <= PGI_EA & PGI_EA <  1.5, ])
pop_female_ea_pgi5 <- glm(as.formula(paste0("children ~ EA_category + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE &  1.5 <= PGI_EA               , ])
# Extract EA estimates
coef_pop_female_ea_pgiall <- summary(pop_female_ea_pgiall)$coefficients[2,]
coef_pop_female_ea_pgi1 <- summary(pop_female_ea_pgi1)$coefficients[2,]
coef_pop_female_ea_pgi2 <- summary(pop_female_ea_pgi2)$coefficients[2,]
coef_pop_female_ea_pgi3 <- summary(pop_female_ea_pgi3)$coefficients[2,]
coef_pop_female_ea_pgi4 <- summary(pop_female_ea_pgi4)$coefficients[2,]
coef_pop_female_ea_pgi5 <- summary(pop_female_ea_pgi5)$coefficients[2,]

# For women as there is significant interaction
pop_male_ea_pgiall <- glm(as.formula(paste0("children ~ EA_category + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[male_unrel == TRUE, ])
pop_male_ea_pgi1 <- glm(as.formula(paste0("children ~ EA_category + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[male_unrel == TRUE &                  PGI_EA < -1.5, ])
pop_male_ea_pgi2 <- glm(as.formula(paste0("children ~ EA_category + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[male_unrel == TRUE & -1.5 <= PGI_EA & PGI_EA < -0.5, ])
pop_male_ea_pgi3 <- glm(as.formula(paste0("children ~ EA_category + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[male_unrel == TRUE & -0.5 <= PGI_EA & PGI_EA <  0.5, ])
pop_male_ea_pgi4 <- glm(as.formula(paste0("children ~ EA_category + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[male_unrel == TRUE &  0.5 <= PGI_EA & PGI_EA <  1.5, ])
pop_male_ea_pgi5 <- glm(as.formula(paste0("children ~ EA_category + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[male_unrel == TRUE &  1.5 <= PGI_EA                , ])
# Extract EA estimates
coef_pop_male_ea_pgiall <- summary(pop_male_ea_pgiall)$coefficients[2,]
coef_pop_male_ea_pgi1 <- summary(pop_male_ea_pgi1)$coefficients[2,]
coef_pop_male_ea_pgi2 <- summary(pop_male_ea_pgi2)$coefficients[2,]
coef_pop_male_ea_pgi3 <- summary(pop_male_ea_pgi3)$coefficients[2,]
coef_pop_male_ea_pgi4 <- summary(pop_male_ea_pgi4)$coefficients[2,]
coef_pop_male_ea_pgi5 <- summary(pop_male_ea_pgi5)$coefficients[2,]


# Table with the regression results
df_fig2d <- data.frame(
  category = factor(rep(c("All", "(, -1.5)", "[-1.5, -0.5)", "[-0.5, 0.5)", "[0.5, 1.5)", "[1.5, )"), 2), 
                    levels = rev(c("All", "(, -1.5)", "[-1.5, -0.5)", "[-0.5, 0.5)", "[0.5, 1.5)", "[1.5, )"))),
  sex = factor(rep(c("Female", "Male"), each = 6), levels = rev(c("Female", "Male"))),
  estimate = c(coef_pop_female_ea_pgiall[1], coef_pop_female_ea_pgi1[1], coef_pop_female_ea_pgi2[1], coef_pop_female_ea_pgi3[1], coef_pop_female_ea_pgi4[1], coef_pop_female_ea_pgi5[1],
               coef_pop_male_ea_pgiall[1], coef_pop_male_ea_pgi1[1], coef_pop_male_ea_pgi2[1], coef_pop_male_ea_pgi3[1], coef_pop_male_ea_pgi4[1], coef_pop_male_ea_pgi5[1]),
  SE = c(coef_pop_female_ea_pgiall[2], coef_pop_female_ea_pgi1[2], coef_pop_female_ea_pgi2[2], coef_pop_female_ea_pgi3[2], coef_pop_female_ea_pgi4[2], coef_pop_female_ea_pgi5[2],
         coef_pop_male_ea_pgiall[2], coef_pop_male_ea_pgi1[2], coef_pop_male_ea_pgi2[2], coef_pop_male_ea_pgi3[2], coef_pop_male_ea_pgi4[2], coef_pop_male_ea_pgi5[2]),
  p_value = c(coef_pop_female_ea_pgiall[4], coef_pop_female_ea_pgi1[4], coef_pop_female_ea_pgi2[4], coef_pop_female_ea_pgi3[4], coef_pop_female_ea_pgi4[4], coef_pop_female_ea_pgi5[4],
              coef_pop_male_ea_pgiall[4], coef_pop_male_ea_pgi1[4], coef_pop_male_ea_pgi2[4], coef_pop_male_ea_pgi3[4], coef_pop_male_ea_pgi4[4], coef_pop_male_ea_pgi5[4])
)

# Make figure 2c
fig2d <- forest_plot(df_fig2d, y = category, colour = sex, colours = rev(c("#CC79A7","#0072B2")), leg_name = "Sex")

st_fig2d <- make_table(df = df_fig2d, EFR = T, cnames = c("$PGS_{EA}$ range", "Sex"))
print(
  xtable(st_fig2d, digits = c(0,0,0,3,0,-2,3,3), label = "st_fig2d"),
  file = "~/EA_selection/contemporary_data/figures/article/st_fig2d.tex",
  type = "latex",
  include.rownames = FALSE,
  sanitize.text.function = identity
)


fig2 <- list(fig2a, fig2b, fig2c, fig2d)


pdf("~/EA_selection/contemporary_data/figures/article/figure2.pdf", width=6, height=6)

print(
  grid.arrange(
    grobs = fig2,
    layout_matrix = matrix(c(1,2,3,4), nrow = 2, byrow = T),
    heights = c(1.2, 1)
  )
)

grid.text("a", x = 0.02, y = 0.98, gp = gpar(fontsize=12, fontface = "bold"))
grid.text("b", x = 0.52, y = 0.98, gp = gpar(fontsize=12, fontface = "bold"))
grid.text("c", x = 0.02, y = 0.435, gp = gpar(fontsize=12, fontface = "bold"))
grid.text("d", x = 0.52, y = 0.435, gp = gpar(fontsize=12, fontface = "bold"))

dev.off()




##########################################
### Figure 2 #############################
### Mediator and moderator roles of EA ###
### stop #################################
##########################################




###########################################
### Figure 3 ##############################
### Mediator and moderator roles of AFP ###
### start #################################
###########################################

pop_female_AFP <- glm(as.formula(paste0("children ~ PGI_EA + AFP + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE, ])
pop_female_cnc_AFP <- glm(as.formula(paste0("children ~ PGI_EA_cog + PGI_EA_noncog + AFP + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE, ])
# Extract PGI_EA and AFP estimates
coef_pop_female_AFP <- summary(pop_female_AFP)$coefficients[2:3,]
coef_pop_female_cnc_AFP <- summary(pop_female_cnc_AFP)$coefficients[2:4,]

# afp adjusted, pgi_ea, cog, non-cog
df_fig3a <- data.frame(
  category = factor(c(rep("PGS EA", 3), rep("PGS\nCog/\nNonCog", 5)), levels = rev(c("PGS EA", "PGS\nCog/\nNonCog"))),
  predictor = factor(c("PGS", "PGS", "AFP", "Cog", "Cog", "NonCog", "NonCog", "AFP"),
                     levels = rev(c("PGS", "PGS adj.", "Cog", "Cog adj.", "NonCog", "NonCog adj.", "AFP"))),
  Model = factor(c("no AFP", "AFP adj.", "AFP adj.", "no AFP", "AFP adj.", "no AFP", "AFP adj.", "AFP adj."),
                 levels = rev(c("no AFP", "AFP adj."))),
  estimate = c(coef_pop_female_wave[1], coef_pop_female_AFP[1,1], coef_pop_female_AFP[2,1], 
               coef_pop_female_cnc[1,1], coef_pop_female_cnc_AFP[1,1], coef_pop_female_cnc[2,1], coef_pop_female_cnc_AFP[2,1], coef_pop_female_cnc_AFP[3,1]),
  SE = c(coef_pop_female_wave[2], coef_pop_female_AFP[1,2], coef_pop_female_AFP[2,2], 
         coef_pop_female_cnc[1,2], coef_pop_female_cnc_AFP[1,2], coef_pop_female_cnc[2,2], coef_pop_female_cnc_AFP[2,2], coef_pop_female_cnc_AFP[3,2]),
  p_value = c(coef_pop_female_wave[4], coef_pop_female_AFP[1,4], coef_pop_female_AFP[2,4], 
              coef_pop_female_cnc[1,4], coef_pop_female_cnc_AFP[1,4], coef_pop_female_cnc[2,4], coef_pop_female_cnc_AFP[2,4], coef_pop_female_cnc_AFP[3,4])
)

# Make figure 3a
fig3a <- forest_plot(df_fig3a, y = category, colour = predictor, alpha = Model, 
                     colours = rev(c("#009E73", "#0072B2", "#E69F00", "#CC79A7")), 
                     leg_name = "Predictor", leg_rows = 3, leg_top = T, alphas = c("AFP adj." = 1, "no AFP" = 0.4),
                     leg_labels = rev(c(expression(italic(PGS[EA])), expression(italic(PGS[Cog])), expression(italic(PGS[NonCog])), "AFP")))

st_fig3a <- make_table(df = df_fig3a, EFR = T, cnames = c("Model", "Predictor", "AFP included"))
st_fig3a <- st_fig3a[`AFP included`=="AFP adj.", ]
st_fig3a[, `AFP included`:=NULL]
st_fig3a[, Model := c(rep("$PGS_{EA}$", 2), rep("$PGS_{Cog/NonCog}$", 3))]
st_fig3a[, Predictor := c("$PGS_{EA}$", "$AFP$", "$PGS_{Cog}$", "$PGS_{NonCog}$", "$AFP$")]
print(
  xtable(st_fig3a, digits = c(0,0,0,3,0,-2,3,3), label = "st_fig3a"),
  file = "~/EA_selection/contemporary_data/figures/article/st_fig3a.tex",
  type = "latex",
  include.rownames = FALSE,
  sanitize.text.function = identity
)


# EA and AFP
pop_female_EA_AFP <- glm(as.formula(paste0("children ~ PGI_EA + EA_category + AFP + YoBcat + PoB + wave +", pc_cov)), 
                         family = quasipoisson, data = ebb[female_unrel == TRUE, ])
coef_pop_female_EA_AFP <- summary(pop_female_EA_AFP)$coefficients[2:4,]

# afp and EA adjusted pgi_ea
df_ea_afp <- data.frame(
  predictor = factor(c("PGS", "EA", "AFP"),
                     levels = rev(c("PGS", "EA", "AFP"))),
  estimate = c(coef_pop_female_EA_AFP[1,1], coef_pop_female_EA_AFP[2,1], coef_pop_female_EA_AFP[3,1]),
  SE = c(coef_pop_female_EA_AFP[1,2], coef_pop_female_EA_AFP[2,2], coef_pop_female_EA_AFP[3,2]),
  p_value = c(coef_pop_female_EA_AFP[1,4], coef_pop_female_EA_AFP[2,4], coef_pop_female_EA_AFP[3,4])
)

st_ea_afp <- make_table(df = df_ea_afp, EFR = T, cnames = c("Predictor"))
st_ea_afp[, Predictor := c("$PGS_{EA}$", "$EA(3)$", "$AFP$")]
print(
  xtable(st_ea_afp, digits = c(0,0,3,0,-2,3,3), label = "st_ea_afp"),
  file = "~/EA_selection/contemporary_data/figures/article/st_ea_afp.tex",
  type = "latex",
  include.rownames = FALSE,
  sanitize.text.function = identity
)




# Interactions
## PGIxAFP
pop_female_gxafp <- glm(as.formula(paste0("children ~ PGI_EA + AFP + I(PGI_EA*AFP) + YoBcat + PoB + wave +", pc_cov)), 
                        family = quasipoisson, data = ebb[female_unrel == TRUE & !is.na(AFP), ])
# Extract PGIxAFP estimates
coef_pop_female_gxafp <- summary(pop_female_gxafp)$coefficients[2:4, c(1,2,4)]
coef_pop_female_gxafp <- data.table(rep(rownames(coef_pop_female_gxafp)), coef_pop_female_gxafp)
colnames(coef_pop_female_gxafp) <- c("Predictor", "beta", "SE", "p-value")
coef_pop_female_gxafp[, `:=`(beta=round(beta, 3), SE=round(SE, 3), `p-value`=format(`p-value`, scientific=T, digits = 2))]
write.table(coef_pop_female_gxafp, "~/EA_selection/contemporary_data/figures/article/PGIxAFP.tsv", 
            row.names = F, quote = F, sep = "\t")



coef_pop_interactions <- rbind(data.table(Trait = "EA", coef_pop_gxea), data.table(Trait = "AFP", Sex = "Female", coef_pop_female_gxafp))
coef_pop_interactions[, Predictor := rep(c("$PGS_{EA}$", "$Trait$", "$PGS_{EA}\\times Trait$"), 3)]
print(
  xtable(coef_pop_interactions, digits = c(1,1,1,1,3,3,-2)),
  file = "~/EA_selection/contemporary_data/figures/article/interactions.tex",
  type = "latex",
  include.rownames = FALSE,
  sanitize.text.function = identity
)



# PGI effect, stratified by AFP
# For women ever having been pregnant
pop_female_afp <-  glm(as.formula(paste0("children ~ PGI_EA + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE & !is.na(AFP), ])
pop_female_afp1 <- glm(as.formula(paste0("children ~ PGI_EA + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE & !is.na(AFP) &                    AFP < 20 - 22.6, ])
pop_female_afp2 <- glm(as.formula(paste0("children ~ PGI_EA + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE & !is.na(AFP) & AFP >= 20 - 22.6 & AFP < 25 - 22.6, ])
pop_female_afp3 <- glm(as.formula(paste0("children ~ PGI_EA + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE & !is.na(AFP) & AFP >= 25 - 22.6 & AFP < 30 - 22.6, ])
pop_female_afp4 <- glm(as.formula(paste0("children ~ PGI_EA + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE & !is.na(AFP) & AFP >= 30 - 22.6 & AFP < 35 - 22.6, ])
pop_female_afp5 <- glm(as.formula(paste0("children ~ PGI_EA + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE & !is.na(AFP) & AFP >= 35 - 22.6                  , ])
# Extract PGI_EA estimates
coef_pop_female_afp <- summary(pop_female_afp)$coefficients[2,]
coef_pop_female_afp1 <- summary(pop_female_afp1)$coefficients[2,]
coef_pop_female_afp2 <- summary(pop_female_afp2)$coefficients[2,]
coef_pop_female_afp3 <- summary(pop_female_afp3)$coefficients[2,]
coef_pop_female_afp4 <- summary(pop_female_afp4)$coefficients[2,]
coef_pop_female_afp5 <- summary(pop_female_afp5)$coefficients[2,]


# PGI effect, stratified by AFP
# For women ever having been pregnant
# With an additional covariate AFP
pop_female_afp_adj <-  glm(as.formula(paste0("children ~ PGI_EA + AFP + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE & !is.na(AFP), ])
pop_female_afp1_adj <- glm(as.formula(paste0("children ~ PGI_EA + AFP + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE & !is.na(AFP) &                    AFP < 20 - 22.6, ])
pop_female_afp2_adj <- glm(as.formula(paste0("children ~ PGI_EA + AFP + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE & !is.na(AFP) & AFP >= 20 - 22.6 & AFP < 25 - 22.6, ])
pop_female_afp3_adj <- glm(as.formula(paste0("children ~ PGI_EA + AFP + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE & !is.na(AFP) & AFP >= 25 - 22.6 & AFP < 30 - 22.6, ])
pop_female_afp4_adj <- glm(as.formula(paste0("children ~ PGI_EA + AFP + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE & !is.na(AFP) & AFP >= 30 - 22.6 & AFP < 35 - 22.6, ])
pop_female_afp5_adj <- glm(as.formula(paste0("children ~ PGI_EA + AFP + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE & !is.na(AFP) & AFP >= 35 - 22.6                  , ])
# Extract PGI_EA estimates
coef_pop_female_afp_adj <-  summary(pop_female_afp_adj)$coefficients[2,]
coef_pop_female_afp1_adj <- summary(pop_female_afp1_adj)$coefficients[2,]
coef_pop_female_afp2_adj <- summary(pop_female_afp2_adj)$coefficients[2,]
coef_pop_female_afp3_adj <- summary(pop_female_afp3_adj)$coefficients[2,]
coef_pop_female_afp4_adj <- summary(pop_female_afp4_adj)$coefficients[2,]
coef_pop_female_afp5_adj <- summary(pop_female_afp5_adj)$coefficients[2,]


# Table with the regression results
df_fig3b <- data.frame(
  category = factor(c("All", rep(c("With AFP", "(, 20)", "[20, 25)", "[25, 30)", "[30, 35)", "[35, )"), 2)), 
                    levels = rev(c("All", "With AFP", "(, 20)", "[20, 25)", "[25, 30)", "[30, 35)", "[35, )"))),
  sex = "Female",
  adjusted = factor(c(rep("False", 7), rep("True", 6)), levels = rev(c("False", "True"))),
  estimate = c(coef_pop_female_wave[1], coef_pop_female_afp[1], coef_pop_female_afp1[1], coef_pop_female_afp2[1], coef_pop_female_afp3[1], coef_pop_female_afp4[1], coef_pop_female_afp5[1],
               coef_pop_female_afp_adj[1], coef_pop_female_afp1_adj[1], coef_pop_female_afp2_adj[1], coef_pop_female_afp3_adj[1], coef_pop_female_afp4_adj[1], coef_pop_female_afp5_adj[1]),
  SE = c(coef_pop_female_wave[2], coef_pop_female_afp[2], coef_pop_female_afp1[2], coef_pop_female_afp2[2], coef_pop_female_afp3[2], coef_pop_female_afp4[2], coef_pop_female_afp5[2],
         coef_pop_female_afp_adj[2], coef_pop_female_afp1_adj[2], coef_pop_female_afp2_adj[2], coef_pop_female_afp3_adj[2], coef_pop_female_afp4_adj[2], coef_pop_female_afp5_adj[2]),
  p_value = c(coef_pop_female_wave[4], coef_pop_female_afp[4], coef_pop_female_afp1[4], coef_pop_female_afp2[4], coef_pop_female_afp3[4], coef_pop_female_afp4[4], coef_pop_female_afp5[4],
              coef_pop_female_afp_adj[4], coef_pop_female_afp1_adj[4], coef_pop_female_afp2_adj[4], coef_pop_female_afp3_adj[4], coef_pop_female_afp4_adj[4], coef_pop_female_afp5_adj[4])
)

# Make figure 3b
fig3b <- forest_plot(df_fig3b, y = category, colour = adjusted, colours = rev(c("#8EDFCC", "#009E73")), leg_name = "Adjusted for AFP")

st_fig3b <- make_table(df = df_fig3b, EFR = T, cnames = c("AFP", "Sex", "Adjusted for AFP"))
print(
  xtable(st_fig3b, digits = c(0,0,0,0,3,0,-2,3,3), label = "st_fig3b"),
  file = "~/EA_selection/contemporary_data/figures/article/st_fig3b.tex",
  type = "latex",
  include.rownames = FALSE,
  sanitize.text.function = identity
)


# AFP effect, stratified by PGI
# For women ever having been pregnant
pop_female_afp_pgiall <- glm(as.formula(paste0("children ~ AFP + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE, ])
pop_female_afp_pgi1 <- glm(as.formula(paste0("children ~ AFP + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE &                  PGI_EA < -1.5, ])
pop_female_afp_pgi2 <- glm(as.formula(paste0("children ~ AFP + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE & -1.5 <= PGI_EA & PGI_EA < -0.5, ])
pop_female_afp_pgi3 <- glm(as.formula(paste0("children ~ AFP + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE & -0.5 <= PGI_EA & PGI_EA <  0.5, ])
pop_female_afp_pgi4 <- glm(as.formula(paste0("children ~ AFP + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE &  0.5 <= PGI_EA & PGI_EA <  1.5, ])
pop_female_afp_pgi5 <- glm(as.formula(paste0("children ~ AFP + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE &  1.5 <= PGI_EA               , ])
# Extract AFP estimates
coef_pop_female_afp_pgiall <- summary(pop_female_afp_pgiall)$coefficients[2,]
coef_pop_female_afp_pgi1 <- summary(pop_female_afp_pgi1)$coefficients[2,]
coef_pop_female_afp_pgi2 <- summary(pop_female_afp_pgi2)$coefficients[2,]
coef_pop_female_afp_pgi3 <- summary(pop_female_afp_pgi3)$coefficients[2,]
coef_pop_female_afp_pgi4 <- summary(pop_female_afp_pgi4)$coefficients[2,]
coef_pop_female_afp_pgi5 <- summary(pop_female_afp_pgi5)$coefficients[2,]


# Table with the regression results
df_fig3c <- data.frame(
  category = factor(c("All", "(, -1.5)", "[-1.5, -0.5)", "[-0.5, 0.5)", "[0.5, 1.5)", "[1.5, )"), 
                    levels = rev(c("All", "(, -1.5)", "[-1.5, -0.5)", "[-0.5, 0.5)", "[0.5, 1.5)", "[1.5, )"))),
  sex = "Female",
  estimate = c(coef_pop_female_afp_pgiall[1], coef_pop_female_afp_pgi1[1], coef_pop_female_afp_pgi2[1], coef_pop_female_afp_pgi3[1], coef_pop_female_afp_pgi4[1], coef_pop_female_afp_pgi5[1]),
  SE = c(coef_pop_female_afp_pgiall[2], coef_pop_female_afp_pgi1[2], coef_pop_female_afp_pgi2[2], coef_pop_female_afp_pgi3[2], coef_pop_female_afp_pgi4[2], coef_pop_female_afp_pgi5[2]),
  p_value = c(coef_pop_female_afp_pgiall[4], coef_pop_female_afp_pgi1[4], coef_pop_female_afp_pgi2[4], coef_pop_female_afp_pgi3[4], coef_pop_female_afp_pgi4[4], coef_pop_female_afp_pgi5[4])
)

# Make figure 3c
fig3c <- forest_plot(df_fig3c, y = category, colour = sex, colours = "#CC79A7", hide_legend = TRUE)

st_fig3c <- make_table(df = df_fig3c, EFR = T, cnames = c("$PGS_{EA}$", "Sex"))
print(
  xtable(st_fig3c, digits = c(0,0,0,3,0,-2,3,3), label = "st_fig3c"),
  file = "~/EA_selection/contemporary_data/figures/article/st_fig3c.tex",
  type = "latex",
  include.rownames = FALSE,
  sanitize.text.function = identity
)



fig3 <- list(fig3a, fig3b, fig3c)


pdf("~/EA_selection/contemporary_data/figures/article/figure3.pdf", width=9, height=3.5)

print(
  grid.arrange(
    grobs = fig3,
    layout_matrix = matrix(c(1,2,3), nrow = 1, byrow = T)
  )
)

grid.text("a", x = 0.02, y = 0.96, gp = gpar(fontsize=12, fontface = "bold"))
grid.text("b", x = 0.35, y = 0.96, gp = gpar(fontsize=12, fontface = "bold"))
grid.text("c", x = 0.68, y = 0.96, gp = gpar(fontsize=12, fontface = "bold"))

dev.off()


###########################################
### Figure 3 ##############################
### Mediator and moderator roles of AFP ###
### stop ##################################
###########################################




##############################
### Figure 4 #################
### Within-family effects ####
### start ####################
##############################

#  children female
dt <- fread("input_files/covar_female.tsv")
covar <- paste0("`", colnames(dt)[-c(1, 2)], "`", collapse = " + ")
dt <- merge(dt, fread("input_files/pheno_children_female.tsv"), by = c("FID", "IID"))
dt <- merge(dt, fread("input_files/pgi_ea.tsv"), by = c("FID", "IID"))
dt[, `:=`(proband=scale(proband), maternal=scale(maternal), paternal=scale(paternal))]

dt_unrel <- dt[, .SD[1], by = FID]
pop_female_prob <- glm(paste0("children ~ proband + ", covar), data = dt, family = "quasipoisson")
fam_female_prob <- glm(paste0("children ~ proband + paternal + maternal + ", covar), data = dt, family = "quasipoisson")
coef_pop_female_prob <- summary(pop_female_prob)$coefficients[2,]
coef_fam_female_prob <- summary(fam_female_prob)$coefficients[2,]


#  children male
dt <- fread("input_files/covar_male.tsv")
covar <- paste0("`", colnames(dt)[-c(1, 2)], "`", collapse = " + ")
dt <- merge(dt, fread("input_files/pheno_children_male.tsv"), by = c("FID", "IID"))
dt <- merge(dt, fread("input_files/pgi_ea.tsv"), by = c("FID", "IID"))
dt[, `:=`(proband=scale(proband), maternal=scale(maternal), paternal=scale(paternal))]

dt_unrel <- dt[, .SD[1], by = FID]
pop_male_prob <- glm(paste0("children ~ proband + ", covar), data = dt, family = "quasipoisson")
fam_male_prob <- glm(paste0("children ~ proband + paternal + maternal + ", covar), data = dt, family = "quasipoisson")
coef_pop_male_prob <- summary(pop_male_prob)$coefficients[2,]
coef_fam_male_prob <- summary(fam_male_prob)$coefficients[2,]

# PGI paternal and maternal
df_fig4a <- data.frame(
  category = factor(rep(c("Female", "Male"), 2), levels = rev(c("Female", "Male"))),
  model = factor(rep(c("Population", "Within-family"), each = 2),
                 levels = rev(c("Population", "Within-family"))),
  estimate = c(coef_pop_female_prob[1], coef_pop_male_prob[1], coef_fam_female_prob[1], coef_fam_male_prob[1]),
  SE = c(coef_pop_female_prob[2], coef_pop_male_prob[2], coef_fam_female_prob[2], coef_fam_male_prob[2]),
  p_value = c(coef_pop_female_prob[4], coef_pop_male_prob[4], coef_fam_female_prob[4], coef_fam_male_prob[4])
)

fig4a <- forest_plot(df_fig4a, y = category, colour = model, colours = rev(c("#009E73", "#D55E00")), 
                     leg_name = expression(paste(italic(PGS[EA]), " effect")), leg_rows = 1, leg_top = T,
                     leg_labels = rev(c("Population", "Within-family")))


st_fig4a <- make_table(df = df_fig4a, EFR = T, cnames = c("Sex", "Model"))
st_fig4a <- data.table(st_fig4a[, .(Sex)], 
                       Effect=rep(c("Population", "Direct"), each = 2), 
                       st_fig4a[, .(`EFR`, `95% CI`, `p-value`, beta, se)])
print(
  xtable(st_fig4a, digits = c(0,0,0,3,0,-2,3,3), label = "st_fig4a"),
  file = "~/EA_selection/contemporary_data/figures/article/st_fig4a.tex",
  type = "latex",
  include.rownames = FALSE,
  sanitize.text.function = identity
)


# Female siblings
ebb_female_sib <- infer_siblings(ebb = ebb[Sex==2, ], 
                                 kinship_file = "/hidden_path/EstBB_genotyping_merged_degree2.kin0")
within_sib_female <- glm(as.formula(paste0("children ~ PGI_EA_sib_deviation + PGI_EA_mean_sib + YoBcat + PoB + wave +", pc_cov)), 
                         family = quasipoisson, data = ebb_female_sib)
within_sib_female_cnc <- glm(as.formula(paste0("children ~ PGI_EA_cog_sib_deviation + PGI_EA_noncog_sib_deviation + PGI_EA_cog_mean_sib + PGI_EA_noncog_mean_sib + YoBcat + PoB + wave +", pc_cov)), 
                             family = quasipoisson, data = ebb_female_sib)

# Extract estimates
coef_sib_female <- summary(within_sib_female)$coefficients[2:3,]
coef_sib_female_cnc <- summary(within_sib_female_cnc)$coefficients[2:5,]


df_fig4b <- data.frame(
  category = factor(c(rep("EA", 3), rep("Cog", 3), rep("NonCog", 3)), levels = rev(c("EA", "Cog", "NonCog"))),
  predictor = factor(rep(c("Pop.", "Within-sib.", "Between-sib."), 3),
                     levels = rev(c("Pop.", "Within-sib.", "Between-sib."))),
  estimate = c(coef_pop_female_wave[1], coef_sib_female[1,1], coef_sib_female[2,1], 
               coef_pop_female_cnc[1,1], coef_sib_female_cnc[1,1], coef_sib_female_cnc[3,1], 
               coef_pop_female_cnc[2,1], coef_sib_female_cnc[2,1], coef_sib_female_cnc[4,1]),
  SE = c(coef_pop_female_wave[2], coef_sib_female[1,2], coef_sib_female[2,2], 
         coef_pop_female_cnc[1,2], coef_sib_female_cnc[1,2], coef_sib_female_cnc[3,2], 
         coef_pop_female_cnc[2,2], coef_sib_female_cnc[2,2], coef_sib_female_cnc[4,2]),
  p_value = c(coef_pop_female_wave[4], coef_sib_female[1,4], coef_sib_female[2,4], 
              coef_pop_female_cnc[1,4], coef_sib_female_cnc[1,4], coef_sib_female_cnc[3,4], 
              coef_pop_female_cnc[2,4], coef_sib_female_cnc[2,4], coef_sib_female_cnc[4,4])
)

# Make figure 4b
fig4b <- forest_plot(df_fig4b, y = category, colour = predictor,
                     colours = rev(c("#009E73", "#D55E00", "#E69F00")), 
                     leg_name = expression(paste(italic(PGS), " effect")), leg_rows = 2, leg_top = T,
                     leg_labels = rev(c("Population", "Within-family", "Between-family")))


st_fig4b <- make_table(df = df_fig4b, EFR = T, cnames = c("PGS", "Effect"))
st_fig4b <- st_fig4b[Effect != "Pop.", ]
st_fig4b[, Effect := rep(c("Within-family", "Between-family"), 3)]
print(
  xtable(st_fig4b, digits = c(0,0,0,3,0,-2,3,3), label = "st_fig4b"),
  file = "~/EA_selection/contemporary_data/figures/article/st_fig4b.tex",
  type = "latex",
  include.rownames = FALSE,
  sanitize.text.function = identity
)


fig4 <- list(fig4a, fig4b)

pdf("~/EA_selection/contemporary_data/figures/article/figure4.pdf", width=6, height=3.5)

print(
  grid.arrange(
    grobs = fig4,
    layout_matrix = matrix(c(1,2,3,2), nrow = 2, byrow = T),
    heights = c(1, 0.06)
  )
)

grid.text("a", x = 0.02, y = 0.96, gp = gpar(fontsize=12, fontface = "bold"))
grid.text("b", x = 0.52, y = 0.96, gp = gpar(fontsize=12, fontface = "bold"))

dev.off()

#############################
### Figure 4 ################
### Within-family effects ###
### stop ####################
#############################





############################################################
### Figure 5 ###############################################
### Within-family and population effects for EA and AFP ####
### start ##################################################
############################################################

######
# EA #
######

# Population
pop_female_prob_ea <- fread("~/EA_selection/contemporary_data/snipar/results/ea_female.1.effects.txt")
coef_pop_female_prob_ea <- pop_female_prob_ea[nrow(pop_female_prob_ea),]
coef_pop_female_prob_ea[, V4 := 2*pnorm(-abs(V2), 0, V3)]

pop_male_prob_ea <- fread("~/EA_selection/contemporary_data/snipar/results/ea_male.1.effects.txt")
coef_pop_male_prob_ea <- pop_male_prob_ea[nrow(pop_male_prob_ea),]
coef_pop_male_prob_ea[, V4 := 2*pnorm(-abs(V2), 0, V3)]

# Family
fam_female_prob_ea <- fread("~/EA_selection/contemporary_data/snipar/results/ea_female.2.effects.txt")
coef_fam_female_prob_ea <- fam_female_prob_ea[(nrow(fam_female_prob_ea)-2):nrow(fam_female_prob_ea),]
coef_fam_female_prob_ea[, V4 := 2*pnorm(-abs(V2), 0, V3)]

fam_male_prob_ea <- fread("~/EA_selection/contemporary_data/snipar/results/ea_male.2.effects.txt")
coef_fam_male_prob_ea <- fam_male_prob_ea[(nrow(fam_male_prob_ea)-2):nrow(fam_male_prob_ea),]
coef_fam_male_prob_ea[, V4 := 2*pnorm(-abs(V2), 0, V3)]

# PGI paternal and maternal
df_fig5a <- data.frame(
  category = factor(rep(c("Female", "Male"), 4), levels = rev(c("Female", "Male"))),
  model = factor(rep(c("Population", "Within-family", "Maternal", "Paternal"), each = 2),
                 levels = rev(c("Population", "Within-family", "Maternal", "Paternal"))),
  estimate = unlist(c(coef_pop_female_prob_ea[1,2], coef_pop_male_prob_ea[1,2], coef_fam_female_prob_ea[1,2], coef_fam_male_prob_ea[1,2], 
               coef_fam_female_prob_ea[3,2], coef_fam_male_prob_ea[3,2], coef_fam_female_prob_ea[2,2], coef_fam_male_prob_ea[2,2])),
  SE = unlist(c(coef_pop_female_prob_ea[1,3], coef_pop_male_prob_ea[1,3], coef_fam_female_prob_ea[1,3], coef_fam_male_prob_ea[1,3], 
         coef_fam_female_prob_ea[3,3], coef_fam_male_prob_ea[3,3], coef_fam_female_prob_ea[2,3], coef_fam_male_prob_ea[2,3])),
  p_value = unlist(c(coef_pop_female_prob_ea[1,4], coef_pop_male_prob_ea[1,4], coef_fam_female_prob_ea[1,4], coef_fam_male_prob_ea[1,4], 
              coef_fam_female_prob_ea[3,4], coef_fam_male_prob_ea[3,4], coef_fam_female_prob_ea[2,4], coef_fam_male_prob_ea[2,4]))
)

fig5a <- forest_plot(df_fig5a, y = category, EFR = F, colour = model, colours = rev(c("#009E73", "#D55E00", "#CC79A7", "#0072B2")),
                     leg_name = expression(paste(italic(PGS[EA]), " effect")), leg_rows = 2, leg_top = T,
                     leg_labels = rev(c("Population", "Within-family", "Maternal", "Paternal")))

st_fig5a <- make_table(df = df_fig5a, EFR = F, cnames = c("Sex", "Model"))
st_fig5a <- data.table(st_fig5a[, .(Sex)],
                       Effect=rep(c("Population", "Within-family", "Maternal", "Paternal"), each=2),
                       st_fig5a[, .(beta, se, `95% CI`, `p-value`)])

print(
  xtable(st_fig5a, digits = c(0,0,0,3,3,0,-2), label = "st_fig5a"),
  file = "~/EA_selection/contemporary_data/figures/article/st_fig5a.tex",
  type = "latex",
  include.rownames = FALSE,
  sanitize.text.function = identity
)



# Female siblings
# Population effects of PGI_EA
pop_female_main_ea <- glm(as.formula(paste0("EA_category ~ PGI_EA + YoBcat + PoB + wave +", pc_cov)), family = gaussian, data = ebb[female_unrel == TRUE, ])
# Extract PGI estimates
coef_pop_female_main_ea <- summary(pop_female_main_ea)$coefficients[2,]

# Female siblings
# Recalculate using those with EA data
ebb_female_sib_ea <- infer_siblings(ebb = ebb[Sex==2 & !is.na(EA_category), ], 
                                    kinship_file = "hidden_path/EstBB_genotyping_merged_degree2.kin0")
within_sib_female_main_ea <- glm(as.formula(paste0("EA_category ~ PGI_EA_sib_deviation + PGI_EA_mean_sib + YoBcat + PoB + wave +", pc_cov)),
                                 family = gaussian, data = ebb_female_sib_ea)
# Extract estimates
coef_sib_female_main_ea <- summary(within_sib_female_main_ea)$coefficients[2:3,]


df_fig5c <- data.frame(
  category = factor("Female", levels = "Female"),
  predictor = factor(c("Pop.", "Within-sib.", "Between-sib."),
                     levels = rev(c("Pop.", "Within-sib.", "Between-sib."))),
  estimate = c(coef_pop_female_main_ea[1], coef_sib_female_main_ea[1,1], coef_sib_female_main_ea[2,1]),
  SE = c(coef_pop_female_main_ea[2], coef_sib_female_main_ea[1,2], coef_sib_female_main_ea[2,2]),
  p_value = c(coef_pop_female_main_ea[4], coef_sib_female_main_ea[1,4], coef_sib_female_main_ea[2,4])
)

# Make figure 5b
fig5c <- forest_plot(df_fig5c, y = category, EFR = F, colour = predictor,
                     colours = rev(c("#009E73", "#D55E00", "#E69F00")), leg_name = "Effect", leg_rows = 2, leg_top = T,
                     leg_labels = rev(c("Population", "Within-family", "Between-family")))


st_fig5c <- make_table(df = df_fig5c, EFR = F, cnames = c("Sex", "Effect"))
st_fig5c[, Sex := NULL]
st_fig5c[, Effect := c("Population", "Within-family", "Between-family")]
print(
  xtable(st_fig5c, digits = c(0,0,3,3,0,-2), label = "st_fig5c"),
  file = "~/EA_selection/contemporary_data/figures/article/st_fig5c.tex",
  type = "latex",
  include.rownames = FALSE,
  sanitize.text.function = identity
)



######
# AFP #
######

# Population
pop_female_prob_afp <- fread("~/EA_selection/contemporary_data/snipar/results/afp.1.effects.txt")
coef_pop_female_prob_afp <- pop_female_prob_afp[nrow(pop_female_prob_afp),]
coef_pop_female_prob_afp[, V4 := 2*pnorm(-abs(V2), 0, V3)]

# Family
fam_female_prob_afp <- fread("~/EA_selection/contemporary_data/snipar/results/afp.2.effects.txt")
coef_fam_female_prob_afp <- fam_female_prob_afp[(nrow(fam_female_prob_afp)-2):nrow(fam_female_prob_afp),]
coef_fam_female_prob_afp[, V4 := 2*pnorm(-abs(V2), 0, V3)]

# PGI paternal and maternal
df_fig5b <- data.frame(
  category = factor(rep(c("Female"), 4)),
  model = factor(c("Population", "Within-family", "Maternal", "Paternal"),
                 levels = rev(c("Population", "Within-family", "Maternal", "Paternal"))),
  estimate = unlist(c(coef_pop_female_prob_afp[1,2], coef_fam_female_prob_afp[1,2], 
                      coef_fam_female_prob_afp[3,2], coef_fam_female_prob_afp[2,2])),
  SE = unlist(c(coef_pop_female_prob_afp[1,3], coef_fam_female_prob_afp[1,3], 
                coef_fam_female_prob_afp[3,3], coef_fam_female_prob_afp[2,3])),
  p_value = unlist(c(coef_pop_female_prob_afp[1,4], coef_fam_female_prob_afp[1,4], 
                     coef_fam_female_prob_afp[3,4], coef_fam_female_prob_afp[2,4]))
)

fig5b <- forest_plot(df_fig5b, y = category, EFR = F, colour = model, colours = rev(c("#009E73", "#D55E00", "#CC79A7", "#0072B2")),
                     leg_name = expression(paste(italic(PGS[EA]), " effect")), leg_rows = 2, leg_top = T,
                     leg_labels = rev(c("Population", "Within-family", "Maternal", "Paternal")))


st_fig5b <- make_table(df = df_fig5b, EFR = F, cnames = c("Sex", "Model"))
st_fig5b <- data.table(st_fig5b[, .(Sex)], 
                       Effect=c("Population", "Within-family", "Maternal", "Paternal"), 
                       st_fig5b[, .(beta, se, `95% CI`, `p-value`)])

print(
  xtable(st_fig5b, digits = c(0,0,0,3,3,0,-2), label = "st_fig5b"),
  file = "~/EA_selection/contemporary_data/figures/article/st_fig5b.tex",
  type = "latex",
  include.rownames = FALSE,
  sanitize.text.function = identity
)


# Female siblings
# Population effects of PGI_EA
pop_female_main_afp <- glm(as.formula(paste0("AFP ~ PGI_EA + YoBcat + PoB + wave +", pc_cov)), family = gaussian, data = ebb[female_unrel == TRUE, ])
# Extract PGI estimates
coef_pop_female_main_afp <- summary(pop_female_main_afp)$coefficients[2,]

# Female siblings
# Recalculate using those with EA data
ebb_female_sib_afp <- infer_siblings(ebb = ebb[Sex==2 & !is.na(AFP), ], 
                                     kinship_file = "/hidden_path/EstBB_genotyping_merged_degree2.kin0")

within_sib_female_main_afp <- glm(as.formula(paste0("AFP ~ PGI_EA_sib_deviation + PGI_EA_mean_sib + YoBcat + PoB + wave +", pc_cov)),
                                  family = gaussian, data = ebb_female_sib_afp)
# Extract estimates
coef_sib_female_main_afp <- summary(within_sib_female_main_afp)$coefficients[2:3,]


df_fig5d <- data.frame(
  category = factor("Female", levels = "Female"),
  predictor = factor(c("Pop.", "Within-sib.", "Between-sib."),
                     levels = rev(c("Pop.", "Within-sib.", "Between-sib."))),
  estimate = c(coef_pop_female_main_afp[1], coef_sib_female_main_afp[1,1], coef_sib_female_main_afp[2,1]),
  SE = c(coef_pop_female_main_afp[2], coef_sib_female_main_afp[1,2], coef_sib_female_main_afp[2,2]),
  p_value = c(coef_pop_female_main_afp[4], coef_sib_female_main_afp[1,4], coef_sib_female_main_afp[2,4])
)

# Make figure 5d
fig5d <- forest_plot(df_fig5d, y = category, EFR = F, colour = predictor,
                     colours = rev(c("#009E73", "#D55E00", "#E69F00")), leg_name = "Effect", leg_rows = 2, leg_top = T,
                     leg_labels = rev(c("Population", "Within-family", "Between-family")))

st_fig5d <- make_table(df = df_fig5d, EFR = F, cnames = c("Sex", "Effect"))
st_fig5d[, Sex := NULL]
st_fig5d[, Effect := c("Population", "Within-family", "Between-family")]
print(
  xtable(st_fig5d, digits = c(0,0,3,3,0,-2), label = "st_fig5d"),
  file = "~/EA_selection/contemporary_data/figures/article/st_fig5d.tex",
  type = "latex",
  include.rownames = FALSE,
  sanitize.text.function = identity
)



fig5 <- list(fig5a, fig5b, fig5c, fig5d)

pdf("~/EA_selection/contemporary_data/figures/article/figure5.pdf", width=6, height=6.8)

print(
  grid.arrange(
    grobs = fig5,
    layout_matrix = matrix(c(1:4), nrow = 2, byrow = T),
    heights = c(0.94, 0.65)
  )
)

grid.text("a", x = 0.02, y = 0.98, gp = gpar(fontsize=12, fontface = "bold"))
grid.text("b", x = 0.52, y = 0.98, gp = gpar(fontsize=12, fontface = "bold"))
grid.text("c", x = 0.02, y = 0.38, gp = gpar(fontsize=12, fontface = "bold"))
grid.text("d", x = 0.52, y = 0.38, gp = gpar(fontsize=12, fontface = "bold"))

dev.off()



############################################
### Figure 5 ###############################
### Within-family effects for EA and AFP ###
### stop ###################################
############################################



###########################
### SFigure 1 #############
### Sample distribution ###
### start #################
###########################

ebb[Sex == 2, sex := "Female"]
ebb[Sex == 1, sex := "Male"]
ebb[, sex := factor(sex, levels = c("Female", "Male"))]
sample_hist <- ggplot(ebb[female_unrel ==  T | male_unrel ==  T, ], aes(x = YoB, fill = sex, color = sex, group = sex)) + 
  geom_histogram(position="identity", alpha=0.5, binwidth = 1) +
  xlab("Year of birth") + ylab("Number of individuals") + 
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5),
    text = element_text(size = 10),
    legend.text = element_text(size = 8),
    legend.title = element_text(size = 9),
    legend.spacing.x = unit(3, "pt"),
    legend.spacing.y = unit(2, "pt"),
    legend.key.height = unit(10, "pt"),
    legend.key.width  = unit(12, "pt")
  ) + 
  scale_fill_discrete(name = "Sex", type = c("#CC79A7", "#0072B2")) + 
  scale_color_discrete(name = "Sex", type = c("#CC79A7", "#0072B2"))

pdf("~/EA_selection/contemporary_data/figures/article/sfig_hist.pdf", width=4, height=3)
plot(sample_hist)
dev.off()

###########################
### SFigure 1 #############
### Sample distribution ###
### stop ##################
###########################



##########################
### SFigure 2 ############
### PGSea effect trend ###
### start ################
##########################

extr_coef <- function(model) {
  # extract coef and SE for PGI_EA
  if (is.null(model)) return(c(NA, NA))
  sm <- summary(model)$coefficients
  if (!("PGI_EA" %in% rownames(sm))) return(c(NA, NA))
  sm["PGI_EA", 1:2]
}

fit_or_na <- function(formula, data, n_threshold) {
  # if too few samples, return NULL
  if (nrow(data) < n_threshold) return(NULL)
  # try fitting the model
  out <- try(glm(formula, family = quasipoisson, data = data), silent = TRUE)
  if (inherits(out, "try-error")) return(NULL)
  out
}

# out_dt <- data.frame()
dt_list <- list()

for (yob in 1922:1973) {
  
  ebb_sub <- ebb[YoB >= yob - 2 & YoB <= yob + 2, ]
  
  formula_obj <- as.formula(paste0("children ~ PGI_EA + YoBcat + PoB + wave + ", pc_cov))
  #  formula_obj_ea <- as.formula(paste0("children ~ PGI_EA + EA_category + YoBcat + PoB + wave + ", pc_cov))
  #  formula_obj_ea11 <- as.formula(paste0("children ~ PGI_EA + EduName + YoBcat + PoB + wave + ", pc_cov))
  
  # fit 
  pop_male   <- fit_or_na(formula_obj, ebb_sub[male_unrel == TRUE, ], n_threshold = 200)
  pop_female <- fit_or_na(formula_obj, ebb_sub[female_unrel == TRUE, ], n_threshold = 200)
  
  pop_male_ea0   <- fit_or_na(formula_obj, ebb_sub[EA_category == 0 & male_unrel == TRUE, ], n_threshold = 200)
  pop_male_ea1   <- fit_or_na(formula_obj, ebb_sub[EA_category == 1 & male_unrel == TRUE, ], n_threshold = 200)
  pop_male_ea2   <- fit_or_na(formula_obj, ebb_sub[EA_category == 2 & male_unrel == TRUE, ], n_threshold = 200)
  pop_female_ea0 <- fit_or_na(formula_obj, ebb_sub[EA_category == 0 & female_unrel == TRUE, ], n_threshold = 200)
  pop_female_ea1 <- fit_or_na(formula_obj, ebb_sub[EA_category == 1 & female_unrel == TRUE, ], n_threshold = 200)
  pop_female_ea2 <- fit_or_na(formula_obj, ebb_sub[EA_category == 2 & female_unrel == TRUE, ], n_threshold = 200)
  
  
  # extract coefficients or NA
  cmu <- extr_coef(pop_male)
  cfu <- extr_coef(pop_female)
  
  cmu_ea0 <- extr_coef(pop_male_ea0)
  cmu_ea1 <- extr_coef(pop_male_ea1)
  cmu_ea2 <- extr_coef(pop_male_ea2)
  cfu_ea0 <- extr_coef(pop_female_ea0)
  cfu_ea1 <- extr_coef(pop_female_ea1)
  cfu_ea2 <- extr_coef(pop_female_ea2)

  dt_list <- append(dt_list, list(
    data.frame(YoB = yob, Sex = "Male",   Education = "All", beta = cmu[1], se = cmu[2]),
    data.frame(YoB = yob, Sex = "Female", Education = "All", beta = cfu[1], se = cfu[2]),
    data.frame(YoB = yob, Sex = "Male",   Education = "Basic", beta = cmu_ea0[1], se = cmu_ea0[2]),
    data.frame(YoB = yob, Sex = "Female", Education = "Basic", beta = cfu_ea0[1], se = cfu_ea0[2]),
    data.frame(YoB = yob, Sex = "Male",   Education = "Intermediate", beta = cmu_ea1[1], se = cmu_ea1[2]),
    data.frame(YoB = yob, Sex = "Female", Education = "Intermediate", beta = cfu_ea1[1], se = cfu_ea1[2]),
    data.frame(YoB = yob, Sex = "Male",   Education = "Advanced", beta = cmu_ea2[1], se = cmu_ea2[2]),
    data.frame(YoB = yob, Sex = "Female", Education = "Advanced", beta = cfu_ea2[1], se = cfu_ea2[2])
  ))
  
  
  out_dt <- dplyr::bind_rows(dt_list)
  
  
}

out_dt <- as.data.table(out_dt)
out_dt[, Education := factor(Education, levels = c("All", "Advanced", "Intermediate", "Basic"))]


assoc_trend <- ggplot(out_dt[Education == "All"], aes(x = YoB, y = beta, color = Sex)) + 
  geom_pointrange(aes(ymin = beta - se, ymax = beta + se), size = 0.04, linewidth = 0.3) +
  geom_smooth(method = "lm", formula = y~x, mapping = aes(weight = 1/se^2), se = FALSE, linewidth = 0.5) + 
  scale_color_discrete(type = c("#CC79A7", "#0072B2"))

assoc_trend_ea_female <- ggplot(out_dt[Education != "All" & Sex == "Female"], aes(x = YoB, y = beta, color = Education)) +
  geom_pointrange(aes(ymin = beta - se, ymax = beta + se), size = 0.04, linewidth = 0.3) +
  geom_smooth(method = "lm", formula = y~x, mapping = aes(weight = 1/se^2), se = FALSE, linewidth = 0.5)

# Education != "Basic" - because in all the cases N < 200
assoc_trend_ea_male <- ggplot(out_dt[Education != "All" & Education != "Basic" & Sex == "Male"], aes(x = YoB, y = beta, color = Education)) +
  geom_pointrange(aes(ymin = beta - se, ymax = beta + se), size = 0.04, linewidth = 0.3) +
  geom_smooth(method = "lm", formula = y~x, mapping = aes(weight = 1/se^2), se = FALSE, linewidth = 0.5) + 
  scale_color_discrete(type = c("#F8776D", "#00BA38"))


fig_assoc_trend <- list(assoc_trend, assoc_trend_ea_female, assoc_trend_ea_male)


for(i in 1:3){
  
  fig_assoc_trend[[i]] <- fig_assoc_trend[[i]] + theme_bw() +
    xlab("Year of birth") + ylab(substitute(italic(beta))) +  
    theme(
      plot.title = element_text(hjust = 0.5),
      text = element_text(size = 10),
      legend.text = element_text(size = 8),
      legend.title = element_text(size = 9),
      # legend.position = "bottom",
      # legend.title.position = "left",
      legend.spacing.x = unit(3, "pt"),
      legend.spacing.y = unit(2, "pt"),
      legend.key.height = unit(10, "pt"),
      legend.key.width  = unit(12, "pt")
    )
  
}


pdf("~/EA_selection/contemporary_data/figures/article/sfig_assoc_trend.pdf", width=5, height=7)

print(
  grid.arrange(
    grobs = fig_assoc_trend,
    layout_matrix = matrix(c(1:3), nrow = 3, byrow = T)
  )
)

grid.text("a", x = 0.02, y = 0.98, gp = gpar(fontsize=12, fontface = "bold"))
grid.text("b", x = 0.02, y = 0.647, gp = gpar(fontsize=12, fontface = "bold"))
grid.text("c", x = 0.02, y = 0.323, gp = gpar(fontsize=12, fontface = "bold"))

dev.off()


##########################
### SFigure 2 ############
### PGSea effect trend ###
### stop #################
##########################



#######################################################################
### SFigure 6 #########################################################
### Within-family and population effects for fertility from snipar ####
### start #############################################################
#######################################################################

# Population
pop_female_prob_snipar <- fread("~/EA_selection/contemporary_data/snipar/results/children_female.1.effects.txt")
coef_pop_female_prob_snipar <- pop_female_prob_snipar[nrow(pop_female_prob_snipar),]
coef_pop_female_prob_snipar[, V4 := 2*pnorm(-abs(V2), 0, V3)]

pop_male_prob_snipar <- fread("~/EA_selection/contemporary_data/snipar/results/children_male.1.effects.txt")
coef_pop_male_prob_snipar <- pop_male_prob_snipar[nrow(pop_male_prob_snipar),]
coef_pop_male_prob_snipar[, V4 := 2*pnorm(-abs(V2), 0, V3)]


# Family
fam_female_prob_snipar <- fread("~/EA_selection/contemporary_data/snipar/results/children_female.2.effects.txt")
coef_fam_female_prob_snipar <- fam_female_prob_snipar[(nrow(fam_female_prob_snipar)-2):nrow(fam_female_prob_snipar),]
coef_fam_female_prob_snipar[, V4 := 2*pnorm(-abs(V2), 0, V3)]

fam_male_prob_snipar <- fread("~/EA_selection/contemporary_data/snipar/results/children_male.2.effects.txt")
coef_fam_male_prob_snipar <- fam_male_prob_snipar[(nrow(fam_male_prob_snipar)-2):nrow(fam_male_prob_snipar),]
coef_fam_male_prob_snipar[, V4 := 2*pnorm(-abs(V2), 0, V3)]

# PGI paternal and maternal
df_sfig6 <- data.frame(
  category = factor(rep(c("Female", "Male"), 4), levels = rev(c("Female", "Male"))),
  model = factor(rep(c("Population", "Within-family", "Maternal", "Paternal"), each = 2),
                 levels = rev(c("Population", "Within-family", "Maternal", "Paternal"))),
  estimate = unlist(c(coef_pop_female_prob_snipar[1,2], coef_pop_male_prob_snipar[1,2], coef_fam_female_prob_snipar[1,2], coef_fam_male_prob_snipar[1,2], 
                      coef_fam_female_prob_snipar[3,2], coef_fam_male_prob_snipar[3,2], coef_fam_female_prob_snipar[2,2], coef_fam_male_prob_snipar[2,2])),
  SE = unlist(c(coef_pop_female_prob_snipar[1,3], coef_pop_male_prob_snipar[1,3], coef_fam_female_prob_snipar[1,3], coef_fam_male_prob_snipar[1,3], 
                coef_fam_female_prob_snipar[3,3], coef_fam_male_prob_snipar[3,3], coef_fam_female_prob_snipar[2,3], coef_fam_male_prob_snipar[2,3])),
  p_value = unlist(c(coef_pop_female_prob_snipar[1,4], coef_pop_male_prob_snipar[1,4], coef_fam_female_prob_snipar[1,4], coef_fam_male_prob_snipar[1,4], 
                     coef_fam_female_prob_snipar[3,4], coef_fam_male_prob_snipar[3,4], coef_fam_female_prob_snipar[2,4], coef_fam_male_prob_snipar[2,4]))
)

sfig6 <- forest_plot(df_sfig6, y = category, EFR = F, colour = model, colours = rev(c("#009E73", "#D55E00", "#CC79A7", "#0072B2")),
                     leg_name = expression(paste(italic(PGS[EA]), " effect")), leg_rows = 2, leg_top = T,
                     leg_labels = rev(c("Population", "Within-family", "Maternal", "Paternal")))


pdf("~/EA_selection/contemporary_data/figures/article/figureS6.pdf", width=3, height=3.5)

plot(sfig6)

dev.off()


st_sfig6 <- make_table(df = df_sfig6, EFR = F, cnames = c("Sex", "Model"))
st_sfig6 <- data.table(st_sfig6[, .(Sex)], 
                       Effect=rep(c("Population", "Within-family", "Maternal", "Paternal"), each=2), 
                       st_sfig6[, .(beta, se, `95% CI`, `p-value`)])

print(
  xtable(st_sfig6, digits = c(0,0,0,3,3,0,-2), label = "st_sfig6"),
  file = "~/EA_selection/contemporary_data/figures/article/st_sfig6.tex",
  type = "latex",
  include.rownames = FALSE,
  sanitize.text.function = identity
)

#######################################################################
### SFigure 6 #########################################################
### Within-family and population effects for fertility from snipar ####
### stop ##############################################################
#######################################################################







pop_female_ea_afp <- glm(as.formula(paste0("children ~ PGI_EA + EA_category + AFP + YoBcat + PoB + wave +", pc_cov)), family = quasipoisson, data = ebb[female_unrel == TRUE, ])
summary(pop_female_ea_afp)


afp_female <- lm(as.formula(paste0("AFP ~ YoBcat  + YoBcat+ PoB + wave + ", pc_cov)), data = ebb[female_unrel == TRUE, ])
afp_female_pgi <- lm(as.formula(paste0("AFP ~ PGI_EA + YoBcat + PoB + wave + ", pc_cov)), data = ebb[female_unrel == TRUE, ])
afp_female_ea <- lm(as.formula(paste0("AFP ~ EA_category + YoBcat + PoB + wave + ", pc_cov)), data = ebb[female_unrel == TRUE, ])
afp_female_ea11 <- lm(as.formula(paste0("AFP ~ EduCode + YoBcat + PoB + wave + ", pc_cov)), data = ebb[female_unrel == TRUE, ])
afp_female_pgi_ea11 <- lm(as.formula(paste0("AFP ~ PGI_EA + EduCode + YoBcat + PoB + wave + ", pc_cov)), data = ebb[female_unrel == TRUE, ])
afp_female_pgi_ea <- lm(as.formula(paste0("AFP ~ PGI_EA + EA_category + YoBcat + PoB + wave + ", pc_cov)), data = ebb[female_unrel == TRUE, ])


ea_cnc_female <- lm(as.formula(paste0("EA_category ~ PGI_EA_cog + PGI_EA_noncog + YoBcat + PoB + wave + ", pc_cov)), data = ebb[female_unrel == TRUE, ])
ea_cnc_male <- lm(as.formula(paste0("EA_category ~ PGI_EA_cog + PGI_EA_noncog + YoBcat + PoB + wave + ", pc_cov)), data = ebb[male_unrel == TRUE, ])
summary(ea_cnc_female)
linearHypothesis(ea_cnc_female, "PGI_EA_noncog = PGI_EA_cog")

afp_cnc_female <- lm(as.formula(paste0("AFP ~ PGI_EA_cog + PGI_EA_noncog + YoBcat + PoB + wave + ", pc_cov)), data = ebb[female_unrel == TRUE, ])
