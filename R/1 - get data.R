pak::pak("timjmiller/wham")

library(wham) 
library(tidyverse)
packageVersion("wham")
packageVersion("TMB")
find.package("wham")

# Data load ####
load("data/data_spring.RData")

#Formating
basic_info <- list(
    n_stocks = as.integer(n_stocks),
    n_seasons = n_seasons,
    n_fleets = 1L,
    ages = seq_ages,
    n_fleets = n_fleets,
    fracyr_SSB = cbind(unname(fracyr_SSB)), #(n_years x n_stocks) 
    maturity = age_maturity, #(n_stocks x n_years x n_ages)
    years = as.integer(years), #(n_years)
    waa = unname(waa), #(any no. x n_years x n_ages)
    waa_pointer_ssb = waa_pointer_ssb, #(n_stocks)
    spawn_regions = spawn_reg, #(n_stocks)
    spawn_seasons = spawn_seas #(n_stocks)
)


catch_info <- list(
    n_fleets = NCOL(landings), #(n_fleets)
    agg_catch = cbind(unname(landings)), #(n_years x n_fleets)
    agg_catch_cv = cbind(unname(agg_catch_cv)), #(n_years x n_fleets)
    catch_paa = unname(paa), #(n_fleets x n_years x n_ages)
    use_catch_paa = cbind(unname(use_catch_paa)), #(n_years x n_fleets), 0: don't use, 1: use
    catch_Neff = cbind(unname(catch_Neff)), #(n_years x n_fleets)
    selblock_pointer_fleets = cbind(unname(selblock_pointer_fleets)), #(n_years x n_fleets)
    waa_pointer_fleets =  waa_pointer_fleets, #(n_fleets)
    fleet_regions = rep(1,n_fleets) #(n_fleets)
)


#dont use CPUE and turn off q process error
agg_indices = agg_indices[,1:2]
index_Neff[,c(1:3)] = 50

index_info <- list(
    n_indices = NCOL(agg_indices),
    agg_indices = cbind(unname(agg_indices)), #(n_years x n_indices)
    units_indices = units_indices[1:2], #(n_indices) 1: biomass 2: numbers
    units_index_paa = units_index_paa[1:2], #(n_indices) 1: biomass 2: numbers
    agg_index_cv = cbind(unname(agg_index_cv[,c(1:2)])), #(n_years x n_indices)
    index_Neff = cbind(unname(index_Neff[,c(1:2)])), #(n_years x n_indices)
    fracyr_indices = cbind(unname(fracyr_indices[,c(1:2)])), #(n_years x n_indices)
    use_indices = cbind(unname(use_indices[,c(1:2)])), #(n_years x n_indices)
    use_index_paa = cbind(unname(use_index_paa[,c(1:2)])),  #(n_years x n_indices)
    index_paa = unname(index_paa[1:2,,]),  #(n_indices x n_years x n_ages)
    selblock_pointer_indices = cbind(unname(selblock_pointer_indices[,c(1:2)])), #(n_years x n_indices)
    waa_pointer_indices = waa_pointer_indices[1:2], #(n_indices)
    index_regions = rep(1,2)) #(n_indices)

#replace 0 in total catch by very small number otherwise get Inf or Nan (log of 0)
catch_info$agg_catch == 0
catch_info$agg_catch[catch_info$agg_catch == 0] = 0.0000001

#initial values for annual fully-selected fishing mortality
F_info <- list(F = matrix(0.3, length(basic_info$years), catch_info$n_fleets)) #(n_years x n_fleets)

#NAA
NAA_info = list(
    N1_model = "age-specific-fe",
    sigma = "rec",
    cor = "ar1_y",
    bias_correct_process = F,
    recruit_model = 2) 

#age comp
age_comp = "dirichlet-miss0"

#q
#scale indices 
#1 is BDCM
#2 is SG
index_info$agg_indices
index_info$agg_indices[,2] = index_info$agg_indices[,2]*1000 # to match bdcm scale
index_info$agg_indices

catchability = list(re = c("none","none"),
                    initial_q = c(1.2,0.2))

#M
M_info = list(mean_model = "fixed-M",
              re_model    = matrix(c("ar1_y"), nrow = 1, ncol = 1),
              sigma_vals = matrix(c(0.35), nrow = 1, ncol = 1),
              #sigma_map = matrix(c(NA), nrow = 1, ncol = 1),
              cor_vals = array(c(0.9), dim = c(1,1,2)),
              initial_means = array(c(0.3), dim = c(1,1,10)),
              re_map = array(c(NA,NA,NA,NA,NA,NA,1,1,1,1), dim = c(1, 1, 10)))


#selectivity model
data.frame(years = 1978:year_model)
catch_info$selblock_pointer_fleets
index_info$selblock_pointer_indices

sel_info <- list(
    model = c("age-specific", "logistic", "age-specific","logistic"),
    n_selblocks = 4,
    re = c("ar1_y", "none","none", "none"),
    fix_pars = list(
        c(7:8), #ages 8 and 9 fixed at 0.99 (see below)
        NULL, #mobile
        c(1:10),# bdcm
        c(1,2)), 
    initial_pars = list(
        c(0.001,0.006,0.1,0.45,0.81,0.99,1,1,0.95,0.57),
        c(3,0.7),#mobile gear logistic 
        c(0,0,1,1,1,1,1,1,1,1), #bdcm
        c(3,0.7)#RV copied south [16:17]
    )
)


#set reference point years for averaging spr inputs
basic_info$XSPR_input_average_years = c(1:10)

#CVs 
index_info$agg_index_cv
index_info$initial_index_sd_scale = c(10,1) # one CV multiplier per survey

#remove problematic years in survey from likelihood
index_info$use_indices[18,1] = 0 #bdcm second year is outlier low with tight CV

#bad age comp year
catch_info$use_catch_paa[45,1] = 0
#use but no catch? fix
catch_info$use_catch[45,2] = 0
catch_info$catch_paa
catch_info$use_catch_paa[44:48,2] = 0


#######################################################################

#adjust CVs for sdnr
index_info$agg_index_cv[,2] = 0.8
catch_info$agg_catch_cv[,2] = 0.1


##############################################################################

#EVs
#load EVs
#ev1 <- readRDS("data/ev_data.RDS")
#ev1 <- readRDS("~/shares/AquaRes_turcottef/herring model cjfas/ev_data.RDS")
#ev1 = ev1[,-2]

ev1 = read.csv("data/ev.csv")
labels = unique(ev1$var)

#select variables
# unique(ev1$variable)
# 
# ev = ev1 %>% filter(variable %in% c("civ.hyp.early_summer",
#                                     "largecal.early_summer", 
#                                     "warm.annual" 
#                                    ))

# labels = c(unique(ev$variable))
# labels
# ev

ev <- ev1 %>%
  mutate(value = ifelse(grepl("^civ", var), value, exp(value)))

ev <- ev %>%
  group_by(var) %>%
  mutate(value = as.numeric(scale(value))) %>%
  ungroup()

ev %>% ggplot(aes(as.numeric(year), value))+
  geom_line()+
  facet_wrap(.~var, scales = "free")+
  theme_bw()+
  xlab("")+
  ylab("Scaled value")+
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave("figures/evs.png", width = 7, height = 3)

ev = ev %>% pivot_wider(names_from = var, values_from = value)
ev <- ev %>%
    arrange(year)

#get SE
se_cov <- ev %>%
  summarise(across(
    -year,
    ~ sd(.x, na.rm = TRUE) / sqrt(sum(!is.na(.x)))
  )) %>%
  tidyr::pivot_longer(everything(),
                      names_to = "covariate",
                      values_to = "se")

logsigma = log(se_cov$se)

use =  (!is.na(as.matrix(ev[,-1]))) * 1
nvar = length(labels)

ecov = list(label = labels,
            mean = as.matrix(ev[,2:(nvar+1)]),
            logsigma = logsigma,
            year = ev$year,
            process_model = "ar1", 
            use_obs = use, 
            recruitment_how = matrix(rep("none", nvar), nrow = nvar, ncol = 1))



#prepare input
input_base <- prepare_wham_input(
    model_name="Spring 4T Herring",
    basic_info = basic_info,
    catch_info = catch_info, 
    index_info = index_info,
    selectivity =sel_info,
    NAA_re = NAA_info,
    M = M_info,
    F = F_info, 
    catchability = catchability,
    age_comp = age_comp,
    ecov = ecov
    
)

input_base$fleet_names =  c("Fixed gear", "Mobile gear")
input_base$index_names = c("BDCM", "RV",'CPUE')


ecov_on = list(label = labels,
            mean = as.matrix(ev[,2:(nvar+1)]),
            logsigma = logsigma,
            year = ev$year,
            process_model = "ar1", 
            use_obs = use, 
            recruitment_how = matrix(rep("controlling-lag-2-linear", nvar), nrow = nvar, ncol = 1))

input_ev = set_ecov(input_base, ecov_on)

#saveRDS(input_base, "data/input_base.RDS")
#saveRDS(input_ev, "data/input_ev.RDS")
