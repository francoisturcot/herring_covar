library(tidyverse)

mod   <- mods[[2]]
peels <- mod$peels
labs  <- mod$input$options$ecov$label

get_beta <- function(fit, term_year){
  sdr <- if(!is.null(fit$sdrep)) fit$sdrep else TMB::sdreport(fit)
  s   <- summary(sdr)
  b   <- s[grep("Ecov_beta_R", rownames(s)), , drop = FALSE]
  data.frame(term_year = term_year,
             covariate = labs[seq_len(nrow(b))],
             est       = b[, 1],
             se        = b[, 2])
}

beta_all <- bind_rows(
  map_dfr(seq_along(peels), ~get_beta(peels[[.x]], max(peels[[.x]]$years))),
  get_beta(mod, max(mod$years))
) %>%
  mutate(lo = est - 1.96 * se,
         hi = est + 1.96 * se)

ggplot(beta_all, aes(term_year, est)) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.2, colour = "steelblue") +
  geom_point(size = 2.4, colour = "steelblue") +
  facet_wrap(~covariate, scales = "free_y") +
  labs(x = "Terminal year", y = expression(beta)) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank())

ggsave("figures/betas.png", width = 6, height = 4)