library(tidyverse)
# needs mods$mev, ev1 (long: year, var, value); ages 2..11+ so age 8 is column 7
yrs <- mods$mev$years
M8  <- tibble(year = yrs, M8 = mods$m$rep$MAA[1, 1, seq_along(yrs), 7])
civ <- ev1 %>% filter(var == "civ") %>% transmute(year, neg_civ = -value)
d <- M8 %>% left_join(civ, by = "year") %>%
  left_join(civ %>% mutate(year = year + 2) %>% rename(neg_civ_lag2 = neg_civ), by = "year") %>%
  filter(year >= 2001)
z <- function(x) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
d %>% mutate(across(-year, z)) %>% pivot_longer(-year) %>%
  ggplot(aes(year, value, colour = name)) + geom_line(linewidth = 0.8, na.rm = TRUE) +
  scale_colour_manual(values = c(M8 = "black", neg_civ = "#D55E00", neg_civ_lag2 = "#56B4E9"),
                      labels = c("M ages 8+", "-CIV (same year)", "-CIV (2 years earlier)"), name = NULL) +
  labs(x = NULL, y = "Standardized value") + theme_bw() + theme(legend.position = "bottom")
dd <- na.omit(d)
c(lag0 = cor(dd$M8, dd$neg_civ), lag2 = cor(dd$M8, dd$neg_civ_lag2))
c(lag0 = pp_test(dd$neg_civ, dd$M8)["p_adj"], lag2 = pp_test(dd$neg_civ_lag2, dd$M8)["p_adj"])
