# =====================================================================
# Vicia faba: modelling per-gene isoform number (n_isoforms)
# All predictors come from the reference annotation.
#
# Model:  y ~ s(L_sum) + s(L_nex) + s(L_exl) + s(L_int),  NB-GAM
#         y = n_isoforms - 1
#
# Sections
#   0. Data preparation
#   1. Spearman correlation among response and predictors
#   2. How much deviance each predictor explains
#   3. Quantile residuals, gene classification and over-dispersion test
#   4. Figures
#   5. Annotation and export

# =====================================================================

library(tidyverse)
library(mgcv)
library(corrplot)
library(patchwork)
library(ggrepel)

load("~/Downloads/burp-like/moreisoform/highnumberisoforms_model.RData")
set.seed(1)

# ---------------------------------------------------------------------
# 0. Data preparation
# ---------------------------------------------------------------------
# Short names: sum = total reads, nex = exon number,
#              exl = mean exon length, int = mean intron length
vars <- c("sum", "nex", "exl", "int")

d <- dat_mi %>%
  transmute(
    PB_group,
    associated_gene,
    n_isoforms,
    y     = n_isoforms - 1,           # NB response starts at 0
    R_sum = sum,
    R_nex = n_exons_ref,
    R_exl = mean_exon_length_ref,
    R_int = mean_intron_length_ref
  ) %>%
  # Multi-exon genes only (single-exon genes have no intron);
  # drop missing / non-positive values and non-integer exon numbers
  filter(!is.na(R_sum), !is.na(R_nex), !is.na(R_exl), !is.na(R_int),
         R_sum > 0, R_exl > 0, R_int > 0,
         R_nex >= 2, R_nex == round(R_nex)) %>%
  mutate(
    L_sum = log10(R_sum + 1),
    L_nex = log10(R_nex),
    L_exl = log10(R_exl),
    L_int = log10(R_int)
  )

cat("Genes analysed:", nrow(d), "\n")
summary(d$n_isoforms)

# ---------------------------------------------------------------------
# 1. Spearman correlation
# ---------------------------------------------------------------------
# Spearman uses ranks only, so raw and log10 values give the same result
cor_mat <- cor(d %>% dplyr::select(n_isoforms, starts_with("L_")),
               method = "spearman")
colnames(cor_mat) <- rownames(cor_mat) <- c("n_isoforms", vars)
round(cor_mat, 2)
corrplot(cor_mat, method = "number", type = "upper")

# Predictor pairs with |rho| > 0.7 (potential collinearity)
which(abs(cor_mat[vars, vars]) > 0.7 & upper.tri(cor_mat[vars, vars]),
      arr.ind = TRUE) %>%
  as.data.frame() %>%
  mutate(var1 = vars[row], var2 = vars[col],
         rho  = map2_dbl(var1, var2, ~ cor_mat[.x, .y])) %>%
  dplyr::select(var1, var2, rho)

# ---------------------------------------------------------------------
# 2. Deviance explained by each predictor
# ---------------------------------------------------------------------
term_of <- function(v) paste0("s(L_", v, ")")
make_f  <- function(vs) as.formula(paste("y ~", paste(map_chr(vs, term_of), collapse = " + ")))

# Final model
m_add <- gam(make_f(vars), family = nb(), data = d, method = "REML")
summary(m_add)
plot(m_add, pages = 1, shade = TRUE, scale = 0)   # partial effects

# 2a. Fit all 2^4 = 16 subsets once and store deviance explained
fit_dev <- function(vs) {
  if (length(vs) == 0) return(0)
  summary(gam(make_f(vs), family = nb(), data = d, method = "REML"))$dev.expl
}
subs <- unlist(lapply(0:length(vars), function(k) combn(vars, k, simplify = FALSE)),
               recursive = FALSE)
dev_tab <- tibble(key = map_chr(subs, ~ paste(sort(.x), collapse = "|")),
                  dev = map_dbl(subs, fit_dev))
get_dev <- function(vs) {
  if (length(vs) == 0) return(0)
  dev_tab$dev[dev_tab$key == paste(sort(vs), collapse = "|")]
}

# 2b. Shapley decomposition of deviance explained, per variable
shapley <- function(items, devfun) {
  n <- length(items)
  map_dfr(items, function(v) {
    others <- setdiff(items, v); tot <- 0
    for (k in 0:length(others)) {
      w    <- factorial(k) * factorial(n - k - 1) / factorial(n)
      sets <- if (k == 0) list(character(0)) else combn(others, k, simplify = FALSE)
      for (s in sets) tot <- tot + w * (devfun(c(s, v)) - devfun(s))
    }
    tibble(item = v, shapley_dev = tot)
  }) %>%
    mutate(pct = round(100 * shapley_dev / sum(shapley_dev), 1)) %>%
    arrange(desc(shapley_dev))
}

shap_var <- shapley(vars, get_dev)
shap_var
# Sanity check: Shapley values should sum to the full-model deviance explained
c(sum_shapley = sum(shap_var$shapley_dev), full_dev = get_dev(vars))

# 2c. Shapley by group (nex + exl merged as "exon structure");
#     shares are more stable when two predictors are collinear
groups    <- list(depth = "sum", exon_structure = c("nex", "exl"), intron = "int")
dev_group <- function(gs) get_dev(unlist(groups[gs]))
shap_grp  <- shapley(names(groups), dev_group)
shap_grp

# 2d. Deviance explained alone vs unique contribution (drop-one)
full_dev <- get_dev(vars)
imp_tab <- tibble(variable  = vars,
                  dev_alone = map_dbl(vars, get_dev),
                  drop_one  = map_dbl(vars, ~ full_dev - get_dev(setdiff(vars, .x)))) %>%
  arrange(desc(drop_one))
imp_tab

# 2e. Concurvity (GAM analogue of collinearity) among smooth terms
round(concurvity(m_add, full = FALSE)$worst, 2)

# ---------------------------------------------------------------------
# 3. Quantile residuals and gene classification
# ---------------------------------------------------------------------
th <- m_add$family$getTheta(TRUE)    # NB size parameter
d$mu_hat <- fitted(m_add)            # expected y
d$fitted_iso <- d$mu_hat + 1         # expected isoform number (add back 1)

# Randomised quantile residual: Uniform(0,1) if the model is correct
q_resid <- function(y, mu, th) {
  set.seed(1)
  runif(length(y), pnbinom(y - 1, mu = mu, size = th),
                   pnbinom(y,     mu = mu, size = th))
}
d$q_res <- q_resid(d$y, d$mu_hat, th)

# Diagnostics
gam.check(m_add)
ks.test(d$q_res, "punif")
qqplot(qunif(ppoints(nrow(d))), d$q_res, xlab = "Expected", ylab = "Observed")
abline(0, 1, col = "red")

# 3a. Descriptive classification by quantile residual (top / bottom 5%)
d <- d %>%
  mutate(group = case_when(q_res > 0.95 ~ "high",
                           q_res < 0.05 ~ "low",
                           TRUE         ~ "expected"),
         group = factor(group, levels = c("low", "expected", "high")))
table(d$group)

# Post-hoc comparison of the three groups (raw-scale medians)
d %>% group_by(group) %>%
  summarise(across(c(R_sum, R_nex, R_exl, R_int), median), n = n())

# 3b. Formal test: one-sided NB tail probabilities with BH correction
d <- d %>% mutate(
  p_high    = pnbinom(y - 1, mu = mu_hat, size = th, lower.tail = FALSE),  # P(Y >= y)
  p_low     = pnbinom(y,     mu = mu_hat, size = th),                      # P(Y <= y)
  padj_high = p.adjust(p_high, "BH"),
  padj_low  = p.adjust(p_low,  "BH"),
  # Signed -log10 P: + for more isoforms than expected, - for fewer
  signed_lp = ifelse(p_high <= p_low, -log10(p_high), log10(p_low))
)
c(n_sig_high = sum(d$padj_high < 0.05), n_sig_low = sum(d$padj_low < 0.05))

# Per-gene p threshold equivalent to BH 5%: geometric mean of the last
# significant and first non-significant p; if none is significant, use 0.05/n
bh_thr <- function(p, padj) {
  if (any(padj < 0.05)) sqrt(max(p[padj < 0.05]) * min(p[padj >= 0.05]))
  else 0.05 / length(p)
}
thr_high <- bh_thr(d$p_high, d$padj_high)
thr_low  <- bh_thr(d$p_low,  d$padj_low)

# FDR boundary in isoform units: smallest n_isoforms that is significant.
# qnbinom gives k with P(Y > k) <= thr, so first significant y = k + 1,
# i.e. n_isoforms = k + 2.
# Check: both counts should be 0
d %>%
  mutate(line = qnbinom(1 - thr_high, mu = mu_hat, size = th) + 2) %>%
  summarise(above_line_not_sig = sum(n_isoforms >= line & padj_high >= 0.05),
            sig_below_line     = sum(n_isoforms <  line & padj_high <  0.05))

# ---------------------------------------------------------------------
# 4. Figures
# ---------------------------------------------------------------------
cols <- c(low = "#3B7DD8", expected = "grey70", high = "#D8503B")
lab  <- filter(d, padj_high < 0.05 | padj_low < 0.05)

# Boundary curve for plotting (drawn at k + 1.5 so the step sits between
# integer isoform numbers on the log axis)
band <- tibble(mu = sort(unique(c(d$mu_hat,
                                  10^seq(log10(min(d$mu_hat)), log10(max(d$mu_hat)),
                                         length.out = 2000))))) %>%
  mutate(fitted_iso = mu + 1,
         fdr_line   = qnbinom(1 - thr_high, mu = mu, size = th) + 1.5)

# 4a. Observed vs expected isoform number
p1 <- ggplot(d, aes(fitted_iso, n_isoforms, colour = group)) +
  geom_point(data = filter(d, group == "expected"), alpha = .15, size = .5) +
  geom_point(data = filter(d, group != "expected"), alpha = .6,  size = .8) +
  geom_abline(slope = 1, intercept = 0, linetype = 2) +
  geom_step(data = band, aes(fitted_iso, fdr_line), inherit.aes = FALSE,
            colour = "#D8503B", linewidth = .6) +
  geom_point(data = lab, shape = 21, size = 2.5, stroke = .8,
             colour = "black", fill = NA) +
  geom_text_repel(data = lab, aes(label = associated_gene), colour = "black",
                  size = 3, box.padding = .5, min.segment.length = 0,
                  segment.colour = "grey40", max.overlaps = Inf) +
  scale_x_log10() + scale_y_log10() + scale_colour_manual(values = cols) +
  labs(x = "Expected isoform number (model)", y = "Observed isoform number",
       colour = NULL)
p1
ggsave("~/Downloads/fabaisoseqfig_pdf/isoform_diversity_model_residual_groups_observeisonumber.pdf",
       p1, width = 5, height = 5)

# 4b. Signed -log10 P vs expected isoform number
p1b <- ggplot(d, aes(fitted_iso, signed_lp, colour = group)) +
  geom_point(data = filter(d, group == "expected"), alpha = .15, size = .5) +
  geom_point(data = filter(d, group != "expected"), alpha = .6,  size = .8) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_hline(yintercept = -log10(thr_high), colour = "#D8503B") +
  geom_hline(yintercept =  log10(thr_low),  colour = "#3B7DD8") +
  geom_text_repel(data = lab, aes(label = associated_gene), colour = "black",
                  size = 3, min.segment.length = 0, max.overlaps = Inf) +
  scale_x_log10() + scale_colour_manual(values = cols) +
  labs(x = "Expected isoform number (model)",
       y = expression("Signed " * -log[10] * P ~ "(+ more / − fewer isoforms than expected)"),
       colour = NULL)
p1b
ggsave("~/Downloads/fabaisoseqfig_pdf/isoform_diversity_model_residual_groups.pdf",
       p1b, width = 5, height = 5)

# ---------------------------------------------------------------------
# 5. Annotation and export
# ---------------------------------------------------------------------
# Join by gene ID (not cbind), so rows stay aligned after filtering
strip_ver <- function(x) gsub("\\.\\d+$", "", x)

func_anno <- read.table("~/Downloads/genome/faba_Functional_annotations.tsv",
                        header = TRUE, sep = "\t", stringsAsFactors = FALSE)
d$gene_anno <- func_anno$Annotation[match(d$associated_gene, strip_ver(func_anno$Gene))]

homol <- readxl::read_excel("~/Downloads/genome/FabaHomologues.xlsx")
d <- bind_cols(d, homol[match(d$associated_gene, strip_ver(homol$geneID_HedinV2)), ])

write.csv(d, "~/Downloads/burp-like/moreisoform/isoform_residuals.csv",
          row.names = FALSE, quote = TRUE)
