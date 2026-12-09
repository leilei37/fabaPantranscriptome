counts<-read.csv('~/Downloads/legume/isoseq/filter/expression_matrix/all_gene_level_no_doublecount_nonovel_filter184.csv',row.names = 1)

library(DESeq2)
sizeFactors <- estimateSizeFactorsForMatrix(counts)
eff_libsize <- colSums(counts) * sizeFactors   # 或直接用 sizeFactors 作为 offset
library(glmmTMB)
counts_mat <- as.matrix(t(counts))
fit_zinb_gene <- function(g, counts_mat, eff_libsize) {
  # counts_mat: samples x genes
  idx <- which(colnames(counts_mat) == g)
  dat <- data.frame(
    count = counts_mat[, idx],
    offset_log_lib = log(eff_libsize)
  )
  
  ######### what we choose
#  m <- glmmTMB(
#    count ~ 1 + offset(offset_log_lib),   # 均值部分只包含截距 + offset
#    ziformula = ~ 1,                      # 零膨胀部分用一个截距（基因整体的结构零概率）
#    family = nbinom2(),
#    data = dat
#  )
  m <- glmmTMB(
    count ~ 1 + offset(offset_log_lib),  
    ziformula = ~ log_lib,                     # structure zero probility changed by depth
    family = nbinom2(),
    data = transform(dat, log_lib = log(eff_libsize))
  )
  m
}
posterior_absence <- function(model, eff_libsize, counts_vec) {
  dat <- data.frame(offset_log_lib = log(eff_libsize),
                    log_lib = log(eff_libsize))
  
  mu  <- predict(model, type = "response", newdata = dat)   # NB 均值 μ_i
  zi  <- predict(model, type = "zprob",    newdata = dat)   # 结构零概率 π_i
  
  # nbinom2: var = mu * (1 + mu/k); size = k = dispersion
  k <- sigma(model)
  nb_p0 <- dnbinom(0, mu = mu, size = k)                    # P_NB(0 | μ_i, k)
  
  post_abs <- rep(NA_real_, length(counts_vec))
  idx0 <- which(counts_vec == 0)
  post_abs[idx0] <- zi[idx0] / (zi[idx0] + (1 - zi[idx0]) * nb_p0[idx0])
  post_abs
}

expected_presence_freq <- numeric(16492)
names(expected_presence_freq) <- colnames(counts_mat)
for (i in 1:16492) {
Gene<-colnames(counts_mat)[i]
m_g <- fit_zinb_gene(Gene, counts_mat, eff_libsize)
counts_g <- counts_mat[, Gene]
post_abs_g <- posterior_absence(m_g, eff_libsize, counts_g)

post_present_g <- ifelse(counts_g > 0, 1, 1 - post_abs_g)

expected_presence_freq_g <- sum(post_present_g, na.rm = TRUE)
#save in a list

expected_presence_freq[i] <- expected_presence_freq_g
}

expected_presence_freq<-as.data.frame(expected_presence_freq)

expected_presence_freq_1<-expected_presence_freq
expected_presence_freq_alllibsize<-expected_presence_freq
expected_presence_freq_1libsize<-expected_presence_freq

length(which(expected_presence_freq_1$expected_presence_freq>184*0.9))
length(which(expected_presence_freq_1$expected_presence_freq<184*0.1))
# between 0.1 and 0.9
length(which(expected_presence_freq_1$expected_presence_freq>184*0.1 & expected_presence_freq_1$expected_presence_freq<184*0.9))
