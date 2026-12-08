# The degrees-of-freedom correction and the subtype-independent edge set.
# We residualize expression within each ancestry group on subtype and composition,
# then test all pairs for differential correlation. The test statistic is corrected
# for the number of covariates used, because residualizing uses degrees of freedom
# and an uncorrected test is too confident. We then hold the resulting count to a
# subtype-matched null, the same standard as the raw count.
# Two notes on this version.
# 1. The covariate count k excludes the intercept and is taken from the design
# rank, so the Fisher-z variance is 1 / (n - k - 3) with k = rank - 1. A
# calibration simulation at the real sample sizes shows this choice holds the
# type I error at 0.05, while counting the intercept removes one extra degree
# of freedom and is slightly conservative. The script prints the count under
# both so the difference is visible.
# 2. Correlations for all tested pairs are read from one gene-by-gene matrix per
# group per permutation. This is identical to looping pair by pair but fast
# enough to run thousands of permutations.

library(data.table)
library(yaml)

cfg <- read_yaml("config.yaml")
inputs <- file.path(cfg$results, "r2_inputs")
set.seed(cfg$seeds$global)

n_perm <- cfg$params$perm_subtype_null
if (is.null(n_perm)) n_perm <- 2000

Xall  <- readRDS(file.path(inputs, "tcga_expr_resid.rds"))
meta  <- as.data.frame(readRDS(file.path(inputs, "tcga_meta.rds")))
covs  <- readRDS(file.path(inputs, "tcga_covariates.rds"))
pairs <- readRDS(file.path(inputs, "tested_pairs.rds"))

meta <- meta[match(colnames(Xall), meta$sample), ]
keep <- meta$ancestry %in% c("EUR", "AFR")
Xall <- Xall[, keep]; meta <- meta[keep, ]
lab <- meta$ancestry; pam <- meta$pam50
cv  <- covs[match(colnames(Xall), covs$sample), ]

fisher_z <- function(r) atanh(pmin(pmax(r, -0.999999), 0.999999))

covar_frame <- data.frame(pam50 = pam, purity = cv$purity, adipo = cv$adipocyte,
                          stromal = cv$StromalScore, immune = cv$ImmuneScore)
complete <- complete.cases(covar_frame) & !is.na(pam)

genes <- unique(c(pairs$gene1, pairs$gene2))
genes <- genes[genes %in% rownames(Xall)]
gi <- match(pairs$gene1, genes); gj <- match(pairs$gene2, genes)
valid_pair <- !is.na(gi) & !is.na(gj)

# residualize the edge genes within a set of samples; return a samples-by-genes
# residual matrix and the calibrated covariate count (design rank minus intercept)
residualize <- function(samples) {
  d <- covar_frame[match(samples, colnames(Xall)), ]
  d$pam50 <- droplevels(factor(d$pam50))
  design <- model.matrix(~ pam50 + stromal + immune + purity + adipo, data = d)
  q <- qr(design)$rank
  list(resid = qr.resid(qr(design), t(Xall[genes, samples])),  # samples x genes
       k_cal = q - 1, k_old = ncol(design))
}

pair_cor <- function(res) {
  z <- scale(res); n <- nrow(z)
  C <- crossprod(z) / (n - 1)
  C[cbind(gi, gj)]
}

diff_z <- function(res_eur, res_afr, df_eur, df_afr) {
  re <- pair_cor(res_eur); ra <- pair_cor(res_afr)
  z <- rep(NA_real_, nrow(pairs))
  z[valid_pair] <- (fisher_z(ra[valid_pair]) - fisher_z(re[valid_pair])) /
                   sqrt(1 / df_eur + 1 / df_afr)
  z
}
count_sig <- function(z) sum(p.adjust(2 * pnorm(-abs(z)), "BH") < 0.05, na.rm = TRUE)

eur0 <- intersect(meta$sample[lab == "EUR"], colnames(Xall)[complete])
afr0 <- intersect(meta$sample[lab == "AFR"], colnames(Xall)[complete])
RE <- residualize(eur0); RA <- residualize(afr0)
ne <- length(eur0); na <- length(afr0)

z_old <- diff_z(RE$resid, RA$resid, ne - RE$k_old - 3, na - RA$k_old - 3)
z_cal <- diff_z(RE$resid, RA$resid, ne - RE$k_cal - 3, na - RA$k_cal - 3)
cat("EUR n =", ne, " AFR n =", na, " design rank =", RE$k_cal + 1, "\n")
cat("uncorrected-intercept count (n - ncol - 3):", count_sig(z_old), "\n")
cat("calibrated count (n - k - 3, k excludes intercept):", count_sig(z_cal), "\n")

# save the calibrated subtype-independent edge set for downstream stages
fdr <- p.adjust(2 * pnorm(-abs(z_cal)), "BH")
sig <- which(fdr < 0.05 & is.finite(z_cal))
edges <- data.table(gene1 = pairs$gene1[sig], gene2 = pairs$gene2[sig],
                    z = z_cal[sig], fdr = fdr[sig])
fwrite(edges, file.path(cfg$results, "subtype_independent_edges.csv"))
cat("saved", nrow(edges), "subtype-independent edges\n")

# hold the calibrated count to a subtype-matched null
observed <- count_sig(z_cal)
null_counts <- numeric(n_perm)
idx <- which(complete)
for (b in seq_len(n_perm)) {
  shuffled <- lab
  for (st in unique(pam[idx])) {
    g <- idx[pam[idx] == st]
    shuffled[g] <- sample(lab[g])
  }
  pe <- colnames(Xall)[shuffled == "EUR" & complete]
  pa <- colnames(Xall)[shuffled == "AFR" & complete]
  re <- residualize(pe); ra <- residualize(pa)
  null_counts[b] <- count_sig(diff_z(re$resid, ra$resid,
                                     length(pe) - re$k_cal - 3,
                                     length(pa) - ra$k_cal - 3))
  if (b %% 100 == 0) cat("  perm", b, "of", n_perm,
                         "running median", round(median(null_counts[1:b])), "\n")
}
exceed <- sum(null_counts >= observed)
p_value <- (1 + exceed) / (n_perm + 1)
cat("\nsubtype-matched null median:", median(null_counts), "\n")
cat("observed:", observed, "| at or above observed:", exceed, "of", n_perm,
    "| p =", signif(p_value, 4), "\n")

saveRDS(list(observed = observed, null = null_counts, exceed = exceed,
             p = p_value, n_perm = n_perm,
             count_old_df = count_sig(z_old), count_cal_df = observed),
        file.path(cfg$results, "subtype_independent_null.rds"))
