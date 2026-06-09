# Bu kod, 24 ko??ulda 4 testi (Classical ANOVA, Welch ANOVA, 
# Kruskal-Wallis, %10 Trimmed ANOVA) kar????la??t??r??r.
# Cochran's Q, McNemar testleri (Holm d??zeltmeli), Cohen's h ve 
# Bradley kriteri ile analiz yapar.
# ====================================================================

# =========================
# 1. PAKETLER
# =========================

if(!require(tidyverse)) install.packages("tidyverse")
if(!require(WRS2)) install.packages("WRS2")
if(!require(DescTools)) install.packages("DescTools")
if(!require(ggplot2)) install.packages("ggplot2")

library(tidyverse)
library(WRS2)
library(DescTools)
library(ggplot2)

# =========================
# 2. SAB??TLER
# =========================

set.seed(12345)
alpha <- 0.05
R <- 5000

# =========================
# 3. KO??ULLAR
# =========================

conditions <- expand.grid(
  design = c("5_5_5", "10_10_10", "20_20_20", "5_10_15"),
  VR = c(1, 5),
  dist = c("normal", "chisq", "beta"),
  stringsAsFactors = FALSE
)

# =========================
# 4. YARDIMCI FONKS??YONLAR
# =========================

get_n <- function(design) {
  switch(design,
         "5_5_5" = c(5, 5, 5),
         "10_10_10" = c(10, 10, 10),
         "20_20_20" = c(20, 20, 20),
         "5_10_15" = c(5, 10, 15)
  )
}

get_sigma2 <- function(VR, k = 3) {
  if(VR == 1) return(rep(1, k))
  seq(1, VR, length.out = k)
}

generate_dist <- function(n, dist) {
  if(dist == "normal") {
    return(rnorm(n, 0, 1))
  }
  if(dist == "chisq") {
    x <- rchisq(n, 3)
    return((x - 3) / sqrt(6))
  }
  if(dist == "beta") {
    a <- 2; b <- 5
    mu <- a/(a+b)
    sigma2 <- (a*b)/((a+b)^2*(a+b+1))
    x <- rbeta(n, a, b)
    return((x - mu) / sqrt(sigma2))
  }
  stop("Bilinmeyen da????l??m")
}

generate_data <- function(n_vec, VR, dist) {
  k <- length(n_vec)
  sigma2 <- get_sigma2(VR, k)
  
  dat <- data.frame()
  for(i in 1:k) {
    y <- generate_dist(n_vec[i], dist) * sqrt(sigma2[i])
    dat <- rbind(dat, data.frame(group = factor(i), y = y))
  }
  return(dat)
}

# =========================
# 5. D??RT TEST
# =========================

apply_tests <- function(dat) {
  
  p1 <- tryCatch({
    aov_res <- summary(aov(y ~ group, dat))
    aov_res[[1]][1, "Pr(>F)"]
  }, error = function(e) NA)
  
  p2 <- tryCatch({
    oneway.test(y ~ group, dat)$p.value
  }, error = function(e) NA)
  
  p3 <- tryCatch({
    kruskal.test(y ~ group, dat)$p.value
  }, error = function(e) NA)
  
  p4 <- tryCatch({
    WRS2::t1way(y ~ group, dat, tr = 0.1)$p.value
  }, error = function(e) NA)
  
  return(c(
    Classical = ifelse(is.na(p1), 0, as.numeric(p1 < alpha)),
    Welch = ifelse(is.na(p2), 0, as.numeric(p2 < alpha)),
    Kruskal = ifelse(is.na(p3), 0, as.numeric(p3 < alpha)),
    Trimmed = ifelse(is.na(p4), 0, as.numeric(p4 < alpha))
  ))
}

# =========================
# 6. METR??KLER
# =========================

cohen_h <- function(p) {
  2 * abs(asin(sqrt(p)) - asin(sqrt(0.05)))
}

bradley <- function(te) {
  if(te >= 0.025 & te <= 0.075) return("OK")
  return("FAIL")
}

# =========================
# 7. ANA D??NG??
# =========================

cat("\n")
cat("??????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????\n")
cat("???     4 METHODS COMPARISON                           ???\n")
cat("???     Cochran's Q + McNemar with Holm Correction                     ???\n")
cat("???     R = 5000 | 24 Conditions                                       ???\n")
cat("??????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????\n")
cat("\n")

total_cond <- nrow(conditions)
cat(sprintf("Total conditions: %d\n", total_cond))
cat(sprintf("Replications per condition: %d\n", R))
cat(sprintf("Total datasets: %s\n\n", format(total_cond * R, big.mark = ",")))

# Sonu?? depolar??
type1_results <- list()
cochran_results <- list()
mcnemar_results <- list()

for(cc in 1:total_cond) {
  
  design <- conditions$design[cc]
  VR <- conditions$VR[cc]
  dist <- conditions$dist[cc]
  
  n_vec <- get_n(design)
  sigma2_vals <- get_sigma2(VR, 3)
  
  cat(sprintf("[%d/%d] %s | VR=%d | %s\n", cc, total_cond, design, VR, dist))
  cat(sprintf("  n: (%d,%d,%d) | Variances: (%.1f,%.1f,%.1f)\n", 
              n_vec[1], n_vec[2], n_vec[3], 
              sigma2_vals[1], sigma2_vals[2], sigma2_vals[3]))
  
  reject_mat <- matrix(0, nrow = R, ncol = 4)
  colnames(reject_mat) <- c("Classical", "Welch", "Kruskal", "Trimmed")
  
  for(r in 1:R) {
    dat <- generate_data(n_vec, VR, dist)
    reject_mat[r, ] <- apply_tests(dat)
  }
  
  # Type I Error
  te <- colMeans(reject_mat)
  mcse <- sqrt(te * (1 - te) / R)
  h_val <- sapply(te, cohen_h)
  brad_val <- sapply(te, bradley)
  
  for(m in 1:4) {
    type1_results[[length(type1_results) + 1]] <- data.frame(
      Condition = cc, Design = design, VR = VR, Distribution = dist,
      Method = colnames(reject_mat)[m],
      n1 = n_vec[1], n2 = n_vec[2], n3 = n_vec[3],
      var1 = sigma2_vals[1], var2 = sigma2_vals[2], var3 = sigma2_vals[3],
      Type1_error = te[m], MCSE = mcse[m],
      Cohens_h = h_val[m], Bradley = brad_val[m]
    )
  }
  
  # Cochran's Q
  cochran_data <- as.data.frame(reject_mat)
  cq_test <- tryCatch({
    DescTools::CochranQTest(cochran_data)
  }, error = function(e) {
    # Manuel hesaplama (yedek)
    k <- ncol(reject_mat)
    N <- nrow(reject_mat)
    Cj <- colSums(reject_mat)
    Ri <- rowSums(reject_mat)
    Q_num <- (k-1) * (k * sum(Cj^2) - sum(Cj)^2)
    Q_den <- k * sum(Ri) - sum(Ri^2)
    Q <- Q_num / (Q_den + 1e-9)
    p_val <- pchisq(Q, df = k-1, lower.tail = FALSE)
    list(statistic = Q, p.value = p_val)
  })
  
  cochran_results[[length(cochran_results) + 1]] <- data.frame(
    Condition = cc, Design = design, VR = VR, Distribution = dist,
    n1 = n_vec[1], n2 = n_vec[2], n3 = n_vec[3],
    Q_statistic = as.numeric(cq_test$statistic),
    df = 3, p_value = as.numeric(cq_test$p.value),
    Significant = (as.numeric(cq_test$p.value) < alpha),
    Classical_te = te[1], Welch_te = te[2],
    Kruskal_te = te[3], Trimmed_te = te[4]
  )
  
  # Pairwise McNemar + Holm
  pairs <- combn(4, 2, simplify = FALSE)
  method_names <- colnames(reject_mat)
  pair_results <- list()
  raw_ps <- c()
  
  for(p in seq_along(pairs)) {
    i <- pairs[[p]][1]
    j <- pairs[[p]][2]
    
    tbl <- table(reject_mat[, i], reject_mat[, j])
    
    b <- ifelse("1" %in% rownames(tbl) & "0" %in% colnames(tbl), tbl["1", "0"], 0)
    c_val <- ifelse("0" %in% rownames(tbl) & "1" %in% colnames(tbl), tbl["0", "1"], 0)
    
    total_disc <- b + c_val
    disc_prop <- total_disc / R
    
    if(total_disc > 0) {
      chi2 <- (abs(b - c_val) - 1)^2 / total_disc
      p_raw <- pchisq(chi2, df = 1, lower.tail = FALSE)
    } else {
      chi2 <- 0
      p_raw <- 1
    }
    
    or <- (b + 0.5) / (c_val + 0.5)
    se_log <- sqrt(1/(b + 0.5) + 1/(c_val + 0.5))
    ci_low <- exp(log(or) - 1.96 * se_log)
    ci_up <- exp(log(or) + 1.96 * se_log)
    
    raw_ps <- c(raw_ps, p_raw)
    pair_results[[p]] <- list(
      m1 = method_names[i], m2 = method_names[j],
      b = b, c = c_val,
      total_disc = total_disc, disc_prop = disc_prop,
      p_raw = p_raw, or = or, ci_low = ci_low, ci_up = ci_up
    )
  }
  
  holm_ps <- p.adjust(raw_ps, method = "holm")
  
  for(p in seq_along(pair_results)) {
    pr <- pair_results[[p]]
    mcnemar_results[[length(mcnemar_results) + 1]] <- data.frame(
      Condition = cc, Design = design, VR = VR, Distribution = dist,
      Method1 = pr$m1, Method2 = pr$m2,
      Discordant_B = pr$b, Discordant_C = pr$c,
      Discordant_Total = pr$total_disc,
      Discordance_Proportion = pr$disc_prop,
      OR = pr$or, OR_CI_lower = pr$ci_low, OR_CI_upper = pr$ci_up,
      p_value_raw = pr$p_raw, p_value_holm = holm_ps[p],
      Significant_raw = (pr$p_raw < alpha), 
      Significant_holm = (holm_ps[p] < alpha)
    )
  }
  
  # Konsol ????kt??s??
  cat(sprintf("  Type I: C=%.4f, W=%.4f, K=%.4f, T=%.4f\n", te[1], te[2], te[3], te[4]))
  cat(sprintf("  Cohen's h: C=%.3f, W=%.3f, K=%.3f, T=%.3f\n", 
              h_val[1], h_val[2], h_val[3], h_val[4]))
  cat(sprintf("  Cochran's Q: %.2f (p=%s)\n", 
              cq_test$statistic,
              ifelse(cq_test$p.value < alpha, 
                     sprintf("%.4f***", cq_test$p.value), 
                     sprintf("%.4f", cq_test$p.value))))
  cat(sprintf("  McNemar (Holm): %d/6 significant\n\n", sum(holm_ps < alpha)))
}

# =========================
# 8. B??RLE??T??R VE KAYDET
# =========================

type1_df <- do.call(rbind, type1_results)
cochran_df <- do.call(rbind, cochran_results)
mcnemar_df <- do.call(rbind, mcnemar_results)

# Summary
summary_df <- type1_df %>%
  group_by(Method) %>%
  summarise(
    Mean_Type1 = mean(Type1_error),
    SD_Type1 = sd(Type1_error),
    Median_Type1 = median(Type1_error),
    Min_Type1 = min(Type1_error),
    Max_Type1 = max(Type1_error),
    Mean_MCSE = mean(MCSE),
    Mean_Cohens_h = mean(Cohens_h),
    Bradley_OK_Rate = mean(Bradley == "OK") * 100
  )

# Tablo etiketleri ekle
type1_df$Table <- "Type1"
cochran_df$Table <- "CochranQ"
mcnemar_df$Table <- "McNemar"
summary_df$Table <- "Summary"

# Ana dosya (t??m sonu??lar tek CSV'de)
all_results <- bind_rows(type1_df, cochran_df, mcnemar_df, summary_df)
write.csv(all_results, "Q1_SIMULATION_ALL_RESULTS.csv", row.names = FALSE)

# Ayr?? dosyalar
write.csv(type1_df, "Q1_Type1_Results.csv", row.names = FALSE)
write.csv(cochran_df, "Q1_CochranQ_Results.csv", row.names = FALSE)
write.csv(mcnemar_df, "Q1_McNemar_Results.csv", row.names = FALSE)
write.csv(summary_df, "Q1_Summary_Results.csv", row.names = FALSE)

# =========================
# 9. GRAF??KLER
# =========================

if(!dir.exists("Q1_Figures")) dir.create("Q1_Figures")

# Figure 1: Cochran's Q bar plot
p1 <- cochran_df %>%
  mutate(Condition = as.factor(Condition),
         Significant = ifelse(Significant, "Significant", "Not Significant")) %>%
  ggplot(aes(x = Condition, y = Q_statistic, fill = Significant)) +
  geom_bar(stat = "identity") +
  geom_hline(yintercept = 7.81, linetype = "dashed", color = "red", size = 1) +
  annotate("text", x = 22, y = 8.5, label = "????(3) = 7.81", size = 3, color = "red") +
  labs(title = "Cochran's Q Statistics Across 24 Conditions",
       subtitle = "Red dashed line: critical value at ?? = 0.05",
       y = "Q-statistic", x = "Condition Number") +
  theme_minimal() +
  theme(legend.position = "bottom")
ggsave("Q1_Figures/Figure1_CochranQ.png", p1, width = 14, height = 6, dpi = 300)

# Figure 2: Type I error boxplots
p2 <- type1_df %>%
  mutate(Method = factor(Method, levels = c("Classical", "Welch", "Kruskal", "Trimmed")),
         Distribution = factor(Distribution, 
                               levels = c("normal", "chisq", "beta"),
                               labels = c("Normal", "Chi-Square (df=3)", "Beta(2,5)"))) %>%
  ggplot(aes(x = Method, y = Type1_error, fill = Method)) +
  geom_boxplot(alpha = 0.7) +
  geom_hline(yintercept = 0.05, linetype = "dashed", color = "red", size = 1) +
  geom_hline(yintercept = c(0.025, 0.075), linetype = "dotted", color = "blue", alpha = 0.6) +
  facet_wrap(~Distribution, nrow = 1) +
  labs(title = "Type I Error Rates by Method and Distribution",
       subtitle = "Red dashed: ?? = 0.05 | Blue dotted: Bradley's liberal criterion [0.025, 0.075]",
       y = "Type I Error Rate", x = "Method") +
  theme_minimal() +
  theme(legend.position = "none")
ggsave("Q1_Figures/Figure2_Type1_Boxplot.png", p2, width = 12, height = 5, dpi = 300)

# =========================
# 10. F??NAL ??IKTI
# =========================

cat("\n")
cat("??????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????\n")
cat("???                    SIMULATION COMPLETED!                           ???\n")
cat("??????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????????\n")
cat("\n")

cat("??? OUTPUT FILES:\n")
cat("   ??? Q1_SIMULATION_ALL_RESULTS.csv - All results (4 tables combined)\n")
cat("   ??? Q1_Type1_Results.csv - Type I error results\n")
cat("   ??? Q1_CochranQ_Results.csv - Cochran's Q test results\n")
cat("   ??? Q1_McNemar_Results.csv - McNemar test results (Holm correction)\n")
cat("   ??? Q1_Summary_Results.csv - Summary statistics\n")
cat("   ??? Q1_Figures/ - Publication-ready figures\n\n")

cat("???? SUMMARY TABLE:\n")
print(summary_df %>% 
        mutate(Method = ifelse(Method == "Trimmed", "Trimmed (10%)", Method)) %>%
        select(Method, Mean_Type1, SD_Type1, Mean_Cohens_h, Bradley_OK_Rate) %>%
        mutate(Mean_Type1 = round(Mean_Type1, 4),
               SD_Type1 = round(SD_Type1, 4),
               Mean_Cohens_h = round(Mean_Cohens_h, 3)))

cat("\n??? COCHRAN'S Q SIGNIFICANCE RATE:\n")
sig_rate <- mean(cochran_df$Significant) * 100
cat(sprintf("   Significant in %.1f%% of conditions\n", sig_rate))

cat("\n??? READY FOR PUBLICATION - Q1 LEVEL\n")
