library(EnvStats)
library(glue)
library(ggplot2)
library(tidyverse)
library(gridExtra)
library(doParallel)
library(doRNG)
library(RBesT)
library(matrixStats)


savecsv <- function(df, file_name, index.TF = FALSE) {
  if (missing(file_name)) {
    file_name <- as.character(eval(substitute(alist(df))))
  } else {}
  write.csv(df, paste(path, "/", glue({
    file_name
  }), ".csv", sep = ""), row.names = index.TF)
}

savefig <- function(df, w = 15, h = 15, file_name) {
  if (missing(file_name)) {
    file_name <- as.character(eval(substitute(alist(df))))
  } else {}
  ggsave(
    filename = paste(path, "/", glue({
      file_name
    }), ".png", sep = ""), plot = df, device = "png",
    width = w, height = h, units = "cm"
  )
}

sample_size_ratio <- 2

start <- Sys.time()

# variables

nSim <- 50000

nLoop <- 20

# known variance
tau <- 1.0

# reject criteria
phi <- 0.975

# threshold value of null and alt hypothesis
th_value <- 0

y_ec_bar <- 0

effect_size <- -0.6


for (N_EC in c(50, 100, 200)) {
  print(glue("Sample size for external control: {N_EC}"))


  delta_0 <- -abs(y_ec_bar - effect_size)
  print(glue("delta_0: {delta_0}"))
  y_hist_bar <- effect_size

  ##############################################
  # calculate probability of success (Pos)
  ##############################################
  scenarios <- c("TN" = 1, "TA" = 2)

  ss_freq <- (1 + 1 / sample_size_ratio) * (qnorm(0.975) + qnorm(0.8))^2 * tau^2 / (abs(delta_0))^2

  N_CC <- ceiling(max(ss_freq - 30, 10))

  length <- 0

  print(glue("Required sample size for control arm on frequentist method: {ceiling(ss_freq)}"))
  print(glue("Required sample size for treatment arm on frequentist method: {ceiling(ss_freq * sample_size_ratio)}"))

  total_freq <- ceiling(ss_freq) + ceiling(ss_freq * sample_size_ratio)

  path <- glue("./two_arms/simulation_study/ratio_{sample_size_ratio}/SSD/results/N_EC_{N_EC}/delta_0_{format(abs(delta_0), scientific = FALSE)}")
  # output dir
  if (file.exists(path)) {
    print("Already existed")
  } else {
    dir.create(path, recursive = TRUE)
  }

  while (TRUE) {
    N_CT <- ceiling(N_CC * sample_size_ratio)

    print(glue("Simulation on sample size for treatment arm: {N_CT}"))
    print(glue("Simulation on sample size for control arm: {N_CC}"))

    # parameters to define RMAP prior components
    mu_analytic_prior <- cbind(y_ec_bar, y_ec_bar)
    var_analytic_prior <- cbind((tau^2 / N_EC), tau^2)

    ess_N_EC <- N_CT - N_CC
    cat(glue("Required ESS for historical control data: {ess_N_EC}"), "\n")

    weights <- seq(0, 1, by = 0.001)
    ess_results <- sapply(weights, function(w) {
      nmix <- mixnorm(c(w, mu_analytic_prior[1], sqrt(var_analytic_prior[1])), c(1 - w, mu_analytic_prior[2], sqrt(var_analytic_prior[2])))
      floor(ess(nmix, sigma = tau, method = "elir"))
    })

    target_indices <- which(ess_results >= ess_N_EC & ess_results < ess_N_EC + 1)

    if (length(target_indices) > 0) {
      # Find the index of the maximum ESS value among the target indices
      best_idx <- max(target_indices)

      # Get the corresponding weight and ESS
      omega <- weights[best_idx]
      actual_ess <- ess_results[best_idx]

      cat("Weight found:", omega, "\n")
      cat("Actual ESS value:", actual_ess, "\n")
      cat("Floor value:", floor(actual_ess), "\n")
    } else if (tail(ess_results, n = 1) < ess_N_EC) {
      cat("Less ESS values found in the range. Therefore, w is set to 1 \n")
      omega <- 1
    } else if (N_CT + N_CC > total_freq + 10) {
      cat("No ESS values found in the range and sample size exceeds the maximum limit. Stopping the simulation. \n")
      break
    } else {
      cat("No ESS values found in the range. Skipping this sample-size configuration. \n")
      N_CT <- N_CT + 1
      next
    }

    seed_value <- paste0(sprintf("%02d", as.integer(abs(y_hist_bar) * 10)), sprintf("%03d", N_EC), sprintf("%03d", N_CC)) %>%
      as.numeric()

    set.seed(seed_value)

    omega <- cbind(omega, 1 - omega)

    # results for each scenario
    results <- c()

    for (replication in 1:nLoop) {
      for (num in seq_along(scenarios)) {
        if (names(scenarios)[num] == "TN") {
          mu_c <- y_ec_bar
          sigma_c <- sqrt(tau^2 / N_EC)
          mu_t <- y_ec_bar
          sigma_t <- sqrt(tau^2 / N_EC)

          # --- Parameters of Delta ---
          mu_delta <- mu_t - mu_c
          sd_delta <- sqrt(sigma_t^2 + sigma_c^2)

          # --- Sample Delta with delta >= 0 ---
          delta_samples <- rnormTrunc(nSim, mean = mu_delta, sd = sd_delta, min = 0, max = Inf)

          # --- Sample theta_t with the conditional distribution ---
          w <- sigma_t^2 / (sigma_t^2 + sigma_c^2)

          # --- Mean and sd of theta_t given Delta
          mu_cond <- mu_t + w * (delta_samples - mu_delta)
          sd_cond <- sqrt((sigma_t^2 * sigma_c^2) / (sigma_t^2 + sigma_c^2))

          # --- Sample theta_t and recover theta_c
          SP_t <- rnorm(nSim, mean = mu_cond, sd = sd_cond)

          SP_c <- SP_t - delta_samples
        } else if (names(scenarios)[num] == "TA") {
          mu_c <- y_ec_bar
          sigma_c <- sqrt(tau^2 / N_EC)
          mu_t <- y_ec_bar + delta_0
          sigma_t <- sqrt(tau^2 / N_EC)

          # --- Parameters of Delta ---
          mu_delta <- mu_t - mu_c # 12 - 10 = 2
          sd_delta <- sqrt(sigma_t^2 + sigma_c^2)

          # --- Sample Delta with delta < 0 ---
          delta_samples <- rnormTrunc(nSim, mean = mu_delta, sd = sd_delta, min = -Inf, max = 0)

          # --- Sample theta_t with the conditional distribution ---
          w <- sigma_t^2 / (sigma_t^2 + sigma_c^2)

          # --- Mean and sd of theta_t given Delta
          mu_cond <- mu_t + w * (delta_samples - mu_delta)
          sd_cond <- sqrt((sigma_t^2 * sigma_c^2) / (sigma_t^2 + sigma_c^2))

          # --- Sample theta_t and recover theta_c
          SP_t <- rnorm(nSim, mean = mu_cond, sd = sd_cond)

          SP_c <- SP_t - delta_samples
        }

        # generate new trial data
        theta_c <- SP_c
        theta_t <- SP_t

        y_current_control <- sapply(theta_c, function(x) {
          return(rnorm(N_CC, x, sqrt(tau^2)))
        })
        y_current_treatment <- sapply(theta_t, function(x) {
          return(rnorm(N_CT, x, sqrt(tau^2)))
        })

        # mean value for each parameter
        y_cc_bar <- apply(y_current_control, 2, mean)
        y_ct_bar <- apply(y_current_treatment, 2, mean)

        weight <- sapply(omega, function(x) {
          return(rep(x, nSim))
        })
        pp <- array(0, dim = c(nSim, 2))
        posterior_mean <- array(0, dim = c(nSim, 2))
        posterior_val <- array(0, dim = c(nSim, 2))


        for (j in c(1, 2)) {
          # mean and variance of analytic prior
          var0 <- var_analytic_prior[j]
          mu0 <- mu_analytic_prior[j]

          post_val <- (((var0)^(-1)) + ((tau^2 / N_CC)^(-1)))^(-1)
          post_mean <- post_val * (((var0)^(-1)) * mu0 + ((tau^2 / N_CC)^(-1)) * y_cc_bar)

          posterior_mean[, j] <- post_mean
          posterior_val[, j] <- post_val

          weight[, j] <- log(weight[, j]) + dnorm(y_cc_bar, mu0, sqrt(var0 + (tau^2 / N_CC)), log = TRUE)

          # calculate Pr(delta < 0) for posterior prior
          # pp[, j] <- pnorm(0, post_mean, sqrt(post_val))
          mean_diff <- y_ct_bar - post_mean
          var_diff <- tau^2 / N_CT + post_val
          pp[, j] <- pnorm(th_value, mean_diff, sqrt(var_diff))
        }


        # posterior weight
        weight <- apply(weight, 1, function(x) {
          exp(x - logSumExp(x))
        }) %>% t()

        pos <- mean(apply(pp * weight, 1, sum) > phi)


        med_weight <- median(weight[, 1])
        mean_weight <- mean(weight[, 1])


        results <- rbind(results, cbind(
          y_hist_bar,
          tau,
          replication,
          num,
          median(y_cc_bar), mean(y_cc_bar), N_CC,
          median(y_ct_bar), mean(y_ct_bar), N_CT,
          omega[1],
          med_weight[1], mean_weight[1],
          pos
        ))
      }
    }
    colnames(results) <- c(
      "hist_bar",
      "hist_var",
      "replication",
      "scenario",
      "med_y_cc", "mean_y_cc", "N_CC",
      "med_y_ct", "mean_y_ct", "N_CT",
      "priorw",
      "medw", "meanw",
      "prob_of_success"
    )
    aggregated_results <- aggregate(cbind(med_y_cc, mean_y_cc, med_y_ct, mean_y_ct, medw, meanw, prob_of_success)
    ~ hist_bar + hist_var + scenario + priorw + N_CC + N_CT, results, mean)
    aggregated_results["SamplingPrior"] <- replace(aggregated_results$scenario, scenarios, names(scenarios))
    aggregated_results <- aggregated_results[, c(
      "hist_bar",
      "hist_var",
      "scenario",
      "SamplingPrior",
      "med_y_cc", "mean_y_cc", "N_CC",
      "med_y_ct", "mean_y_ct", "N_CT",
      "priorw",
      "medw", "meanw",
      "prob_of_success"
    )]

    # savecsv(aggregated_results[order(aggregated_results[, 3]), ], glue("aggregated_results_samplesize_N_CC_{N_CC}"), index.TF = FALSE)

    # check type 1 error and power meet each criteria
    df_null <- aggregated_results %>% filter(SamplingPrior == "TN" & prob_of_success <= 0.025)
    df_alt <- aggregated_results %>% filter(SamplingPrior == "TA" & prob_of_success >= 0.80)
    length <- length(intersect(df_null$priorw, df_alt$priorw))
    if (length == 0) {
      N_CC <- N_CC + 1
    } else if (length != 0) {
      print(glue("Meets criteria"))

      print(glue("Required sample size for control arm is {ceiling(N_CC)}"))
      print(glue("Required sample size for treatment arm is {ceiling(N_CT)}"))
      res <- data.frame(N_CC = N_CC, N_CT = N_CT, ESS = actual_ess, weight = omega[1])
      savecsv(res, "required_sample_size", index.TF = FALSE)
      break
    }

    end <- Sys.time()

    time_diff <- end - start
    time_diff_mins <- difftime(end, start, units = "mins")
    print(time_diff_mins)
    print("==================================================")

    if (N_CT + N_CC > total_freq + 10) {
      print(glue("not continued more than N_CT {N_CT} and N_CC {N_CC} because it already exceeds the required sample size by frequentist method"))
      break
    }
  }
}
