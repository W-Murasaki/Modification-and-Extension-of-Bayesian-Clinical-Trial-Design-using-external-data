library(EnvStats)
library(glue)
library(dplyr)
library(foreach)
library(doParallel)
library(doRNG)
library(matrixStats)


savecsv <- function(df, file_name, index.TF = FALSE, save_dir = path) {
  if (missing(file_name)) {
    file_name <- as.character(eval(substitute(alist(df))))
  } else {}
  write.csv(df, paste(save_dir, "/", glue({
    file_name
  }), ".csv", sep = ""), row.names = index.TF)
}

ptm <- proc.time()

ef_list <- c(-0.4, -0.6, -0.8, -1.0)

for (N_E in c(50, 200)) {
  for (effect_size in ef_list) {
    message(glue("effect size is {abs(effect_size)}"))

    path <- glue("./single_arm/SSD/simulation_study/results_existing_method/N_E_{N_E}/effect_size_{abs(effect_size)}")
    # output dir
    if (file.exists(path)) {
      message("Already existed")
    } else {
      dir.create(path, recursive = TRUE)
    }


    # variables

    nSim <- 50000

    nLoop <- 20


    # known variance
    tau <- 1.00

    # reject criteria
    phi <- 0.975

    th_value <- 0

    # mean of historical data
    y_external_bar <- effect_size

    pp <- pnorm(th_value, y_external_bar, sqrt(tau^2 / N_E))

    # parameters to define RMAP prior components
    mu_analytic_prior <- cbind(y_external_bar, th_value)
    var_analytic_prior <- cbind((tau^2 / N_E), (tau^2 / N_E))


    # range for alternative prior
    den1 <- dnorm(y_external_bar, y_external_bar, sqrt(tau^2 / N_E))
    ratio <- 1 # initial value
    xValue <- y_external_bar # initial value

    while (ratio <= 2) {
      xValue <- xValue + 1e-6
      den2 <- dnorm(xValue, y_external_bar, sqrt(tau^2 / N_E))
      ratio <- den1 / den2
    }

    delta <- xValue - y_external_bar

    upper_ASP <- min(y_external_bar + delta, th_value)
    lower_ASP <- y_external_bar - delta

    # range for null prior
    den3 <- dnorm(th_value, y_external_bar, sqrt(tau^2 / N_E))
    ratio <- 1 # initial value
    xValue <- th_value # initial value

    while (ratio <= 2) {
      xValue <- xValue + 1e-6
      den4 <- dnorm(xValue, y_external_bar, sqrt(tau^2 / N_E))
      ratio <- den3 / den4
    }

    upper_NSP <- xValue

    scenarios <- c("TN" = 1, "TA" = 2)

    omega_list <- seq(0, 1, by = 0.01)

    ss_freq <- ((qnorm(0.8) + qnorm(0.975)) / (abs(y_external_bar - th_value) / tau))^2
    max_ss <- (ceiling(ss_freq) %/% 10 + 1) * 10 + 100
    N_C <- 10 # initial sample size for current trial
    length <- 0
    max_ss_flag <- FALSE
    stop_flag <- FALSE


    while (!stop_flag) {
      message(glue("Simulation on sample size {N_C}"))

      unregister_dopar <- function() {
        env <- foreach:::.foreachGlobals
        rm(list = ls(name = env), pos = env)
      }
      unregister_dopar()
      cores <- detectCores() - 1
      cl <- makeCluster(cores)
      clusterEvalQ(cl)
      registerDoParallel(cl)
      on.exit(stopCluster(cl))

      seed_value <- paste0(sprintf("%02d", as.integer(abs(y_external_bar) * 10)), sprintf("%03d", N_E), sprintf("%03d", N_C)) %>%
        as.numeric()
      joined_aggregated_results <- foreach(
        weight_prior = omega_list, .combine = "rbind",
        .packages = c("dplyr", "EnvStats", "glue", "matrixStats"),
        .options.RNG = list(seed = seed_value)
      ) %dorng% {
        # prior weight for historical data (the weight of RMAP)
        omega <- weight_prior
        omega <- cbind(omega, 1 - omega)

        # results for each scenario
        results <- c()

        for (replication in 1:nLoop) {
          NSP <- rnormTrunc(nSim, y_external_bar, sqrt(tau^2 / N_E), min = th_value, max = upper_NSP)
          ASP <- rnormTrunc(nSim, y_external_bar, sqrt(tau^2 / N_E), min = lower_ASP, max = upper_ASP)

          NSP[is.infinite(NSP)] <- th_value
          ASP[is.infinite(ASP)] <- th_value

          for (num in seq_along(scenarios)) {
            if (names(scenarios)[num] == "TN") {
              SP <- NSP
            } else if (names(scenarios)[num] == "TA") {
              SP <- ASP
            }

            # generate new trial data (sample size = N1)
            y_current <- sapply(SP, function(x) {
              return(rnorm(N_C, x, sqrt(tau^2)))
            })

            # mean value for each parameter
            y_current_bar <- apply(y_current, 2, mean)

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

              post_val <- (((var0)^(-1)) + ((tau^2 / N_C)^(-1)))^(-1)
              post_mean <- post_val * (((var0)^(-1)) * mu0 + ((tau^2 / N_C)^(-1)) * y_current_bar)

              posterior_mean[, j] <- post_mean
              posterior_val[, j] <- post_val

              weight[, j] <- log(weight[, j]) + dnorm(y_current_bar, mu0, sqrt(var0 + (tau^2 / N_C)), log = TRUE)

              # calculate Pr(theta < 0) for posterior prior
              pp[, j] <- pnorm(th_value, post_mean, sqrt(post_val))
            }

            # posterior weight
            weight <- apply(weight, 1, function(x) {
              exp(x - logSumExp(x))
            }) %>% t()

            pos <- mean(apply(pp * weight, 1, sum) > phi)


            med_weight <- median(weight[, 1])
            mean_weight <- mean(weight[, 1])

            results <- rbind(results, cbind(y_external_bar, tau, replication, num, omega[1], med_weight[1], mean_weight[1], N_C, pos))
          }
        }
        colnames(results) <- c("external_bar", "external_var", "replication", "scenario", "priorw", "medw", "meanw", "sample_size", "prob_of_success")
        aggregated_results <- aggregate(cbind(medw, meanw, prob_of_success) ~ external_bar + external_var + scenario + priorw + sample_size, results, mean)
        aggregated_results["SamplingPrior"] <- replace(aggregated_results$scenario, scenarios, names(scenarios))
        aggregated_results <- aggregated_results[, c("external_bar", "external_var", "scenario", "SamplingPrior", "priorw", "medw", "meanw", "sample_size", "prob_of_success")]
      }

      # savecsv(joined_aggregated_results[order(joined_aggregated_results[, 3]), ], glue("aggregated_results_samplesize{N_C}"), index.TF = FALSE, save_dir = path)


      # check type 1 error and power meet each criteria
      df_null <- joined_aggregated_results %>% filter(SamplingPrior == "TN" & prob_of_success <= 0.025)
      df_alt <- joined_aggregated_results %>% filter(SamplingPrior == "TA" & prob_of_success >= 0.80)
      length <- length(intersect(df_null$priorw, df_alt$priorw))
      if (length != 0 & !max_ss_flag) {
        message(glue("{N_C} meets criteria"))
        max_ss_flag <- TRUE
        if (N_C == 10) {
          N_C <- N_C - 5
        } else if (N_C != 10) {
          N_C <- N_C - 10
        }
      } else if (length == 0 & !max_ss_flag) {
        N_C <- N_C + 10
      } else if (length == 0 & max_ss_flag) {
        N_C <- N_C + 1
      } else if (length != 0 & max_ss_flag) {
        message(glue("Required sample size is {N_C}"))
        max_w <- max(intersect(df_null$priorw, df_alt$priorw))
        min_w <- min(intersect(df_null$priorw, df_alt$priorw))
        message(glue("min weight is {min_w} and max weight is {max_w}"))
        res <- data.frame(N_C = N_C, min_w = min_w, max_w = max_w)
        savecsv(res, glue("required_sample_size"), index.TF = FALSE, save_dir = path)
        message("================================")
        break
      }


      if (N_C > max_ss) {
        message(glue("not continued more than ss {N_C}"))
        break
      }

      stopCluster(cl)


      time_taken <- proc.time() - ptm
      elapsed_seconds <- time_taken["elapsed"]

      hours <- floor(elapsed_seconds / 3600)
      minutes <- floor((elapsed_seconds %% 3600) / 60)
      seconds <- round(elapsed_seconds %% 60, 3)

      message(sprintf("Time: %d hours %d minutes %.3f seconds\n", hours, minutes, seconds))
    }
  }
}
