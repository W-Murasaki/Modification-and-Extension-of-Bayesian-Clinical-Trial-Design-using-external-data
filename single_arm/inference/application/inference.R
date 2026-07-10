library(EnvStats)
library(glue)
library(tidyverse)
library(gridExtra)
library(doParallel)
library(doRNG)
library(grid)
library(matrixStats)


savecsv <- function(df, file_name, index.TF = FALSE, save_dir = path) {
  if (missing(file_name)) {
    file_name <- as.character(eval(substitute(alist(df))))
  } else {}
  write.csv(df, paste(save_dir, "/", glue({
    file_name
  }), ".csv", sep = ""), row.names = index.TF)
}

savefig <- function(fig, w = 15, h = 15, file_name, save_dir = path) {
  if (missing(file_name)) {
    file_name <- as.character(eval(substitute(alist(df))))
  } else {}
  ggsave(
    filename = paste(save_dir, "/", glue({
      file_name
    }), ".png", sep = ""), plot = fig, device = "png",
    width = w, height = h, units = "cm"
  )
}


ptm <- proc.time()

# variables

nSim <- 50000

nLoop <- 20

# reject criteria
phi <- 0.975

# threshold value of null and alt hypothesis
th_value <- -14.5

N_E <- 26
y_external_bar <- -38.8
se <- 7.5
tau <- se * sqrt(N_E)

join_all <- c()


effect_size <- y_external_bar
effect_size_list <- c(effect_size, effect_size)
weight_prior_list <- c(0.61, 0.44)
N_C_list <- c(21, 17)



message(glue("External ss {N_E}"))


# mixture_normal_pdf function to calculate the PDF of a mixture of normal distributions
mixture_normal_pdf <- function(x, mus, sigmas, weights) {
  pdf_val <- 0
  for (i in 1:length(mus)) {
    pdf_val <- pdf_val + weights[i] * dnorm(x, mean = mus[i], sd = sigmas[i])
  }
  return(pdf_val)
}

calculate_hpd_interval <- function(pdf_func, confidence_level = 0.95, x_range = c(-100, 30), num_points = 10000) {
  x <- seq(x_range[1], x_range[2], length.out = num_points)
  y <- sapply(x, pdf_func)

  dx <- x[2] - x[1]
  y <- y / (sum(y) * dx)

  sorted_indices <- order(y, decreasing = TRUE)
  sorted_y <- y[sorted_indices]

  cumulative_prob <- 0
  threshold_y <- 0

  for (i in 1:length(sorted_y)) {
    cumulative_prob <- cumulative_prob + sorted_y[i] * dx
    if (cumulative_prob >= confidence_level) {
      threshold_y <- sorted_y[i]
      break
    }
  }

  hpd_points_indices <- which(y >= threshold_y)
  hpd_points <- x[hpd_points_indices]

  hpd_intervals <- list()
  if (length(hpd_points) > 0) {
    current_start <- hpd_points[1]
    for (i in 2:length(hpd_points)) {
      if (hpd_points[i] - hpd_points[i - 1] > dx * 1.5) {
        hpd_intervals <- c(hpd_intervals, list(c(current_start, hpd_points[i - 1])))
        current_start <- hpd_points[i]
      }
    }
    hpd_intervals <- c(hpd_intervals, list(c(current_start, hpd_points[length(hpd_points)])))
  }

  return(list(hpd_intervals = hpd_intervals, threshold_y = threshold_y, x = x, y = y))
}


theta_sp_list <- seq(-62.5, 9.5, by = 6)


for (theta_sp in theta_sp_list) {
  message(glue("Theta of SP is {theta_sp}"))


  message(glue("effect_size: {effect_size}"))
  y_external_bar <- effect_size

  pp <- pnorm(0, y_external_bar, sqrt(tau^2))

  path <- glue("./single_arm/inference/application/results/N_E_{N_E}/effect_size_{abs(effect_size)}")
  # output dir
  if (file.exists(path)) {
    message("Already existed")
  } else {
    dir.create(path, recursive = TRUE)
  }

  ##############################################
  # calculate probability of success (Pos)
  ##############################################
  for (i in seq_along(effect_size_list)) {
    seed_value <- i + theta_sp * 1000
    set.seed(seed_value)

    effect_size <- effect_size_list[i]
    weight_prior <- weight_prior_list[i]
    N_C <- N_C_list[i]

    # parameters to define RMAP prior components
    mu_analytic_prior <- cbind(y_external_bar, th_value)


    if (i == 1) {
      var_analytic_prior <- cbind((tau^2 / N_E), (tau^2 / N_E))
    } else if (i == 2) {
      var_analytic_prior <- cbind((tau^2 / N_E), (tau^2))
    }


    joined_aggregated_results <- c()
    omega <- weight_prior
    omega <- cbind(omega, 1 - omega)

    # results for each scenario
    results <- c()

    for (replication in 1:nLoop) {
      SP <- rep(theta_sp, nSim)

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

        # calculate Pr(theta < th_value) for posterior prior
        pp[, j] <- pnorm(th_value, post_mean, sqrt(post_val))
      }


      # posterior weight
      weight <- apply(weight, 1, function(x) {
        exp(x - logSumExp(x))
      }) %>% t()

      post_theta_mean <- apply(posterior_mean * weight, 1, sum)

      mse <- mean((post_theta_mean - SP)^2)

      pos <- mean(apply(pp * weight, 1, sum) > phi, na.rm = TRUE)


      med_weight <- median(weight[, 1], na.rm = TRUE)
      mean_weight <- mean(weight[, 1], na.rm = TRUE)

      mean_post_theta <- mean(post_theta_mean)

      bias <- mean_post_theta - theta_sp

      variance <- mean((post_theta_mean - mean_post_theta)^2)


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

      # parameters for calculate_hpd_interval
      common_hpd_args <- list(
        confidence_level = 0.95,
        x_range = c(-100, 30),
        num_points = 10000
      )


      overall_hpd_ranges <- foreach(
        iter = 1:nSim, .combine = "rbind",
        .packages = c("stats"),
        .options.RNG = seed_value
      ) %dorng% {
        current_mus <- posterior_mean[iter, ]
        current_sigmas <- sqrt(posterior_val[iter, ])
        current_weights <- weight[iter, ]


        current_pdf_func <- function(x) {
          mixture_normal_pdf(x, current_mus, current_sigmas, current_weights)
        }

        hpd_results <- do.call(
          calculate_hpd_interval,
          c(list(pdf_func = current_pdf_func), common_hpd_args)
        )

        hpd_intervals <- hpd_results$hpd_intervals

        if (length(hpd_intervals) > 0) {
          all_hpd_values <- unlist(hpd_intervals)
          result_row <- c(min(all_hpd_values), max(all_hpd_values))
        } else {
          result_row <- c(NA, NA)
        }

        return(result_row)
      }

      stopCluster(cl)

      mean_of_interval <- apply(overall_hpd_ranges, 2, mean)
      median_of_interval <- apply(overall_hpd_ranges, 2, median)


      results <- rbind(
        results,
        cbind(
          i, y_external_bar, tau, replication, theta_sp,
          median(y_current_bar), mean(y_current_bar),
          omega[1], med_weight[1], mean_weight[1],
          N_C, pos, mean_post_theta, mse, mean(apply(pp * weight, 1, sum)),
          bias, variance,
          mean_of_interval[1], mean_of_interval[2], median_of_interval[1], median_of_interval[2]
        )
      )
    }
    colnames(results) <- c(
      "scenario", "external_bar", "external_var", "replication", "theta_sp",
      "med_y_current", "mean_y_current",
      "priorw", "medw", "meanw",
      "sample_size", "prob_of_success", "mean_post_theta", "mse", "post_prob",
      "bias", "variance",
      "lower_hpd_mean", "upper_hpd_mean", "lower_hpd_median", "upper_hpd_median"
    )


    aggregated_results <- aggregate(cbind(med_y_current, mean_y_current, medw, meanw, prob_of_success, mean_post_theta, mse, post_prob, bias, variance, lower_hpd_mean, upper_hpd_mean, lower_hpd_median, upper_hpd_median)
    ~ scenario + theta_sp + external_bar + external_var + priorw + sample_size, results, mean)
    aggregated_results <- aggregated_results[, c(
      "scenario", "external_bar", "external_var", "theta_sp",
      "med_y_current", "mean_y_current",
      "priorw", "medw", "meanw",
      "sample_size", "prob_of_success", "mean_post_theta", "mse", "post_prob",
      "bias", "variance",
      "lower_hpd_mean", "upper_hpd_mean", "lower_hpd_median", "upper_hpd_median"
    )]
    joined_aggregated_results <- rbind(joined_aggregated_results, aggregated_results)

    join_all <- rbind(join_all, joined_aggregated_results[order(joined_aggregated_results[, 3]), ])

    time_taken <- proc.time() - ptm

    elapsed_seconds <- time_taken["elapsed"]

    hours <- floor(elapsed_seconds / 3600)
    minutes <- floor((elapsed_seconds %% 3600) / 60)
    seconds <- round(elapsed_seconds %% 60, 3)

    message(glue("Time taken: {hours} hours, {minutes} minutes, {seconds} seconds"))
    message(glue("Scenario {i} is done"))
    message("\n##################################################\n")
  }
}

savecsv(join_all, index.TF = FALSE, save_dir = path)
