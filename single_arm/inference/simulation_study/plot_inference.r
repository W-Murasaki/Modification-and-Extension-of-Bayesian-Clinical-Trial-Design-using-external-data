library(EnvStats)
library(glue)
library(ggplot2)
library(tidyverse)
library(gridExtra)
library(doParallel)
library(grid)

library(showtext)
library(ggtext)

options(minus_sign = "\u2212")

font_add("CMU Serif",
  regular = "C:/Windows/Fonts/cmunrm.ttf",
  italic = "C:/Windows/Fonts/cmunti.ttf",
  bold = "C:/path/to/cmunbx.ttf",
  bolditalic = "C:/path/to/cmunbi.ttf"
)

font_add(
  family = "CMU math",
  regular = "C:/Windows/Fonts/NewCMMath-Regular.otf",
  italic = "C:/Windows/Fonts/NewCM10-Italic.otf",
  bold = "C:/Windows/Fonts/NewCMMath-Bold.otf"
)

font_add(
  family = "Segoe UI",
  regular = "C:/Windows/Fonts/segoeui.ttf",
  italic = "C:/Windows/Fonts/segoeuii.ttf",
  bold = "C:/Windows/Fonts/segoeuib.ttf",
  bolditalic = "C:/Windows/Fonts/segoeuiz.ttf"
)

font_add(
  family = "Cambria Text",
  regular = "C:/Windows/Fonts/Cambria.ttc",
  italic = "C:/Windows/Fonts/cambriai.ttf",
  bold = "C:/Windows/Fonts/cambriab.ttf",
  bolditalic = "C:/Windows/Fonts/cambriaz.ttf"
)


showtext_auto()
showtext_opts(dpi = 800)

font <- "CMU math"


path <- glue("./single_arm/inference/simulation_study/figs")
# output dir
if (file.exists(path)) {
  message("Already existed")
} else {
  dir.create(path, recursive = TRUE)
}

savecsv <- function(df, file_name, index.TF = FALSE, save_dir = path) {
  if (missing(file_name)) {
    file_name <- as.character(eval(substitute(alist(df))))
  } else {}
  write.csv(df, paste(save_dir, "/", glue({
    file_name
  }), ".csv", sep = ""), row.names = index.TF)
}

savefig <- function(fig, w = 18, h = 18, file_name, save_dir = path) {
  if (missing(file_name)) {
    file_name <- as.character(eval(substitute(alist(df))))
  } else {}
  ggsave(
    filename = paste(save_dir, "/", glue({
      file_name
    }), ".eps", sep = ""), plot = fig, device = cairo_ps,
    width = w, height = h, units = "cm"
  )
}


N_E <- 200

for (ef in c(0.4, 0.6, 0.8, 1)) {
  df <- read.csv((glue("./single_arm/inference/simulation_study/results/N_E_{N_E}/effect_size_{ef}/join_all.csv"))) %>%
    mutate(scenario = as.factor(scenario))

  df <- df %>%
    filter(scenario %in% c(1, 2))

  bias_min <- floor(min(df$bias) * 10) / 10
  bias_max <- ceiling(max(df$bias) * 10) / 10

  plot_bias <- ggplot(data = df, aes(x = theta_sp, y = bias, group = scenario, color = scenario)) +
    geom_line(linewidth = 1) +
    geom_point(aes(shape = scenario), size = 3) +
    geom_hline(yintercept = 0, color = "black", linetype = "dashed") +
    geom_vline(xintercept = -ef, color = "black", linetype = "dashed") +
    theme_classic(base_size = 15, base_family = font) +
    theme(
      plot.title = element_text(size = 15),
      legend.position = "bottom"
    ) +
    labs(x = "\u03B8", y = "Bias of treatment effect") +
    # scale_y_continuous(breaks = c(seq(0, 1, 0.2))) +
    # scale_x_continuous(breaks = c(-1.0, 0, 0.5, -ef)) +
    scale_x_continuous(
      breaks = c(-1.0, 0, 0.5, -ef),
      labels = function(x) {
        sapply(x, function(v) {
          if (is.na(v)) {
            return(NA_character_)
          }
          if (v < 0) paste0("\u2212", format(abs(v), trim = TRUE)) else format(v, trim = TRUE)
        })
      }
    ) +
    scale_y_continuous(
      breaks = seq(bias_min, bias_max, 0.1),
      labels = function(x) {
        sapply(x, function(v) {
          if (is.na(v)) {
            return(NA_character_)
          }

          # ここで数値を丸める (例: 小数点以下3桁)
          v_rounded <- round(v, 3)

          # 丸めた値を使って処理を続行
          if (v_rounded < 0) {
            # format()のtrim=TRUEは後続のゼロを削除します。
            # 例: -0.100 -> -0.1
            paste0("\u2212", format(abs(v_rounded), trim = TRUE))
          } else {
            format(v_rounded, trim = TRUE)
          }
        })
      }
    ) +
    scale_color_manual(
      name = "",
      labels = c("Existing method", "Modified method"),
      values = c("firebrick1", "dodgerblue1")
    ) +
    scale_shape_manual(
      name = "",
      labels = c("Existing method", "Modified method"),
      values = c(16, 3)
    ) +
    guides(
      color = guide_legend(title = ""),
      shape = guide_legend(title = "")
    )

  # savefig(plot_bias, w = 15, h = 15, file_name = glue("plot_bias_N_E_{N_E}_ef_{ef}"))

  plot_power <- ggplot(data = df, aes(x = theta_sp, y = prob_of_success, group = scenario, color = scenario)) +
    geom_line(linewidth = 1, position = position_dodge(width = 0.01)) +
    geom_point(position = position_dodge(width = 0.01), aes(shape = scenario), size = 3) +
    geom_hline(yintercept = 0.80, color = "black", linetype = "dashed") +
    geom_hline(yintercept = 0.025, color = "black", linetype = "dashed") +
    geom_vline(xintercept = -ef, color = "black", linetype = "dashed") +
    theme_classic(base_size = 15, base_family = font) +
    theme(
      plot.title = element_text(size = 15),
      legend.position = "top"
    ) +
    labs(x = "\u03B8", y = "Rejection rate of null hypothesis") +
    # scale_y_continuous(breaks = c(seq(0, 1, 0.2))) +
    # scale_x_continuous(breaks = c(-1.0, 0, 0.5, -ef)) +
    scale_x_continuous(
      breaks = c(-1.0, 0, 0.5, -ef),
      labels = function(x) {
        sapply(x, function(v) {
          if (is.na(v)) {
            return(NA_character_)
          }
          if (v < 0) paste0("\u2212", format(abs(v), trim = TRUE)) else format(v, trim = TRUE)
        })
      }
    ) +
    scale_y_continuous(
      breaks = seq(0, 1, 0.2),
      labels = function(x) {
        sapply(x, function(v) {
          if (is.na(v)) {
            return(NA_character_)
          }
          if (v < 0) paste0("\u2212", format(abs(v), trim = TRUE)) else format(v, trim = TRUE)
        })
      }
    ) +
    annotate("text",
      x = 0.3, y = 0.025, label = "0.025",
      hjust = 0, vjust = -0.5, color = "black", size = 5,
      family = font
    ) +
    annotate("text",
      x = 0.3, y = 0.8, label = "0.8",
      hjust = 0, vjust = -0.5, color = "black", size = 5,
      family = font
    ) +
    scale_color_manual(
      name = "",
      labels = c("Existing method", "Modified method"),
      values = c("firebrick1", "dodgerblue1")
    ) +
    scale_shape_manual(
      name = "",
      labels = c("Existing method", "Modified method"),
      values = c(16, 3)
    ) +
    guides(
      color = guide_legend(title = ""),
      shape = guide_legend(title = "")
    )

  savefig(plot_power, w = 21, h = 13, file_name = glue("plot_power_N_E_{N_E}_ef_{ef}"))

  plot_pre_post_theta <- ggplot(data = df, aes(x = theta_sp, y = mean_post_theta, group = scenario, color = scenario)) +
    geom_line(linewidth = 1) +
    geom_point(aes(shape = scenario), size = 3) +
    geom_ribbon(aes(ymin = lower_hpd_mean, ymax = upper_hpd_mean, color = scenario, fill = scenario), alpha = 0.3, linewidth = 0) +
    # geom_line(aes(y = lower_hpd_mean), linetype = "solid", linewidth = 0.8) +
    # geom_line(aes(y = upper_hpd_mean), linetype = "solid", linewidth = 0.8) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    geom_vline(xintercept = -ef, color = "black", linetype = "dashed") +
    theme_classic(base_size = 15, base_family = font) +
    theme(
      plot.title = element_text(size = 15),
      # legend.position = "right"
      legend.position = "bottom"
    ) +
    labs(x = "\u03B8", y = "Posterior mean") +
    # scale_y_continuous(breaks = seq(-1.0, 0.5, 0.2)) +
    # scale_x_continuous(breaks = seq(-1.0, 0.5, 0.2)) +
    scale_x_continuous(
      breaks = c(-1.0, 0, 0.5, -ef),
      labels = function(x) {
        sapply(x, function(v) {
          if (is.na(v)) {
            return(NA_character_)
          }
          if (v < 0) paste0("\u2212", format(abs(v), trim = TRUE)) else format(v, trim = TRUE)
        })
      }
    ) +
    scale_y_continuous(
      breaks = seq(-1.0, 0.5, 0.2),
      labels = function(x) {
        sapply(x, function(v) {
          if (is.na(v)) {
            return(NA_character_)
          }
          if (v < 0) paste0("\u2212", format(abs(v), trim = TRUE)) else format(v, trim = TRUE)
        })
      }
    ) +
    scale_color_manual(
      name = "",
      labels = c("Existing method", "Modified method"),
      values = c("firebrick1", "dodgerblue1")
    ) +
    scale_fill_manual(
      name = "",
      labels = c("Existing method", "Modified method"),
      values = c("firebrick1", "dodgerblue1")
    ) +
    scale_shape_manual(
      name = "",
      labels = c("Existing method", "Modified method"),
      values = c(16, 3)
    ) +
    guides(
      color = guide_legend(title = ""),
      shape = guide_legend(title = "")
    )

  # savefig(plot_pre_post_theta, w = 15, h = 15, file_name = glue("plot_theta_N_E_{N_E}_ef_{ef}"))

  plot_bias_adjusted <- plot_bias +
    theme(
      plot.tag.position = c(0.55, -0.05),
      plot.tag = element_text(size = 15, face = "bold", hjust = 0.5, vjust = 1),
      plot.margin = margin(t = 10, r = 10, b = 55, l = 10)
    )

  plot_pre_post_theta_adjusted <- plot_pre_post_theta +
    theme(
      plot.tag.position = c(0.55, -0.05),
      plot.tag = element_text(size = 15, face = "bold", hjust = 0.5, vjust = 1),
      plot.margin = margin(t = 10, r = 10, b = 55, l = 10)
    )


  final_bias_theta_plot <- (plot_pre_post_theta_adjusted + plot_bias_adjusted) +
    # plot_layout(guides = "collect") +
    plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") &
    theme(
      legend.position = "top",
      legend.box = "horizontal"
    )


  savefig(
    final_bias_theta_plot,
    w = 26,
    h = 15,
    file_name = glue("combined_bias_theta_N_E_{N_E}_ef_{ef}")
  )
}
