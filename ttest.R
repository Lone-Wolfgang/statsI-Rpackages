library(ggplot2)
library(ggthemes)
library(gtable)
library(gridExtra)
library(grid)
library(dplyr)
library(patchwork)
library(ggtext)




default_theme <- theme_excel_new() + theme(
    plot.title = element_text(size = 20),
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 14),
    legend.text = element_text(size = 14)
  )

plot_ttest <- function(
    tt,
    alpha,
    theme = default_theme
      
) {

  # ---- Step 1: critical values ----
  if (tt$alternative == "two.sided") {
    tcrit <- qt(1 - alpha / 2, tt$parameter)
    crit_lines <- c(-tcrit, tcrit)
  } else if (tt$alternative == "less") {
    crit_lines <- qt(alpha, tt$parameter)
  } else {
    crit_lines <- qt(1 - alpha, tt$parameter)
  }

  
  # ---- Step 2: x-range ----
  x.min <- min(-4, crit_lines - 2, tt$statistic - 1, na.rm = TRUE)
  x.max <- max( 4, crit_lines + 2, tt$statistic + 1, na.rm = TRUE)
  
  x <- seq(x.min, x.max, length.out = 4000)
  y <- dt(x, tt$parameter)

  # ---- Step 3: plot dataframe ----
  df.plot <- data.frame(
    x = x,
    y = y
    ) %>% 
      dplyr::mutate(
        shaded = dplyr::case_when(
          tt$alternative == "two.sided" ~ x <= min(crit_lines) | x >= max(crit_lines),
          tt$alternative == "less"      ~ x <= crit_lines,
          tt$alternative == "greater"   ~ x >= crit_lines
        ),
      shade_group = cumsum(shaded & !dplyr::lag(shaded, default = FALSE))
    )
  
  y_max <- max(df.plot$y)

  df.crit <- data.frame(x = crit_lines)

  # ---- Step 4: base plot ----
  p <- ggplot(df.plot, aes(x, y)) +
    geom_line(linewidth = 1) +
    
    geom_ribbon(
      data = subset(df.plot, shaded),
      aes(
        ymin = 0,
        ymax = y,
        group = shade_group,
        fill = "Critical region"
      ),
      alpha = 0.4
    ) +
    
    geom_segment(
      data = df.crit,
      aes(x = x, xend = x, y = 0, yend = y_max),
      linetype = "dashed",
      color = "red",
      linewidth = 1.2,
      inherit.aes = FALSE
    ) +
    
    geom_text(
      data = df.crit,
      aes(x = x, y = -0.03 * y_max, label = round(x, 3)),
      color = "red",
      fontface = "bold",
      size = 5,
      vjust = 1,
      inherit.aes = FALSE
    ) +
    
    labs(
      title = "t-test Results",
      x = "t value",
      y = "Density"
    ) +
    coord_cartesian(clip = "off") +
    theme(plot.margin = margin(10, 10, 30, 10))
  
  # ---- Step 5: observed t----
  df.obs <- data.frame(
    x = tt$statistic,
    y = dt(tt$statistic, tt$parameter),
    label = paste0("t = ", round(tt$statistic, 3))
  )
  
  p <- p +
    geom_segment(
      data = df.obs,
      aes(x = x, xend = x, y = 0, yend = y),
      color = "blue",
      linewidth = 1.5,
      inherit.aes = FALSE
    ) +
    geom_point(
      data = df.obs,
      aes(x = x, y = y),
      color = "blue",
      size = 5,
      inherit.aes = FALSE
    ) +
    geom_text(
      data = df.obs,
      aes(x = x, y = y, label = label),
      vjust = -1,
      color = "blue",
      fontface = "bold",
      size = 6,
      inherit.aes = FALSE
    )
  
  
  # ---- Step 6: theme (optional) ----
  if (!is.null(theme)){
    p <- p + theme
  }
  
  return(p)
}

summarise_ttest <- function(tt, alpha) {
  
  # Produces a summary table of test statistics to place next to the t-test
  # plot.
  
  #Helper function that handles confidence interval formatting
  
  format_ci <- function(tt, digits = 3) {
    ci  <- tt$conf.int
    alt <- tt$alternative
    
    fmt <- function(x) format(round(x, digits), nsmall = digits)
    
    if (alt == "two.sided") {
      paste0("{", fmt(ci[1]), ", ", fmt(ci[2]), "}")
    } else if (alt == "greater") {
      paste0("{", fmt(ci[1]), ", ∞}")
    } else {
      paste0("{-∞, ", fmt(ci[2]), "}")
    }
  }
  
  # Helper function that dynamically generates the confidence interval
  # title based on the input ttest values
  
  format_ci_header <- function(tt) {
    paste0(
      "Conf Int (",
      attr(tt$conf.int, "conf.level") * 100,
      "%)"
    )
  }

  decision <- if (tt$p.value < alpha) {
    "Reject H0"
  } else {
    "Fail to Reject H0"
  }
  
  type <- switch(
    tt$alternative,
    "two.sided" = "Two-tailed",
    "less"      = "Left-tailed",
    "greater"   = "Right-tailed"
  )

  df <- data.frame(
    Header = c(
      "Method",
      "Type",
      "Alpha",
      "D.F.",
      "t value",
      "p value",
      format_ci_header(tt),
      "Decision"
    ),
    Value = c(
      tt$method,
      type,
      alpha,
      round(tt$parameter, 2),
      round(tt$statistic, 3),
      signif(tt$p.value, 3),
      format_ci(tt),
      decision
    ),
    stringsAsFactors = FALSE
  )

  tableGrob(
    df["Value"],          
    rows = df$Header,     
    cols = NULL,          
    theme = ttheme_minimal(
      base_size = 14,
      rowhead = list(
        gp = gpar(fontface = "italic")
      ),
      core = list(
        fg_params = list(hjust = 0, x = 0.05)
      )
    )
  )
}


six_step_hypothesis_test <- function(
    x,
    y = NULL,
    alternative = c("two.sided", "less", "greater"),
    mu = 0,
    paired = FALSE,
    var.equal = TRUE,
    alpha = 0.05,
    plot_theme = default_theme) {
  
  
  tt <- t.test(
    x = x,
    y = y,
    alternative = alternative,
    mu = mu,
    paired = paired,
    var.equal = var.equal,
    conf.level = 1 - alpha
  )

  plot <- plot_ttest(
    tt,
    theme = plot_theme,
    alpha = alpha
  )


  table <- summarise_ttest(
    tt,
    alpha = alpha
    )

  output <- plot +
    wrap_elements(table) +
    plot_layout(widths = c(3, 1.5))

  result <- c(
    tt = tt,
    alpha = alpha,
    plot = plot,
    output = output
  )
  print(output)
  
  return(result)
}





# form_hypotheses <- function(
#     tt,
#     pop_map = list(
#       samp  = "samp",
#       delta = "Delta",
#       pop1  = "1",
#       pop2  = "2"
#     )
# ) {
#   
#   method <- tt$method
#   alt    <- tt$alternative
#   mu0    <- if (is.null(tt$mu)) 0 else tt$mu
#   
#   # -------------------------
#   # helper: alternative
#   # -------------------------
#   make_alt <- function(lhs, rhs) {
#     switch(
#       alt,
#       "two.sided" = paste0("H[A]: ", lhs, " != ", rhs),
#       "greater"   = paste0("H[A]: ", lhs, " > ",  rhs),
#       "less"      = paste0("H[A]: ", lhs, " < ",  rhs),
#       stop("Unknown alternative: ", alt)
#     )
#   }
#   
#   # -------------------------
#   # construct LHS via mapping
#   # -------------------------
#   if (grepl("One Sample t-test$", method)) {
#     
#     lhs <- paste0("mu[", pop_map$samp, "]")
#     
#   } else if (grepl("Paired t-test$", method)) {
#     
#     lhs <- paste0("mu[", pop_map$delta, "]")
#     
#   } else if (grepl("Two Sample t-test$", method)) {
#     
#     lhs <- paste0(
#       "mu[", pop_map$pop1, "] - mu[", pop_map$pop2, "]"
#     )
#     
#   } else {
#     stop("Unsupported test type: ", method)
#   }
#   
#   rhs <- mu0
#   
#   # -------------------------
#   # hypotheses
#   # -------------------------
#   H0 <- paste0("H[0]: ", lhs, " == ", rhs)
#   HA <- make_alt(lhs, rhs)
#   
#   c(H0, HA)
# }


# hyp_panel <- function(
#     tt,
#     pop_map = list(
#       samp  = "samp",
#       delta = "Delta",
#       pop1  = "1",
#       pop2  = "2"
#     )) {
#   
#   labs <- form_hypotheses(tt, pop_map = pop_map)
#   
#   ggplot(
#     data.frame(
#       x = 0.5,
#       y = c(0.65, 0.35),
#       label = labs
#     ),
#     aes(x, y, label = label)
#   ) +
#     geom_text(
#       parse = TRUE,
#       hjust = 0.5,
#       vjust = 0.5,
#       size = 10
#     ) +
#     coord_cartesian(clip = "off") +
#     xlim(0, 1) +
#     ylim(0, 1) +
#     theme_void()
# }
