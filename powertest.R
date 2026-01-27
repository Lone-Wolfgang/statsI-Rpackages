plot_power <- function(mu0, mu1, sd, alpha = 0.05, n, type ) {
  
  if (mu1 < mu0) {
    alternative <- "less"
  } else {
    alternative <- "greater"
  }
  
  # ---- Step 0: derived quantities ----
  df <- n - 1
  if (type == "two.sample"){
    se <- sd * (sqrt(2 / n))
  } else {
    se <- sd / sqrt(n)
  }
  tcrit <- qt(1 - alpha, df)
  crit_shift <- tcrit * se
  effect <- abs(mu0 - mu1)
  
  # ---- Step 1: critical line ----
  if (alternative == "less") {
    crit_line <- mu0 - crit_shift
  } else {
    crit_line <- mu0 + crit_shift
  }
  
  # ---- Step 2: x-range ----
  x.min <- min(mu0, mu1) - 4 * se
  x.max <- max(mu0, mu1) + 4 * se
  x <- seq(x.min, x.max, length.out = 4000)
  
  # ---- Step 3: densities ----
  y0 <- dt((x - mu0) / se, df) / se   # H(0)
  y1 <- dt((x - mu1) / se, df) / se   # H(A)
  y_max <- max(y0, y1)
  
  # ---- Step 4: prepare dataframes for plotting ----
  df.plot <- data.frame(x = x, y0 = y0, y1 = y1) %>%
    dplyr::mutate(
      
      # Type I region (under H(0))
      type1 = dplyr::case_when(
        alternative == "less"    ~ x <= crit_line,
        alternative == "greater" ~ x >= crit_line
      ),
      
      # Type II region (under H(A))
      type2 = dplyr::case_when(
        alternative == "less"    ~ x > crit_line,
        alternative == "greater" ~ x < crit_line
      ),
      
      # Group for Shading
      type1_group = cumsum(type1 & !dplyr::lag(type1, default = FALSE)),
      type2_group = cumsum(type2 & !dplyr::lag(type2, default = FALSE))
    )
  
  df.crit <- data.frame(x = crit_line, y = -0.005)
  df.effect <- data.frame(x = c(mu0, mu1), y = c(y_max, y_max))
  
  
  
  
  # ---- Step 5: plot ----
  p <- ggplot(df.plot, aes(x)) +
    
    # H0 and H1 curves (map color to labels)
    geom_line(aes(y = y0, color = "Null Population"), linewidth = 1) +
    geom_line(aes(y = y1, color = "Alt Population"),  linewidth = 1) +
    
    # Type I shading (H0)
    geom_ribbon(
      data = subset(df.plot, type1),
      aes(ymin = 0, ymax = y0, group = type1_group, fill = "Type I error"),
      alpha = 0.4
    ) +
    
    # Type II shading (H1)
    geom_ribbon(
      data = subset(df.plot, type2),
      aes(ymin = 0, ymax = y1, group = type2_group, fill = "Type II error"),
      alpha = 0.4
    ) +
    
    # Critical line
    geom_segment(
      data = df.crit,
      aes(x = x, xend = x, y = 0, yend = y_max),
      linetype = "dashed",
      color = "black",
      linewidth = 1.5,
      inherit.aes = FALSE
    ) +
    geom_text(
      data = df.crit,
      aes(x = x, y = y, label = paste0("Crit Value = ", round(x, 3))),
      color = "black",
      fontface = "bold",
      size = 5,
      vjust = 1,
      inherit.aes = FALSE
    ) +
    
    # Vertical lines at mu(Null) and mu(Alt)
    geom_segment(
      data = df.effect,
      aes(x = x, xend = x, y = 0, yend = y_max),
      linetype = "dotted",
      color = "gray40",
      linewidth = 1,
      inherit.aes = FALSE
    ) +
    
    # Endpoints 
    geom_point(
      data = data.frame(x = c(mu0, mu1), y = c(y_max, y_max)),
      aes(x = x, y = y),
      size = 4,
      color = "black",
      inherit.aes = FALSE
    ) +
    # Labels for mu0 and mu1
    geom_text(
      data = data.frame(
        x = c(mu0, mu1),
        y = c(y_max, y_max),
        label = c(paste0("µ(0) = ", round(mu0, 3)),
                  paste0("µ(A) = ", round(mu1, 3)))
      ),
      aes(x = x, y = y, label = label),
      vjust = -0.5,
      fontface = "bold",
      size = 5,
      inherit.aes = FALSE
    ) +
    
    
    # Manual scales
    scale_fill_manual(values = c("Type I error" = "skyblue", 
                                 "Type II error" = "salmon")) +
    
    scale_color_manual(values = c("Null Population" = "navy",
                                  "Alt Population"  = "red")) +
    
    labs(
      title = "Sampling Distributions and Error Regions",
      fill  = "Region",
      color = "Population"
    ) +
    
    coord_cartesian(clip = "off") +
    default_theme
  
  return(p)
}

summarise_power <- function(mu0, mu1, sd, alpha = 0.05, n, type) {
  delta <- abs(mu0 - mu1)
  cohen_d <- round(delta / sd, 3)

  result <- power.t.test(
    n = n,
    delta = delta,
    sd = sd,
    sig.level = alpha,
    type = type,
    alternative = "one.sided"
  )

  beta <- 1-result$power

  df <- data.frame(
    Header = c(
      "μ(0)",
      "µ(A)",
      "σ",
      "Cohen's d",
      "α",
      "β",
      "Power"
    ),
    Value = c(
      mu0,
      mu1,
      sd,
      cohen_d,
      alpha,
      round(beta, 2),
      scales::percent(result$power)
    )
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

analyze_power <- function(mu0, mu1, sd, alpha = 0.05, n, type) {


  plot <- plot_power(
    mu0 = mu0,
    mu1 = mu1,
    sd = sd,
    alpha = alpha,
    n = n,
    type = type
  )


  table <- summarise_power(
    mu0 = mu0,
    mu1 = mu1,
    sd = sd,
    alpha = alpha,
    n = n,
    type = type
  )

  output <- plot +
    wrap_elements(table) +
    plot_layout(widths = c(3, .5))

  result <- c(
    plot = plot,
    table = table,
    output = output
  )
  print(output)

  return(result)
}