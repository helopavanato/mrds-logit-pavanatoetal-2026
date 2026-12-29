#=========================================================================== ===
# CONDITIONAL DENSITY OF OBSERVED DISTANCES UNDER THE DEPENDENCE MODELS
# Figures 1-3 of the paper: detect_CD.png, detect_PI.png and detect_LI.png
#
# Run from the repository root. Figures are saved in the 'output' folder.
#
# Code written by Heloise Pavanato
# Last edited: 23/12/26
#=========================================================================== ===

rm(list = ls())

###------------------------------------------------------------------------- ---
## Libraries and settings ----
library(ggplot2)
library(viridis)

out_dir <- 'output' # where the figures are saved
dir.create(out_dir, showWarnings = FALSE)

m <- 1001 # Number of distance values on the 0-1 scale
gam0val <- seq(0, 3, 0.5) # Values of gamma_0 (also gamma_1 in Figure 2)

###------------------------------------------------------------------------- ---
## Functions ----

## Conditional density of observed distances, uniform distribution of distance
draw_cond <- function(a1, a2, gam, m = 1001){
  yuse <- seq(from = 0, to = 1, length.out = m)
  By <- exp(a2[1] - a1[1] + (a2[2] - a1[2]) * yuse) +
    exp(a2[1] + a2[2] * yuse) +
    exp(2 * a2[1] - a1[1] + (2 * a2[2] - a1[2]) * yuse)
  Ay <- exp(-gam[1] - gam[2] * yuse)
  detect <- Ay * By / (1 + Ay * By)
  Exp_pi <- sum(detect * (yuse[2] - yuse[1]))
  list(conddist = detect / Exp_pi, exp_pi = Exp_pi, y = yuse)
}

## Whole numbers without a decimal (0, 1, -2); halves keep it (0.5, -1.5)
fmt <- function(v){
  sprintf('%g', v)
}

## A value for a panel title, with a true minus sign when negative
num <- function(v){
  sub('-', '\u2212', fmt(v))
}

## Colour legend labels, in order
gam_factor <- function(k, gamval){
  factor(fmt(gamval[k]), levels = fmt(gamval))
}

## Key in the top right corner of each facet
key_head <- "E*'['*pi['\u00b7']*']'"

key_layers <- function(key, head, size){
  list(geom_segment(data = key, aes(x = 0.63, xend = 0.74, y = y, yend = y),
                    linewidth = 1, show.legend = FALSE),
       geom_text(data = key, aes(x = 0.77, y = y, label = lab), colour = 'black',
                 hjust = 0, size = size),
       geom_text(data = head, aes(x = 0.77, y = y, label = lab), inherit.aes = FALSE,
                 hjust = 0, size = size, parse = TRUE))
}

## Settings shared by the three figures
base_layers <- function(coluse, index){
  list(geom_line(linewidth = 0.7),
       scale_colour_manual(values = coluse, name = bquote('\u03b3'[.(index)])),
       guides(colour = guide_legend(ncol = 1, override.aes = list(linewidth = 1.2))),
       labs(x = 'Distance', y = 'Density'),
       theme_bw(base_size = 13),
       theme(panel.grid.minor = element_blank(),
             strip.background = element_rect(fill = 'white'),
             strip.text = element_text(size = 18),
             axis.text = element_text(size = 15),
             axis.title = element_text(size = 18),
             legend.text = element_text(size = 14),
             legend.title = element_text(size = 18)))
}

###------------------------------------------------------------------------- ---
## Figures 1 and 2: one facet per value of alpha ----

## CD and PI: 2 x 3 facets. The colour legend (gamma) is shared.
draw_facets <- function(file, aval, gamval, strip, index, a2_fun, gam_fun){
  coluse <- viridis(length(gamval))
  panel_lab <- paste0('"\u03b1"[', strip, '] == "', num(aval), '"')
  runs <- expand.grid(k = seq_along(gamval), i = seq_along(aval))
  out <- Map(function(k, i) draw_cond(c(0, 0), a2_fun(aval[i]), gam_fun(gamval[k]), m),
             runs$k, runs$i)

  lab_factor <- function(i) factor(panel_lab[i], levels = panel_lab)

  curves <- do.call(rbind, Map(function(z, k, i)
    data.frame(y = z$y, dens = z$conddist, gam = gam_factor(k, gamval),
               panel = lab_factor(i)),
    out, runs$k, runs$i))

  # y axis common to all facets, fitted to the curves
  ylo <- floor(min(curves$dens) * 4) / 4
  yhi <- max(curves$dens) * 1.08
  step <- (yhi - ylo) * 0.068

  key <- data.frame(y = yhi - step * runs$k, gam = gam_factor(runs$k, gamval),
                    panel = lab_factor(runs$i),
                    lab = sprintf('%.2f', sapply(out, `[[`, 'exp_pi')))
  head <- data.frame(y = yhi, panel = lab_factor(seq_along(aval)), lab = key_head)

  p <- ggplot(curves, aes(y, dens, colour = gam)) +
    base_layers(coluse, index) +
    key_layers(key, head, size = 4.6) +
    facet_wrap(~ panel, ncol = 3, labeller = label_parsed) +
    scale_x_continuous(breaks = seq(0, 1, 0.25), labels = c('0', '0.25', '0.5', '0.75', '1')) +
    coord_cartesian(ylim = c(ylo, yhi)) +
    theme(legend.position = 'inside',
          legend.position.inside = c(0.84, 0.23))

  ggsave(file.path(out_dir, file), p, width = 9, height = 7.5, dpi = 300)
}

###------------------------------------------------------------------------- ---
## Constant dependence: alpha_12 = -1, gamma_1 = 0 ----
draw_facets('detect_CD.png', aval = seq(-2, 2, 1), gamval = gam0val,
            strip = '0*2', index = 0,
            a2_fun = function(a) c(a, -1), gam_fun = function(g) c(g, 0))

###------------------------------------------------------------------------- ---
## Point independence: alpha_02 = 0, gamma_0 = 0 ----
draw_facets('detect_PI.png', aval = seq(-0.5, -2.5, -0.5), gamval = gam0val,
            strip = '1*2', index = 1,
            a2_fun = function(a) c(0, a), gam_fun = function(g) c(0, g))

###------------------------------------------------------------------------- ---
## Figure 3, limiting independence: alpha_12 = -1 ----
# Rows: alpha_02; columns: gamma_1; colours: gamma_0
gam1val <- seq(0, 3, 1)
aval <- seq(-2, 2, 1)
coluse <- viridis(length(gam0val))

row_lab <- paste0('"\u03b1"[0*2] == "', num(aval), '"')
col_lab <- paste0('"\u03b3"[1] == "', num(gam1val), '"')
row_factor <- function(i) factor(row_lab[i], levels = row_lab)
col_factor <- function(h) factor(col_lab[h], levels = col_lab)

runs <- expand.grid(k = seq_along(gam0val), h = seq_along(gam1val), i = seq_along(aval))
out <- Map(function(k, h, i) draw_cond(c(0, 0), c(aval[i], -1), c(gam0val[k], gam1val[h]), m),
           runs$k, runs$h, runs$i)

curves <- do.call(rbind, Map(function(z, k, h, i)
  data.frame(y = z$y, dens = z$conddist, gam = gam_factor(k, gam0val),
             row = row_factor(i), col = col_factor(h)),
  out, runs$k, runs$h, runs$i))

## Top of each row, leaving room for the keys above the curves
top <- sapply(seq_along(aval), function(i)
  max(2.4, 1.08 * max(curves$dens[curves$row == row_lab[i]])))

key <- data.frame(y = top[runs$i] * (1 - 0.08 * runs$k), gam = gam_factor(runs$k, gam0val),
                  row = row_factor(runs$i), col = col_factor(runs$h),
                  lab = sprintf('%.2f', sapply(out, `[[`, 'exp_pi')))
cells <- expand.grid(h = seq_along(gam1val), i = seq_along(aval))
head <- data.frame(y = top[cells$i], row = row_factor(cells$i), col = col_factor(cells$h),
                   lab = key_head)
limits <- data.frame(y = c(rep(0, length(aval)), top),
                     row = row_factor(rep(seq_along(aval), 2)))

p <- ggplot(curves, aes(y, dens, colour = gam)) +
  base_layers(coluse, 0) +
  geom_blank(data = limits, aes(y = y), inherit.aes = FALSE) +
  key_layers(key, head, size = 4.3) +
  facet_grid(row ~ col, scales = 'free_y', switch = 'y', labeller = label_parsed) +
  scale_x_continuous(breaks = seq(0, 1, 0.5), labels = c('0', '0.5', '1')) +
  theme(strip.placement = 'outside',
        panel.spacing.x = unit(10, 'pt'),
        legend.position = 'right')

ggsave(file.path(out_dir, 'detect_LI.png'), p, width = 10, height = 11, dpi = 300)
