#!/usr/bin/env Rscript
# -*- coding: utf-8 -*-
# ============================================================================
# S_aureus_figures_diagrams.R
# Generates Fig 1 and Fig 2 (concept diagrams) for the S. aureus pre-formed-toxin
# QMRA paper. Mirrors the color convention of the Salmonella-paper
# QMRA_selection_diagram.R:
#   red = S-marked context-dependent input (to be re-estimated);
#   blue = invariant mechanism (transportable);
#   thick blue edge = invariant mechanism (dose-response / toxin production /
#                     toxin dose-response).
#
# Key convention: draw_arrow takes the node center coordinates and, internally,
# shrinks to the box half-width/half-height (0.95/0.55) before drawing the arrow,
# so labels are not overwritten and arrows do not overlap.
# Outputs:
#   fig_sa_selection_diagram.pdf   (Fig 1: single-hit reference vs pre-formed-toxin reality)
#   fig_sa_threshold_collapse.pdf  (Fig 2: two invariant mechanisms collapsed into one 10^5 switch)
# ============================================================================

outdir <- "."   # repository root; run from the repo root, or set an absolute path

RED  <- "#E41A1C"
BLUE <- "#2166AC"
GREY <- "grey45"

BW <- 0.95   # box half-width
BH <- 0.55   # box half-height

draw_box <- function(x, y, lab, border = "black", fill = "#F7F7F7",
                    lwd = 2.2, cex = 0.75, w = BW, h = BH) {
  rect(x - w, y - h, x + w, y + h, col = fill, border = border, lwd = lwd)
  text(x, y, lab, cex = cex)
}
# Takes center coordinates, shrinks to the box edge before drawing the arrow
draw_arrow <- function(x0, y0, x1, y1, col = GREY, lwd = 1.6, lty = 1, len = 0.11) {
  dx <- x1 - x0; dy <- y1 - y0; L <- sqrt(dx^2 + dy^2)
  if (L < 1e-9) return(invisible(NULL))
  ux <- dx / L; uy <- dy / L
  arrows(x0 + ux * BW, y0 + uy * BH, x1 - ux * BW, y1 - uy * BH,
         col = col, lwd = lwd, lty = lty, length = len)
}
draw_S <- function() {
  rect(0.05, 5.55, 0.45, 5.95, col = RED, border = RED)
  text(0.25, 5.75, "S", col = "white", cex = 1.0, font = 2)
}

# ============================================================================
# Fig 1 — two selection diagrams side by side
# ============================================================================
cairo_pdf(file.path(outdir, "fig_sa_selection_diagram.pdf"), width = 12, height = 6.2)
par(mfrow = c(1, 2), mar = c(0.5, 0.5, 2.4, 0.5))

## ---- (a) Single-hit reference: one invariant mechanism D -> Y ----
plot(NA, xlim = c(0, 12), ylim = c(0, 6.3), axes = FALSE, xlab = "", ylab = "",
     main = "(a) Single-hit reference  (one invariant mechanism)")

# Causal chain (horizontal, y = 3.4)
draw_box(1.5, 3.4, "N₀\n(initial)", border = RED, cex = 0.62)
draw_box(4.2, 3.4, "N\n(cells)",    border = "black", cex = 0.70)
draw_box(6.9, 3.4, "D\n(dose)",     border = "black", cex = 0.70)
draw_box(9.6, 3.4, "Y\n(illness)",  border = BLUE, cex = 0.70)
# Context inputs (red)
draw_box(3.0, 5.5, "T\n(temp.)",   border = RED, cex = 0.62)
draw_box(3.0, 1.2, "t\n(time)",    border = RED, cex = 0.62)
draw_box(7.4, 5.5, "srv\n(serving)", border = RED, cex = 0.62)

draw_arrow(1.5, 3.4, 4.2, 3.4)                      # N0 -> N
draw_arrow(3.0, 5.5, 4.2, 3.4)                      # T -> N
draw_arrow(3.0, 1.2, 4.2, 3.4)                      # t -> N
draw_arrow(4.2, 3.4, 6.9, 3.4)                      # N -> D
draw_arrow(7.4, 5.5, 6.9, 3.4)                      # srv -> D
draw_arrow(6.9, 3.4, 9.6, 3.4, col = BLUE, lwd = 3.4)   # D -> Y (invariant DR)

draw_S()
arrows(0.45, 5.75, 0.95, 5.50, col = RED, lwd = 1.4, lty = 2, length = 0.08)
arrows(0.45, 5.75, 1.10, 3.60, col = RED, lwd = 1.4, lty = 2, length = 0.08)
arrows(0.45, 5.75, 0.95, 1.35, col = RED, lwd = 1.4, lty = 2, length = 0.08)
arrows(0.45, 5.75, 2.30, 5.50, col = RED, lwd = 1.4, lty = 2, length = 0.08)

## ---- (b) Pre-formed toxin (realistic): two invariant mechanisms N->To, To->Y ----
plot(NA, xlim = c(0, 12), ylim = c(0, 6.3), axes = FALSE, xlab = "", ylab = "",
     main = "(b) Pre-formed toxin (realistic)  (two invariant mechanisms)")

# Causal chain: N0 -> N -> To -> Y
draw_box(1.5, 3.4, "N₀\n(initial)", border = RED, cex = 0.62)
draw_box(4.2, 3.4, "N\n(cells)",    border = "black", cex = 0.70)
draw_box(7.1, 3.4, "To\n(toxin)",   border = "black", cex = 0.70)
draw_box(9.8, 3.4, "Y\n(illness)",  border = BLUE, cex = 0.70)
# Context inputs (red): T/t above/below N, M above To
draw_box(2.8, 5.5, "T\n(temp.)",  border = RED, cex = 0.62)
draw_box(2.8, 1.2, "t\n(time)",   border = RED, cex = 0.62)
draw_box(7.1, 5.5, "M\n(matrix)", border = RED, cex = 0.62)

# Growth side (context -> N)
draw_arrow(1.5, 3.4, 4.2, 3.4)                       # N0 -> N
draw_arrow(2.8, 5.5, 4.2, 3.4)                       # T -> N
draw_arrow(2.8, 1.2, 4.2, 3.4)                       # t -> N
# Production side (context -> To): T/t dashed, M solid red (key: matrix is a production parent)
draw_arrow(2.8, 5.5, 7.1, 3.4, col = GREY, lty = 2, len = 0.09)  # T -> To
draw_arrow(2.8, 1.2, 7.1, 3.4, col = GREY, lty = 2, len = 0.09)  # t -> To
draw_arrow(7.1, 5.5, 7.1, 3.4, col = RED, lwd = 1.8)             # M -> To (matrix parent)
# Invariant mechanisms (thick blue edge)
draw_arrow(4.2, 3.4, 7.1, 3.4, col = BLUE, lwd = 3.4)   # N -> To (production)
draw_arrow(7.1, 3.4, 9.8, 3.4, col = BLUE, lwd = 3.4)   # To -> Y (toxin DR)

draw_S()
arrows(0.45, 5.75, 0.95, 5.50, col = RED, lwd = 1.4, lty = 2, length = 0.08)
arrows(0.45, 5.75, 1.10, 3.60, col = RED, lwd = 1.4, lty = 2, length = 0.08)
arrows(0.45, 5.75, 0.95, 1.35, col = RED, lwd = 1.4, lty = 2, length = 0.08)
arrows(0.45, 5.75, 6.10, 5.50, col = RED, lwd = 1.4, lty = 2, length = 0.08)

dev.off()

# ============================================================================
# Fig 2 — threshold collapse
# ============================================================================
cairo_pdf(file.path(outdir, "fig_sa_threshold_collapse.pdf"), width = 11, height = 5.6)
par(mfrow = c(1, 2), mar = c(0.5, 0.5, 2.4, 0.5))

## ---- (a) Two conditioned mechanisms ----
plot(NA, xlim = c(0, 12), ylim = c(0, 6.3), axes = FALSE, xlab = "", ylab = "",
     main = "(a) Two conditioned mechanisms")

draw_box(3.5, 3.6, "N\n(cells)",   border = "black", cex = 0.70)
draw_box(6.5, 3.6, "To\n(toxin)",  border = "black", cex = 0.70)
draw_box(9.5, 3.6, "Y\n(illness)", border = BLUE, cex = 0.70)
draw_box(4.5, 5.5, "M\n(matrix)",    border = RED, cex = 0.62)
draw_box(7.0, 5.5, "type\n(SEA/SEB)", border = RED, cex = 0.62)

draw_arrow(4.5, 5.5, 6.5, 3.6, col = RED, lwd = 1.8)   # M -> production
draw_arrow(7.0, 5.5, 6.5, 3.6, col = RED, lwd = 1.8)   # type -> production
draw_arrow(3.5, 3.6, 6.5, 3.6, col = BLUE, lwd = 3.4)  # N -> To
draw_arrow(6.5, 3.6, 9.5, 3.6, col = BLUE, lwd = 3.4)  # To -> Y

text(4.2, 2.2, "P(To | N, T, t, M, type)", cex = 0.66, col = BLUE, font = 3)
text(4.2, 1.5, "P(Y | To, type)", cex = 0.66, col = BLUE, font = 3)

## ---- (b) A matrix- and type-blind threshold ----
plot(NA, xlim = c(0, 12), ylim = c(0, 6.3), axes = FALSE, xlab = "", ylab = "",
     main = "(b) A matrix- and type-blind threshold")

# Inputs erased (grey + crossed out)
draw_box(4.5, 5.5, "M\n(matrix)",   border = "grey70", fill = "white", cex = 0.62)
draw_box(7.0, 5.5, "type\n(SEA/SEB)", border = "grey70", fill = "white", cex = 0.62)
text(4.5, 5.5, "×", cex = 1.1, col = "grey55")
text(7.0, 5.5, "×", cex = 1.1, col = "grey55")

draw_box(3.5, 3.6, "N\n(cells)",   border = "black", cex = 0.70)
draw_box(6.5, 3.6, "illness\njudged", border = BLUE, cex = 0.60)
draw_box(9.5, 3.6, "Y\n(illness)", border = BLUE, cex = 0.70)

draw_arrow(4.5, 5.5, 6.5, 3.6, col = "grey70", lty = 3, lwd = 1.2)  # erased M edge
draw_arrow(7.0, 5.5, 6.5, 3.6, col = "grey70", lty = 3, lwd = 1.2)  # erased type edge
draw_arrow(3.5, 3.6, 6.5, 3.6, col = BLUE, lwd = 3.4)   # N -> switch
draw_arrow(6.5, 3.6, 9.5, 3.6, col = BLUE, lwd = 3.4)   # switch -> Y

text(5.0, 2.2, "1[ N ≥ 10⁵ CFU/g ]  →  illness", cex = 0.66, col = "grey25")
text(5.0, 1.5, "(no production model, no toxin type)", cex = 0.60, col = "grey50")

dev.off()

cat("Fig 1 / Fig 2 written to: ", outdir, "\n")
cat("  fig_sa_selection_diagram.pdf / fig_sa_threshold_collapse.pdf\n")
