#!/usr/bin/env Rscript
# PastML tree -3 (clean): left = tree; right = one alluvial of cross-habitat HGT.
# B/C/D heatmaps+bars merged into a single donor→recipient flow panel (literature-style).
# No arrows on the tree. Output: Fig_PastML_ancestral_habitat_tree-3.{pdf,png}

suppressPackageStartupMessages({
  library(ape)
  library(dplyr)
  library(ggplot2)
  library(ggtree)
  library(ggnewscale)
  library(tibble)
  library(tidyr)
  library(patchwork)
  library(ggforce)
  library(ggrepel)
  library(ggtext)
  library(grid)
})

args <- commandArgs(trailingOnly = FALSE)
fa <- sub("^--file=", "", args[grep("^--file=", args)])
script_dir <- if (length(fa)) normalizePath(dirname(fa)) else getwd()
inp <- file.path(script_dir, "fig6_inputs")

tree_path <- file.path(inp, "species_tree_from_pastml.nwk")
pastml_path <- file.path(inp, "pastml_ancestral_states.tsv")
pp_path <- file.path(inp, "pastml_marginal_probabilities.tsv")
br_path <- file.path(inp, "branch_event_summary.tsv")
flow_path <- file.path(inp, "between_genus_cross_habitat_direction_summary.tsv")
edge_path <- file.path(inp, "between_genus_cross_habitat_direction_summary.tsv")
all_edge_path <- file.path(inp, "transfer_edges_ge_0.5_relabeled.tsv")
ann_path <- file.path(inp, "annotations_env.tsv")
pop_path <- file.path(inp, "population_tip_strip.tsv")
pop_edge_path <- file.path(inp, "popcogent_edges57.tsv")
fig_dir <- file.path(script_dir, "figures")
main_dir <- fig_dir
fig_proj <- fig_dir
dir.create(fig_dir, FALSE, TRUE)

norm_id <- function(x) sub("\\.\\d+$", "", as.character(x))
env_pal <- c(cold = "#6FA4C4", temperate = "#C98A8A", ambiguous = "#9A9A9A", unknown = "#D0D0D0")
genus_pal <- c(
  Cognaticolwellia = "#C9965E",
  Colwellia_A = "#B87494",
  Colwellia = "#5F9E8C",
  Pseudocolwellia = "#8B84B8"
)
tdl_pal <- c(T = "#C9965E", D = "#5F9E8C", L = "#8B84B8")
flow_pal <- c(
  "cold → temperate" = "#6FA4C4",
  "temperate → cold" = "#C98A8A"
)
order_g <- c("Cognaticolwellia", "Colwellia_A", "Pseudocolwellia", "Colwellia")
short_g <- c(
  Cognaticolwellia = "Cognati",
  Colwellia_A = "Col_A",
  Colwellia = "Col",
  Pseudocolwellia = "Pseudo"
)

tr <- read.tree(tree_path)
tr$tip.label <- norm_id(tr$tip.label)
# Visual-only horizontal stretch via panel aspect.ratio (see p_tree theme).
# Do NOT rescale edge.length — that widens xlim by the same factor and cancels out
# when ggplot maps x onto a fixed page width.
# 0.8 × prior stretch (was 1.4), then ×1.15 vs that working width.
tree_x_stretch <- 1.4 * 0.8 * 1.15
scale_bar_true <- 0.1

ann <- read.delim(ann_path, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
ann$genome <- norm_id(ann$genome)
ann <- ann %>%
  mutate(
    env_class = ifelse(env_class %in% c("cold", "temperate"), env_class, "unknown"),
    gtdb_genus = as.character(gtdb_genus)
  ) %>%
  filter(genome %in% tr$tip.label) %>%
  rename(label = genome)
pop_tip <- read.delim(pop_path, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE) %>%
  mutate(
    label = norm_id(genome),
    population_color = ifelse(
      display_population == "singleton" | is.na(population_color) | population_color == "",
      "#DCE1E4", as.character(population_color)
    )
  ) %>%
  select(label, display_population, display_label, population_color, population_size)

pas <- read.delim(pastml_path, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
pas_call <- pas %>%
  group_by(node) %>%
  summarise(
    n_state = n_distinct(env_class),
    states = paste(sort(unique(env_class)), collapse = "/"),
    .groups = "drop"
  ) %>%
  mutate(anc_env = case_when(
    n_state > 1 ~ "ambiguous",
    states %in% c("cold", "temperate") ~ states,
    TRUE ~ "unknown"
  ))
pp <- read.delim(pp_path, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
pp$max_pp <- pmax(pp$cold, pp$temperate, na.rm = TRUE)
br <- read.delim(br_path, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
br$species_label <- as.character(br$species_label)

td <- ggtree(tr)$data
x_max <- max(td$x, na.rm = TRUE)
h_tree <- max(10.5, min(26, Ntip(tr) * 0.12 + 2.4))

anc_df <- td %>%
  filter(!isTip) %>%
  mutate(label = as.character(label)) %>%
  left_join(pas_call %>% rename(label = node), by = "label") %>%
  left_join(pp %>% rename(label = node), by = "label") %>%
  mutate(
    anc_env = ifelse(is.na(anc_env), "unknown", anc_env),
    max_pp = ifelse(is.na(max_pp), 0.5, max_pp),
    pp_bin = cut(
      max_pp, c(0, 0.7, 0.9, 1.01),
      labels = c("<70%", "70-90%", ">90%"), include.lowest = TRUE
    )
  )

mrca_of <- function(tips) {
  tips <- intersect(tips, tr$tip.label)
  if (length(tips) < 2) return(NA_integer_)
  ape::getMRCA(tr, tips)
}
node_label <- function(nd) {
  if (is.na(nd)) return(NA_character_)
  as.character(td$label[td$node == nd][1])
}

bar_w <- 0.062
bar_h <- 1.15
bar_gap <- 1.0
# Crown genera + backbone nodes marked for DTL bars (arrows on figure).
# Extra: N0002 (Colwellia sister stem), N0036 (ColA+Pseudo), Colwellia upper
# spine N0063–N0065, Colwellia lower spine N0090–N0092.
node_of_nwk <- function(nwk) {
  hit <- which(as.character(td$label) == nwk & !td$isTip)
  if (!length(hit)) return(NA_integer_)
  as.integer(td$node[hit[1]])
}
key <- tibble::tibble(
  pretty = c(
    "root", "Cognaticolwellia", "Colwellia_A", "Colwellia", "Pseudocolwellia",
    "N0002", "N0036", "N0063", "N0064", "N0065", "N0090", "N0091", "N0092"
  ),
  node = c(
    Ntip(tr) + 1L,
    mrca_of(ann$label[ann$gtdb_genus == "Cognaticolwellia"]),
    mrca_of(ann$label[ann$gtdb_genus == "Colwellia_A"]),
    mrca_of(ann$label[ann$gtdb_genus == "Colwellia"]),
    mrca_of(ann$label[ann$gtdb_genus == "Pseudocolwellia"]),
    node_of_nwk("N0002"),
    node_of_nwk("N0036"),
    node_of_nwk("N0063"),
    node_of_nwk("N0064"),
    node_of_nwk("N0065"),
    node_of_nwk("N0090"),
    node_of_nwk("N0091"),
    node_of_nwk("N0092")
  )
) %>%
  mutate(nwk = vapply(node, node_label, character(1))) %>%
  left_join(br, by = c("nwk" = "species_label")) %>%
  left_join(td %>% select(node, x, y), by = "node") %>%
  filter(!is.na(node), !is.na(transfers)) %>%
  mutate(
    tot = transfers + duplications + losses,
    T_pct = transfers / tot,
    D_pct = duplications / tot,
    L_pct = losses / tot,
    # Stagger nested Colwellia spine bars so they do not stack on top of each other.
    gap_i = case_when(
      pretty %in% c("N0064", "N0091") ~ bar_gap + 1.35,
      pretty %in% c("N0065", "N0092") ~ bar_gap + 2.70,
      TRUE ~ bar_gap
    ),
    place_left = x > 0.13,
    x0 = ifelse(place_left, x - 0.010 - bar_w, x + 0.006),
    xmin = x0,
    xmax = x0 + bar_w,
    ymin = y + gap_i,
    ymax = ymin + bar_h,
    tag = sprintf("T%.0f D%.0f L%.0f", transfers, duplications, losses)
  )

segs <- bind_rows(
  key %>% transmute(pretty, event = "T", xmin = x0, xmax = x0 + bar_w * T_pct, ymin, ymax, n = transfers, pct = T_pct),
  key %>% transmute(pretty, event = "D", xmin = x0 + bar_w * T_pct, xmax = x0 + bar_w * (T_pct + D_pct), ymin, ymax, n = duplications, pct = D_pct),
  key %>% transmute(pretty, event = "L", xmin = x0 + bar_w * (T_pct + D_pct), xmax = x0 + bar_w, ymin, ymax, n = losses, pct = L_pct)
) %>%
  mutate(xmid = (xmin + xmax) / 2, ymid = (ymin + ymax) / 2)
seg_lab <- segs %>% filter(pct >= 0.12)

# Pies use the previous point diameters (mm): <70% 1.6, 70-90% 2.3, >90% 3.1.
GeomPpPie <- ggproto("GeomPpPie", Geom,
  required_aes = c("x", "y", "p"),
  default_aes = aes(size = 2.3, colour = "grey20", fill = "grey55"),
  draw_key = draw_key_point,
  draw_panel = function(data, panel_params, coord) {
    coords <- coord$transform(data, panel_params)
    fill_cold <- unname(env_pal[["cold"]])
    fill_temp <- unname(env_pal[["temperate"]])
    grobs <- lapply(seq_len(nrow(coords)), function(i) {
      p <- coords$p[i]
      p <- max(0, min(1, ifelse(is.na(p), 0.5, p)))
      slice <- function(frac, start, fill) {
        if (frac < 0.012) return(NULL)
        theta <- seq(start, start + frac * 2 * pi, length.out = 48)
        xx <- c(0.5, 0.5 + 0.48 * cos(theta))
        yy <- c(0.5, 0.5 + 0.48 * sin(theta))
        polygonGrob(xx, yy, gp = gpar(fill = fill, col = NA))
      }
      pieces <- Filter(Negate(is.null), list(
        slice(p, pi / 2, fill_cold),
        slice(1 - p, pi / 2 + p * 2 * pi, fill_temp)
      ))
      gTree(
        vp = viewport(
          x = unit(coords$x[i], "npc"), y = unit(coords$y[i], "npc"),
          width = unit(coords$size[i], "mm"), height = unit(coords$size[i], "mm")
        ),
        children = do.call(gList, c(pieces, list(
          circleGrob(0.5, 0.5, r = 0.48, gp = gpar(fill = NA, col = "grey20", lwd = 0.25))
        )))
      )
    })
    gTree(children = do.call(gList, grobs))
  }
)

# ---- Left: clean tree (no HGT arrows) ----
p_tree <- ggtree(tr, linewidth = 0.38 * 1.2, color = "#6E6E6E") %<+% ann +
  geom_tippoint(aes(fill = env_class), shape = 21, color = "white", stroke = 0.15, size = 1.7) +
  scale_fill_manual(values = env_pal, guide = "none")

x_tree0 <- min(td$x, na.rm = TRUE)
tree_span <- x_max - x_tree0
# Right of tree: Habitat squares → AleRax arcs → Pop → Recent arcs.
# Habitat as device-square tiles (shape 22); size in mm so they stay square
# under aspect.ratio (gheatmap rectangles are stretched by x/y scales).
hab_size_mm <- 2.35
# Habitat → AleRax within-genus arcs → Pop → Recent (PopCOGenT) arcs.
# (Pathway brackets removed; AmgK/MurQ kept only in the right-hand legend.)
x_hab_mid <- x_max + 0.028
hab_edge <- x_hab_mid + 0.014
# AleRax within-genus gene flow (no Pop filter), immediately right of Habitat.
alx_x0 <- hab_edge + 0.006
alx_width <- 0.095
alx_right <- alx_x0 + alx_width
# Pop column shifted right of AleRax arcs.
pop_w <- 0.018
x_pop_mid <- alx_right + 0.014 + pop_w / 2
pop_right <- x_pop_mid + pop_w / 2 + 0.004
# PopCOGenT recent gene-flow arcs right of Pop.
arc_x0 <- pop_right + 0.006
arc_width <- 0.095
# Genus strip + labels on the LEFT of the tree.
# Leave enough left room for full italic names (Cognaticolwellia / Pseudocolwellia).
x_bar <- x_tree0 - 0.014
x_lab <- x_bar - 0.008
x_panel_left <- x_lab - 0.090
# Far-right legend column: Crown DTL + Tip habitat + Recent gene-flow width.
x_dtl0 <- arc_x0 + arc_width + 0.024
sq_w <- 0.014 * tree_span
sq_h <- 2.6
gap_y <- 3.6
dtl_leg_y0 <- max(td$y, na.rm = TRUE) - 8
dtl_leg <- data.frame(
  lab = c("T", "D", "L"),
  fill = unname(tdl_pal[c("T", "D", "L")]),
  xmin = x_dtl0,
  xmax = x_dtl0 + sq_w,
  ymin = dtl_leg_y0 - (0:2) * gap_y,
  stringsAsFactors = FALSE
)
dtl_leg$ymax <- dtl_leg$ymin + sq_h
dtl_leg$y_lab <- (dtl_leg$ymin + dtl_leg$ymax) / 2
dtl_leg$x_lab <- dtl_leg$xmax + 0.006 * tree_span
x_dtl_title <- x_dtl0
hab_leg_y0 <- min(dtl_leg$ymin) - 6.5
hab_leg <- data.frame(
  lab = c("cold", "temperate"),
  fill = unname(env_pal[c("cold", "temperate")]),
  xmin = x_dtl0,
  xmax = x_dtl0 + sq_w,
  ymin = hab_leg_y0 - (0:1) * gap_y,
  stringsAsFactors = FALSE
)
hab_leg$ymax <- hab_leg$ymin + sq_h
hab_leg$y_lab <- (hab_leg$ymin + hab_leg$ymax) / 2
hab_leg$x_lab <- hab_leg$xmax + 0.006 * tree_span
x_hab_title <- x_dtl0
# Placeholder; Recent gene flow linewidth legend filled after PopCOGenT edges load.
flow_leg_y0 <- min(hab_leg$ymin) - 6.5
# Single legend column: Crown DTL → Tip habitat → Recent → Genus → Pop.
genus_leg_y0 <- flow_leg_y0 - 3 * 3.2 - 6.5
genus_leg <- data.frame(
  lab = order_g,
  fill = unname(genus_pal[order_g]),
  xmin = x_dtl0,
  xmax = x_dtl0 + sq_w,
  ymin = genus_leg_y0 - (seq_along(order_g) - 1) * gap_y,
  stringsAsFactors = FALSE
)
genus_leg$ymax <- genus_leg$ymin + sq_h
genus_leg$y_lab <- (genus_leg$ymin + genus_leg$ymax) / 2
genus_leg$x_lab <- genus_leg$xmax + 0.006 * tree_span
x_genus_title <- x_dtl0
pop_u <- pop_tip %>%
  distinct(display_population, display_label, population_color) %>%
  mutate(
    ord = ifelse(
      display_population == "singleton",
      99L,
      suppressWarnings(as.integer(sub("^P", "", display_population)))
    ),
    ord = ifelse(is.na(ord), 98L, ord)
  ) %>%
  arrange(ord, display_label)
pop_gap <- 2.25
pop_sq_h <- 1.95
pop_leg_y0 <- min(genus_leg$ymin) - 6.2
pop_leg <- data.frame(
  lab = pop_u$display_label,
  fill = pop_u$population_color,
  xmin = x_dtl0,
  xmax = x_dtl0 + sq_w,
  ymin = pop_leg_y0 - (seq_len(nrow(pop_u)) - 1) * pop_gap,
  stringsAsFactors = FALSE
)
pop_leg$ymax <- pop_leg$ymin + pop_sq_h
pop_leg$y_lab <- (pop_leg$ymin + pop_leg$ymax) / 2
pop_leg$x_lab <- pop_leg$xmax + 0.006 * tree_span
x_pop_title <- x_dtl0
x_panel_right <- max(c(genus_leg$x_lab, pop_leg$x_lab, dtl_leg$x_lab, hab_leg$x_lab)) +
  0.10 * tree_span
et_min_alx <- 5
# ggplot aspect.ratio = panel height/width on the device.
# Free-fill on A4 is ~11.69/8.27; dividing by tree_x_stretch makes the panel
# wider relative to height, so branches look longer vs tip spacing.
panel_aspect <- (11.69 / 8.27) / tree_x_stretch
# One label per Habitat cell.
path_code_of <- c(
  Cognaticolwellia = "AmgK",
  Colwellia_A = "AmgK",
  Pseudocolwellia = "AmgK",
  Colwellia = "MurQ"
)
ann <- ann %>%
  mutate(path_code = unname(path_code_of[as.character(gtdb_genus)]))
cell_lab <- td %>%
  filter(isTip) %>%
  mutate(label = as.character(label)) %>%
  left_join(ann %>% select(label, path_code, env_class), by = "label") %>%
  mutate(x = x_hab_mid)
# Dashed guides: each tip → left edge of Habitat (do not enter/overrun temperature tiles).
hab_left <- x_hab_mid - 0.012
tip_guide <- td %>%
  filter(isTip) %>%
  transmute(
    x = x,
    xend = hab_left,
    y = y,
    yend = y
  )
pop_lab <- td %>%
  filter(isTip) %>%
  mutate(label = as.character(label)) %>%
  left_join(pop_tip, by = "label") %>%
  mutate(
    x = x_pop_mid,
    xmin = x_pop_mid - pop_w / 2,
    xmax = x_pop_mid + pop_w / 2,
    ymin = y - 0.42,
    ymax = y + 0.42,
    population_color = ifelse(is.na(population_color), "#DCE1E4", population_color)
  )
genus_bar <- td %>%
  filter(isTip) %>%
  mutate(label = as.character(label)) %>%
  left_join(ann %>% select(label, gtdb_genus), by = "label") %>%
  filter(gtdb_genus %in% order_g) %>%
  group_by(gtdb_genus) %>%
  summarise(ymin = min(y) - 0.3, ymax = max(y) + 0.3, ymid = (min(y) + max(y)) / 2, .groups = "drop") %>%
  mutate(
    x0 = x_bar, x1 = x_lab, col = unname(genus_pal[gtdb_genus]),
    # Translucent wash from left genus strip across to end of Recent gene flow.
    xmin = x_bar - 0.004, xmax = arc_x0 + arc_width
  )
tip_y <- td %>%
  filter(isTip) %>%
  transmute(label = as.character(label), y = y)

# AleRax within-genus tip–tip E[T] (no Pop filter); colour = genus.
alx_pair <- read.delim(all_edge_path, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE) %>%
  mutate(donor = norm_id(donor), recipient = norm_id(recipient)) %>%
  filter(
    donor_genus_scope == recipient_genus_scope,
    donor_genus_scope != "mixed",
    donor %in% tip_y$label,
    recipient %in% tip_y$label,
    donor != recipient
  ) %>%
  mutate(g1 = pmin(donor, recipient), g2 = pmax(donor, recipient)) %>%
  group_by(g1, g2, donor_genus_scope) %>%
  summarise(et = sum(expected_transfers), .groups = "drop") %>%
  filter(et >= et_min_alx) %>%
  left_join(tip_y %>% rename(y1 = y), by = c("g1" = "label")) %>%
  left_join(tip_y %>% rename(y2 = y), by = c("g2" = "label")) %>%
  mutate(
    col = unname(genus_pal[as.character(donor_genus_scope)]),
    col = ifelse(is.na(col), "#888888", col),
    half = abs(y1 - y2) / 2,
    ym = (y1 + y2) / 2,
    lw = 0.22 + 2.0 * sqrt(et / max(et))
  )
if (nrow(alx_pair) == 0) {
  alx_arc_paths <- data.frame(
    arc_id = integer(), col = character(), lw = numeric(),
    x = numeric(), y = numeric(), stringsAsFactors = FALSE
  )
} else {
  max_half_alx <- max(alx_pair$half, na.rm = TRUE)
  if (!is.finite(max_half_alx) || max_half_alx <= 0) max_half_alx <- 1
  alx_arc_paths <- do.call(rbind, lapply(seq_len(nrow(alx_pair)), function(i) {
    r <- alx_pair[i, ]
    th <- seq(-pi / 2, pi / 2, length.out = 40)
    rad_x <- as.numeric(r$half) / max_half_alx * alx_width
    data.frame(
      arc_id = i,
      col = as.character(r$col),
      lw = as.numeric(r$lw),
      x = alx_x0 + rad_x * cos(th),
      y = as.numeric(r$ym) + as.numeric(r$half) * sin(th),
      stringsAsFactors = FALSE
    )
  }))
}

# Recent gene flow arcs: PopCOGenT retained edges (weight = observed SSD).
flow_pair <- read.delim(pop_edge_path, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE) %>%
  mutate(
    g1 = norm_id(source),
    g2 = norm_id(target),
    et = as.numeric(weight_observed_SSD)
  ) %>%
  filter(
    g1 %in% tip_y$label,
    g2 %in% tip_y$label,
    g1 != g2,
    is.finite(et),
    et > 0
  ) %>%
  left_join(pop_tip %>% select(label, col = population_color), by = c("g1" = "label")) %>%
  left_join(tip_y %>% rename(y1 = y), by = c("g1" = "label")) %>%
  left_join(tip_y %>% rename(y2 = y), by = c("g2" = "label")) %>%
  mutate(
    col = ifelse(is.na(col) | col == "", "#888888", col),
    half = abs(y1 - y2) / 2,
    ym = (y1 + y2) / 2,
    lw = 0.25 + 2.2 * sqrt(et / max(et))
  )
# Right-column legend: journal-style relative width key (not raw SSD numbers).
# Three exemplar strokes (Low / Med / High); line width in the plot is ∝ √SSD.
flow_lw_leg <- data.frame(
  lab = c("Low", "Med", "High"),
  lw = c(0.35, 0.95, 1.75),
  y = flow_leg_y0 - (0:2) * 3.2,
  x0 = x_dtl0,
  x1 = x_dtl0 + 0.036,
  stringsAsFactors = FALSE
)
x_flow_title <- x_dtl0
if (nrow(flow_pair) == 0) {
  flow_arc_paths <- data.frame(
    arc_id = integer(), col = character(), lw = numeric(), et = numeric(),
    x = numeric(), y = numeric(), stringsAsFactors = FALSE
  )
} else {
  max_half <- max(flow_pair$half, na.rm = TRUE)
  if (!is.finite(max_half) || max_half <= 0) max_half <- 1
  flow_arc_paths <- do.call(rbind, lapply(seq_len(nrow(flow_pair)), function(i) {
    r <- flow_pair[i, ]
    th <- seq(-pi / 2, pi / 2, length.out = 42)
    rad_x <- as.numeric(r$half) / max_half * arc_width
    data.frame(
      arc_id = i,
      col = as.character(r$col),
      lw = as.numeric(r$lw),
      et = as.numeric(r$et),
      x = arc_x0 + rad_x * cos(th),
      y = as.numeric(r$ym) + as.numeric(r$half) * sin(th),
      stringsAsFactors = FALSE
    )
  }))
}

# Habitat → AleRax arcs → Pop → Recent (PopCOGenT) arcs.
p_tree <- p_tree +
  geom_point(
    data = cell_lab, aes(x = x, y = y, fill = env_class),
    inherit.aes = FALSE, shape = 22, size = hab_size_mm,
    color = "white", stroke = 0.12
  ) +
  new_scale_colour() +
  geom_path(
    data = alx_arc_paths,
    aes(x = x, y = y, group = arc_id, colour = col, linewidth = lw),
    inherit.aes = FALSE, alpha = 0.55, lineend = "round", show.legend = FALSE
  ) +
  scale_colour_identity(guide = "none") +
  scale_linewidth_identity(guide = "none") +
  new_scale_fill() +
  geom_rect(
    data = pop_lab,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = population_color),
    inherit.aes = FALSE, color = "white", linewidth = 0.12
  ) +
  scale_fill_identity(guide = "none") +
  new_scale_colour() +
  geom_path(
    data = flow_arc_paths,
    aes(x = x, y = y, group = arc_id, colour = col, linewidth = lw),
    inherit.aes = FALSE, alpha = 0.78, lineend = "round", show.legend = FALSE
  ) +
  scale_colour_identity(guide = "none") +
  scale_linewidth_identity(guide = "none")

p_tree <- p_tree +
  geom_rect(
    data = genus_bar,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    inherit.aes = FALSE, fill = genus_bar$col, alpha = 0.10, color = NA
  ) +
  geom_segment(
    data = tip_guide,
    aes(x = x, xend = xend, y = y, yend = yend),
    inherit.aes = FALSE, colour = "#A8A8A8", linewidth = 0.22,
    linetype = "dashed", lineend = "butt"
  ) +
  geom_text(
    data = data.frame(
      x = c(x_hab_mid, x_pop_mid),
      y = -1.25,
      lab = c("Habitat", "Pop"),
      stringsAsFactors = FALSE
    ),
    aes(x = x, y = y, label = lab),
    inherit.aes = FALSE,
    # 45°; tail at column bottom, body extends down-left.
    angle = 45, hjust = 1, vjust = 0.5,
    size = 2.05, color = "#333333", family = "Helvetica"
  ) +
  geom_text(
    data = data.frame(
      x = c(alx_x0 + 0.5 * alx_width, arc_x0 + 0.5 * arc_width),
      y = -1.25,
      lab = c("AleRax gene flow", "Recent gene flow"),
      stringsAsFactors = FALSE
    ),
    aes(x = x, y = y, label = lab),
    inherit.aes = FALSE,
    # Horizontal under AleRax / Recent columns.
    angle = 0, hjust = 0.5, vjust = 1,
    size = 2.05, color = "#333333", family = "Helvetica"
  ) +
  geom_segment(
    data = genus_bar, aes(x = x0, xend = x0, y = ymin, yend = ymax),
    inherit.aes = FALSE, linewidth = 2.0, color = genus_bar$col, lineend = "butt"
  ) +
  geom_text(
    data = genus_bar, aes(x = x1, y = ymid, label = gtdb_genus),
    inherit.aes = FALSE, hjust = 1, vjust = 0.5,
    size = 2.90, fontface = "bold.italic", color = genus_bar$col, family = "Helvetica"
  ) +
  new_scale_fill() +
  geom_segment(
    data = key, aes(x = x, y = y, xend = xmin + bar_w / 2, yend = ymin),
    inherit.aes = FALSE, color = "#888888", linewidth = 0.22
  ) +
  geom_rect(
    data = segs, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = event),
    inherit.aes = FALSE, color = "white", linewidth = 0.1
  ) +
  scale_fill_manual(
    values = tdl_pal, name = "Crown DTL",
    breaks = c("T", "D", "L"),
    labels = c("T", "D", "L"),
    guide = "none"
  ) +
  geom_text(
    data = seg_lab, aes(x = xmid, y = ymid, label = sprintf("%.0f", n)),
    inherit.aes = FALSE, size = 1.1, color = "white"
  ) +
  geom_text(
    data = key, aes(x = xmin, y = ymax + 0.45, label = pretty),
    inherit.aes = FALSE, size = 1.55, fontface = "italic", color = "#444444", hjust = 0
  ) +
  geom_text(
    data = key, aes(x = xmin, y = ymin - 0.35, label = tag),
    inherit.aes = FALSE, size = 1.25, color = "#333333", hjust = 0, family = "Helvetica"
  ) +
  layer(
    data = anc_df,
    mapping = aes(x = x, y = y, p = cold, size = pp_bin),
    geom = GeomPpPie,
    stat = "identity",
    position = "identity",
    inherit.aes = FALSE,
    show.legend = FALSE
  ) +
  scale_size_manual(
    values = c("<70%" = 1.6, "70-90%" = 2.3, ">90%" = 3.1),
    guide = "none"
  ) +
  geom_treescale(
    x = 0, y = 0, width = scale_bar_true, offset = -1.6,
    fontsize = 2.6, linesize = 0.45, color = "grey20"
  ) +
  # Far-right legends: Crown DTL, Tip habitat, Recent gene flow (SSD)
  geom_text(
    data = data.frame(x = x_dtl_title, y = dtl_leg_y0 + 3.2, lab = "Crown DTL"),
    aes(x = x, y = y, label = lab),
    inherit.aes = FALSE, hjust = 0, vjust = 0,
    size = 2.4, fontface = "bold", color = "#222222", family = "Helvetica"
  ) +
  geom_rect(
    data = dtl_leg,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    inherit.aes = FALSE, fill = dtl_leg$fill, color = NA
  ) +
  geom_text(
    data = dtl_leg,
    aes(x = x_lab, y = y_lab, label = lab),
    inherit.aes = FALSE, hjust = 0, vjust = 0.5,
    size = 2.3, color = "#222222", family = "Helvetica"
  ) +
  geom_text(
    data = data.frame(x = x_hab_title, y = hab_leg_y0 + 3.2, lab = "Tip habitat"),
    aes(x = x, y = y, label = lab),
    inherit.aes = FALSE, hjust = 0, vjust = 0,
    size = 2.4, fontface = "bold", color = "#222222", family = "Helvetica"
  ) +
  geom_rect(
    data = hab_leg,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    inherit.aes = FALSE, fill = hab_leg$fill, color = NA
  ) +
  geom_text(
    data = hab_leg,
    aes(x = x_lab, y = y_lab, label = lab),
    inherit.aes = FALSE, hjust = 0, vjust = 0.5,
    size = 2.3, color = "#222222", family = "Helvetica"
  ) +
  geom_text(
    data = data.frame(x = x_flow_title, y = flow_leg_y0 + 3.2, lab = "Recent gene flow"),
    aes(x = x, y = y, label = lab),
    inherit.aes = FALSE, hjust = 0, vjust = 0,
    size = 2.25, fontface = "bold", color = "#222222", family = "Helvetica"
  ) +
  geom_text(
    data = flow_lw_leg,
    aes(x = x1 + 0.006, y = y, label = lab),
    inherit.aes = FALSE, hjust = 0, vjust = 0.5,
    size = 2.05, color = "#333333", family = "Helvetica"
  ) +
  geom_text(
    data = data.frame(x = x_genus_title, y = genus_leg_y0 + 3.2, lab = "Genus"),
    aes(x = x, y = y, label = lab),
    inherit.aes = FALSE, hjust = 0, vjust = 0,
    size = 2.25, fontface = "bold", color = "#222222", family = "Helvetica"
  ) +
  geom_rect(
    data = genus_leg,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    inherit.aes = FALSE, fill = genus_leg$fill, color = NA
  ) +
  geom_text(
    data = genus_leg,
    aes(x = x_lab, y = y_lab, label = lab),
    inherit.aes = FALSE, hjust = 0, vjust = 0.5,
    size = 1.95, fontface = "italic", color = "#222222", family = "Helvetica"
  ) +
  geom_text(
    data = data.frame(x = x_pop_title, y = pop_leg_y0 + 3.0, lab = "Pop"),
    aes(x = x, y = y, label = lab),
    inherit.aes = FALSE, hjust = 0, vjust = 0,
    size = 2.25, fontface = "bold", color = "#222222", family = "Helvetica"
  ) +
  geom_rect(
    data = pop_leg,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    inherit.aes = FALSE, fill = pop_leg$fill, color = "#B0B0B0", linewidth = 0.15
  ) +
  geom_text(
    data = pop_leg,
    aes(x = x_lab, y = y_lab, label = lab),
    inherit.aes = FALSE, hjust = 0, vjust = 0.5,
    size = 1.75, color = "#222222", family = "Helvetica"
  ) +
  coord_cartesian(xlim = c(x_panel_left, x_panel_right), ylim = c(-5.2, NA), expand = FALSE, clip = "off") +
  labs(title = NULL, subtitle = NULL) +
  theme_tree() +
  theme(
    # Smaller aspect.ratio => wider panel => branches look longer vs tip spacing.
    aspect.ratio = panel_aspect,
    legend.position = "none",
    plot.title = element_text(face = "bold", size = 10, hjust = 0),
    # Extra left margin so genus names are not clipped at the page edge.
    plot.margin = margin(6, 28, 4, 22)
  )

# Linewidth key drawn outside aes so it does not clash with arc scale_linewidth_identity.
for (i in seq_len(nrow(flow_lw_leg))) {
  r <- flow_lw_leg[i, ]
  p_tree <- p_tree +
    geom_segment(
      data = r,
      aes(x = x0, xend = x1, y = y, yend = y),
      inherit.aes = FALSE, colour = "#9A9A9A",
      linewidth = r$lw, lineend = "round"
    )
}


# ---- Right: spider / ball-ball network (NMDS-style hubs + HGT spokes) ----
# Visual language from ecology NMDS spider plots (centroid + members + segments),
# but coordinates are a designed layout so edges can encode cross-habitat E[T].
flows <- read.delim(flow_path, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE) %>%
  mutate(
    direction = paste0(donor_habitat, " → ", recipient_habitat),
    d_short = unname(short_g[donor_genus_scope]),
    r_short = unname(short_g[recipient_genus_scope]),
    full_lab = paste0(donor_genus_scope, " → ", recipient_genus_scope)
  ) %>%
  filter(direction %in% names(flow_pal), expected_transfers >= 20) %>%
  arrange(desc(expected_transfers)) %>%
  mutate(direction = factor(direction, levels = names(flow_pal)))

# Soft pastel node fills (full genus names on hubs / legend)
node_fill <- c(
  Cognaticolwellia = "#E8B07A",
  Colwellia_A = "#C9A0B8",
  Pseudocolwellia = "#B7B0D8",
  Colwellia = "#8FBFB0"
)
hab_lab <- c(cold = "cold", temperate = "temperate")

# ---- Clean redesign: Cold | Temperate columns (no heptagon centre tangle) ----
# Keep genome balls; drop within-disk spaghetti; hub arcs only for between-genus × cross-habitat.
d_min <- 0.10
ball_pad <- 0.055
x_cold <- 0.0
x_temp <- 2.70  # closer to cold → smaller Cold|Temperate gutter
col_gap <- 0.28  # extra vertical room for 3-line side labels

hubs <- ann %>%
  filter(gtdb_genus %in% order_g, env_class %in% c("cold", "temperate")) %>%
  mutate(
    g = gtdb_genus,
    hub = paste(g, env_class, sep = " · "),
    g_ord = match(g, order_g)
  ) %>%
  group_by(hub, g, env_class, g_ord) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(
    r_mem = pmax(0.11, d_min / (2 * sin(pi / pmax(n, 2L)))),
    r = r_mem + ball_pad,
    x = ifelse(env_class == "cold", x_cold, x_temp)
  )

# Stack hubs top→bottom within each column, spacing by radius
stack_col <- function(df) {
  df <- df %>% arrange(g_ord)
  y_top <- 0
  ys <- numeric(nrow(df))
  for (i in seq_len(nrow(df))) {
    if (i == 1) {
      ys[i] <- -df$r[i]
    } else {
      ys[i] <- ys[i - 1] - df$r[i - 1] - col_gap - df$r[i]
    }
  }
  # shift so column is centred around 0
  df$y <- ys - mean(range(c(ys - df$r, ys + df$r)))
  df
}

hubs <- bind_rows(
  stack_col(hubs %>% filter(env_class == "cold")),
  stack_col(hubs %>% filter(env_class == "temperate"))
) %>%
  mutate(
    xlab = ifelse(env_class == "cold", x - r - 0.16, x + r + 0.16),
    ylab = y,
    hjust_lab = ifelse(env_class == "cold", 1, 0)
  )

# Genomes on non-overlapping rings
members <- ann %>%
  filter(gtdb_genus %in% order_g, env_class %in% c("cold", "temperate")) %>%
  mutate(
    g = gtdb_genus,
    hub = paste(g, env_class, sep = " · ")
  ) %>%
  left_join(hubs %>% select(hub, x0 = x, y0 = y, n, r_mem), by = "hub") %>%
  group_by(hub) %>%
  mutate(
    i = row_number(),
    n_h = n(),
    mem_ang = -pi / 2 + 2 * pi * (i - 0.5) / n_h,
    x = x0 + r_mem * cos(mem_ang),
    y = y0 + r_mem * sin(mem_ang)
  ) %>%
  ungroup()

# Between-genus × cross-habitat aggregates (narrative-consistent)
all_raw <- read.delim(all_edge_path, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE) %>%
  mutate(
    donor = norm_id(donor),
    recipient = norm_id(recipient),
    direction = paste0(donor_habitat, " → ", recipient_habitat)
  )

# Within-disk gene flow: same genus × same habitat, tip–tip
tip_xy <- members %>% transmute(node = label, x, y)
within_xy <- all_raw %>%
  filter(
    donor_genus_scope == recipient_genus_scope,
    donor_habitat == recipient_habitat,
    donor_genus_scope %in% order_g,
    donor_habitat %in% c("cold", "temperate"),
    donor %in% tip_xy$node,
    recipient %in% tip_xy$node,
    donor != recipient
  ) %>%
  inner_join(tip_xy %>% select(node, x, y), by = c("donor" = "node")) %>%
  inner_join(tip_xy %>% select(node, xend = x, yend = y), by = c("recipient" = "node")) %>%
  mutate(hub = paste(donor_genus_scope, donor_habitat, sep = " · "))

n_within <- nrow(within_xy)

# 圈内 = within-hub tip–tip; 圈外 = between-genus × cross-habitat touching this hub
et_in <- within_xy %>%
  group_by(hub) %>%
  summarise(et_in = sum(expected_transfers), .groups = "drop")

between_raw <- all_raw %>%
  filter(
    direction %in% names(flow_pal),
    donor_genus_scope %in% order_g,
    recipient_genus_scope %in% order_g,
    donor_genus_scope != recipient_genus_scope,
    donor_habitat %in% c("cold", "temperate"),
    recipient_habitat %in% c("cold", "temperate")
  ) %>%
  mutate(
    d_hub = paste(donor_genus_scope, donor_habitat, sep = " · "),
    r_hub = paste(recipient_genus_scope, recipient_habitat, sep = " · ")
  ) %>%
  filter(d_hub %in% hubs$hub, r_hub %in% hubs$hub)

et_out <- bind_rows(
  between_raw %>% transmute(hub = d_hub, expected_transfers),
  between_raw %>% transmute(hub = r_hub, expected_transfers)
) %>%
  group_by(hub) %>%
  summarise(et_out = sum(expected_transfers), .groups = "drop")

# Hub numbers are NOT directional in/out:
#   first  = within-hub tip–tip E[T]
#   second = cross-genus E[T] attached to the hub (both directions summed)
# Same neutral ink for both digits so they cannot be read as arc
# cold→temperate / reverse (blue/pink). Meaning is in the legend only.
col_hub_num <- "#4C5660"
col_slash   <- "#8B929A"

hub_labs <- hubs %>%
  left_join(et_in, by = "hub") %>%
  left_join(et_out, by = "hub") %>%
  mutate(
    et_in = tidyr::replace_na(et_in, 0),
    et_out = tidyr::replace_na(et_out, 0),
    lab_genus = g,
    lab_hab = sprintf("%s (n=%d)", env_class, n),
    lab_flow = sprintf(
      "<span style='color:%s'><b>%.0f</b></span><span style='color:%s'> / </span><span style='color:%s'><b>%.0f</b></span>",
      col_hub_num, et_in, col_slash, col_hub_num, et_out
    ),
    # three well-spaced lines beside each disk (avoid stacking)
    y_genus = y + 0.18,
    y_hab = y,
    y_flow = y - 0.18
  )

between_hub <- between_raw %>%
  group_by(d_hub, r_hub, direction) %>%
  summarise(
    expected_transfers = sum(expected_transfers),
    n_edges = n(),
    .groups = "drop"
  ) %>%
  # keep readable: main highways + light secondary
  filter(expected_transfers >= 20) %>%
  left_join(hubs %>% select(hub, x0 = x, y0 = y, r0 = r), by = c("d_hub" = "hub")) %>%
  left_join(hubs %>% select(hub, x1 = x, y1 = y, r1 = r), by = c("r_hub" = "hub")) %>%
  mutate(
    direction = factor(direction, levels = names(flow_pal)),
    dx = x1 - x0,
    dy = y1 - y0,
    dist = sqrt(dx^2 + dy^2),
    ux = dx / pmax(dist, 1e-6),
    uy = dy / pmax(dist, 1e-6),
    # attach to rim (original style)
    x = x0 + r0 * ux,
    y = y0 + r0 * uy,
    xend = x1 - r1 * ux,
    yend = y1 - r1 * uy,
    # vertical separation for reciprocal pair
    off = ifelse(as.character(direction) == "cold → temperate", 0.05, -0.05),
    y = y + off,
    yend = yend + off,
    d_g = sub(" · .*", "", d_hub),
    r_g = sub(" · .*", "", r_hub),
    d_hab = sub(".* · ", "", d_hub),
    r_hab = sub(".* · ", "", r_hub),
    et_lab = sprintf("%.0f", expected_transfers)
  ) %>%
  arrange(expected_transfers)

n_hub_links <- nrow(between_hub)
top_hub <- between_hub %>% arrange(desc(expected_transfers))
top1 <- top_hub$expected_transfers[1]
top2 <- top_hub$expected_transfers[2]

y_lo <- min(hubs$y - hubs$r) - 0.35
y_hi <- max(hubs$y + hubs$r) + 0.55
# room for “692 / 268” beside disks
x_lo <- min(hubs$xlab) - 1.85
x_hi <- max(hubs$xlab) + 1.85

# Temperate wash trimmed ~10 mm on the outer (right) edge at current B export scale.
# Cold wash matched to the same width (trim from outer / left edge).
temp_wash_trim <- 0.78
temp_xmin <- x_temp - 0.95
temp_xmax <- x_hi - temp_wash_trim
wash_w <- temp_xmax - temp_xmin
cold_xmax <- x_cold + 0.95
cold_xmin <- cold_xmax - wash_w
p_flow <- ggplot() +
  # soft column bands — same width; outer edges trimmed equally
  annotate(
    "rect",
    xmin = cold_xmin, xmax = cold_xmax,
    ymin = y_lo, ymax = y_hi,
    fill = "#E8F1F6", color = NA, alpha = 0.7
  ) +
  annotate(
    "rect",
    xmin = temp_xmin, xmax = temp_xmax,
    ymin = y_lo, ymax = y_hi,
    fill = "#F6EAEA", color = NA, alpha = 0.7
  ) +
  annotate("text", x = x_cold, y = y_hi - 0.12, label = "Cold",
           fontface = "bold", size = 4.2, color = "#4A7A96") +
  annotate("text", x = x_temp, y = y_hi - 0.12, label = "Temperate",
           fontface = "bold", size = 4.2, color = "#A06666") +
  # hub disks (original stroke + fill)
  geom_circle(
    data = hubs,
    aes(x0 = x, y0 = y, r = r, fill = g),
    color = "#444444", linewidth = 0.55, alpha = 0.14, show.legend = FALSE
  ) +
  # within-disk tip–tip gene flow (light grey)
  geom_segment(
    data = within_xy,
    aes(x = x, y = y, xend = xend, yend = yend, alpha = expected_transfers),
    color = "#6E6E6E", linewidth = 0.12, lineend = "round", show.legend = FALSE
  ) +
  scale_alpha(range = c(0.03, 0.18), guide = "none") +
  # hub↔hub arcs (original round ends)
  geom_curve(
    data = between_hub %>% filter(direction == "cold → temperate"),
    aes(x = x, y = y, xend = xend, yend = yend, linewidth = expected_transfers),
    color = unname(flow_pal[["cold → temperate"]]),
    curvature = 0.18, alpha = 0.82, lineend = "round"
  ) +
  geom_curve(
    data = between_hub %>% filter(direction == "temperate → cold"),
    aes(x = x, y = y, xend = xend, yend = yend, linewidth = expected_transfers),
    color = unname(flow_pal[["temperate → cold"]]),
    curvature = -0.18, alpha = 0.82, lineend = "round"
  ) +
  scale_linewidth(range = c(0.45, 5.0), guide = "none") +
  geom_point(
    data = members,
    aes(x = x, y = y, fill = g),
    shape = 21, color = "grey30", stroke = 0.18, size = 3.6, alpha = 0.95, show.legend = TRUE
  ) +
  scale_fill_manual(values = node_fill, name = "Genus") +
  # side labels: Genus / habitat (n=) / coloured in·out totals
  geom_text(
    data = hub_labs,
    aes(x = xlab, y = y_genus, label = lab_genus, hjust = hjust_lab),
    size = 3.05, fontface = "italic", colour = "#222222"
  ) +
  geom_text(
    data = hub_labs,
    aes(x = xlab, y = y_hab, label = lab_hab, hjust = hjust_lab),
    size = 2.85, fontface = "plain", colour = "#333333"
  ) +
  geom_richtext(
    data = hub_labs,
    aes(x = xlab, y = y_flow, label = lab_flow, hjust = hjust_lab),
    size = 2.65, fill = NA, label.color = NA,
    label.padding = unit(0.05, "lines")
  ) +
  coord_fixed(xlim = c(x_lo, x_hi), ylim = c(y_lo, y_hi), clip = "off") +
  labs(title = NULL, subtitle = NULL) +
  theme_void(base_size = 11) +
  theme(
    legend.position = "none",
    plot.margin = margin(0, 4, 2, 10),
    plot.background = element_rect(fill = NA, color = NA),
    panel.background = element_rect(fill = NA, color = NA)
  )

# Right-hand legend column for panel b: Genus + Arc colour.
b_leg_genus <- data.frame(
  lab = names(node_fill),
  fill = unname(node_fill),
  y = 7.55 - (seq_along(node_fill) - 1) * 0.36,
  stringsAsFactors = FALSE
)
b_leg_arc <- data.frame(
  lab = c("from cold", "from temperate"),
  col = unname(flow_pal),
  y = c(5.43, 5.03),
  stringsAsFactors = FALSE
)
p_b_leg <- ggplot() +
  annotate("text", x = 0.05, y = 8.15, label = "Genus",
           hjust = 0, vjust = 0, fontface = "bold", size = 3.3, colour = "#222222") +
  geom_point(
    data = b_leg_genus, aes(x = 0.22, y = y),
    shape = 21, size = 3.4, stroke = 0.35, colour = "grey30", fill = b_leg_genus$fill
  ) +
  geom_text(
    data = b_leg_genus, aes(x = 0.42, y = y, label = lab),
    hjust = 0, vjust = 0.5, size = 2.85, fontface = "italic", colour = "#222222"
  ) +
  annotate("text", x = 0.05, y = 5.83, label = "Arc colour",
           hjust = 0, vjust = 0, fontface = "bold", size = 3.3, colour = "#222222") +
  geom_segment(
    data = b_leg_arc,
    aes(x = 0.08, xend = 0.38, y = y, yend = y),
    colour = b_leg_arc$col, linewidth = 2.4, lineend = "round"
  ) +
  geom_text(
    data = b_leg_arc, aes(x = 0.48, y = y, label = lab),
    hjust = 0, vjust = 0.5, size = 2.7, colour = "#222222"
  ) +
  coord_cartesian(xlim = c(0, 3.8), ylim = c(-2.5, 8.6), expand = FALSE, clip = "off") +
  theme_void() +
  theme(
    plot.margin = margin(0, 8, 8, 4),
    plot.background = element_rect(fill = NA, color = NA),
    panel.background = element_rect(fill = NA, color = NA)
  )

# Vertical grouped bars — cool academic palette (slate / teal / coral)
theme_tsv <- file.path(inp, "hgt_theme_same_vs_cross_habitat.tsv")
theme_keep <- c(
  "membrane_transport", "nitrogen_metabolism", "cold_stress_CSP",
  "peptidoglycan_MurNAc", "secondary_metabolism"
)
theme_lab <- c(
  membrane_transport = "Membrane\ntransport",
  nitrogen_metabolism = "Nitrogen\nmetabolism",
  cold_stress_CSP = "Cold-shock\n/ CSP",
  peptidoglycan_MurNAc = "MurNAc\nrecycling",
  secondary_metabolism = "Secondary\nmetabolism"
)
theme_long <- read.delim(theme_tsv, sep = "\t", stringsAsFactors = FALSE) %>%
  filter(theme %in% theme_keep) %>%
  mutate(theme = factor(theme, levels = theme_keep)) %>%
  pivot_longer(
    cols = c(expected_same_habitat, expected_cross_habitat, expected_A_cold_to_Col_temp),
    names_to = "series", values_to = "expected"
  ) %>%
  mutate(
    series = recode(
      series,
      expected_same_habitat = "Same habitat",
      expected_cross_habitat = "Cross habitat",
      expected_A_cold_to_Col_temp = "Col._A (c)->Col. (t)"
    ),
    series = factor(
      series,
      levels = c("Same habitat", "Cross habitat", "Col._A (c)->Col. (t)")
    ),
    theme_lab = factor(
      unname(theme_lab[as.character(theme)]),
      levels = unname(theme_lab[theme_keep])
    )
  )

theme_pal_ser <- c(
  "Same habitat" = "#8E9AAF",
  "Cross habitat" = "#2A9D8F",
  "Col._A (c)->Col. (t)" = "#E76F51"
)

p_theme_bars <- ggplot(theme_long, aes(x = theme_lab, y = expected, fill = series)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.72, color = "white", linewidth = 0.25) +
  scale_fill_manual(values = theme_pal_ser, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(
    title = "Cross-habitat themes: transport-rich, not N-storage / CSP",
    subtitle = "Named AleRax themes (edges >= 0.5). Membrane leads; nitrogen & CSP stay low on Col._A(c)->Col.(t).",
    x = NULL, y = "Expected transfers"
  ) +
  theme_minimal(base_size = 9) +
  theme(
    legend.position = "bottom",
    legend.text = element_text(size = 7.6),
    legend.key.size = unit(0.35, "cm"),
    plot.title = element_text(face = "bold", size = 10, hjust = 0, colour = "#1D3557"),
    plot.subtitle = element_text(size = 7.2, colour = "#5C6770"),
    axis.text.x = element_text(size = 7.4, lineheight = 0.95, colour = "#1D3557"),
    axis.text.y = element_text(size = 7.5, colour = "#333333"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_line(color = "#E8EEF2", linewidth = 0.4),
    plot.margin = margin(4, 12, 2, 10),
    plot.background = element_rect(fill = "white", color = NA)
  )

# Network left, legend column right; theme bars below (A4 page B).
p_b_net_leg <- (p_flow | p_b_leg) + plot_layout(widths = c(4.6, 1.0))
p_flow <- p_b_net_leg / p_theme_bars + plot_layout(heights = c(3.55, 1.15))

# ---- Export: two A4 pages (A = tree, B = enlarged heptagon network) ----
stem <- "Fig6_envclass_66_47"
a4_w <- 8.27
a4_h <- 11.69

p_A <- p_tree +
  labs(title = NULL, subtitle = NULL) +
  theme(
    plot.title = element_blank(),
    plot.subtitle = element_blank(),
    plot.margin = margin(6, 30, 8, 22)
  )

p_B <- p_flow +
  plot_annotation(
    title = "B  Cross- and within-hub gene flow + theme bars",
    subtitle = "Network = who exchanges; bars = what functions move (transport-rich, not N-storage / CSP).",
    theme = theme(
      plot.title = element_text(face = "bold", size = 14, hjust = 0),
      plot.subtitle = element_text(size = 8.2, colour = "#1D3557", hjust = 0)
    )
  )
# Composite uses network + right legend column only (no theme bars).
# Transparent bg so AB composite does not cover panel a with a white slab.
p_B_composite <- p_b_net_leg +
  plot_annotation(
    theme = theme(
      plot.background = element_rect(fill = NA, color = NA),
      panel.background = element_rect(fill = NA, color = NA)
    )
  )

pdf_A <- file.path(fig_dir, paste0(stem, "_A_A4.pdf"))
pdf_B <- file.path(fig_dir, paste0(stem, "_B_A4.pdf"))
pdf_B_net <- file.path(fig_dir, paste0(stem, "_B_netleg.pdf"))
png_A <- file.path(fig_dir, paste0(stem, "_A_A4.png"))
png_B <- file.path(fig_dir, paste0(stem, "_B_A4.png"))
pdf_2p <- file.path(fig_dir, paste0(stem, "_A4_2pages.pdf"))

ggsave(pdf_A, p_A, width = a4_w, height = a4_h, limitsize = FALSE, device = grDevices::pdf)
ggsave(png_A, p_A, width = a4_w, height = a4_h, dpi = 300, limitsize = FALSE, device = grDevices::png)
ggsave(pdf_B, p_B, width = a4_w, height = a4_h, limitsize = FALSE, device = grDevices::pdf)
ggsave(png_B, p_B, width = a4_w, height = a4_h, dpi = 300, limitsize = FALSE, device = grDevices::png)
# Landscape-ish network + right legend for AB composite (no theme bars).
ggsave(
  pdf_B_net, p_B_composite, width = 10.5, height = 6.2,
  limitsize = FALSE, device = grDevices::pdf, bg = "transparent"
)

# Two-page A4 PDF (page1=A, page2=B)
grDevices::pdf(pdf_2p, width = a4_w, height = a4_h, useDingbats = FALSE)
print(p_A)
print(p_B)
grDevices::dev.off()

# outputs stay in fig_dir

# Keep a wide side-by-side preview as well
right <- plot_spacer() / p_flow / plot_spacer() + plot_layout(heights = c(0.05, 1, 0.08))
final <- p_tree | right
final <- final + plot_layout(widths = c(1.1, 1)) +
  plot_annotation(
    title = "PastML habitat tree with gene-flow heptagon (preview)",
    subtitle = "Official layout: separate A4 PDFs (*_A_A4.pdf / *_B_A4.pdf).",
    theme = theme(
      plot.title = element_text(face = "bold", size = 11),
      plot.subtitle = element_text(size = 8, colour = "#555555")
    )
  )
pdf_path <- file.path(fig_dir, paste0(stem, ".pdf"))
png_path <- file.path(fig_dir, paste0(stem, ".png"))
ggsave(pdf_path, final, width = 14.5, height = max(10, h_tree * 0.85), limitsize = FALSE, device = grDevices::pdf)
ggsave(png_path, final, width = 14.5, height = max(10, h_tree * 0.85), dpi = 280, limitsize = FALSE, device = grDevices::png)
# side-by-side preview stays in fig_dir

# Interactive HTML: hoverable aggregated hub arcs
html_path <- file.path(fig_dir, "Fig_PastML_cross_habitat_HGT_edges_interactive.html")
tryCatch({
  if (requireNamespace("plotly", quietly = TRUE) && requireNamespace("htmlwidgets", quietly = TRUE)) {
    eg <- between_hub %>%
      mutate(
        mid_x = (x + xend) / 2,
        mid_y = (y + yend) / 2,
        hover = sprintf(
          "%s → %s<br>%s<br>E[T]=%.1f (%d edges)",
          d_hub, r_hub, direction, expected_transfers, n_edges
        ),
        lw = 1 + 6 * expected_transfers / max(expected_transfers)
      )
    p_ly <- plotly::plot_ly()
    for (dir_lab in names(flow_pal)) {
      dsub <- eg %>% filter(as.character(direction) == dir_lab)
      if (!nrow(dsub)) next
      xs <- as.numeric(rbind(dsub$x, dsub$xend, NA))
      ys <- as.numeric(rbind(dsub$y, dsub$yend, NA))
      p_ly <- plotly::add_paths(
        p_ly, x = xs, y = ys,
        line = list(color = flow_pal[[dir_lab]], width = 2.2),
        opacity = 0.65, name = dir_lab, hoverinfo = "skip"
      )
    }
    p_ly <- plotly::add_markers(
      p_ly, data = eg, x = ~mid_x, y = ~mid_y, text = ~hover, hoverinfo = "text",
      marker = list(size = 8, opacity = 0.02, color = "black"),
      name = "hub arcs", showlegend = FALSE
    )
    p_ly <- plotly::add_markers(
      p_ly, data = members, x = ~x, y = ~y, color = ~g, colors = node_fill,
      text = ~paste0(label, "<br>", g, " · ", env_class), hoverinfo = "text",
      marker = list(size = 8, line = list(width = 0.3, color = "#444")),
      name = "genomes"
    )
    p_ly <- plotly::layout(
      p_ly,
      title = list(text = sprintf("Aggregated hub↔hub HGT (%d arcs)", n_hub_links), font = list(size = 14)),
      xaxis = list(visible = FALSE), yaxis = list(visible = FALSE, scaleanchor = "x"),
      plot_bgcolor = "white", paper_bgcolor = "white"
    )
    htmlwidgets::saveWidget(p_ly, html_path, selfcontained = FALSE)
    message("Wrote ", html_path)
    message("wrote interactive ", basename(html_path))
  }
}, error = function(e) message("interactive HTML skipped: ", conditionMessage(e)))

writeLines(c(
  "图　PastML 树 + 基因流七边形（A/B 分页 A4）。",
  "正式输出：*_A_A4.pdf（树）、*_B_A4.pdf（放大七边形）、*_A4_2pages.pdf（两页合订）。",
  "A：生境树 + 属色条 + 冠群/骨干节点 T/D/L。",
  "B：左冷 / 右温双栏布局（避免七边形中心交叉）。",
  "   大圆=属×生境；小球=基因组（等距不重叠）。",
  "   圆内灰线=同属同生境 tip–tip 基因流；彩色弧=跨属×跨生境汇总（线宽∝E[T]；停在圆边）。",
  sprintf("   圆内 tip–tip %d 条；跨属枢纽弧 %d 条；最强 ≈ %.0f / %.0f。", n_within, n_hub_links, top1, top2)
), file.path(fig_dir, paste0(stem, "_caption_CN.txt")))

message("wrote A4 panels: ", basename(pdf_A), " / ", basename(pdf_B), " / ", basename(pdf_2p))
message(sprintf("within tip-tip %d; hub arcs %d; top %.0f / %.0f", n_within, n_hub_links, top1, top2))
print(between_hub %>% arrange(desc(expected_transfers)) %>% select(d_hub, r_hub, direction, expected_transfers, n_edges) %>% head(10))
print(hubs %>% select(hub, n, r_mem, r, x, y))
