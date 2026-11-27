#!/usr/bin/env Rscript
# Sea-ice versus non-sea-ice tests for the cyanophycin pair.
# Formal tests: Cognaticolwellia and Colwellia only.
# Unresolved cold genomes are excluded from the formal contrast.

suppressPackageStartupMessages({
  library(ape)
  library(phylolm)
})

root <- "/Users/hujiayu/Desktop/cursor/12_case_Colwellia"
out <- file.path(root, "Colwellia_8/写作数据包_65cold_48temperate/04_来源细分_海冰与深海")
meta <- read.delim(file.path(out, "source_detail.tsv"), stringsAsFactors = FALSE)
tree <- read.tree(file.path(root, "reconciliation/06_methods_and_QC/species_tree_113_labeled.nwk"))
ani_raw <- read.delim(
  file.path(root, "docs/投稿建议结果/ani_result.txt"),
  header = FALSE, stringsAsFactors = FALSE,
  col.names = c("query", "ref", "ani", "mapped", "total")
)
formal <- c("Cognaticolwellia", "Colwellia")
detail_levels <- c("sea_ice", "deep_sea", "polar_surface", "cold_sediment", "other_cold", "temperate")

write_tsv <- function(df, name) {
  write.table(df, file.path(out, name), sep = "\t", quote = FALSE, row.names = FALSE)
}

wilson <- function(k, n) {
  if (n == 0) return(c(prevalence = NA_real_, low = NA_real_, high = NA_real_))
  z <- 1.96
  p <- k / n
  den <- 1 + z^2 / n
  center <- (p + z^2 / (2 * n)) / den
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / den
  c(prevalence = p, low = max(0, center - half), high = min(1, center + half))
}

sample_or <- function(a, n1, c, n0) {
  b <- n1 - a
  d <- n0 - c
  if (b == 0 || c == 0) return(Inf)
  if (a == 0 || d == 0) return(0)
  (a / b) / (c / d)
}

fisher_row <- function(a, n1, c, n0) {
  tab <- matrix(c(a, c, n1 - a, n0 - c), nrow = 2)
  ft <- fisher.test(tab)
  data.frame(
    sea_pos = a, sea_n = n1, non_pos = c, non_n = n0,
    sample_or = sample_or(a, n1, c, n0),
    fisher_or = unname(ft$estimate),
    or_low = unname(ft$conf.int[1]),
    or_high = unname(ft$conf.int[2]),
    fisher_p = ft$p.value
  )
}

counts_of <- function(df) {
  sea <- df$sea_ice_contrast == "sea_ice"
  non <- df$sea_ice_contrast == "non_sea_ice"
  list(
    a = sum(df$cyanophycin_pair == 1 & sea),
    n1 = sum(sea),
    c = sum(df$cyanophycin_pair == 1 & non),
    n0 = sum(non)
  )
}

# ---- descriptive prevalence -------------------------------------------------
desc <- list()
for (g in c(formal, "Colwellia_A", "Pseudocolwellia")) {
  sub <- meta[meta$genus == g, ]
  for (detail in detail_levels) {
    ss <- sub[sub$source_detail == detail, ]
    w <- wilson(sum(ss$cyanophycin_pair == 1), nrow(ss))
    desc[[paste(g, detail)]] <- data.frame(
      genus = g, source_detail = detail, n = nrow(ss),
      pair_positive = sum(ss$cyanophycin_pair == 1),
      prevalence = unname(w["prevalence"]),
      wilson_low = unname(w["low"]),
      wilson_high = unname(w["high"]),
      formal_test = "no",
      stringsAsFactors = FALSE
    )
  }
}
write_tsv(do.call(rbind, desc), "prevalence_by_source.tsv")

# ---- formal sea-ice contrast ------------------------------------------------
formal_rows <- list()
for (g in formal) {
  sub <- meta[meta$genus == g & meta$included_in_formal_test == "yes", ]
  ct <- counts_of(sub)
  row <- cbind(
    data.frame(genus = g, coding = "unresolved_excluded", n_excluded_unresolved = sum(meta$genus == g & meta$sea_ice_contrast == "unresolved")),
    fisher_row(ct$a, ct$n1, ct$c, ct$n0)
  )
  # sensitivity: unresolved cold counted as non-sea-ice
  alt <- meta[meta$genus == g, ]
  alt$sea_ice_contrast[alt$sea_ice_contrast == "unresolved"] <- "non_sea_ice"
  ct2 <- counts_of(alt)
  row2 <- cbind(
    data.frame(genus = g, coding = "unresolved_as_non_sea_ice", n_excluded_unresolved = 0),
    fisher_row(ct2$a, ct2$n1, ct2$c, ct2$n0)
  )
  formal_rows[[g]] <- rbind(row, row2)
}
formal_tab <- do.call(rbind, formal_rows)
primary <- formal_tab$coding == "unresolved_excluded"
formal_tab$q_BH_two_genera <- NA_real_
formal_tab$q_BH_two_genera[primary] <- p.adjust(formal_tab$fisher_p[primary], method = "BH")
formal_tab$q_scope <- "BH across the two within-genus sea-ice Fisher tests that exclude unresolved records; not combined with the original cold/temperate tests"
write_tsv(formal_tab, "fisher_seaice.tsv")

# ---- ANI dereplication direction --------------------------------------------
ani_raw$query <- sub("\\.fna$", "", ani_raw$query)
ani_raw$ref <- sub("\\.fna$", "", ani_raw$ref)
ani_raw <- ani_raw[ani_raw$query != ani_raw$ref, ]
ani_raw$af <- ani_raw$mapped / ani_raw$total
key <- paste(ani_raw$query, ani_raw$ref, sep = ">")
rev_key <- paste(ani_raw$ref, ani_raw$query, sep = ">")
ani_raw$ani_rev <- setNames(ani_raw$ani, key)[rev_key]
ani_raw$af_rev <- setNames(ani_raw$af, key)[rev_key]
ani_raw <- ani_raw[ani_raw$query < ani_raw$ref, ]
ani_raw$ani_mean <- (ani_raw$ani + ani_raw$ani_rev) / 2
ani_raw$af_min <- pmin(ani_raw$af, ani_raw$af_rev)

cluster_at <- function(threshold) {
  edges <- ani_raw[ani_raw$ani_mean >= threshold & ani_raw$af_min >= 0.65, ]
  parent <- new.env(parent = emptyenv())
  for (id in meta$tree_tip) parent[[id]] <- id
  find <- function(x) {
    path <- character()
    while (!identical(parent[[x]], x)) {
      path <- c(path, x)
      x <- parent[[x]]
    }
    for (p in path) parent[[p]] <- x
    x
  }
  if (nrow(edges)) {
    for (i in seq_len(nrow(edges))) {
      ra <- find(edges$query[i]); rb <- find(edges$ref[i])
      if (!identical(ra, rb)) parent[[rb]] <- ra
    }
  }
  roots <- vapply(meta$tree_tip, find, character(1))
  cl <- as.integer(factor(roots, levels = unique(roots)))
  names(cl) <- meta$tree_tip
  cl
}

pick_rep <- function(tips) {
  sub <- meta[match(tips, meta$tree_tip), ]
  sub <- sub[order(-as.numeric(sub$completeness), as.numeric(sub$contamination), sub$tree_tip), ]
  sub$tree_tip[1]
}

derep_rows <- list()
for (thr in c(95, 99)) {
  cl <- cluster_at(thr)
  pieces <- split(names(cl), cl)
  reps <- lapply(pieces, function(tips) {
    sub <- meta[match(tips, meta$tree_tip), ]
    statuses <- unique(sub$sea_ice_contrast)
    data.frame(
      representative = pick_rep(tips),
      mixed_contrast = "sea_ice" %in% statuses & "non_sea_ice" %in% statuses,
      stringsAsFactors = FALSE
    )
  })
  rep_df <- do.call(rbind, reps)
  rep_df <- merge(rep_df, meta, by.x = "representative", by.y = "tree_tip")
  for (g in formal) {
    use <- rep_df[rep_df$genus == g, ]
    n_mixed <- sum(use$mixed_contrast)
    for (drop_mixed in c(FALSE, TRUE)) {
      uu <- if (drop_mixed) use[!use$mixed_contrast, ] else use
      uu <- uu[uu$sea_ice_contrast != "unresolved", ]
      ct <- counts_of(uu)
      derep_rows[[paste(thr, g, drop_mixed)]] <- cbind(
        data.frame(
          threshold = thr, genus = g, drop_mixed_contrast = drop_mixed,
          n_representatives_used = nrow(uu), n_mixed_clusters_in_genus = n_mixed
        ),
        fisher_row(ct$a, ct$n1, ct$c, ct$n0)
      )
    }
  }
}
write_tsv(do.call(rbind, derep_rows), "derep_seaice_direction.tsv")

# ---- phylogenetic logistic and clade / project drops ------------------------
fit_phy <- function(df) {
  if (nrow(df) < 8 || length(unique(df$sea_ice)) < 2 || length(unique(df$pair)) < 2) {
    return(data.frame(converged = FALSE, or_sea = NA_real_, or_low = NA_real_, or_high = NA_real_, p_wald = NA_real_, note = "too little variation"))
  }
  rownames(df) <- df$tree_tip
  phy <- keep.tip(tree, df$tree_tip)
  phy$node.label <- NULL
  warns <- character()
  fit <- withCallingHandlers(
    tryCatch(phyloglm(pair ~ sea_ice, data = df, phy = phy, method = "logistic_MPLE", boot = 0), error = function(e) e),
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") }
  )
  if (inherits(fit, "error") || !isTRUE(fit$convergence == 0)) {
    return(data.frame(converged = FALSE, or_sea = NA_real_, or_low = NA_real_, or_high = NA_real_, p_wald = NA_real_,
                       note = if (inherits(fit, "error")) fit$message else "not converged"))
  }
  sm <- summary(fit)$coefficients
  est <- unname(sm["sea_ice", "Estimate"])
  se <- unname(sm["sea_ice", "StdErr"])
  data.frame(
    converged = TRUE,
    or_sea = exp(est),
    or_low = exp(est - 1.96 * se),
    or_high = exp(est + 1.96 * se),
    p_wald = unname(sm["sea_ice", "p.value"]),
    alpha = unname(fit$alpha),
    note = paste(unique(warns), collapse = " | ")
  )
}

prepare <- function(g, drop_tips = character()) {
  sub <- meta[meta$genus == g & meta$included_in_formal_test == "yes", ]
  sub <- sub[!sub$tree_tip %in% drop_tips, ]
  sub$pair <- as.integer(sub$cyanophycin_pair)
  sub$sea_ice <- as.integer(sub$sea_ice_contrast == "sea_ice")
  sub
}

phy_rows <- lapply(formal, function(g) {
  df <- prepare(g)
  cbind(data.frame(genus = g, n = nrow(df), sea_n = sum(df$sea_ice), pair_pos = sum(df$pair)), fit_phy(df))
})
phy_tab <- do.call(rbind, phy_rows)
if (sum(!is.na(phy_tab$p_wald)) == 2) {
  phy_tab$q_BH_two_phyloglm <- p.adjust(phy_tab$p_wald, method = "BH")
  phy_tab$q_scope <- "BH across the two sea-ice phyloglm tests only"
} else {
  phy_tab$q_BH_two_phyloglm <- NA_real_
  phy_tab$q_scope <- "q not computed"
}
write_tsv(phy_tab, "phyloglm_seaice.tsv")

clade_rows <- list()
for (g in formal) {
  df <- prepare(g)
  phy <- keep.tip(tree, df$tree_tip)
  phy$node.label <- NULL
  base <- counts_of(meta[match(df$tree_tip, meta$tree_tip), ])
  for (i in seq_len(Nnode(phy))) {
    node <- Ntip(phy) + i
    dropped <- extract.clade(phy, node)$tip.label
    if (length(dropped) < 4 || length(dropped) > nrow(df) - 4) next
    kept <- df[!df$tree_tip %in% dropped, ]
    sea_dropped <- sum(df$sea_ice[df$tree_tip %in% dropped] == 1)
    pos_dropped <- sum(df$pair[df$tree_tip %in% dropped] == 1)
    if (length(unique(kept$sea_ice)) < 2) {
      clade_rows[[paste(g, i)]] <- data.frame(
        genus = g, clade_size = length(dropped), sea_ice_dropped = sea_dropped,
        pair_positive_dropped = pos_dropped, sea_pos = NA_integer_, sea_n = NA_integer_,
        non_pos = NA_integer_, non_n = NA_integer_, sample_or = NA_real_, direction = "not_estimable"
      )
      next
    }
    ct <- counts_of(meta[match(kept$tree_tip, meta$tree_tip), ])
    orv <- sample_or(ct$a, ct$n1, ct$c, ct$n0)
    clade_rows[[paste(g, i)]] <- data.frame(
      genus = g, clade_size = length(dropped), sea_ice_dropped = sea_dropped,
      pair_positive_dropped = pos_dropped, sea_pos = ct$a, sea_n = ct$n1,
      non_pos = ct$c, non_n = ct$n0, sample_or = orv,
      direction = ifelse(is.na(orv), "not_estimable", ifelse(orv > 1, "sea_ice_higher", ifelse(orv < 1, "reversed", "or_1")))
    )
  }
}
clade_tab <- do.call(rbind, clade_rows)
write_tsv(clade_tab, "leave_one_clade.tsv")

proj_rows <- list()
for (g in formal) {
  sub <- meta[meta$genus == g & meta$included_in_formal_test == "yes", ]
  projects <- unique(sub$bioproject)
  projects <- projects[nzchar(projects)]
  for (proj in projects) {
    n_proj <- sum(sub$bioproject == proj)
    n_sea <- sum(sub$bioproject == proj & sub$sea_ice_contrast == "sea_ice")
    if (n_proj < 2 && n_sea < 1) next
    kept <- sub[sub$bioproject != proj, ]
    if (length(unique(kept$sea_ice_contrast)) < 2) {
      proj_rows[[paste(g, proj)]] <- data.frame(
        genus = g, bioproject = proj, n_removed = n_proj, sea_ice_removed = n_sea,
        sea_pos = NA_integer_, sea_n = NA_integer_, non_pos = NA_integer_, non_n = NA_integer_,
        sample_or = NA_real_, direction = "not_estimable"
      )
      next
    }
    ct <- counts_of(kept)
    orv <- sample_or(ct$a, ct$n1, ct$c, ct$n0)
    proj_rows[[paste(g, proj)]] <- data.frame(
      genus = g, bioproject = proj, n_removed = n_proj, sea_ice_removed = n_sea,
      sea_pos = ct$a, sea_n = ct$n1, non_pos = ct$c, non_n = ct$n0,
      sample_or = orv,
      direction = ifelse(orv > 1, "sea_ice_higher", ifelse(orv < 1, "reversed", "or_1"))
    )
  }
}
write_tsv(do.call(rbind, proj_rows), "leave_one_bioproject.tsv")

cat("\nFORMAL\n"); print(formal_tab)
cat("\nPHYLO\n"); print(phy_tab)
cat("\nDEREP\n"); print(do.call(rbind, derep_rows))
