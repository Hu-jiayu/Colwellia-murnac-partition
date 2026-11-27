#!/usr/bin/env Rscript
# Step 0 (REQUIRED before any downstream analysis):
#   1) reroot on o_* outgroup
#   2) Increase node order (FigTree-compatible flip after ladderize)
# Writes: trees/tree_rerooted.treefile + tables/tip_order.tsv

suppressPackageStartupMessages({
  library(ape)
  library(ggtree)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript scripts/00_reroot_increase.R <raw.treefile> <outdir_project_root>")
}
raw_tree <- args[[1]]
root <- normalizePath(args[[2]])
tree_dir <- file.path(root, "trees")
tab_dir <- file.path(root, "tables")
dir.create(tree_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(tab_dir, showWarnings = FALSE, recursive = TRUE)

norm_id <- function(x) {
  x <- as.character(x)
  x <- sub("^o_", "o_", x) # keep o_
  x
}

reroot_increase <- function(tr) {
  og <- grep("^o_", tr$tip.label, value = TRUE)
  if (length(og) == 0) stop("No outgroup tip starting with o_")
  message("Outgroup: ", paste(og, collapse = ", "))
  if (is.rooted(tr)) tr <- unroot(tr)
  if (length(og) == 1) {
    tr <- root(tr, outgroup = og, resolve.root = TRUE, edgelabel = TRUE)
  } else {
    tr <- root(tr, node = getMRCA(tr, og), resolve.root = TRUE, edgelabel = TRUE)
  }
  # Restore a clear outgroup arm (ape root() often leaves og tip length = 0).
  # Put most of the root-stem length on the outgroup tip (FigTree-like).
  root_n <- Ntip(tr) + 1L
  root_e <- which(tr$edge[, 1] == root_n)
  if (length(root_e) >= 2) {
    stem <- sum(tr$edge.length[root_e], na.rm = TRUE)
    og_tip_i <- match(og, tr$tip.label)
    og_e <- which(tr$edge[, 2] %in% og_tip_i)
    sister <- setdiff(root_e, og_e)
    if (length(og_e) == 1 && length(sister) == 1 && is.finite(stem) && stem > 0) {
      tr$edge.length[og_e] <- stem * 0.90
      tr$edge.length[sister] <- stem * 0.10
      message(sprintf("Outgroup tip branch length set to %.4f (of stem %.4f)",
                      tr$edge.length[og_e], stem))
    } else {
      tr$edge.length[root_e] <- stem / length(root_e)
    }
  }
  tr <- ladderize(tr, right = FALSE)
  # Increase node order: flip children so ggtree tip order matches FigTree
  # IMPORTANT: flip edge.length together with edge rows
  for (p in unique(tr$edge[, 1])) {
    idx <- which(tr$edge[, 1] == p)
    if (length(idx) > 1) {
      tr$edge[idx, ] <- tr$edge[rev(idx), ]
      tr$edge.length[idx] <- tr$edge.length[rev(idx)]
    }
  }
  if (!is.null(tr$node.label)) {
    tr$node.label[tr$node.label %in% c("Root", "NA")] <- ""
  }
  p_tmp <- ggtree(tr)
  td <- p_tmp$data
  tips_y <- td[td$isTip, ]
  tips_y <- tips_y[order(tips_y$y, decreasing = TRUE), ]
  tip_order <- as.character(tips_y$label)
  if (!tail(tip_order, 1) %in% og) {
    rootn <- Ntip(tr) + 1L
    idx <- which(tr$edge[, 1] == rootn)
    if (length(idx) == 2) {
      tr$edge[idx, ] <- tr$edge[rev(idx), ]
      tr$edge.length[idx] <- tr$edge.length[rev(idx)]
      p_tmp <- ggtree(tr)
      td <- p_tmp$data
      tips_y <- td[td$isTip, ]
      tips_y <- tips_y[order(tips_y$y, decreasing = TRUE), ]
      tip_order <- as.character(tips_y$label)
    }
  }
  list(tr = tr, og = og, tip_order = tip_order)
}

tr0 <- read.tree(raw_tree)
tr0$tip.label <- norm_id(tr0$tip.label)
rr <- reroot_increase(tr0)
tr <- rr$tr
tip_order <- rr$tip_order
og <- rr$og
ingroup <- tip_order[!tip_order %in% og]

out_tree <- file.path(tree_dir, "tree_rerooted.treefile")
write.tree(tr, out_tree)

pad <- if (length(ingroup) >= 1000) 4 else 3
ord <- data.frame(
  tip_order_index = seq_along(tip_order),
  tip = tip_order,
  is_outgroup = tip_order %in% og,
  order = ifelse(tip_order %in% og, NA_character_,
                 sprintf(paste0("order%0", pad, "d"), match(tip_order, ingroup))),
  stringsAsFactors = FALSE
)
write.table(ord, file.path(tab_dir, "tip_order.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

message("Wrote ", out_tree)
message("Tips: ", length(tip_order), " (ingroup ", length(ingroup),
        "; outgroup at ", if (tail(tip_order, 1) %in% og) "bottom" else "NOT bottom", ")")
