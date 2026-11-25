# From BatadaLab/scID 2.2 by Katerina Boufea and Nizar N. Batada.
# GPL-3.0. See NOTICE.md for the source and modification details.
# Modified 2026-11-25 to retain the precomputed-weight scoring path.
scid_multiclass <- function(target_gem, markers, weights) {
  markers$gene <- toupper(markers$gene)
  # Target
  rownames(target_gem) <- make.names(toupper(rownames(target_gem)), unique=TRUE)
  # Remove genes that are zero across all cells
  target_gem <- target_gem[which(rowSums(target_gem) != 0), ]

  markers <- markers[which(markers$gene %in% rownames(target_gem)), ]
  celltypes <- unique(markers$cluster)

  target_gem_norm <- t(apply(target_gem[unique(markers$gene), ], 1, function(x) normalize_gene(x)))
  target_gem_norm <- target_gem_norm[complete.cases(target_gem_norm), ]

  message("Stage 3.1-2: Calculate scores and find matching cells")
  
  scores <- data.frame(matrix(NA, length(celltypes), ncol(target_gem)), row.names = celltypes)
  colnames(scores) <- colnames(target_gem)
  
  full_scores <- data.frame(matrix(NA, length(celltypes), ncol(target_gem)), row.names = celltypes)
  colnames(full_scores) <- colnames(target_gem)
  
  for (i in 1:length(celltypes)) {
    celltype <- as.character(celltypes[i])
    signature <- intersect(names(weights[[celltype]]), rownames(target_gem_norm))
    weighted_gem <- weights[[celltype]][signature] * target_gem_norm[signature, ,drop=FALSE]
    # Check if whole weighted gem is 0 (when all gene weighst are zero)
    if (all(weighted_gem == 0)) {
      full_scores[as.character(celltype), ] <- rep(0, ncol(full_scores))
    } else {
      score <- colSums(weighted_gem)/sqrt(sum(weights[[celltype]]^2))
      matches <- final_populations(score) 
      scores[as.character(celltype), matches] <- scale(score[matches])
      full_scores[as.character(celltype), ] <- score
    }
    if (i==length(celltypes)) cat("Done!")
  }
  
  # Resolve multiclass assignments
  message ("Stage 3.3: Resolve multiclass assignments")
  labels <- apply(scores, 2, function(x) {ifelse(all(is.na(x)), "unassigned", rownames(scores)[which(x == max(x, na.rm = T))])})

  # return result
  list(markers=markers, estimated_weights=weights, labels=labels, scores=full_scores)

}
