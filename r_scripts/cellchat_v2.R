#!/usr/bin/env Rscript
# Normalized human-symbol input; CellChat itself handles receptor complexes.
suppressPackageStartupMessages(library(CellChat))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Usage: cellchat_v2.R expr.csv meta.csv out_dir [seed min_cells nboot]")
expr_csv <- args[1]; meta_csv <- args[2]; out_dir <- args[3]
seed <- if (length(args) >= 4) as.integer(args[4]) else 123L
min_cells <- if (length(args) >= 5) as.integer(args[5]) else 10L
nboot <- if (length(args) >= 6) as.integer(args[6]) else 200L
stopifnot(is.finite(seed), min_cells >= 1, nboot >= 1)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(seed)
expr <- as.matrix(read.csv(expr_csv, row.names = 1, check.names = FALSE))
meta <- read.csv(meta_csv, row.names = 1, check.names = FALSE)
stopifnot(!anyDuplicated(rownames(expr)), !anyDuplicated(colnames(expr)),
          all(is.finite(expr)), all(expr >= 0), "celltype" %in% names(meta),
          all(colnames(expr) %in% rownames(meta)))
meta <- meta[colnames(expr), , drop = FALSE]
stopifnot(all(table(meta$celltype) >= min_cells))
expr <- Matrix::Matrix(expr, sparse = TRUE)
cellchat <- createCellChat(object = expr, meta = meta, group.by = "celltype")
cellchat@DB <- subsetDB(CellChatDB.human, non_protein = FALSE)
write.csv(cellchat@DB$interaction, file.path(out_dir, "cellchat_db_interactions.csv"), row.names = FALSE)
write.csv(cellchat@DB$complex, file.path(out_dir, "cellchat_db_complexes.csv"))
write.csv(cellchat@DB$cofactor, file.path(out_dir, "cellchat_db_cofactors.csv"))
cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- computeCommunProb(cellchat, type = "truncatedMean", trim = 0.1,
                             population.size = FALSE, nboot = nboot, seed.use = seed)
cellchat <- filterCommunication(cellchat, min.cells = min_cells)
if (any(!is.finite(cellchat@net$prob))) stop("CellChat returned nonfinite probabilities")
empty <- data.frame(source = character(), target = character(), ligand = character(),
                    receptor = character(), prob = numeric(), pval = numeric())
comm <- if (any(cellchat@net$prob > 0)) subsetCommunication(cellchat, thresh = 1) else empty
write.csv(comm, file.path(out_dir, "cellchat_comm_prob.csv"), row.names = FALSE)
pathways <- data.frame(source = character(), target = character(), pathway_name = character(), prob = numeric())
centrality <- data.frame(group = character(), pathway = character())
if (any(cellchat@net$prob > 0 & cellchat@net$pval < 0.05)) {
  cellchat <- computeCommunProbPathway(cellchat)
  cellchat <- aggregateNet(cellchat)
  if (length(cellchat@netP$pathways) > 0) {
    pathways <- as.data.frame(subsetCommunication(cellchat, slot.name = "netP"))
    cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
    centrality <- do.call(rbind, lapply(seq_along(cellchat@netP$centr), function(i) {
      entry <- as.data.frame(cellchat@netP$centr[[i]])
      entry$group <- rownames(entry)
      entry$pathway <- cellchat@netP$pathways[i]
      entry
    }))
  }
}
write.csv(pathways, file.path(out_dir, "cellchat_pathway.csv"), row.names = FALSE)
write.csv(centrality, file.path(out_dir, "cellchat_centrality.csv"), row.names = FALSE)
write.csv(data.frame(package_version = as.character(packageVersion("CellChat")),
                     random_seed = seed, min_cells = min_cells, nboot = nboot,
                     cells = ncol(expr), genes = nrow(expr),
                     database = "CellChatDB.human protein interactions",
                     database_interactions = nrow(cellchat@DB$interaction),
                     summary_threshold = 1, pathway_pvalue_threshold = 0.05,
                     type = "truncatedMean", trim = 0.1, population_size = FALSE),
          file.path(out_dir, "cellchat_backend_info.csv"), row.names = FALSE)
saveRDS(cellchat, file.path(out_dir, "cellchat_object.rds"))
cat(sprintf("CellChat %s completed: %d exported rows, %d bootstraps, seed %d\n",
            as.character(packageVersion("CellChat")), nrow(comm), nboot, seed))
