args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 1) stop("Expected one JSON configuration file")
if (!requireNamespace("SoupX", quietly=TRUE)) stop("SoupX is not installed in the scAtelier R library")
if (!requireNamespace("Matrix", quietly=TRUE)) stop("Matrix is required")
config <- jsonlite::fromJSON(args[[1]])
set.seed(as.integer(config$seed))
toc <- as(Matrix::readMM(config$toc), "CsparseMatrix")
tod <- as(Matrix::readMM(config$tod), "CsparseMatrix")
genes <- readLines(config$genes)
cells <- readLines(config$cells)
droplets <- readLines(config$droplets)
rownames(toc) <- rownames(tod) <- genes
colnames(toc) <- cells
colnames(tod) <- droplets
clusters <- read.delim(config$clusters, stringsAsFactors=FALSE, check.names=FALSE)
channel <- SoupX::SoupChannel(tod=tod, toc=toc)
channel <- SoupX::setClusters(channel, setNames(clusters$cluster, clusters$cell))
if (config$contamination > 0) {
  channel <- SoupX::setContaminationFraction(channel, config$contamination)
  estimation <- "user_specified"
} else {
  channel <- SoupX::autoEstCont(channel, doPlot=FALSE, forceAccept=FALSE)
  estimation <- "automatic"
}
corrected <- SoupX::adjustCounts(channel, roundToInt=TRUE)
Matrix::writeMM(corrected, config$corrected)
write.csv(data.frame(cell=rownames(channel$metaData), rho=channel$metaData$rho), config$fractions, row.names=FALSE)
write.csv(data.frame(gene=rownames(channel$soupProfile), channel$soupProfile), config$profile, row.names=FALSE)
jsonlite::write_json(list(
  method="SoupX", version=as.character(utils::packageVersion("SoupX")),
  estimation=estimation, rho=median(channel$metaData$rho), seed=config$seed
), config$summary, auto_unbox=TRUE, pretty=TRUE)
