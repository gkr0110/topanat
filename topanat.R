# TopAnat Galaxy wrapper using the BgeeDB R package.
#
# Performs GO-like enrichment of anatomical terms and cell types mapped to
# genes by expression patterns (topAnat analysis).
#
# BgeeDB API used (in order):
#   1. Bgee$new()           – create Bgee reference object
#   2. loadTopAnatData()    – download gene-to-anatomy mapping + ontology
#   3. topAnat()            – build topGO-compatible object
#   4. runTest()            – run enrichment test (topGO)
#   5. makeTable()          – format and write results
#
# ARGS:
#   --species     s  required  Species in Genus_species format (e.g. Homo_sapiens)
#   --dataTypes   d  optional  Comma-separated data types: rna_seq, sc_full_length,
#                              sc_droplet_based, affymetrix
#   --stageId     t  optional  Developmental stage ontology ID (e.g. UBERON:0000092)
#   --fgFile      f  required  One-column file (no header) with foreground gene IDs
#   --bgFile      b  optional  One-column file (no header) with background gene IDs;
#                              if omitted, all Bgee genes for the species are used
#   --algorithm   a  optional  topGO decorrelation algorithm (default: classic)
#   --statistics  S  optional  Test statistic (default: fisher)
#   --nodeSize    n  optional  Min genes per node (default: 10)
#   --confidence  c  optional  Call quality: silver (default), gold, all, high_quality
#   --resultFile  r  required  Output TSV file path
#
# OUT:
#   TSV table of enriched anatomical entities (organId, organName, annotated,
#   significant, expected, foldEnrichment, pValue, FDR)

time_start <- Sys.time()

# Send R errors to stderr and exit with code 1
options(show.error.messages = TRUE, error = function() {
    cat(geterrmessage(), file = stderr())
    q("no", 1, FALSE)
})

loc <- Sys.setlocale("LC_MESSAGES", "en_US.UTF-8")

library(methods, quietly = TRUE, warn.conflicts = FALSE)
library(BgeeDB,  quietly = TRUE, warn.conflicts = FALSE)

################################################################################
### Argument parsing
################################################################################

parse_args <- function() {
    argv <- commandArgs(trailingOnly = TRUE)
    opt  <- list()
    i <- 1L
    while (i <= length(argv)) {
        if (grepl("^--", argv[i])) {
            key <- sub("^--", "", argv[i])
            if (i < length(argv) && !grepl("^--", argv[i + 1L])) {
                opt[[key]] <- argv[i + 1L]
                i <- i + 2L
            } else {
                opt[[key]] <- TRUE
                i <- i + 1L
            }
        } else {
            i <- i + 1L
        }
    }
    opt
}

opt <- parse_args()
if (!is.null(opt$nodeSize)) opt$nodeSize <- as.integer(opt$nodeSize)

# Validate required arguments
if (is.null(opt$species))    stop("--species is required (e.g. Homo_sapiens)")
if (is.null(opt$fgFile))     stop("--fgFile is required")
if (is.null(opt$resultFile)) stop("--resultFile is required")

# Apply defaults for optional arguments
if (is.null(opt$algorithm))  opt$algorithm  <- "classic"
if (is.null(opt$statistics)) opt$statistics <- "fisher"
if (is.null(opt$nodeSize))   opt$nodeSize   <- 10L
if (is.null(opt$confidence)) opt$confidence <- "silver"

# Parse comma-separated dataTypes into a character vector (or NULL = all types)
dataTypes <- if (!is.null(opt$dataTypes) && nzchar(opt$dataTypes)) {
    trimws(unlist(strsplit(opt$dataTypes, ",", fixed = TRUE)))
} else {
    NULL
}

################################################################################
### Read gene input files
################################################################################

read_gene_file <- function(path) {
    genes <- readLines(path)
    genes <- trimws(genes)
    genes[nzchar(genes)]  # drop empty lines
}

foregroundGenes <- read_gene_file(opt$fgFile)
backgroundGenes <- if (!is.null(opt$bgFile) && nzchar(opt$bgFile)) {
    read_gene_file(opt$bgFile)
} else {
    NULL
}

cat(sprintf("Species:          %s\n", opt$species))
cat(sprintf("Data types:       %s\n",
    if (is.null(dataTypes)) "all" else paste(dataTypes, collapse = ", ")))
cat(sprintf("Stage filter:     %s\n",
    if (is.null(opt$stageId) || !nzchar(opt$stageId)) "none" else opt$stageId))
cat(sprintf("Confidence:       %s\n", opt$confidence))
cat(sprintf("Algorithm:        %s\n", opt$algorithm))
cat(sprintf("Statistic:        %s\n", opt$statistics))
cat(sprintf("Node size:        %d\n", opt$nodeSize))
cat(sprintf("Foreground genes: %d\n", length(foregroundGenes)))
cat(sprintf("Background genes: %s\n",
    if (is.null(backgroundGenes)) "all Bgee genes (default)" else length(backgroundGenes)))

################################################################################
### Step 1: Create Bgee object
################################################################################

cat("\n[1/5] Creating Bgee object...\n")

bgee_args <- list(species = opt$species)
if (!is.null(dataTypes)) bgee_args$dataType <- dataTypes

bgee <- do.call(Bgee$new, bgee_args)

################################################################################
### Step 2: Download gene-to-anatomy mapping and ontology from Bgee
################################################################################

cat("[2/5] Loading topAnat data from Bgee (may take several minutes)...\n")

load_args <- list(myBgeeObject = bgee, callType = "presence")

if (!is.null(opt$confidence) && nzchar(opt$confidence)) {
    load_args$confidence <- opt$confidence
}
if (!is.null(opt$stageId) && nzchar(opt$stageId)) {
    load_args$stage <- opt$stageId
}

myTopAnatData <- do.call(loadTopAnatData, load_args)

################################################################################
### Step 3: Build named gene list (required format for topAnat)
################################################################################
#
# topAnat() expects a named factor where:
#   - names  = all genes in the universe (background)
#   - values = 1 (gene is in foreground) or 0 (gene is background-only)

cat("[3/5] Building gene list...\n")

if (!is.null(backgroundGenes)) {
    # Custom background: universe = provided background genes
    # If any foreground genes are absent from the background, add them
    missing_in_bg <- setdiff(foregroundGenes, backgroundGenes)
    if (length(missing_in_bg) > 0) {
        warning(sprintf(
            "%d foreground gene(s) not found in the background and will be added to the universe: %s",
            length(missing_in_bg),
            paste(head(missing_in_bg, 5), collapse = ", ")
        ))
        geneUniverse <- unique(c(backgroundGenes, missing_in_bg))
    } else {
        geneUniverse <- backgroundGenes
    }
} else {
    # Default: use all genes with expression data in Bgee for this species
    geneUniverse <- unique(names(myTopAnatData$gene2anatomy))
}

# Build named factor
geneList <- as.factor(as.integer(geneUniverse %in% foregroundGenes))
names(geneList) <- geneUniverse

nFg <- sum(geneList == 1)
cat(sprintf("  Universe size:             %d genes\n", length(geneUniverse)))
cat(sprintf("  Foreground in universe:    %d / %d genes\n",
            nFg, length(foregroundGenes)))

if (nFg == 0) {
    stop("No foreground genes found in the gene universe. ",
         "Check that gene IDs are Ensembl IDs matching the selected species in Bgee.")
}

################################################################################
### Step 4: Build topAnat object and run enrichment test
################################################################################

cat("[4/5] Building topAnat object and running enrichment test...\n")

myTopAnatObject <- topAnat(myTopAnatData, geneList, nodeSize = opt$nodeSize)

# runTest() is exported from the topGO package (a dependency of BgeeDB)
results <- runTest(myTopAnatObject,
                   algorithm = opt$algorithm,
                   statistic = opt$statistics)

################################################################################
### Step 5: Format and write results
################################################################################

cat("[5/5] Writing results...\n")

# cutoff = 1 returns all tested terms (sorted by p-value)
resultTable <- makeTable(myTopAnatData, myTopAnatObject, results, cutoff = 1)

write.table(resultTable,
            file      = opt$resultFile,
            sep       = "\t",
            quote     = FALSE,
            row.names = FALSE)

cat(sprintf("Done. %d anatomical terms written to output.\n", nrow(resultTable)))
cat(sprintf("Started:  %s\n", format(time_start)))
cat(sprintf("Finished: %s\n", format(Sys.time())))
cat(sprintf("Elapsed:  %.1f seconds\n",
            as.numeric(difftime(Sys.time(), time_start, units = "secs"))))
