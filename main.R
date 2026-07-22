###############################################################################
###############################################################################
###############################################################################
rm(list = ls(all.names = TRUE))
set.seed(123)
#https://platform.opentargets.org/disease/EFO_0000519/associations?table=associations #GBM

###############################################################################
###############################################################################
###############################################################################
source("C:/Users/stefa/OneDrive/Desktop/ECCB/funzione_filtraggio.R")
library(readr)
library(igraph)
library(dplyr)
library(tibble)

# 1) librerie
load_libraries(get_default_packages())

# 2) lettura file
counts     <- read.table("C:/Users/stefa/OneDrive/Desktop/ECCB/GSE68086_TEP_data_matrix.txt", header = TRUE)
colData    <- read.table("C:/Users/stefa/OneDrive/Desktop/ECCB/patients_GSE68086.csv", header = TRUE, sep = ";", row.names = 1)
genes_info <- read.delim("C:/Users/stefa/OneDrive/Desktop/ECCB/Human.GRCh38.p13.annot.tsv")

table(colData$cancer.type.ch1)

prep <- preprocess_data(
  counts = counts,
  colData = colData,
  genes_info = genes_info,
  condition = "GBM",
  min_row_sum = 100,
  padj_cutoff = 0.05,
  lfc_cutoff = 0.5
)

############################################
############################################
############################################

human_ppis <- read.delim("C:/Users/stefa/OneDrive/Desktop/nuove investigazioni/BIOGRID-ORGANISM-Homo_sapiens-5.0.255.tab3.txt", header = TRUE, sep = "\t")

# Convert data frame to tibble to ensure compatibility with dplyr function
human_ppis <- human_ppis %>%
  filter(Organism.ID.Interactor.A == 9606 & Organism.ID.Interactor.B == 9606)

# Filter for physical interactions in humans, remove self-loops and redundant interactions
human_ppis <- human_ppis %>%
  filter(Experimental.System.Type == "physical")

# Remove redundant and self-loop interactions
human_ppis <- unique(human_ppis[, c("Entrez.Gene.Interactor.A", "Entrez.Gene.Interactor.B")])
human_ppis <- human_ppis[human_ppis$Entrez.Gene.Interactor.A != human_ppis$Entrez.Gene.Interactor.B, ]

head(human_ppis)

disease_genes <- read.delim("C:/Users/stefa/OneDrive/Desktop/nuove investigazioni/IntOGen-DriverGenes_GBM.tsv", header = T)
disease_genes <- disease_genes$Symbol
head(disease_genes)






###############################################################################
######################## GBM TEP NETWORK PAPER PIPELINE ########################
###############################################################################
rm(list = ls(all.names = TRUE))
set.seed(123)

###############################################################################
# 0. LIBRARIES
###############################################################################

library(dplyr)
library(tibble)
library(readr)
library(igraph)
library(purrr)
library(Matrix)
library(clusterProfiler)
library(org.Hs.eg.db)
library(ReactomePA)

###############################################################################
# 1. USER PATHS
###############################################################################

source("C:/Users/stefa/OneDrive/Desktop/ECCB/funzione_filtraggio.R")

counts_path <- "C:/Users/stefa/OneDrive/Desktop/ECCB/GSE68086_TEP_data_matrix.txt"
coldata_path <- "C:/Users/stefa/OneDrive/Desktop/ECCB/patients_GSE68086.csv"
genes_info_path <- "C:/Users/stefa/OneDrive/Desktop/ECCB/Human.GRCh38.p13.annot.tsv"

biogrid_path <- "C:/Users/stefa/OneDrive/Desktop/nuove investigazioni/BIOGRID-ORGANISM-Homo_sapiens-5.0.255.tab3.txt"
gbm_seed_path <- "C:/Users/stefa/OneDrive/Desktop/nuove investigazioni/IntOGen-DriverGenes_GBM.tsv"


gbm_seed_path <- "C:/Users/stefa/OneDrive/Desktop/nuove investigazioni/GBM.tsv"

#output_dir <- "GBM_TEP_network_paper_outputs"


###############################################################################
# 2. ANALYSIS PARAMETERS
###############################################################################

condition_of_interest <- "GBM"

min_row_sum <- 100

padj_grid <- c(0.01, 0.05)
lfc_grid <- c(0, 0.5, 1)

restart_grid <- c(0.3, 0.5, 0.7, 0.9)
top_n_grid <- c(25, 50, 100)

n_perm_random <- 1
n_perm_degree <- 500

degree_bin_width <- 25

###############################################################################
# 3. LOAD DATA
###############################################################################

load_libraries(get_default_packages())

counts <- read.table(
  counts_path,
  header = TRUE,
  check.names = FALSE
)

colData <- read.table(
  coldata_path,
  header = TRUE,
  sep = ";",
  row.names = 1,
  check.names = FALSE
)


if (!"cancer.type.ch1" %in% colnames(colData)) {
  if ("cancer type:ch1" %in% colnames(colData)) {
    colData$cancer.type.ch1 <- colData[["cancer type:ch1"]]
  } else {
    stop("Cannot find cancer type column in colData.")
  }
}

cat("\nCancer type table:\n")
print(table(colData$cancer.type.ch1))

genes_info <- read.delim(
  genes_info_path,
  header = TRUE,
  check.names = FALSE
)

human_ppis_raw <- read.delim(
  biogrid_path,
  header = TRUE,
  sep = "\t",
  check.names = FALSE
)

disease_genes_tbl <- read.delim(
  gbm_seed_path,
  header = TRUE,
  check.names = FALSE
)

disease_genes <- unique(as.character(disease_genes_tbl$Symbol))


disease_genes <- disease_genes[!is.na(disease_genes) & disease_genes != ""]
disease_genes <- disease_genes_tbl$`Associated genes`

###############################################################################
# 4. HELPER FUNCTIONS
###############################################################################

clean_column_names <- function(x) {
  x <- gsub("^#", "", x)
  x <- gsub("\\s+", ".", x)
  x <- gsub("_+", ".", x)
  x <- gsub("\\.+", ".", x)
  x
}

find_col <- function(df, patterns, required = TRUE) {
  
  cn <- colnames(df)
  
  hit <- cn[
    Reduce(
      `&`,
      lapply(patterns, function(p) grepl(p, cn, ignore.case = TRUE))
    )
  ]
  
  if (length(hit) == 0 && required) {
    stop(
      "Cannot find column matching patterns: ",
      paste(patterns, collapse = " + "),
      "\nAvailable columns:\n",
      paste(cn, collapse = "\n")
    )
  }
  
  if (length(hit) == 0) return(NA_character_)
  
  hit[1]
}

###############################################################################
# 4A. Extract DE table from preprocess_data output
###############################################################################

extract_deg_table <- function(prep_object) {
  
  if (is.data.frame(prep_object)) {
    
    deg <- prep_object
    
  } else if (is.list(prep_object)) {
    
    candidate_tables <- prep_object[sapply(prep_object, is.data.frame)]
    
    found <- NULL
    
    for (tb in candidate_tables) {
      cn <- colnames(tb)
      if (any(c("log2FoldChange", "logFC", "padj", "pvalue", "lfcSE", "stat") %in% cn)) {
        found <- tb
        break
      }
    }
    
    if (is.null(found)) {
      stop("Cannot automatically find DE table inside preprocess_data output.")
    }
    
    deg <- found
    
  } else {
    
    stop("preprocess_data output is not interpretable.")
  }
  
  if (!"gene" %in% colnames(deg)) {
    deg$gene <- rownames(deg)
  }
  
  if ("log2FoldChange" %in% colnames(deg)) {
    deg$logFC <- deg$log2FoldChange
  }
  
  if (!"logFC" %in% colnames(deg)) {
    stop("No logFC or log2FoldChange column found.")
  }
  
  if (!"padj" %in% colnames(deg)) {
    stop("No padj column found.")
  }
  
  deg %>%
    dplyr::select(gene, logFC, padj, everything()) %>%
    distinct(gene, .keep_all = TRUE) %>%
    filter(!is.na(gene), gene != "")
}

###############################################################################
# 4B. Map DEGs Ensembl -> Symbol
###############################################################################

map_degs_to_symbol <- function(deg_table, genes_info, padj_cutoff, lfc_cutoff) {
  
  deg_sig <- deg_table %>%
    dplyr::filter(!is.na(logFC), !is.na(padj)) %>%
    dplyr::filter(padj < padj_cutoff) %>%
    dplyr::filter(abs(logFC) >= lfc_cutoff)
  
  deg_sig_symbol <- deg_sig %>%
    dplyr::mutate(
      gene = as.character(gene),
      gene_clean = sub("\\..*$", "", gene)
    ) %>%
    dplyr::left_join(
      genes_info %>%
        dplyr::select(EnsemblGeneID, Symbol) %>%
        dplyr::mutate(
          EnsemblGeneID = as.character(EnsemblGeneID),
          Symbol = as.character(Symbol)
        ) %>%
        dplyr::filter(
          !is.na(EnsemblGeneID), EnsemblGeneID != "",
          !is.na(Symbol), Symbol != ""
        ) %>%
        dplyr::distinct(),
      by = c("gene_clean" = "EnsemblGeneID")
    ) %>%
    dplyr::filter(!is.na(Symbol), Symbol != "") %>%
    dplyr::group_by(Symbol) %>%
    dplyr::slice_max(order_by = abs(logFC), n = 1, with_ties = FALSE) %>%
    dplyr::ungroup() %>%
    dplyr::rename(gene_symbol = Symbol)
  
  list(
    deg_sig = deg_sig,
    deg_sig_symbol = deg_sig_symbol
  )
}

###############################################################################
# 4C. Build BioGRID physical human PPI
###############################################################################
build_biogrid_ppi <- function(human_ppis_raw, genes_info) {
  
  human_ppis_raw <- human_ppis_raw
  colnames(human_ppis_raw) <- clean_column_names(colnames(human_ppis_raw))
  colnames(genes_info) <- clean_column_names(colnames(genes_info))
  
  entrez_a_col <- find_col(human_ppis_raw, c("Entrez", "Gene", "Interactor", "A"))
  entrez_b_col <- find_col(human_ppis_raw, c("Entrez", "Gene", "Interactor", "B"))
  
  organism_a_col <- find_col(human_ppis_raw, c("Organism", "Interactor", "A"), required = FALSE)
  organism_b_col <- find_col(human_ppis_raw, c("Organism", "Interactor", "B"), required = FALSE)
  exp_type_col <- find_col(human_ppis_raw, c("Experimental", "System", "Type"), required = FALSE)
  
  geneid_col <- find_col(genes_info, c("GeneID"))
  symbol_col <- find_col(genes_info, c("Symbol"))
  
  cat("\nBioGRID columns used:\n")
  cat("Entrez A:", entrez_a_col, "\n")
  cat("Entrez B:", entrez_b_col, "\n")
  cat("Organism A:", organism_a_col, "\n")
  cat("Organism B:", organism_b_col, "\n")
  cat("Experimental type:", exp_type_col, "\n")
  cat("GeneID column:", geneid_col, "\n")
  cat("Symbol column:", symbol_col, "\n")
  
  ppi_tbl <- human_ppis_raw
  
  if (!is.na(organism_a_col) && !is.na(organism_b_col)) {
    ppi_tbl <- ppi_tbl %>%
      dplyr::filter(
        .data[[organism_a_col]] == 9606,
        .data[[organism_b_col]] == 9606
      )
  } else {
    warning("Organism columns not found. Assuming BioGRID input is already human-only.")
  }
  
  if (!is.na(exp_type_col)) {
    ppi_tbl <- ppi_tbl %>%
      dplyr::filter(.data[[exp_type_col]] == "physical")
  } else {
    warning("Experimental.System.Type column not found. Assuming BioGRID input is already physical-only.")
  }
  
  human_ppis_filtered <- ppi_tbl %>%
    dplyr::transmute(
      Entrez_A = as.character(.data[[entrez_a_col]]),
      Entrez_B = as.character(.data[[entrez_b_col]])
    ) %>%
    dplyr::distinct() %>%
    dplyr::filter(
      !is.na(Entrez_A), !is.na(Entrez_B),
      Entrez_A != "", Entrez_B != "",
      Entrez_A != Entrez_B
    )
  
  genes_info_map <- genes_info %>%
    dplyr::transmute(
      GeneID = as.character(.data[[geneid_col]]),
      Symbol = as.character(.data[[symbol_col]])
    ) %>%
    dplyr::filter(
      !is.na(GeneID), GeneID != "",
      !is.na(Symbol), Symbol != ""
    ) %>%
    dplyr::distinct()
  
  genes_info_map_A <- genes_info_map %>%
    dplyr::rename(
      Entrez_A = GeneID,
      Symbol_A = Symbol
    )
  
  genes_info_map_B <- genes_info_map %>%
    dplyr::rename(
      Entrez_B = GeneID,
      Symbol_B = Symbol
    )
  
  ppi_edges <- human_ppis_filtered %>%
    dplyr::left_join(
      genes_info_map_A,
      by = "Entrez_A"
    ) %>%
    dplyr::left_join(
      genes_info_map_B,
      by = "Entrez_B"
    ) %>%
    dplyr::filter(
      !is.na(Symbol_A), !is.na(Symbol_B),
      Symbol_A != "", Symbol_B != "",
      Symbol_A != Symbol_B
    ) %>%
    dplyr::select(from = Symbol_A, to = Symbol_B) %>%
    dplyr::distinct()
  
  g_ppi <- igraph::graph_from_data_frame(ppi_edges, directed = FALSE)
  g_ppi <- igraph::simplify(g_ppi, remove.multiple = TRUE, remove.loops = TRUE)
  
  cat("\nPPI built successfully.\n")
  cat("Nodes:", igraph::vcount(g_ppi), "\n")
  cat("Edges:", igraph::ecount(g_ppi), "\n")
  
  list(
    human_ppis_filtered = human_ppis_filtered,
    ppi_edges = ppi_edges,
    g_ppi = g_ppi
  )
}

###############################################################################
# 4D. LCC stats
###############################################################################

get_lcc_stats <- function(graph) {
  
  comp <- igraph::components(graph)
  
  lcc_id <- which.max(comp$csize)
  
  lcc_nodes <- names(comp$membership[comp$membership == lcc_id])
  
  g_lcc <- igraph::induced_subgraph(
    graph,
    vids = lcc_nodes
  )
  
  data.frame(
    lcc_nodes = igraph::vcount(g_lcc),
    lcc_edges = igraph::ecount(g_lcc),
    lcc_fraction_nodes = igraph::vcount(g_lcc) / igraph::vcount(graph),
    lcc_fraction_edges = igraph::ecount(g_lcc) / igraph::ecount(graph),
    stringsAsFactors = FALSE
  )
}

###############################################################################
# 4E. Proximity
###############################################################################

compute_proximity <- function(graph, query_genes, disease_genes) {
  
  query_genes <- intersect(unique(query_genes), V(graph)$name)
  disease_genes <- intersect(unique(disease_genes), V(graph)$name)
  
  if (length(query_genes) == 0) return(NA_real_)
  if (length(disease_genes) == 0) return(NA_real_)
  
  dmat <- distances(
    graph,
    v = query_genes,
    to = disease_genes,
    mode = "all"
  )
  
  min_dist <- apply(dmat, 1, function(x) {
    x <- x[is.finite(x)]
    if (length(x) == 0) return(NA_real_)
    min(x)
  })
  
  mean(min_dist, na.rm = TRUE)
}

run_random_proximity_test <- function(graph,
                                      deg_genes_no_overlap,
                                      disease_genes_net,
                                      n_perm = 500,
                                      seed = 123) {
  
  set.seed(seed)
  
  observed_proximity <- compute_proximity(
    graph = graph,
    query_genes = deg_genes_no_overlap,
    disease_genes = disease_genes_net
  )
  
  background_genes <- V(graph)$name %>%
    setdiff(disease_genes_net) %>%
    setdiff(deg_genes_no_overlap)
  
  if (length(background_genes) < length(deg_genes_no_overlap)) {
    stop("Insufficient random background.")
  }
  
  null_proximity <- replicate(n_perm, {
    
    rand_genes <- sample(
      background_genes,
      length(deg_genes_no_overlap),
      replace = FALSE
    )
    
    compute_proximity(
      graph = graph,
      query_genes = rand_genes,
      disease_genes = disease_genes_net
    )
  })
  
  z_score <- (
    observed_proximity - mean(null_proximity, na.rm = TRUE)
  ) / sd(null_proximity, na.rm = TRUE)
  
  empirical_p <- (
    sum(null_proximity <= observed_proximity, na.rm = TRUE) + 1
  ) / (sum(!is.na(null_proximity)) + 1)
  
  list(
    observed_proximity = observed_proximity,
    null_mean = mean(null_proximity, na.rm = TRUE),
    null_sd = sd(null_proximity, na.rm = TRUE),
    z_score = z_score,
    empirical_p = empirical_p,
    null_distribution = null_proximity
  )
}

###############################################################################
# 4F. Degree-matched proximity
###############################################################################

make_degree_bins <- function(graph, bin_width = 25) {
  
  deg_tbl <- data.frame(
    gene_symbol = V(graph)$name,
    degree = igraph::degree(graph, mode = "all"),
    stringsAsFactors = FALSE
  ) %>%
    mutate(
      degree_bin = cut(
        degree,
        breaks = c(
          -Inf,
          seq(0, max(degree, na.rm = TRUE) + bin_width, by = bin_width),
          Inf
        ),
        include.lowest = TRUE,
        right = TRUE
      )
    )
  
  deg_tbl
}

sample_degree_matched_genes <- function(query_genes,
                                        degree_tbl,
                                        excluded_genes = character(0)) {
  
  query_tbl <- degree_tbl %>%
    filter(gene_symbol %in% query_genes)
  
  background_tbl <- degree_tbl %>%
    filter(!gene_symbol %in% excluded_genes)
  
  sampled <- c()
  
  for (bin_i in unique(query_tbl$degree_bin)) {
    
    n_i <- sum(query_tbl$degree_bin == bin_i)
    
    candidates_i <- background_tbl %>%
      filter(degree_bin == bin_i) %>%
      pull(gene_symbol) %>%
      setdiff(sampled)
    
    if (length(candidates_i) < n_i) {
      candidates_i <- background_tbl %>%
        pull(gene_symbol) %>%
        setdiff(sampled)
    }
    
    sampled_i <- sample(candidates_i, n_i, replace = FALSE)
    sampled <- c(sampled, sampled_i)
  }
  
  sampled
}

run_degree_matched_proximity_test <- function(graph,
                                              deg_genes_no_overlap,
                                              disease_genes_net,
                                              n_perm = 500,
                                              bin_width = 25,
                                              seed = 123) {
  
  set.seed(seed)
  
  observed_proximity <- compute_proximity(
    graph = graph,
    query_genes = deg_genes_no_overlap,
    disease_genes = disease_genes_net
  )
  
  degree_tbl <- make_degree_bins(graph, bin_width = bin_width)
  
  excluded_genes <- unique(c(
    disease_genes_net,
    deg_genes_no_overlap
  ))
  
  null_proximity <- replicate(n_perm, {
    
    rand_genes <- sample_degree_matched_genes(
      query_genes = deg_genes_no_overlap,
      degree_tbl = degree_tbl,
      excluded_genes = excluded_genes
    )
    
    compute_proximity(
      graph = graph,
      query_genes = rand_genes,
      disease_genes = disease_genes_net
    )
  })
  
  z_score <- (
    observed_proximity - mean(null_proximity, na.rm = TRUE)
  ) / sd(null_proximity, na.rm = TRUE)
  
  empirical_p <- (
    sum(null_proximity <= observed_proximity, na.rm = TRUE) + 1
  ) / (sum(!is.na(null_proximity)) + 1)
  
  list(
    observed_proximity = observed_proximity,
    degree_null_mean = mean(null_proximity, na.rm = TRUE),
    degree_null_sd = sd(null_proximity, na.rm = TRUE),
    degree_z_score = z_score,
    degree_empirical_p = empirical_p,
    degree_null_distribution = null_proximity
  )
}

###############################################################################
# 4G. Random walk with restart
###############################################################################

rwr_propagation <- function(graph,
                            seeds,
                            restart = 0.7,
                            max_iter = 1000,
                            tol = 1e-10) {
  
  seeds <- intersect(unique(seeds), V(graph)$name)
  
  if (length(seeds) == 0) {
    stop("No seed genes found in graph.")
  }
  
  A <- as_adjacency_matrix(graph, sparse = TRUE)
  
  col_sums <- Matrix::colSums(A)
  col_sums[col_sums == 0] <- 1
  
  W <- A %*% Matrix::Diagonal(x = 1 / col_sums)
  
  nodes <- V(graph)$name
  
  p0 <- rep(0, length(nodes))
  names(p0) <- nodes
  p0[seeds] <- 1 / length(seeds)
  
  p <- p0
  
  for (i in seq_len(max_iter)) {
    
    p_new <- (1 - restart) * as.numeric(W %*% p) + restart * p0
    names(p_new) <- nodes
    
    if (sum(abs(p_new - p)) < tol) {
      p <- p_new
      break
    }
    
    p <- p_new
  }
  
  p
}

run_rwr_sensitivity <- function(graph,
                                disease_genes_net,
                                deg_sig_symbol,
                                deg_genes_no_overlap,
                                restart_grid) {
  
  purrr::map_dfr(restart_grid, function(rst) {
    
    prop_scores <- rwr_propagation(
      graph = graph,
      seeds = disease_genes_net,
      restart = rst
    )
    
    data.frame(
      gene_symbol = names(prop_scores),
      propagation_score = as.numeric(prop_scores),
      stringsAsFactors = FALSE
    ) %>%
      left_join(
        deg_sig_symbol %>%
          dplyr::select(gene_symbol, logFC, padj, gene, gene_clean),
        by = "gene_symbol"
      ) %>%
      mutate(
        restart = rst,
        is_deg_no_overlap = gene_symbol %in% deg_genes_no_overlap,
        is_seed = gene_symbol %in% disease_genes_net
      ) %>%
      filter(is_deg_no_overlap) %>%
      filter(!is_seed) %>%
      arrange(desc(propagation_score)) %>%
      mutate(rank = row_number())
  })
}

compute_topN_sensitivity <- function(rwr_all_tbl, top_n_grid) {
  
  map_dfr(top_n_grid, function(n_top) {
    
    rwr_all_tbl %>%
      group_by(padj_cutoff, lfc_cutoff, restart) %>%
      arrange(rank, .by_group = TRUE) %>%
      slice_head(n = n_top) %>%
      ungroup() %>%
      mutate(top_n = n_top) %>%
      relocate(top_n, .after = restart)
  })
}

compute_rwr_jaccard_topN <- function(rwr_topN_tbl) {
  
  grouping_tbl <- rwr_topN_tbl %>%
    distinct(padj_cutoff, lfc_cutoff, top_n)
  
  pmap_dfr(grouping_tbl, function(padj_cutoff, lfc_cutoff, top_n) {
    
    tbl_sub <- rwr_topN_tbl %>%
      filter(
        .data$padj_cutoff == padj_cutoff,
        .data$lfc_cutoff == lfc_cutoff,
        .data$top_n == top_n
      )
    
    restarts <- sort(unique(tbl_sub$restart))
    
    map_dfr(combn(restarts, 2, simplify = FALSE), function(pair) {
      
      r1 <- pair[1]
      r2 <- pair[2]
      
      genes_1 <- tbl_sub %>%
        filter(restart == r1) %>%
        pull(gene_symbol) %>%
        unique()
      
      genes_2 <- tbl_sub %>%
        filter(restart == r2) %>%
        pull(gene_symbol) %>%
        unique()
      
      inter_n <- length(intersect(genes_1, genes_2))
      union_n <- length(union(genes_1, genes_2))
      
      data.frame(
        padj_cutoff = padj_cutoff,
        lfc_cutoff = lfc_cutoff,
        top_n = top_n,
        restart_1 = r1,
        restart_2 = r2,
        intersection = inter_n,
        union = union_n,
        jaccard = inter_n / union_n,
        stringsAsFactors = FALSE
      )
    })
  })
}

###############################################################################
# 4H. Enrichment
###############################################################################

symbol_to_entrez <- function(symbols) {
  
  symbols <- unique(symbols)
  symbols <- symbols[!is.na(symbols) & symbols != ""]
  
  if (length(symbols) == 0) return(character(0))
  
  mapped <- suppressMessages(
    bitr(
      symbols,
      fromType = "SYMBOL",
      toType = "ENTREZID",
      OrgDb = org.Hs.eg.db
    )
  )
  
  unique(mapped$ENTREZID)
}

run_enrichment_one <- function(candidate_symbols,
                               background_symbols,
                               padj_cutoff,
                               lfc_cutoff,
                               restart,
                               top_n) {
  
  candidate_entrez <- symbol_to_entrez(candidate_symbols)
  background_entrez <- symbol_to_entrez(background_symbols)
  
  empty_result <- list(
    go_bp = data.frame(),
    go_cc = data.frame(),
    go_mf = data.frame(),
    reactome = data.frame()
  )
  
  if (length(candidate_entrez) == 0 || length(background_entrez) == 0) {
    return(empty_result)
  }
  
  ego_bp <- tryCatch({
    enrichGO(
      gene = candidate_entrez,
      universe = background_entrez,
      OrgDb = org.Hs.eg.db,
      keyType = "ENTREZID",
      ont = "BP",
      pAdjustMethod = "BH",
      pvalueCutoff = 0.05,
      qvalueCutoff = 0.20,
      readable = TRUE
    )
  }, error = function(e) NULL)
  
  ego_cc <- tryCatch({
    enrichGO(
      gene = candidate_entrez,
      universe = background_entrez,
      OrgDb = org.Hs.eg.db,
      keyType = "ENTREZID",
      ont = "CC",
      pAdjustMethod = "BH",
      pvalueCutoff = 0.05,
      qvalueCutoff = 0.20,
      readable = TRUE
    )
  }, error = function(e) NULL)
  
  ego_mf <- tryCatch({
    enrichGO(
      gene = candidate_entrez,
      universe = background_entrez,
      OrgDb = org.Hs.eg.db,
      keyType = "ENTREZID",
      ont = "MF",
      pAdjustMethod = "BH",
      pvalueCutoff = 0.05,
      qvalueCutoff = 0.20,
      readable = TRUE
    )
  }, error = function(e) NULL)
  
  ereact <- tryCatch({
    enrichPathway(
      gene = candidate_entrez,
      universe = background_entrez,
      organism = "human",
      pvalueCutoff = 0.05,
      pAdjustMethod = "BH",
      qvalueCutoff = 0.20,
      readable = TRUE
    )
  }, error = function(e) NULL)
  
  format_enrichment <- function(obj, source_name) {
    
    if (is.null(obj)) return(data.frame())
    
    tbl <- as.data.frame(obj)
    
    if (nrow(tbl) == 0) return(data.frame())
    
    tbl %>%
      mutate(
        source = source_name,
        padj_cutoff = padj_cutoff,
        lfc_cutoff = lfc_cutoff,
        restart = restart,
        top_n = top_n,
        n_candidate_symbols = length(unique(candidate_symbols)),
        n_candidate_entrez = length(candidate_entrez),
        n_background_symbols = length(unique(background_symbols)),
        n_background_entrez = length(background_entrez)
      ) %>%
      relocate(
        source,
        padj_cutoff,
        lfc_cutoff,
        restart,
        top_n,
        n_candidate_symbols,
        n_candidate_entrez,
        n_background_symbols,
        n_background_entrez
      )
  }
  
  list(
    go_bp = format_enrichment(ego_bp, "GO_BP"),
    go_cc = format_enrichment(ego_cc, "GO_CC"),
    go_mf = format_enrichment(ego_mf, "GO_MF"),
    reactome = format_enrichment(ereact, "Reactome")
  )
}

run_enrichment_sensitivity <- function(rwr_topN_tbl,
                                       background_by_cutoff_tbl) {
  
  grouping_tbl <- rwr_topN_tbl %>%
    distinct(padj_cutoff, lfc_cutoff, restart, top_n)
  
  enrichment_list <- pmap(
    grouping_tbl,
    function(padj_cutoff, lfc_cutoff, restart, top_n) {
      
      candidate_symbols <- rwr_topN_tbl %>%
        filter(
          .data$padj_cutoff == padj_cutoff,
          .data$lfc_cutoff == lfc_cutoff,
          .data$restart == restart,
          .data$top_n == top_n
        ) %>%
        arrange(rank) %>%
        pull(gene_symbol) %>%
        unique()
      
      background_symbols <- background_by_cutoff_tbl %>%
        filter(
          .data$padj_cutoff == padj_cutoff,
          .data$lfc_cutoff == lfc_cutoff
        ) %>%
        pull(gene_symbol) %>%
        unique()
      
      run_enrichment_one(
        candidate_symbols = candidate_symbols,
        background_symbols = background_symbols,
        padj_cutoff = padj_cutoff,
        lfc_cutoff = lfc_cutoff,
        restart = restart,
        top_n = top_n
      )
    }
  )
  
  list(
    go_bp = bind_rows(map(enrichment_list, "go_bp")),
    go_cc = bind_rows(map(enrichment_list, "go_cc")),
    go_mf = bind_rows(map(enrichment_list, "go_mf")),
    reactome = bind_rows(map(enrichment_list, "reactome")),
    all = bind_rows(
      bind_rows(map(enrichment_list, "go_bp")),
      bind_rows(map(enrichment_list, "go_cc")),
      bind_rows(map(enrichment_list, "go_mf")),
      bind_rows(map(enrichment_list, "reactome"))
    )
  )
}

summarise_enrichment_stability <- function(enrichment_tbl) {
  
  if (nrow(enrichment_tbl) == 0) return(data.frame())
  
  enrichment_tbl %>%
    group_by(source, ID, Description, top_n) %>%
    summarise(
      n_detected = n(),
      n_deg_thresholds = n_distinct(paste(padj_cutoff, lfc_cutoff, sep = "_")),
      n_restarts = n_distinct(restart),
      min_p_adjust = min(p.adjust, na.rm = TRUE),
      median_p_adjust = median(p.adjust, na.rm = TRUE),
      max_gene_count = max(Count, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    arrange(source, top_n, min_p_adjust)
}

###############################################################################
# 5. BUILD PPI
###############################################################################

ppi_objects <- build_biogrid_ppi(
  human_ppis_raw = human_ppis_raw,
  genes_info = genes_info
)

human_ppis_filtered <- ppi_objects$human_ppis_filtered
ppi_edges <- ppi_objects$ppi_edges
g_ppi <- ppi_objects$g_ppi

lcc_stats <- get_lcc_stats(g_ppi)

###############################################################################
# 6. PREPARE GBM SEEDS
###############################################################################

disease_genes_net <- intersect(disease_genes, V(g_ppi)$name)

seed_summary <- data.frame(
  seed_genes_total = length(disease_genes),
  seed_genes_in_ppi = length(disease_genes_net),
  seed_genes_missing_from_ppi = length(setdiff(disease_genes, V(g_ppi)$name)),
  stringsAsFactors = FALSE
)


if (length(disease_genes_net) == 0) {
  stop("No GBM seed genes found in the PPI.")
}

###############################################################################
# 7. MAIN LOOP: DEG THRESHOLD SENSITIVITY
###############################################################################

sensitivity_grid <- expand.grid(
  padj_cutoff = padj_grid,
  lfc_cutoff = lfc_grid,
  stringsAsFactors = FALSE
)

summary_tables <- list()
deg_gene_tables <- list()
background_by_cutoff_tables <- list()
rwr_all_tables <- list()
random_null_tables <- list()
degree_null_tables <- list()


###############################################################################
# Direct DESeq2 function: GBM vs Healthy
###############################################################################

run_deseq2_gbm_vs_healthy <- function(counts,
                                      colData,
                                      condition = "GBM",
                                      healthy_label = "Healthy",
                                      min_row_sum = 100) {
  
  library(DESeq2)
  library(dplyr)
  library(tibble)
  
  if (!"source_name_ch1" %in% colnames(colData)) {
    stop("source_name_ch1 not found in colData.")
  }
  
  if (!"cancer.type.ch1" %in% colnames(colData)) {
    if ("cancer type:ch1" %in% colnames(colData)) {
      colData$cancer.type.ch1 <- colData[["cancer type:ch1"]]
    } else {
      stop("Cannot find cancer type column in colData.")
    }
  }
  
  colData$cancer.type.ch1 <- as.character(colData$cancer.type.ch1)
  colData$cancer.type.ch1[colData$cancer.type.ch1 == "HC"] <- healthy_label
  
  colData_sub <- colData %>%
    filter(cancer.type.ch1 %in% c(healthy_label, condition))
  
  colData_sub$cancer.type.ch1 <- factor(
    colData_sub$cancer.type.ch1,
    levels = c(healthy_label, condition)
  )
  
  cat("\nDESeq2 comparison table:\n")
  print(table(colData_sub$cancer.type.ch1, useNA = "ifany"))
  
  colData_sub$sample_id_for_counts <- as.character(colData_sub$source_name_ch1)
  
  common_samples <- intersect(
    colnames(counts),
    colData_sub$sample_id_for_counts
  )
  
  cat("\nCommon samples between colnames(counts) and colData$source_name_ch1:", 
      length(common_samples), "\n")
  
  if (length(common_samples) == 0) {
    cat("\nFirst colnames(counts):\n")
    print(head(colnames(counts), 10))
    
    cat("\nFirst colData$source_name_ch1:\n")
    print(head(colData_sub$source_name_ch1, 10))
    
    stop("No matching sample names between colnames(counts) and colData$source_name_ch1.")
  }
  
  counts_sub <- counts[, common_samples, drop = FALSE]
  
  colData_final <- colData_sub %>%
    filter(sample_id_for_counts %in% common_samples) %>%
    distinct(sample_id_for_counts, .keep_all = TRUE) %>%
    as.data.frame()
  
  rownames(colData_final) <- colData_final$sample_id_for_counts
  
  colData_final <- colData_final[colnames(counts_sub), , drop = FALSE]
  
  stopifnot(all(colnames(counts_sub) == rownames(colData_final)))
  
  counts_sub <- as.matrix(counts_sub)
  storage.mode(counts_sub) <- "integer"
  
  keep <- rowSums(counts_sub, na.rm = TRUE) >= min_row_sum
  counts_sub <- counts_sub[keep, , drop = FALSE]
  
  cat("Genes retained after min_row_sum filter:", nrow(counts_sub), "\n")
  
  dds <- DESeqDataSetFromMatrix(
    countData = counts_sub,
    colData = colData_final,
    design = ~ cancer.type.ch1
  )
  
  dds$cancer.type.ch1 <- relevel(dds$cancer.type.ch1, ref = healthy_label)
  
  dds <- DESeq(dds)
  
  res <- results(
    dds,
    contrast = c("cancer.type.ch1", condition, healthy_label)
  )
  
  res_tbl <- as.data.frame(res) %>%
    tibble::rownames_to_column("gene") %>%
    dplyr::rename(logFC = log2FoldChange) %>%
    dplyr::arrange(padj)
  
  return(list(
    dds = dds,
    res = res_tbl,
    colData_sub = colData_final,
    counts_sub = counts_sub,
    matched_samples = common_samples
  ))
}



for (i in seq_len(nrow(sensitivity_grid))) {
  
  padj_i <- sensitivity_grid$padj_cutoff[i]
  lfc_i <- sensitivity_grid$lfc_cutoff[i]
  
  cat("\n============================================================\n")
  cat("Running threshold: padj <", padj_i, "| abs(log2FC) >=", lfc_i, "\n")
  cat("============================================================\n")
  
  ###########################################################################
  # Differential expression
  ###########################################################################
  
  de_i <- run_deseq2_gbm_vs_healthy(
    counts = counts,
    colData = colData,
    condition = condition_of_interest,
    healthy_label = "Healthy",
    min_row_sum = min_row_sum
  )
  
  deg_table_i <- de_i$res
  
  mapped_i <- map_degs_to_symbol(
    deg_table = deg_table_i,
    genes_info = genes_info,
    padj_cutoff = padj_i,
    lfc_cutoff = lfc_i
  )
  
  deg_sig_i <- mapped_i$deg_sig
  deg_sig_symbol_i <- mapped_i$deg_sig_symbol
  
  deg_genes_symbol_i <- unique(deg_sig_symbol_i$gene_symbol)
  deg_genes_net_i <- intersect(deg_genes_symbol_i, igraph::V(g_ppi)$name)
  
  overlap_genes_i <- intersect(deg_genes_net_i, disease_genes_net)
  deg_genes_no_overlap_i <- setdiff(deg_genes_net_i, disease_genes_net)
  
  ###########################################################################
  # DEG gene-level table
  ###########################################################################
  
  deg_gene_table_i <- deg_sig_symbol_i %>%
    mutate(
      padj_cutoff = padj_i,
      lfc_cutoff = lfc_i,
      in_ppi = gene_symbol %in% igraph::V(g_ppi)$name,
      is_gbm_seed = gene_symbol %in% disease_genes_net,
      is_overlap_deg_seed = gene_symbol %in% overlap_genes_i,
      is_non_overlapping_deg = gene_symbol %in% deg_genes_no_overlap_i
    ) %>%
    relocate(padj_cutoff, lfc_cutoff, gene_symbol)
  
  deg_gene_tables[[i]] <- deg_gene_table_i
  
  background_by_cutoff_tables[[i]] <- data.frame(
    padj_cutoff = padj_i,
    lfc_cutoff = lfc_i,
    gene_symbol = deg_genes_symbol_i,
    stringsAsFactors = FALSE
  )
  
  ###########################################################################
  # Default NA values
  ###########################################################################
  
  random_test_i <- list(
    observed_proximity = NA_real_,
    null_mean = NA_real_,
    null_sd = NA_real_,
    z_score = NA_real_,
    empirical_p = NA_real_,
    null_distribution = numeric(0)
  )
  
  degree_test_i <- list(
    degree_null_mean = NA_real_,
    degree_null_sd = NA_real_,
    degree_z_score = NA_real_,
    degree_empirical_p = NA_real_,
    degree_null_distribution = numeric(0)
  )
  
  ###########################################################################
  # Proximity tests
  ###########################################################################
  
  if (length(deg_genes_no_overlap_i) > 0) {
    
    random_test_i <- run_random_proximity_test(
      graph = g_ppi,
      deg_genes_no_overlap = deg_genes_no_overlap_i,
      disease_genes_net = disease_genes_net,
      n_perm = n_perm_random,
      seed = 123
    )
    
    degree_test_i <- run_degree_matched_proximity_test(
      graph = g_ppi,
      deg_genes_no_overlap = deg_genes_no_overlap_i,
      disease_genes_net = disease_genes_net,
      n_perm = n_perm_degree,
      bin_width = degree_bin_width,
      seed = 123
    )
    
    random_null_tables[[i]] <- data.frame(
      padj_cutoff = padj_i,
      lfc_cutoff = lfc_i,
      permutation = seq_along(random_test_i$null_distribution),
      null_type = "random",
      null_proximity = random_test_i$null_distribution,
      stringsAsFactors = FALSE
    )
    
    degree_null_tables[[i]] <- data.frame(
      padj_cutoff = padj_i,
      lfc_cutoff = lfc_i,
      permutation = seq_along(degree_test_i$degree_null_distribution),
      null_type = "degree_matched",
      null_proximity = degree_test_i$degree_null_distribution,
      stringsAsFactors = FALSE
    )
    
    #########################################################################
    # RWR
    #########################################################################
    
    rwr_all_i <- run_rwr_sensitivity(
      graph = g_ppi,
      disease_genes_net = disease_genes_net,
      deg_sig_symbol = deg_sig_symbol_i,
      deg_genes_no_overlap = deg_genes_no_overlap_i,
      restart_grid = restart_grid
    ) %>%
      mutate(
        padj_cutoff = padj_i,
        lfc_cutoff = lfc_i
      ) %>%
      relocate(padj_cutoff, lfc_cutoff, restart)
    
    rwr_all_tables[[i]] <- rwr_all_i
  }
  
  ###########################################################################
  # Summary row
  ###########################################################################
  
  summary_i <- data.frame(
    padj_cutoff = padj_i,
    lfc_cutoff = lfc_i,
    
    ppi_nodes = igraph::vcount(g_ppi),
    ppi_edges = igraph::ecount(g_ppi),
    
    lcc_nodes = lcc_stats$lcc_nodes,
    lcc_edges = lcc_stats$lcc_edges,
    lcc_fraction_nodes = lcc_stats$lcc_fraction_nodes,
    lcc_fraction_edges = lcc_stats$lcc_fraction_edges,
    
    degs = nrow(deg_sig_i),
    degs_symbol = length(deg_genes_symbol_i),
    degs_in_ppi = length(deg_genes_net_i),
    
    seed_genes_total = length(disease_genes),
    seed_genes_in_ppi = length(disease_genes_net),
    
    deg_seed_intersection = length(overlap_genes_i),
    non_overlapping_degs = length(deg_genes_no_overlap_i),
    
    random_observed_proximity = random_test_i$observed_proximity,
    random_null_mean = random_test_i$null_mean,
    random_null_sd = random_test_i$null_sd,
    random_z_score = random_test_i$z_score,
    random_empirical_p = random_test_i$empirical_p,
    
    degree_observed_proximity = random_test_i$observed_proximity,
    degree_null_mean = degree_test_i$degree_null_mean,
    degree_null_sd = degree_test_i$degree_null_sd,
    degree_z_score = degree_test_i$degree_z_score,
    degree_empirical_p = degree_test_i$degree_empirical_p,
    
    stringsAsFactors = FALSE
  )
  
  summary_tables[[i]] <- summary_i
}

###############################################################################
# 8. COMBINE RESULTS
###############################################################################

sensitivity_summary <- bind_rows(summary_tables) %>%
  arrange(padj_cutoff, lfc_cutoff)

deg_gene_sensitivity <- bind_rows(deg_gene_tables)

background_by_cutoff <- bind_rows(background_by_cutoff_tables)

rwr_all_sensitivity <- bind_rows(rwr_all_tables) %>%
  arrange(padj_cutoff, lfc_cutoff, restart, rank)

random_null_sensitivity <- bind_rows(random_null_tables)

degree_null_sensitivity <- bind_rows(degree_null_tables)

all_null_sensitivity <- bind_rows(
  random_null_sensitivity,
  degree_null_sensitivity
)


###############################################################################
# 9. MAIN RWR TOP 50 CANDIDATES
###############################################################################

# Main configuration selected based on strongest degree-matched proximity signal
padj_cutoff_main <- 0.05
lfc_cutoff_main <- 0.5
restart_main <- 0.7
top_n_main <- 50

rwr_top50_main <- rwr_all_sensitivity %>%
  filter(
    padj_cutoff == padj_cutoff_main,
    lfc_cutoff == lfc_cutoff_main,
    restart == restart_main
  ) %>%
  arrange(desc(propagation_score)) %>%
  distinct(gene_symbol, .keep_all = TRUE) %>%
  slice_head(n = top_n_main) %>%
  mutate(
    top_n = top_n_main,
    rank = row_number()
  ) %>%
  dplyr::select(
    padj_cutoff,
    lfc_cutoff,
    restart,
    top_n,
    rank,
    gene_symbol,
    logFC,
    padj,
    propagation_score
  )

# Sanity check
cat("\nNumber of main top candidates:", nrow(rwr_top50_main), "\n")


###############################################################################
# 10. ENRICHMENT OF MAIN TOP 50 CANDIDATES
###############################################################################

cat("\n============================================================\n")
cat("Running GO and Reactome enrichment for main top 50 candidates\n")
cat("============================================================\n")

candidate_symbols_main <- rwr_top50_main %>%
  pull(gene_symbol) %>%
  unique()

background_symbols_main <- background_by_cutoff %>%
  filter(
    padj_cutoff == padj_cutoff_main,
    lfc_cutoff == lfc_cutoff_main
  ) %>%
  pull(gene_symbol) %>%
  unique()

enrichment_top50_main <- run_enrichment_one(
  candidate_symbols = candidate_symbols_main,
  background_symbols = background_symbols_main,
  padj_cutoff = padj_cutoff_main,
  lfc_cutoff = lfc_cutoff_main,
  restart = restart_main,
  top_n = top_n_main
)

go_bp_top50_main <- enrichment_top50_main$go_bp
go_cc_top50_main <- enrichment_top50_main$go_cc
go_mf_top50_main <- enrichment_top50_main$go_mf
reactome_top50_main <- enrichment_top50_main$reactome

all_enrichment_top50_main <- bind_rows(
  go_bp_top50_main,
  go_cc_top50_main,
  go_mf_top50_main,
  reactome_top50_main
)


###############################################################################
# 11. PAPER TABLES
###############################################################################

paper_table_network_summary <- sensitivity_summary %>%
  mutate(
    random_proximity_result = paste0(
      round(random_observed_proximity, 3),
      " vs ",
      round(random_null_mean, 3),
      " ± ",
      round(random_null_sd, 3)
    ),
    degree_proximity_result = paste0(
      round(degree_observed_proximity, 3),
      " vs ",
      round(degree_null_mean, 3),
      " ± ",
      round(degree_null_sd, 3)
    ),
    random_empirical_p_label = ifelse(
      random_empirical_p <= 1 / (n_perm_random + 1),
      paste0("< ", signif(2 / (n_perm_random + 1), 3)),
      as.character(signif(random_empirical_p, 3))
    ),
    degree_empirical_p_label = ifelse(
      degree_empirical_p <= 1 / (n_perm_degree + 1),
      paste0("< ", signif(2 / (n_perm_degree + 1), 3)),
      as.character(signif(degree_empirical_p, 3))
    )
  ) %>%
  dplyr::select(
    padj_cutoff,
    lfc_cutoff,
    ppi_nodes,
    ppi_edges,
    lcc_nodes,
    lcc_edges,
    lcc_fraction_nodes,
    degs,
    degs_symbol,
    degs_in_ppi,
    seed_genes_total,
    seed_genes_in_ppi,
    deg_seed_intersection,
    non_overlapping_degs,
    random_proximity_result,
    random_z_score,
    random_empirical_p,
    random_empirical_p_label,
    degree_proximity_result,
    degree_z_score,
    degree_empirical_p,
    degree_empirical_p_label
  )

paper_table_top_candidates <- rwr_top50_main

paper_table_enrichment_top50 <- all_enrichment_top50_main %>%
  arrange(p.adjust) %>%
  dplyr::select(
    source,
    padj_cutoff,
    lfc_cutoff,
    restart,
    top_n,
    ID,
    Description,
    GeneRatio,
    BgRatio,
    pvalue,
    p.adjust,
    qvalue,
    geneID,
    Count,
    n_candidate_symbols,
    n_candidate_entrez,
    n_background_symbols,
    n_background_entrez
  )


###############################################################################
# 13. PRINT MAIN OUTPUTS
###############################################################################

cat("\n\n==================== PAPER NETWORK SUMMARY ====================\n")
print(paper_table_network_summary)

cat("\n\n==================== MAIN TOP 50 CANDIDATES ====================\n")
print(paper_table_top_candidates)

cat("\n\n==================== TOP 50 ENRICHMENT TERMS ====================\n")

if (nrow(paper_table_enrichment_top50) > 0) {
  print(
    paper_table_enrichment_top50 %>%
      group_by(source) %>%
      slice_head(n = 10) %>%
      ungroup()
  )
} else {
  cat("No significant GO or Reactome enrichment terms found for the main top 50 candidates.\n")
}



paper_table_enrichment_top50_main <- paper_table_enrichment_top50 %>%
  filter(padj_cutoff == 0.05, lfc_cutoff == 0.5) %>%
  group_by(source) %>%
  #slice_head(n = 10) %>%
  ungroup()

if (nrow(paper_table_enrichment_top50_main) > 0) {
  print(paper_table_enrichment_top50_main)
} else {
  cat("No significant GO or Reactome enrichment terms found for FDR < 0.05 and |log2FC| >= 0.5.\n")
}









###############################################################################
# 14. CROSS-DISEASE MODULE PROXIMITY ANALYSIS
###############################################################################
# Goal:
# Test whether GBM-associated TEP DEGs are preferentially closer to the GBM
# disease module than to alternative cancer disease modules.
#
# First comparison: GBM vs COADREAD.
###############################################################################

cat("\n============================================================\n")
cat("Running cross-disease module proximity analysis: GBM vs COADREAD\n")
cat("============================================================\n")


###############################################################################
# 14A. Load alternative disease seed genes
###############################################################################

seed_dir <- "C:/Users/stefa/OneDrive/Desktop/nuove investigazioni"

seed_files <- data.frame(
  disease_module = c(
    "COADREAD",
    "HCC",
    "ESCA"
  ),
  file_name = c(
    "IntOGen-DriverGenes_COADREAD.tsv",
    "IntOGen-DriverGenes_HCC.tsv",
    "IntOGen-DriverGenes_ESCA.tsv"
  ),
  stringsAsFactors = FALSE
)



seed_files <- data.frame(
  disease_module = c(
    "COADREAD",
    "HCC",
    "ESCA"
  ),
  file_name = c(
    "CRC.tsv",
    "HBC.tsv",
    "ESCA.tsv"
  ),
  stringsAsFactors = FALSE
)



seed_files <- data.frame(
  disease_module = c(
    "ASL"
  ),
  file_name = c(
    "ASL.tsv"
  ),
  stringsAsFactors = FALSE
)



load_seed_genes <- function(file_path) {
  
  seed_tbl <- read.delim(
    file_path,
    header = TRUE,
    check.names = FALSE
  )
  
  #if (!"Symbol" %in% colnames(seed_tbl)) {
  #  stop("Column 'Symbol' not found in seed file: ", file_path)
  #}
  
  #seed_genes <- unique(as.character(seed_tbl$Symbol))
  #seed_genes <- seed_genes[!is.na(seed_genes) & seed_genes != ""]
  
  #seed_genes <- seed_genes[!is.na(seed_genes) & seed_genes != ""]
  
  # DA COMMENTARE IN CASO
  seed_genes <- unique(as.character(seed_tbl$`Associated genes`))
}

alternative_disease_modules <- setNames(
  lapply(seq_len(nrow(seed_files)), function(i) {
    
    file_path_i <- file.path(seed_dir, seed_files$file_name[i])
    
    if (!file.exists(file_path_i)) {
      stop("Seed file not found: ", file_path_i)
    }
    
    load_seed_genes(file_path_i)
    
  }),
  seed_files$disease_module
)

###############################################################################
# 14B. Prepare main DEG query set
###############################################################################

padj_cutoff_main <- 0.05
lfc_cutoff_main <- 0.5
restart_main <- 0.7
top_n_main <- 50

if (exists("deg_gene_sensitivity")) {
  
  cat("\nUsing existing deg_gene_sensitivity object.\n")
  
  # Keep all significant DEGs mapped to the PPI.
  # Module-specific overlaps will be removed later, separately for each cancer.
  deg_query_main <- deg_gene_sensitivity %>%
    filter(
      padj_cutoff == padj_cutoff_main,
      lfc_cutoff == lfc_cutoff_main,
      in_ppi
    ) %>%
    pull(gene_symbol) %>%
    unique()
  
} else {
  
  cat("\ndeg_gene_sensitivity not found. Recomputing main DEG query set.\n")
  
  de_main <- run_deseq2_gbm_vs_healthy(
    counts = counts,
    colData = colData,
    condition = condition_of_interest,
    healthy_label = "Healthy",
    min_row_sum = min_row_sum
  )
  
  mapped_main <- map_degs_to_symbol(
    deg_table = de_main$res,
    genes_info = genes_info,
    padj_cutoff = padj_cutoff_main,
    lfc_cutoff = lfc_cutoff_main
  )
  
  deg_query_main <- mapped_main$deg_sig_symbol %>%
    pull(gene_symbol) %>%
    unique() %>%
    intersect(igraph::V(g_ppi)$name)
}

cat("\nTotal main DEGs in PPI:", length(deg_query_main), "\n")


###############################################################################
# 14C. Prepare disease modules
###############################################################################

disease_modules <- c(
  list(GBM = disease_genes),
  alternative_disease_modules
)

disease_module_tbl <- imap_dfr(disease_modules, function(seed_vec, disease_name) {
  
  seed_vec <- unique(as.character(seed_vec))
  seed_vec <- seed_vec[!is.na(seed_vec) & seed_vec != ""]
  
  seeds_in_ppi <- intersect(seed_vec, igraph::V(g_ppi)$name)
  
  data.frame(
    disease_module = disease_name,
    seed_genes_total = length(seed_vec),
    seed_genes_in_ppi = length(seeds_in_ppi),
    seed_genes_missing_from_ppi = length(setdiff(seed_vec, igraph::V(g_ppi)$name)),
    stringsAsFactors = FALSE
  )
})

print(disease_module_tbl)

###############################################################################
# 14D. Degree-matched seed sampling
###############################################################################
# This randomizes disease seed genes while keeping the GBM TEP DEG query set fixed.
# This asks:
# Are GBM TEP DEGs unusually close to this disease module compared with
# random disease modules of similar degree distribution?

sample_degree_matched_seed_genes <- function(seed_genes,
                                             degree_tbl,
                                             excluded_genes = character(0)) {
  
  seed_tbl <- degree_tbl %>%
    filter(gene_symbol %in% seed_genes)
  
  background_tbl <- degree_tbl %>%
    filter(!gene_symbol %in% excluded_genes)
  
  sampled <- c()
  
  for (bin_i in unique(seed_tbl$degree_bin)) {
    
    n_i <- sum(seed_tbl$degree_bin == bin_i)
    
    candidates_i <- background_tbl %>%
      filter(degree_bin == bin_i) %>%
      pull(gene_symbol) %>%
      setdiff(sampled)
    
    if (length(candidates_i) < n_i) {
      candidates_i <- background_tbl %>%
        pull(gene_symbol) %>%
        setdiff(sampled)
    }
    
    sampled_i <- sample(candidates_i, n_i, replace = FALSE)
    sampled <- c(sampled, sampled_i)
  }
  
  sampled
}


run_degree_matched_seed_module_test <- function(graph,
                                                query_genes,
                                                seed_genes,
                                                n_perm = 500,
                                                bin_width = 25,
                                                seed = 123) {
  
  set.seed(seed)
  
  query_genes <- intersect(unique(query_genes), igraph::V(graph)$name)
  seed_genes <- intersect(unique(seed_genes), igraph::V(graph)$name)
  
  if (length(query_genes) == 0) {
    stop("No query genes found in the PPI.")
  }
  
  if (length(seed_genes) == 0) {
    stop("No disease seed genes found in the PPI.")
  }
  
  observed_proximity <- compute_proximity(
    graph = graph,
    query_genes = query_genes,
    disease_genes = seed_genes
  )
  
  degree_tbl <- make_degree_bins(
    graph = graph,
    bin_width = bin_width
  )
  
  excluded_genes <- unique(c(
    query_genes,
    seed_genes
  ))
  
  null_proximity <- sapply(seq_len(n_perm), function(p) {
    
    if (p %% 10 == 0) {
      cat("Permutation", p, "of", n_perm, "\n")
    }
    
    random_seed_genes <- sample_degree_matched_seed_genes(
      seed_genes = seed_genes,
      degree_tbl = degree_tbl,
      excluded_genes = excluded_genes
    )
    
    compute_proximity(
      graph = graph,
      query_genes = query_genes,
      disease_genes = random_seed_genes
    )
  })
  
  z_score <- (
    observed_proximity - mean(null_proximity, na.rm = TRUE)
  ) / sd(null_proximity, na.rm = TRUE)
  
  empirical_p <- (
    sum(null_proximity <= observed_proximity, na.rm = TRUE) + 1
  ) / (sum(!is.na(null_proximity)) + 1)
  
  list(
    observed_proximity = observed_proximity,
    null_mean = mean(null_proximity, na.rm = TRUE),
    null_sd = sd(null_proximity, na.rm = TRUE),
    z_score = z_score,
    empirical_p = empirical_p,
    null_distribution = null_proximity
  )
}

###############################################################################
# 14E. Run cross-disease proximity tests
###############################################################################

n_perm_cross_disease <- 500

cross_disease_test_list <- imap(
  disease_modules,
  function(seed_vec, disease_name) {
    
    seeds_in_ppi <- intersect(
      unique(seed_vec),
      igraph::V(g_ppi)$name
    )
    
    # Compute overlap separately for the current disease module
    overlap_query_seed <- intersect(
      deg_query_main,
      seeds_in_ppi
    )
    
    # Remove only the overlap with the current module
    query_no_overlap <- setdiff(
      deg_query_main,
      seeds_in_ppi
    )
    
    cat("\nRunning disease module:", disease_name, "\n")
    cat("Total DEGs in PPI:", length(deg_query_main), "\n")
    cat("Seeds in PPI:", length(seeds_in_ppi), "\n")
    cat("DEG-seed overlap:", length(overlap_query_seed), "\n")
    cat("Query DEGs used:", length(query_no_overlap), "\n")
    
    test_i <- run_degree_matched_seed_module_test(
      graph = g_ppi,
      query_genes = query_no_overlap,
      seed_genes = seeds_in_ppi,
      n_perm = n_perm_cross_disease,
      bin_width = degree_bin_width,
      seed = 123
    )
    
    list(
      disease_module = disease_name,
      seeds_in_ppi = seeds_in_ppi,
      query_no_overlap = query_no_overlap,
      overlap_query_seed = overlap_query_seed,
      test = test_i
    )
  }
)



cross_disease_results <- imap_dfr(cross_disease_test_list, function(x, disease_name) {
  
  data.frame(
    disease_module = disease_name,
    padj_cutoff = padj_cutoff_main,
    lfc_cutoff = lfc_cutoff_main,
    query_degs_total = length(deg_query_main),
    query_seed_overlap = length(x$overlap_query_seed),
    query_degs_used = length(x$query_no_overlap),
    seed_genes_total = length(unique(disease_modules[[disease_name]])),
    seed_genes_in_ppi = length(x$seeds_in_ppi),
    observed_proximity = x$test$observed_proximity,
    degree_null_mean = x$test$null_mean,
    degree_null_sd = x$test$null_sd,
    degree_z_score = x$test$z_score,
    degree_empirical_p = x$test$empirical_p,
    stringsAsFactors = FALSE
  )
}) %>%
  arrange(degree_z_score)



cross_disease_null_distributions <- imap_dfr(cross_disease_test_list, function(x, disease_name) {
  
  data.frame(
    disease_module = disease_name,
    permutation = seq_along(x$test$null_distribution),
    null_proximity = x$test$null_distribution,
    stringsAsFactors = FALSE
  )
})

###############################################################################
# 14F. Add formatted paper table
###############################################################################

paper_table_cross_disease_proximity <- cross_disease_results %>%
  mutate(
    proximity_result = paste0(
      round(observed_proximity, 3),
      " vs ",
      round(degree_null_mean, 3),
      " ± ",
      round(degree_null_sd, 3)
    ),
    empirical_p_label = ifelse(
      degree_empirical_p <= 1 / (n_perm_cross_disease + 1),
      paste0("≤ ", signif(1 / (n_perm_cross_disease + 1), 3)),
      as.character(signif(degree_empirical_p, 3))
    )
  ) %>%
  dplyr::select(
    disease_module,
    seed_genes_total,
    seed_genes_in_ppi,
    query_degs_total,
    query_seed_overlap,
    query_degs_used,
    proximity_result,
    degree_z_score,
    degree_empirical_p,
    empirical_p_label
  )


###############################################################################
# 14H. Print outputs
###############################################################################

cat("\n\n==================== CROSS-DISEASE MODULE PROXIMITY ====================\n")
print(paper_table_cross_disease_proximity)













