# ============================================================
# Protist–Resource Bipartite Network Properties
# Study period: 2009–2015
#
# Purpose:
# Calculate sample-level network structure, network stability,
# robustness, and temporal properties for signed bipartite networks.
#
# Network groups:
# Bacteria, Fungi, Archaea, and Nematodes linked to Protists.
#
# Selected cross-group correlation cutoffs:
# Bacteria–Protists: 0.640
# Fungi–Protists: 0.760
# Archaea–Protists: 0.609
# Nematodes–Protists: 0.880
#
# Required input files (stored in data/):
#   sample_manifest.csv                 Sample IDs, treatment, year, block
#   sample_networks_signed.rds          Named list of 56 signed network matrices
#   community_abundance_metadata.rds    List containing metadata and
#                                       networked_abundance
#
# Matrix format:
# Rows are Protist nodes; columns are resource nodes.
# Positive and negative values represent signed associations; zero indicates
# no observed association.
#
# Usage: keep this script beside the data/ folder. Open it in RStudio
# and click Source once. Results are saved in output/ beside the script.
# Command line: Rscript network_properties_RStudio.R
#
# Cascade simulations use base R only.
# ============================================================

read_network_inputs <- function(data_dir) {
  required <- c("community_abundance_metadata.rds", "sample_manifest.csv",
                "sample_networks_signed.rds")
  missing <- required[!file.exists(file.path(data_dir, required))]
  if (length(missing)) {
    stop("Missing input files in ", data_dir, ": ", paste(missing, collapse = ", "))
  }

  manifest <- read.csv(file.path(data_dir, "sample_manifest.csv"),
                       stringsAsFactors = FALSE, check.names = FALSE)
  samples <- readRDS(file.path(data_dir, "sample_networks_signed.rds"))
  community <- readRDS(file.path(data_dir, "community_abundance_metadata.rds"))

  stopifnot(
    all(c("sample_id", "group", "year", "block") %in% names(manifest)),
    !anyDuplicated(manifest$sample_id),
    setequal(manifest$sample_id, names(samples)),
    is.list(community),
    all(c("metadata", "networked_abundance") %in% names(community)),
    all(c("sample_id", "group", "year", "block") %in% names(community$metadata)),
    identical(rownames(community$networked_abundance),
              as.character(community$metadata$sample_id)),
    setequal(community$metadata$sample_id, names(samples))
  )

  list(
    manifest = manifest,
    samples = samples[manifest$sample_id],
    community = community
  )
}

canonical_matrix <- function(x) x[if(nrow(x)) order(rownames(x)) else integer(), if(ncol(x)) order(colnames(x)) else integer(), drop = FALSE]
network_hash <- function(x) digest::digest(canonical_matrix(x), algo = "sha256")
sparse_bipartite_adjacency <- function(x) {
  nr <- nrow(x)
  nc <- ncol(x)
  nz <- which(x != 0, arr.ind = TRUE)
  ids <- c(rownames(x), colnames(x))
  Matrix::sparseMatrix(i = c(nz[, 1], nr + nz[, 2]),
                       j = c(nr + nz[, 2], nz[, 1]), x = rep(x[nz], 2),
                       dims = rep(nr + nc, 2), dimnames = list(ids, ids))
}

# Reachable connectance: proportion of cross-guild pairs connected by a path. ####
reachable_connectance <- function(binary) {
  p <- nrow(binary)
  r <- ncol(binary)
  edges <- which(binary != 0, arr.ind = TRUE)
  graph <- igraph::make_empty_graph(p + r, directed = FALSE)
  graph <- igraph::add_edges(graph, as.vector(t(cbind(edges[, 1], p + edges[, 2]))))
  components <- igraph::components(graph)
  consumers <- tabulate(components$membership[seq_len(p)], nbins = components$no)
  resources <- tabulate(components$membership[p + seq_len(r)], nbins = components$no)
  sum(consumers * resources) / (p * r)
}

# Sample-level network structure properties ####
sample_properties <- function(x) {
  x <- as.matrix(x)
  b <- 1 * (x != 0)
  p <- nrow(x)
  r <- ncol(x)
  n <- p + r
  links <- sum(b)
  stopifnot(links > 0, all(rowSums(b) > 0), all(colSums(b) > 0))
  degrees <- c(rowSums(b), colSums(b))
  strength <- sum(abs(x))
  adj <- as.matrix(sparse_bipartite_adjacency(x))
  c(
    Network_size = n,
    Network_connectivity = links,
    Average_K = 2 * links / n,
    Density = links / (p * r),
    Linkage_density = unname(bipartite::networklevel(
      b, index = "linkage density", weighted = TRUE)),
    Connectance = reachable_connectance(b),
    Protist_nodes = p, Other_nodes = r,
    Bacterial_nodes = sum(startsWith(colnames(x), "Bac")),
    Fungal_nodes = sum(startsWith(colnames(x), "Fun")),
    Archaeal_nodes = sum(startsWith(colnames(x), "Arc")),
    Nematode_nodes = sum(startsWith(colnames(x), "Nem")),
    Protist_degree = links / p, Other_degree = links / r,
    Protist_weighted_degree = strength / p, Other_weighted_degree = strength / r,
    Average_weighted_degree = 2 * strength / n,
    Maximal_K = max(degrees),
    Weighted_connectance = unname(bipartite::networklevel(
      abs(x), index = "weighted connectance")),
    Krackhardt_connectedness = as.numeric(sna::connectedness(abs(adj))),
    Web_asymmetry = (p - r) / n
  )
}

# Module structure and node roles ####
module_properties <- function(x) {
  x <- as.matrix(x)
  seed <- strtoi(substr(network_hash(x), 1, 7), 16L)
  stability_rng(seed)
  modules <- MENA::module(sparse_bipartite_adjacency(x), methods = "greedy",
                          absolute = TRUE, zi.threshold = 2.5, Pi.threshold = 0.62)
  nodes <- modules$node
  hubs <- nodes$ID[nodes$zi > 2.5 & nodes$Pi <= 0.62]
  stopifnot(setequal(hubs, nodes$ID[nodes$Classification == "Module.hubs"]))
  nodf <- vegan::nestednodf(1 * (x != 0), order = TRUE, weighted = FALSE)
  list(metrics = c(Modularity_greedy = modules$module$Modularity,
                   NODF = unname(nodf$statistic[3]),
                   Key_nodes = sum(nodes$Classification %in%
                                     c("Module.hubs", "Network.hubs", "Connectors"))),
       module_hubs = hubs, nodes = nodes)
}

# Guild-level network properties ####
# The transposed web has Protists as rows and resources as columns.
guild_properties <- function(x, index = c("partner diversity", "niche overlap",
                                            "functional complementarity")) {
  web <- t(1 * (as.matrix(x) != 0))
  bipartite::grouplevel(web, index = index, level = "both", weighted = TRUE,
                        empty.web = TRUE, dist = "horn", CCfun = mean,
                        logbase = "e", normalise = TRUE, extinctmethod = "r",
                        nrep = 100, fcweighted = TRUE, fcdist = "euclidean")
}

extended_guild_properties <- function(x) {
  binary <- 1 * (as.matrix(x) != 0)
  id <- network_hash(binary)
  indices <- c("number of species", "mean number of links", "mean number of shared partners",
               "cluster coefficient", "weighted cluster coefficient", "niche overlap",
               "togetherness", "V ratio", "discrepancy", "partner diversity",
               "functional complementarity", "generality", "vulnerability")
  seed <- function(bundle) {
    stability_rng(strtoi(substr(digest::digest(paste(id, bundle), algo = "sha256"),
                                1, 7), 16L))
  }
  seed("basic")
  basic <- guild_properties(x, indices)
  seed("C_score")
  score <- guild_properties(x, "C score")
  seed("degree_distribution")
  distribution <- bipartite::degreedistr(t(binary), level = "both",
                                         plot.it = FALSE, pure.call = FALSE)
  list(basic = basic, C_score = score, degree_distribution = distribution)
}

# Robustness to random node removal ####
extinction_properties <- function(x) {
  binary <- 1 * (as.matrix(x) != 0)
  id <- network_hash(binary)
  nrep <- 100L
  directions <- c(Pro = "lower", Other = "higher")
  lapply(directions, function(participant) {
    seed <- strtoi(substr(digest::digest(paste(id, participant, nrep),
                                           algo = "sha256"), 1, 7), 16L)
    stability_rng(seed)
    curve <- bipartite::second.extinct(binary, participant = participant,
                                       method = "random", nrep = nrep, details = FALSE)
    list(AUC = as.numeric(bipartite::robustness(curve)), curve = curve)
  })
}

# Summarise extinction curves by guild ####
# Supply the output of extinction_properties() for this same matrix.
guild_extinction <- function(x, extinction) {
  id <- network_hash(1 * (as.matrix(x) != 0))
  key <- paste(id, "extinction")
  stability_rng(strtoi(substr(digest::digest(key, algo = "sha256"), 1, 7), 16L))
  curves <- list(HL = extinction$Pro$curve, LL = extinction$Other$curve)
  curves$HL <- curves$HL[, c(1, 3, 2), drop = FALSE]
  colnames(curves$HL) <- c("no", "ext.lower", "ext.higher")
  class(curves$HL) <- "bipartite"
  attr(curves$HL, "exterminated") <- "higher"
  lapply(curves, function(curve) {
    stopifnot(attr(curve, "exterminated") == "higher")
    auc <- bipartite::robustness(curve)
    slope <- bipartite::slope.bipartite(curve, plot.it = FALSE)
    c(robustness = as.numeric(auc), extinction_slope = as.numeric(slope))
  })
}

# Network vulnerability based on loss of global efficiency ####
stability_rng <- function(seed) {
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(seed)
}

efficiency_explicit <- function(g) {
  if (igraph::vcount(g) < 2L) return(NA_real_)
  as.numeric(igraph::global_efficiency(g,weights=NA,directed=FALSE))
}

vulnerability_properties <- function(x) {
  adj <- as.matrix(sparse_bipartite_adjacency(as.matrix(x)))
  graph <- igraph::graph_from_adjacency_matrix(adj != 0, mode = "undirected", diag = FALSE)
  efficiency <- efficiency_explicit(graph)
  n <- igraph::vcount(graph)
  if (n < 3L || !is.finite(efficiency) || efficiency <= 0) {
    return(c(Vulnerability_max = NA_real_, Vulnerability_mean = NA_real_,
             Invulnerability = NA_real_))
  }
  loss <- vapply(seq_len(n), function(i) {
    (efficiency - efficiency_explicit(igraph::delete_vertices(graph, i))) / efficiency
  }, numeric(1))
  c(Vulnerability_max = max(loss), Vulnerability_mean = mean(loss),
    Invulnerability = 1 - max(loss))
}

# Natural connectivity under node removal ####
nc_bipartite<-function(x) {
 # The spectrum of [0 B; B' 0] is +/-singular_values(B), plus zeros.
 # This is exactly the original binary-adjacency natural connectivity definition.
 x<-1*(x!=0);N<-sum(dim(x));if(N==0L)return(NA_real_)
 if(min(dim(x))==0L||!any(x!=0))return(0)
 s<-svd(x,nu=0,nv=0)$d;m<-max(s)
 m+log((N-2*length(s))*exp(-m)+sum(exp(s-m))+sum(exp(-s-m)))-log(N)
}

natural_connectivity <- function(x, proportions = (2:18) / 20) {
  x <- as.matrix(x)
  b <- 1 * (x != 0)
  n <- sum(dim(b))
  nrep <- 100L
  seed_key <- paste("natural_connectivity", network_hash(x), nrep, sep = "|")
  stability_rng(strtoi(substr(digest::digest(seed_key, algo = "sha256"), 1, 7), 16L))
  orders <- replicate(nrep, sample.int(n, n, replace = FALSE))
  counts <- as.integer(round(proportions * n))
  values <- matrix(NA_real_, length(counts), nrep)
  for (r in seq_len(nrep)) {
    for (j in seq_along(counts)) {
      keep <- rep(TRUE, n)
      keep[orders[seq_len(counts[j]), r]] <- FALSE
      y <- b[keep[seq_len(nrow(b))], keep[nrow(b) + seq_len(ncol(b))], drop = FALSE]
      values[j, r] <- nc_bipartite(y)
    }
  }
  data.frame(proportion = proportions, value = rowMeans(values),
             simulation_sd = apply(values, 1, sd))
}

# Pure-R replacement for the original stability_cascade.cpp ####
# The algorithm preserves the original cascade definition:
# 1. Remove the requested primary nodes.
# 2. In each round, identify all surviving nodes whose remaining strength <= 0.
# 3. Remove those nodes simultaneously, then repeat until no further failures occur.
#
# absolute = FALSE: use signed edge weights (positive and negative values can cancel).
# absolute = TRUE: use absolute edge weights.
#
# The batch function uses one random permutation per replicate. Deletion sets at
# different values of `counts` are nested prefixes of that same permutation.

cascade_replay_R <- function(x, removed = integer(), absolute = FALSE) {
  x <- as.matrix(x)
  storage.mode(x) <- "double"

  nr <- nrow(x)
  nc <- ncol(x)
  n <- nr + nc

  if (anyNA(x) || any(!is.finite(x))) {
    stop("x must contain only finite, non-missing values.")
  }

  removed <- as.integer(removed)
  if (anyNA(removed) || any(removed < 1L | removed > n)) {
    stop("Invalid deletion index.")
  }

  alive <- rep(TRUE, n)
  alive[unique(removed)] <- FALSE
  rounds <- 0L

  # Store each node's neighbors and corresponding edge weights once.
  neighbors <- vector("list", n)
  weights <- vector("list", n)

  for (i in seq_len(nr)) {
    jj <- which(x[i, ] != 0)
    neighbors[[i]] <- nr + jj
    weights[[i]] <- x[i, jj]
  }

  for (j in seq_len(nc)) {
    ii <- which(x[, j] != 0)
    neighbors[[nr + j]] <- ii
    weights[[nr + j]] <- x[ii, j]
  }

  repeat {
    alive_nodes <- which(alive)
    dead <- integer()

    for (u in alive_nodes) {
      nb <- neighbors[[u]]
      if (length(nb) == 0L) {
        dead <- c(dead, u)
        next
      }

      keep <- alive[nb]
      if (!any(keep)) {
        dead <- c(dead, u)
        next
      }

      w <- weights[[u]][keep]
      strength <- if (absolute) sum(abs(w)) else sum(w)

      if (strength <= 0) {
        dead <- c(dead, u)
      }
    }

    if (length(dead) == 0L) break

    # Simultaneous removal: do not update `alive` inside the node loop.
    alive[dead] <- FALSE
    rounds <- rounds + 1L

    if (rounds > n) {
      stop("Cascade failed monotone-removal termination bound.")
    }
  }

  c(
    pro = sum(alive[seq_len(nr)]),
    other = sum(alive[nr + seq_len(nc)]),
    rounds = rounds
  )
}


cascade_batch_R <- function(x, pool, counts, nrep = 100L) {
  x <- as.matrix(x)
  pool <- as.integer(pool)
  counts <- as.integer(counts)
  nrep <- as.integer(nrep)

  n <- sum(dim(x))

  if (anyNA(pool) || any(pool < 1L | pool > n) || anyDuplicated(pool)) {
    stop("pool must contain unique, valid 1-based node indices.")
  }
  if (anyNA(counts) || any(counts < 0L)) {
    stop("counts must contain non-negative integers.")
  }
  if (length(nrep) != 1L || is.na(nrep) || nrep < 1L) {
    stop("nrep must be a positive integer.")
  }

  np <- length(counts)

  # One permutation per replicate; each deletion level uses a nested prefix.
  orders <- matrix(NA_integer_, nrow = length(pool), ncol = nrep)
  for (r in seq_len(nrep)) {
    if (length(pool) > 0L) {
      orders[, r] <- pool[sample.int(length(pool))]
    }
  }

  # Columns: count index, replicate, mode, surviving protists,
  # surviving resource nodes, cascade rounds.
  result <- matrix(NA_integer_, nrow = np * nrep * 2L, ncol = 6L)
  z <- 0L

  for (j in seq_len(np)) {
    for (r in seq_len(nrep)) {
      for (mode in 0:1) {
        z <- z + 1L
        result[z, 1:3] <- c(j, r, mode)

        if (counts[j] > length(pool)) next

        removed <- if (counts[j] == 0L) {
          integer()
        } else {
          orders[seq_len(counts[j]), r]
        }

        ans <- cascade_replay_R(x, removed, absolute = (mode == 1L))
        result[z, 4:6] <- as.integer(ans)
      }
    }
  }

  baseline <- matrix(NA_integer_, nrow = 2L, ncol = 3L)
  for (mode in 0:1) {
    baseline[mode + 1L, ] <- as.integer(
      cascade_replay_R(x, integer(), absolute = (mode == 1L))
    )
  }

  list(
    replicates = result,
    orders = orders,
    baseline = baseline
  )
}


# Keep the original call structure in cascade_properties(), but use pure R.
cascade_kernel <- function() {
  cascade_batch_R
}

# Cascade failure and node-removal simulations ####
cascade_properties <- function(x, module_hubs) {
  x <- as.matrix(x)
  id <- network_hash(x)
  n <- sum(dim(x))
  pool <- match(module_hubs, c(rownames(x), colnames(x)))
  stopifnot(!anyNA(pool))
  batch <- cascade_kernel()
  survival <- function(nodes, counts, policy) {
    nrep <- 100L
    seed_key <- paste(id, policy, nrep, sep = "|")
    stability_rng(strtoi(substr(digest::digest(seed_key, algo = "sha256"), 1, 7), 16L))
    result <- batch(x, as.integer(nodes), as.integer(counts), nrep)$replicates
    vapply(seq_along(counts), function(j) {
      if (counts[j] > length(nodes)) return(NA_real_)
      rows <- result[result[, 1] == j & result[, 3] == 1, , drop = FALSE]
      mean((rows[, 4] + rows[, 5]) / n)
    }, numeric(1))
  }
  c(Global_random_abs50 = survival(seq_len(n), round(0.5 * n), "random_remove_All_p50"),
    setNames(survival(pool, 1:20, "target_Module_hubs_counts1_20"),
             sprintf("target_abs_k%02d", 1:20)))
}

stability_properties <- function(x) {
  modules <- module_properties(x)
  auc <- extinction_properties(x)
  c(modules$metrics, Robustness_remove_Pro = auc$Pro$AUC,
    Robustness_remove_Other = auc$Other$AUC, vulnerability_properties(x),
    Natural_connectivity_p50 = natural_connectivity(x, 0.5)$value,
    cascade_properties(x, modules$module_hubs))
}

# Temporal properties using rolling three-year windows ####
temporal_properties <- function(community) {
  meta <- community$metadata
  abundance <- community$networked_abundance
  plots <- split(meta, list(meta$group, meta$block), drop = TRUE)

  lapply(plots, function(plot) {
    plot <- plot[order(plot$year), ]
    stopifnot(identical(as.integer(plot$year), 2009:2015))
    a <- abundance[plot$sample_id, , drop = FALSE]

    # Calculate only rolling three-year windows.
    k <- 3L
    windows <- do.call(rbind, lapply(seq_len(nrow(a) - k + 1L), function(first) {
      ids <- first + seq_len(k) - 1L
      x <- a[ids, , drop = FALSE]
      counts <- colSums(x > 0)
      union <- sum(counts > 0)
      data.frame(
        k = k,
        year = plot$year[max(ids)],
        Node_persistence = if (union > 0) sum(counts == k) / union else NA_real_,
        Compositional_stability = if (sum(x) > 0)
          sqrt(k * sum(apply(x, 2, min)) / sum(x)) else NA_real_
      )
    }))

    windows
  })
}

# Additional network indices ####
# newnetindex() accepts a square adjacency matrix.
# new.bipartite.index() accepts a bipartite web.
# Optional dependencies for newnetindex(): brainGraph and sna.
newnetindex <- function(assmc, absolute = TRUE, fast = FALSE, complexity = FALSE) 
{
  require(igraph)
  require(sna)
  require(brainGraph)
  
  assmc[is.na(assmc)] <- 0
  diag(assmc) <- 0
  assmc <- assmc[, colSums(assmc != 0) > 0]
  assmc <- assmc[rowSums(assmc != 0) > 0, ]
  
  # 基础指标计算
  net.edgen <- sum(abs(assmc[upper.tri(assmc)]) > 0)
  pos.edge <- sum(assmc[upper.tri(assmc)] > 0)
  neg.edge <- sum(assmc[upper.tri(assmc)] < 0)
  
  if (neg.edge != 0) {
    edge.ratio <- pos.edge / neg.edge
  } else {
    edge.ratio <- -1
  }
  edge.ratio_1 <- pos.edge / (neg.edge + pos.edge)
  
  if (absolute) {
    amg <- abs(as.matrix(assmc))
  } else {
    amg <- as.matrix(assmc)
  }
  
  ag <- igraph::graph_from_adjacency_matrix(
    adjmatrix = amg, 
    mode = "undirected", 
    weighted = TRUE, 
    diag = FALSE
  )
  
  nod.name <- igraph::V(ag)$name
  
  # 初始化所有指标为默认值
  net.noden <- nrow(assmc)
  net.deg <- 0
  net.wdeg <- 0
  net.cc <- 0
  net.w.cc <- 0
  net.meandis <- 0
  net.centdeg.max <- 0
  nod.maxdeg <- ""
  net.centdeg <- 0
  net.centbt.max <- 0
  nod.maxbetw <- ""
  net.centbt <- 0
  net.strcent.max <- 0
  nod.maxstrcent <- ""
  net.strcent <- 0
  net.centev.max <- 0
  nod.maxcentev <- ""
  net.centev <- 0
  net.transit <- 0
  net.connect <- 0
  net.keff <- 0
  net.eff <- 0
  net.density <- 0
  net.diam.wt <- 0
  net.plr2 <- 0
  
  # 节点属性初始化
  nod.deg <- numeric(length(nod.name))
  nod.wdeg <- numeric(length(nod.name))
  nod.betw <- numeric(length(nod.name))
  nod.strcent <- numeric(length(nod.name))
  nod.centev <- numeric(length(nod.name))
  nod.transit <- numeric(length(nod.name))
  nod.w.transit <- numeric(length(nod.name))
  nod.eff <- numeric(length(nod.name))
  
  if (complexity) {
    # complexity=TRUE时，只计算指定的5个指标
    
    # 1. 总链接数 (Total links)
    # 已经在前面计算了: net.edgen
    
    # 2. 平均度 (Average degree)
    centr.deg <- igraph::centr_degree(ag, mode = "all", loops = FALSE, normalized = TRUE)
    nod.deg <- centr.deg$res
    net.deg <- mean(nod.deg, na.rm = TRUE)
    
    # 3. 平均聚类系数 (Average clustering coefficient)
    nod.transit <- igraph::transitivity(ag, type = "local")
    net.cc <- mean(nod.transit, na.rm = TRUE)
    
    # 4. 密度 (Density)
    net.density <- igraph::edge_density(ag, loops = FALSE)
    
    # 5. 连通性 (Krackhardt Connectedness) - 只有在fast=FALSE时才计算
    if (!fast) {
      net.connect <- sna::connectedness(amg)
    }
    
  } else {
    # complexity=FALSE时，计算所有指标（根据fast参数决定是否跳过耗时计算）
    
    # 1. 度中心性相关
    centr.deg <- igraph::centr_degree(ag, mode = "all", loops = FALSE, normalized = TRUE)
    nod.deg <- centr.deg$res
    net.centdeg <- centr.deg$centralization
    net.centdeg.max <- max(nod.deg, na.rm = TRUE)
    nod.maxdeg <- paste(nod.name[which(nod.deg == net.centdeg.max)], collapse = ";")
    net.deg <- mean(nod.deg, na.rm = TRUE)
    
    # 2. 加权度
    nod.wdeg <- igraph::strength(ag, mode = "all", loops = FALSE)
    net.wdeg <- mean(nod.wdeg, na.rm = TRUE)
    
    # 3. 聚类系数
    nod.transit <- igraph::transitivity(ag, type = "local")
    net.cc <- mean(nod.transit, na.rm = TRUE)
    nod.w.transit <- igraph::transitivity(ag, type = "weighted")
    net.w.cc <- mean(nod.w.transit, na.rm = TRUE)
    net.transit <- igraph::transitivity(ag, type = "global")
    
    # 4. 密度
    net.density <- igraph::edge_density(ag, loops = FALSE)
    
    # 5. 平均距离
    net.meandis <- igraph::mean_distance(ag, directed = FALSE)
    
    # 6. 中间中心性
    centr.betw <- igraph::centr_betw(ag, directed = FALSE, normalized = TRUE)
    nod.betw <- centr.betw$res
    net.centbt <- centr.betw$centralization
    net.centbt.max <- max(nod.betw, na.rm = TRUE)
    nod.maxbetw <- paste(nod.name[which(nod.betw == net.centbt.max)], collapse = ";")
    
    # 7. 特征向量中心性
    centr.eig <- igraph::centr_eigen(ag, directed = FALSE, normalized = TRUE)
    nod.centev <- centr.eig$vector
    net.centev <- centr.eig$centralization
    net.centev.max <- max(nod.centev, na.rm = TRUE)
    nod.maxcentev <- paste(nod.name[which(nod.centev == net.centev.max)], collapse = ";")
    
    # 8. 应力中心性（耗时计算）
    if (!fast) {
      nod.strcent <- sna::stresscent(amg, gmode = "graph", diag = FALSE, cmode = "undirected")
      net.strcent.max <- max(nod.strcent, na.rm = TRUE)
      nod.maxstrcent <- paste(nod.name[which(nod.strcent == net.strcent.max)], collapse = ";")
      net.strcent <- sna::centralization(amg, sna::stresscent, mode = "graph", 
                                         diag = FALSE, normalize = TRUE, cmode = "undirected")
    }
    
    # 9. 连通性（耗时计算）
    if (!fast) {
      net.connect <- sna::connectedness(amg)
    }
    
    # 10. 局部效率（耗时计算）
    if (!fast) {
      nod.eff <- brainGraph::efficiency(ag, type = "local", use.parallel = TRUE)
    }
    
    # 11. 全局效率（耗时计算）
    if (!fast) {
      net.eff <- brainGraph::efficiency(ag, type = "global", use.parallel = TRUE)
    }
    
    # 12. Krackhardt效率（耗时计算）
    if (!fast) {
      net.keff <- sna::efficiency(amg, diag = FALSE)
    }
    
    # 13. 直径
    net.diam.wt <- igraph::diameter(ag, directed = FALSE)
    
    # 14. 幂律分布拟合（耗时计算）
    if (!fast) {
      fitpowerlaw <- function(graph) {
        d <- igraph::degree(graph, mode = "all")
        dd <- igraph::degree_distribution(graph, mode = "all", 
                                          loops = FALSE, cumulative = FALSE)
        degree <- 1:max(d)
        probability <- dd[-1]
        nonzero.position <- which(probability != 0)
        probability <- probability[nonzero.position]
        degree <- degree[nonzero.position]
        reg <- lm(log(probability) ~ log(degree))
        cozf <- coef(reg)
        R.square <- summary(reg)$r.squared
        list(R.square = R.square)
      }
      net.plr2 <- fitpowerlaw(ag)$R.square
    }
  }
  
  # 构建结果数据框
  net.att <- data.frame(
    NetworkIndex = c(
      "Total nodes", "Total links", "Positive links", "Negative links", 
      "edge ratio pos to neg", "edge ratio of pos", "R squared of power-law", 
      "Average degree", "Average weighted degree", 
      "Average clustering coefficient", "Average weighted clustering coefficient", 
      "Average path distance", "Maximal degree", "Nodes with max degree", 
      "Centralization of degree", "Maximal betweenness", "Nodes with max betweenness", 
      "Centralization of betweenness", "Maximal stress centrality", 
      "Nodes with max stress centrality", "Centralization of stress centrality", 
      "Maximal eigenvector centrality", "Nodes with max eigenvector centrality", 
      "Centralization of eigenvector centrality", "Transitivity", 
      "Krackhardt Connectedness", "Krackhardt Efficiency", "Efficiency", 
      "Density", "network weighted diameter"
    ), 
    Value = c(
      net.noden, net.edgen, pos.edge, neg.edge, edge.ratio, edge.ratio_1, 
      net.plr2, net.deg, net.wdeg, net.cc, net.w.cc, net.meandis, 
      net.centdeg.max, nod.maxdeg, net.centdeg, net.centbt.max, nod.maxbetw, 
      net.centbt, net.strcent.max, nod.maxstrcent, net.strcent, 
      net.centev.max, nod.maxcentev, net.centev, net.transit, net.connect, 
      net.keff, net.eff, net.density, net.diam.wt
    ), 
    stringsAsFactors = FALSE
  )
  
  # 构建节点属性数据框
  nod.att <- data.frame(
    Degree = nod.deg, 
    Weighted.degree = nod.wdeg, 
    Betweenness = nod.betw, 
    Stress.centrality = nod.strcent, 
    Eigenvector.centrality = nod.centev, 
    Cluster.coefficient = nod.transit, 
    Local.efficiency = nod.eff, 
    stringsAsFactors = FALSE
  )
  
  # 如果complexity=TRUE，确保只返回5个指标对应的列
  if (complexity) {
    # 找到对应的行索引
    target_rows <- c("Total links", "Average degree", "Average clustering coefficient", 
                     "Density", "Krackhardt Connectedness")
    
    # 检查哪些指标存在
    available_rows <- net.att$NetworkIndex[net.att$NetworkIndex %in% target_rows]
    
    # 只保留这5个指标
    net.att <- net.att[net.att$NetworkIndex %in% target_rows, ]
    
    # 按目标顺序排序
    net.att <- net.att[match(target_rows, net.att$NetworkIndex), ]
  }
  
  list(network = net.att, node = nod.att)
}

new.bipartite.index <- function(web, index = "ALLBUTDD", level = "both", weighted = TRUE,
                                ISAmethod = "Bluethgen", SAmethod = "Bluethgen", extinctmethod = "r",
                                nrep = 100, CCfun = median, dist = "horn", normalise = TRUE,
                                empty.web = TRUE, logbase = "e", intereven = "prod",
                                H2_integer = TRUE, fcweighted = TRUE, fcdist = "euclidean",
                                legacy = FALSE, modular = FALSE, group.number = FALSE,
                                complexity = FALSE) {
  
  bipartite_krackhardt_connectedness <- function(adj_matrix) {
    if (!is.matrix(adj_matrix)) stop("输入必须是矩阵")
    if (nrow(adj_matrix) == 0 || ncol(adj_matrix) == 0) return(0)
    
    nA <- nrow(adj_matrix)
    nB <- ncol(adj_matrix)
    
    full_adj <- matrix(0, nrow = nA + nB, ncol = nA + nB)
    
    full_adj[1:nA, (nA + 1):(nA + nB)] <- as.matrix(adj_matrix)
    full_adj[(nA + 1):(nA + nB), 1:nA] <- t(as.matrix(adj_matrix))
    
    g <- igraph::graph_from_adjacency_matrix(full_adj, mode = "undirected")
    reachability <- igraph::distances(g, mode = "all")
    
    A_nodes <- 1:nA
    B_nodes <- (nA + 1):(nA + nB)
    
    total_pairs <- nA * nB * 2
    
    connected_pairs <- sum(!is.infinite(reachability[A_nodes, B_nodes])) +
      sum(!is.infinite(reachability[B_nodes, A_nodes]))
    
    if (total_pairs == 0) return(0)
    
    return(connected_pairs / total_pairs)
  }
  
  flatten_grouplevel_output <- function(outg) {
    if (is.list(outg)) {
      if (length(outg) >= 2) {
        SEQ <- seq(1, 2 * length(outg[[1]]), by = 2)
        sorted.outg <- c(outg[[1]], outg[[2]])
        outg <- sorted.outg[order(c(SEQ, SEQ + 1))]
      } else {
        outg <- unlist(outg)
      }
    } else {
      outg <- unlist(outg)
    }
    
    return(outg)
  }
  
  standardise_group_output <- function(outg, template_names) {
    template <- setNames(rep(NA_real_, length(template_names)), template_names)
    
    if (is.null(outg)) {
      return(template)
    }
    
    outg <- flatten_grouplevel_output(outg)
    
    if (length(outg) == 0) {
      return(template)
    }
    
    outg_numeric <- suppressWarnings(as.numeric(outg))
    names(outg_numeric) <- names(outg)
    
    if (!is.null(names(outg_numeric))) {
      direct_match <- intersect(names(template), names(outg_numeric))
      template[direct_match] <- outg_numeric[direct_match]
      
      still_missing <- names(template)[is.na(template)]
      
      normalise_name <- function(x) {
        x <- tolower(x)
        x <- gsub("[^a-z0-9]+", ".", x)
        x <- gsub("^\\.|\\.$", "", x)
        return(x)
      }
      
      template_key <- normalise_name(names(template))
      outg_key <- normalise_name(names(outg_numeric))
      
      for (i in seq_along(template)) {
        if (is.na(template[i])) {
          hit <- which(outg_key == template_key[i])
          if (length(hit) >= 1) {
            template[i] <- outg_numeric[hit[1]]
          }
        }
      }
    }
    
    if (all(is.na(template)) && length(outg_numeric) == length(template)) {
      template[] <- outg_numeric
    }
    
    return(template)
  }
  
  if (is.data.frame(web)) {
    web <- as.matrix(web)
  }
  
  if (!is.matrix(web)) {
    stop("web 必须是 matrix 或 data.frame。")
  }
  
  if (empty.web) {
    web <- empty(web)
  }
  
  if (NROW(web) < 2 | NCOL(web) < 2) {
    warning("Web is really too small to calculate any reasonable index. You will get the values nonetheless, but I wouldn't put any faith in them!")
  }
  
  allindex <- c(
    "number of species",
    "Density",
    "Connectance",
    "web asymmetry",
    "cluster coefficient",
    "mean number of shared partners",
    "nestedness",
    "NODF",
    "weighted nestedness",
    "ISA",
    "SA",
    "niche overlap",
    "weighted cluster coefficient",
    "modularity",
    "weighted NODF",
    "partner diversity",
    "linkage density",
    "weighted connectance",
    "functional complementarity",
    "H2"
  )
  
  allowed.index <- c(
    allindex,
    "ALL",
    "ALLBUTDD",
    "info",
    "quantitative",
    "binary",
    "topology",
    "networklevel"
  )
  
  wrong.name <- which(is.na(pmatch(index, allowed.index)))
  
  if (length(wrong.name) > 0) {
    stop(
      "You selected an index that is not available: ",
      paste(index[wrong.name], collapse = ", ")
    )
  }
  
  if (length(index) == 1 && !index %in% allindex) {
    index <- switch(index,
                    ALL = allindex,
                    
                    ALLBUTDD = allindex,
                    
                    info = c(
                      "number of species",
                      "Density",
                      "Connectance",
                      "web asymmetry"
                    ),
                    
                    quantitative = c(
                      "weighted cluster coefficient",
                      "modularity",
                      "weighted nestedness",
                      "weighted NODF",
                      "functional complementarity",
                      "partner diversity",
                      "H2",
                      "linkage density",
                      "weighted connectance",
                      "niche overlap"
                    ),
                    
                    binary = c(
                      "number of species",
                      "Density",
                      "Connectance",
                      "nestedness",
                      "cluster coefficient"
                    ),
                    
                    topology = c(
                      "number of species",
                      "Density",
                      "Connectance",
                      "web asymmetry",
                      "cluster coefficient",
                      "nestedness",
                      "NODF"
                    ),
                    
                    networklevel = c(
                      "number of species",
                      "Density",
                      "Connectance",
                      "web asymmetry",
                      "cluster coefficient",
                      "modularity",
                      "nestedness",
                      "NODF",
                      "weighted NODF",
                      "ISA",
                      "SA",
                      "linkage density",
                      "weighted connectance",
                      "H2"
                    ),
                    
                    stop("Your index is not recognised! Typo? Check help for options!", call. = FALSE)
    )
  }
  
  index <- unique(index)
  
  if (legacy == FALSE) {
    
    out <- list()
    
    if ("number of species" %in% index) {
      out$"number of species" <- sum(dim(web))
    }
    
    if ("Density" %in% index) {
      suppressWarnings(
        out$Density <- sum(web > 0) / prod(dim(web))
      )
    }
    
    if ("Connectance" %in% index) {
      out$Connectance <- bipartite_krackhardt_connectedness(web)
    }
    
    if ("web asymmetry" %in% index) {
      out$"web asymmetry" <- (NCOL(web) - NROW(web)) / sum(dim(web))
    }
    
    LD_q <- NA_real_
    weighted_connectance_q <- NA_real_
    
    if (complexity) {
      if (!logbase %in% c("e", "2", 2)) {
        stop("logbase 只能是 'e'、'2' 或 2。")
      }
      
      preytot.mat <- matrix(
        rep(colSums(web), NROW(web)),
        NROW(web),
        byrow = TRUE
      )
      
      preyprop.mat <- web / preytot.mat
      
      predtot.mat <- matrix(
        rep(rowSums(web), NCOL(web)),
        NROW(web),
        byrow = FALSE
      )
      
      predprop.mat <- web / predtot.mat
      
      if (logbase == 2 | logbase == "2") {
        H_Nk <- apply(preyprop.mat, 2, function(x) {
          -sum(x * log2(x), na.rm = TRUE)
        })
        
        H_Pk <- apply(predprop.mat, 1, function(x) {
          -sum(x * log2(x), na.rm = TRUE)
        })
        
        n_Nk <- ifelse(colSums(web) != 0, 2^H_Nk, 0)
        n_Pk <- ifelse(rowSums(web) != 0, 2^H_Pk, 0)
      }
      
      if (logbase == "e") {
        H_Nk <- apply(preyprop.mat, 2, function(x) {
          -sum(x * log(x), na.rm = TRUE)
        })
        
        H_Pk <- apply(predprop.mat, 1, function(x) {
          -sum(x * log(x), na.rm = TRUE)
        })
        
        n_Nk <- ifelse(colSums(web) != 0, exp(H_Nk), 0)
        n_Pk <- ifelse(rowSums(web) != 0, exp(H_Pk), 0)
      }
      
      if (sum(web) > 0) {
        V <- sum(rowSums(web) / sum(web) * n_Pk)
        G <- sum(colSums(web) / sum(web) * n_Nk)
        
        LD_q <- 0.5 * (V + G)
        weighted_connectance_q <- LD_q / sum(dim(web))
      }
    }
    
    if ("linkage density" %in% index) {
      out$"linkage density" <- LD_q
    }
    
    if ("weighted connectance" %in% index) {
      out$"weighted connectance" <- weighted_connectance_q
    }
    
    modularity_q <- NA_real_
    nestedness_value <- NA_real_
    NODF_value <- NA_real_
    
    if (modular) {
      Q <- try(bipartite::computeModules(web)@likelihood, silent = TRUE)
      modularity_q <- ifelse(inherits(Q, "try-error"), NA_real_, Q)
      
      nest <- try(vegan::nestedtemp(web)$statistic, silent = TRUE)
      nestedness_value <- ifelse(inherits(nest, "try-error"), NA_real_, nest)
      
      NODF <- try(
        unname(vegan::nestednodf(
          web,
          order = TRUE,
          weighted = FALSE
        )$statistic[3]),
        silent = TRUE
      )
      
      NODF_value <- ifelse(inherits(NODF, "try-error"), NA_real_, NODF)
    }
    
    if ("modularity" %in% index) {
      out$"modularity Q" <- modularity_q
    }
    
    if ("nestedness" %in% index) {
      out$nestedness <- nestedness_value
    }
    
    if ("NODF" %in% index) {
      out$NODF <- NODF_value
    }
    
    if ("H2" %in% index) {
      out$H2 <- NA_real_
    }
    
    group_output_names <- c(
      "number.of.species.HL",
      "number.of.species.LL",
      "cluster.coefficient.HL",
      "cluster.coefficient.LL",
      "weighted.cluster.coefficient.HL",
      "weighted.cluster.coefficient.LL",
      "niche.overlap.HL",
      "niche.overlap.LL",
      "functional.complementarity.HL",
      "functional.complementarity.LL",
      "partner.diversity.HL",
      "partner.diversity.LL"
    )
    
    group_out <- setNames(rep(NA_real_, length(group_output_names)), group_output_names)
    
    if (group.number) {
      group_index <- c(
        "number of species",
        "cluster coefficient",
        "weighted cluster coefficient",
        "niche overlap",
        "functional complementarity",
        "partner diversity"
      )
      
      outg_raw <- try(
        bipartite::grouplevel(
          web,
          index = group_index,
          level = level,
          weighted = weighted,
          extinctmethod = extinctmethod,
          nrep = nrep,
          CCfun = CCfun,
          dist = dist,
          normalise = normalise,
          empty.web = empty.web,
          logbase = logbase,
          fcweighted = fcweighted,
          fcdist = fcdist
        ),
        silent = TRUE
      )
      
      if (!inherits(outg_raw, "try-error")) {
        group_out <- standardise_group_output(outg_raw, group_output_names)
      }
    }
    
    out <- c(unlist(out), group_out)
  }
  
  if (legacy == TRUE) {
    # This optional historical branch needs the original .networklevel helper.
    out <- .networklevel(
      web,
      index = index,
      ISAmethod = ISAmethod,
      SAmethod = SAmethod,
      extinctmethod = extinctmethod,
      nrep = nrep,
      plot.it.extinction = FALSE,
      plot.it.dd = FALSE,
      CCfun = CCfun,
      dist = dist,
      normalise = normalise,
      empty.web = empty.web,
      logbase = logbase,
      fcweighted = fcweighted,
      fcdist = fcdist
    )
  }
  
  return(out)
}


# ============================================================
# Integrated analysis workflow
# ============================================================

# Convert a named list of numeric vectors into a sample-level data frame.
bind_named_results <- function(results, sample_ids = names(results)) {
  if (is.null(sample_ids)) {
    sample_ids <- as.character(seq_along(results))
  }

  out <- lapply(seq_along(results), function(i) {
    value <- unlist(results[[i]])
    data.frame(
      sample_id = sample_ids[i],
      as.list(value),
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  })

  do.call(rbind, out)
}


# Run all selected network analyses and save the results.
run_network_analysis <- function(data_dir = "data",
                                 output_dir = "output",
                                 run_extended_guild = TRUE,
                                 run_stability = TRUE,
                                 run_temporal = TRUE) {

  required_packages <- c(
    "Matrix", "igraph", "bipartite", "vegan",
    "MENA", "sna", "digest"
  )

  missing_packages <- required_packages[
    !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
  ]

  if (length(missing_packages) > 0L) {
    stop(
      "Please install the following packages first: ",
      paste(missing_packages, collapse = ", ")
    )
  }

  message("Reading input data...")
  inputs <- read_network_inputs(data_dir)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  if (length(inputs$samples) != 56L) {
    warning("Expected 56 sample networks; found ", length(inputs$samples), ".")
  }

  message("Calculating sample-level network properties...")
  basic_results <- lapply(inputs$samples, sample_properties)
  basic_table <- bind_named_results(basic_results)
  write.csv(
    basic_table,
    file.path(output_dir, "sample_network_properties.csv"),
    row.names = FALSE
  )

  message("Calculating module properties...")
  module_results <- lapply(inputs$samples, module_properties)
  module_metrics <- lapply(module_results, `[[`, "metrics")
  module_table <- bind_named_results(module_metrics)
  write.csv(
    module_table,
    file.path(output_dir, "sample_module_properties.csv"),
    row.names = FALSE
  )
  saveRDS(module_results, file.path(output_dir, "module_details.rds"))

  message("Calculating guild-level properties...")
  guild_results <- lapply(inputs$samples, guild_properties)
  saveRDS(guild_results, file.path(output_dir, "guild_properties.rds"))

  if (isTRUE(run_extended_guild)) {
    message("Calculating extended guild-level properties...")
    extended_guild_results <- lapply(
      inputs$samples, extended_guild_properties
    )
    saveRDS(
      extended_guild_results,
      file.path(output_dir, "extended_guild_properties.rds")
    )
  }

  if (isTRUE(run_stability)) {
    message("Calculating network stability properties...")
    stability_results <- lapply(
      inputs$samples, stability_properties
    )
    stability_table <- bind_named_results(stability_results)
    write.csv(
      stability_table,
      file.path(output_dir, "sample_network_stability.csv"),
      row.names = FALSE
    )
  } else {
    stability_results <- NULL
  }

  if (isTRUE(run_temporal)) {
    message("Calculating three-year temporal properties...")
    temporal_results <- temporal_properties(inputs$community)
    saveRDS(
      temporal_results,
      file.path(output_dir, "temporal_properties_3year_windows.rds")
    )

    temporal_table <- do.call(rbind, lapply(names(temporal_results), function(nm) {
      x <- temporal_results[[nm]]
      if (is.null(x) || nrow(x) == 0L) return(NULL)
      x$series_id <- nm
      x
    }))
    if (!is.null(temporal_table)) {
      write.csv(
        temporal_table,
        file.path(output_dir, "temporal_properties_3year_windows.csv"),
        row.names = FALSE
      )
    }
  } else {
    temporal_results <- NULL
  }

  results <- list(
    sample_properties = basic_results,
    module_properties = module_results,
    guild_properties = guild_results,
    stability_properties = stability_results,
    temporal_properties = temporal_results
  )

  if (isTRUE(run_extended_guild)) {
    results$extended_guild_properties <- extended_guild_results
  }

  saveRDS(results, file.path(output_dir, "all_network_properties.rds"))

  message("Analysis completed. Results saved in: ", normalizePath(output_dir))
  invisible(results)
}


# Resolve the script location without changing the working directory.
local({
  script <- NULL
  for (frame in rev(sys.frames())) {
    if (!is.null(frame$ofile) && file.exists(frame$ofile)) {
      script <- frame$ofile
      break
    }
  }
  if (is.null(script) && !interactive()) {
    arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(arg)) script <- sub("^--file=", "", arg[1])
  }
  if (is.null(script) && interactive() && requireNamespace("rstudioapi", quietly = TRUE) &&
      rstudioapi::isAvailable()) {
    script <- rstudioapi::getSourceEditorContext()$path
  }

  root <- if (length(script) == 1L && file.exists(script)) {
    dirname(normalizePath(script))
  } else {
    getwd()
  }
  run_network_analysis(data_dir = file.path(root, "data"),
                       output_dir = file.path(root, "output"))
})
