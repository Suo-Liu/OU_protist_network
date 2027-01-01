# Global bipartite networks: warming and control ####
# Run from the project root in RStudio.
project.dir <- "."
input.dir <- file.path(project.dir, "fixed_network_code", "inputs")
output.dir <- file.path(dirname(input.dir), "output_bipartite")
helper.dir <- file.path(project.dir, "results", "source_snapshot")
dir.create(output.dir, recursive = TRUE, showWarnings = FALSE)

# Run both RMT threshold searches before constructing the final networks.
run.rmt <- TRUE
com2.f <- file.path(input.dir, "Pro.txt")
clas.file <- file.path(input.dir, "clas.txt")
treat.file <- file.path(input.dir, "treat.csv")

# Original correlation function ####
  CLRbipcor <- function(comm1, comm2,
                        cor.method = "spearman",
                        prefixi = prefixi, save.wd = getwd()) {
    CLRtrsf <- function(xm) {
      xm[xm == 0] <- NA
      xm0 <- xm
      xm0[is.na(xm0)] <- 0
      xmn0 <- zCompositions::cmultRepl(xm0,
                                       label = 0, method = "BL",
                                       delta = 0.65, suppress.print = FALSE, output = "p-counts"
      )
      x_log <- log(xm)
      x_lnam <- rowMeans(x_log, na.rm = TRUE)
      x_clr <- log(xmn0) - x_lnam
      xm[which(!is.na(xm), arr.ind = TRUE)] <- x_clr[which(!is.na(xm), arr.ind = TRUE)]
      list(xm = xm, xmn0 = x_clr)
    }
    
    com1.clr <- CLRtrsf(comm1)
    com1cna <- com1.clr$xm
    com1cn0 <- com1.clr$xmn0
    com2.clr <- CLRtrsf(comm2)
    com2cna <- com2.clr$xm
    com2cn0 <- com2.clr$xmn0
    
    trck <- seq(from = 1, to = ncol(comm1), by = 100)
    corm12 <- sapply(1:ncol(comm1), function(i) {
      if (i %in% trck) {
        message("i=", i, " in ", ncol(comm1), ". ", date())
      }
      sapply(1:ncol(comm2), function(j) {
        idij <- which(!(is.na(com1cna[, i]) & is.na(com2cna[, j])))
        ctij <- stats::cor.test(com1cn0[idij, i], com2cn0[idij, j], method = cor.method)
        c(r = ctij$estimate[[1]], p = ctij$p.value)
      })
    }, simplify = "array")
    dim(corm12)
    dimnames(corm12)[[2]] <- colnames(comm2)
    dimnames(corm12)[[3]] <- colnames(comm1)
    corm12.r <- corm12[1, , ]
    corm12.p <- corm12[2, , ]
    corm12.padj <- matrix(p.adjust(as.vector(corm12.p), method = "fdr"),
                          nrow = nrow(corm12.p), ncol = ncol(corm12.p)
    )
    rownames(corm12.padj) <- rownames(corm12.p)
    colnames(corm12.padj) <- colnames(corm12.p)
    
    dim(corm12.r)
    dim(corm12.p)
    dim(corm12.padj)
    corm12.r[1:5, 1:5]
    corm12.p[1:5, 1:5]
    corm12.padj[1:5, 1:5]
    
    # save.file(corm12.r, prefix = prefixi, filename = "CorCoef", rowname.title = "TaxID", folder = save.wd)
    # save.file(corm12.p, prefix = prefixi, filename = "Pvalue", rowname.title = "TaxID", folder = save.wd)
    # save.file(corm12.padj, prefix = prefixi, filename = "Padjust", rowname.title = "TaxID", folder = save.wd)
    
    list(
      rho = corm12.r, p = corm12.p, p.adj = corm12.padj,
      stats = c(
        ra0.3 = sum(abs(corm12.r) > 0.3),
        ra0.5 = sum(abs(corm12.r) > 0.5),
        pu0.05 = sum(corm12.p < 0.05),
        padju0.05 = sum(corm12.padj < 0.05)
      )
    )
  }


# Network-specific settings ####
settings <- data.frame(
  prefix1 = c("Bac", "Fungi", "Arc", "Nem"),
  com1.f = file.path(input.dir, c("Bac.txt", "Fungi.txt", "Arc.txt", "Nem.txt")),
  maj.1 = c(.75, .35, .50, .14),
  maj.2 = c(.50, .14, .50, .14),
  # Exact grid values; rounded values in Table S8 are for display.
  cutoff1 = c(.759, .784, .641, .868),
  cutoff2 = c(.628, .839, .628, .864),
  cutoff12 = c(.640, .760, .609, .880),
  stringsAsFactors = FALSE
)
prefix2 <- "Pro"
cor.meth <- "spearman"

read.comm <- function(f) {
  t(read.table(f, header = TRUE, sep = "\t", row.names = 1,
               as.is = TRUE, stringsAsFactors = FALSE, comment.char = "",
               check.names = FALSE))
}

# Prepare community matrices ####
treat <- read.csv(treat.file, row.names = 1, check.names = FALSE)
treat <- subset(treat, combined_treat %in% c("W", "ctrl") & year %in% 2009:2015)
stopifnot(nrow(treat) == 56, all(table(treat$combined_treat, treat$year) == 4))
clas <- read.delim(clas.file, row.names = 1, comment.char = "", check.names = FALSE)
protists <- read.comm(com2.f)
communities <- list()

for (k in seq_len(nrow(settings))) {
  setting <- settings[k, ]
  prefix1 <- setting$prefix1
  resources <- read.comm(setting$com1.f)
  eligible <- switch(prefix1,
    Fungi = grepl("fungi", clas$associated_organism) & clas$main_functional_class == "predator",
    Nem = grepl("animal|nematode", clas$associated_organism) & grepl("symbiotroph", clas$main_functional_class),
    grepl("bacteria", clas$associated_organism) & grepl("predator", clas$main_functional_class))
  candidates <- rownames(clas)[which(eligible)]

  for (j in c("W", "ctrl")) {
    ss <- rownames(treat)[treat$combined_treat == j]
    stopifnot(length(ss) == 28, all(ss %in% rownames(resources)), all(ss %in% rownames(protists)))
    comm1 <- resources[ss, , drop = FALSE]
    comm2 <- protists[ss, colnames(protists) %in% candidates, drop = FALSE]
    comm1 <- comm1[, colMeans(comm1 > 0) >= setting$maj.1, drop = FALSE]
    comm2 <- comm2[, colMeans(comm2 > 0) >= setting$maj.2, drop = FALSE]
    stopifnot(identical(rownames(comm1), rownames(comm2)), all(rowSums(comm1) > 0),
              all(rowSums(comm2) > 0), ncol(comm1) > 1, ncol(comm2) > 1)
    colnames(comm1) <- paste0(prefix1, colnames(comm1))
    colnames(comm2) <- paste0(prefix2, colnames(comm2))

    file.stem <- paste(j, prefix1, prefix2, sep = "_")
    communities[[file.stem]] <- list(comm1 = comm1, comm2 = comm2, setting = setting, layer = prefix1, treatment = j)
  }
}

# Step 1. Determine within-group correlation cutoffs ####
# Scan each resource and protist association matrix independently.
within <- list()
if (run.rmt) {
  source(file.path(helper.dir, "findcutoff2.r"))
  source(file.path(helper.dir, "brodyrmt2.r"))

  # Use each community's own prevalence threshold as the majority parameter.
  within.assmatrix <- function(comm, prevalence) {
    MENA::assmatrix(comm, method = cor.meth, majority = prevalence,
                    missing.data.fill = "fill.pair.BL", logarithm = TRUE,
                    fillzero.value = .01, samp.time = NULL, time.lag = 0,
                    silent = FALSE, mklthread = 4, output.filled.matrix = FALSE,
                    CLR.transform = TRUE)
  }

  scan <- function(x, fixed = NULL) {
    curve <- if (is.null(fixed)) {
      MENA::brodyrmt(ass.matrix = x, nthread = 4)
    } else {
      brodyrmt2(ass.matrix = x, id.const = fixed, nthread = 4)
    }
    list(curve = curve,
         transition = findcutoff2(curve, outputxy = TRUE, criteria = c(.1, .5, .9)))
  }
  for (file.stem in names(communities)) {
    x <- communities[[file.stem]]
    setting <- x$setting
    a1 <- within.assmatrix(x$comm1, setting$maj.1)
    a2 <- within.assmatrix(x$comm2, setting$maj.2)
    within1 <- scan(a1)
    within2 <- scan(a2)
    within[[file.stem]] <- list(a1 = a1, a2 = a2)
    saveRDS(list(within1 = within1, within2 = within2,
                 selected = c(setting$cutoff1, setting$cutoff2)),
            file.path(output.dir, paste0(file.stem, "_within_RMT.rds")))
  }
}

# Step 2. Determine cross-group correlation cutoffs ####
# Hold the selected within-group blocks fixed during the RMT scan.
# Retain the cross-group correlations for final network construction.
cross <- list()
for (file.stem in names(communities)) {
  x <- communities[[file.stem]]
  comm1 <- x$comm1
  comm2 <- x$comm2
  setting <- x$setting
  prefix1 <- x$layer
  j <- x$treatment
  prefixm <- paste0(j, ".", cor.meth)
  prefixi <- paste0(prefixm, ".All.", prefix1, ".", setting$maj.1, ".", prefix2, ".", setting$maj.2)
  cbcor.all <- CLRbipcor(comm1, comm2, cor.method = cor.meth,
                        prefixi = prefixi, save.wd = getwd())
  assmbt <- cbcor.all$rho
  cross[[file.stem]] <- assmbt
  if (run.rmt) {
    a1 <- within[[file.stem]]$a1
    a2 <- within[[file.stem]]$a2
    rho <- assmbt
    b1 <- MENA::assmcut(a1, cutoff = setting$cutoff1)
    b2 <- MENA::assmcut(a2, cutoff = setting$cutoff2)
    ids <- c(colnames(rho), rownames(rho))
    joint <- matrix(0, length(ids), length(ids), dimnames = list(ids, ids))
    joint[rownames(b1), colnames(b1)] <- b1
    joint[rownames(b2), colnames(b2)] <- b2
    joint[rownames(rho), colnames(rho)] <- rho
    joint[colnames(rho), rownames(rho)] <- t(rho)
    joint[is.na(joint)] <- 0
    id.const <- rbind(
      as.matrix(expand.grid(list(
        match(colnames(comm1), rownames(joint)),
        match(colnames(comm1), colnames(joint))
      ))),
      as.matrix(expand.grid(list(
        match(colnames(comm2), rownames(joint)),
        match(colnames(comm2), colnames(joint))
      )))
    )
    between <- scan(joint, id.const)
    saveRDS(list(between = between, selected = setting$cutoff12),
            file.path(output.dir, paste0(file.stem, "_cross_RMT.rds")))
  }
}

# Step 3. Construct bipartite networks using selected cutoffs ####
# Use the fixed study thresholds in settings, not automatically fitted midpoints.
layers <- list(W = list(), ctrl = list())
for (file.stem in names(communities)) {
  x <- communities[[file.stem]]
  setting <- x$setting
  prefix1 <- x$layer
  j <- x$treatment
  assmbt <- cross[[file.stem]]
  cutoff.use12 <- setting$cutoff12
  assmc12 <- assmbt
  assmc12[is.na(assmc12) | abs(assmc12) < cutoff.use12] <- 0
  assmc12 <- assmc12[rowSums(abs(assmc12)) > 0, colSums(abs(assmc12)) > 0, drop = FALSE]
  layers[[j]][[prefix1]] <- assmc12
  output3 <- list(assmx = assmbt, cutoff.use = cutoff.use12, assmc = assmc12)
  file.stem <- paste(j, prefix1, prefix2, sep = "_")
  save(output3, file = file.path(output.dir, paste0(file.stem, ".rda")))
}

# Merge layers by protist ID ####
merge_layers <- function(x) {
  pro <- sort(unique(unlist(lapply(x, rownames))))
  other <- unlist(lapply(x, colnames), use.names = FALSE)
  stopifnot(!anyDuplicated(other))
  net <- matrix(0, length(pro), length(other), dimnames = list(pro, other))
  for (part in x) net[rownames(part), colnames(part)] <- part
  net
}
mothers <- lapply(layers, merge_layers)
saveRDS(layers, file.path(output.dir, "layer_networks.rds"))
saveRDS(mothers, file.path(output.dir, "mother_networks_signed.rds"))
print(t(vapply(mothers, function(net) c(nodes = sum(dim(net)), links = sum(net != 0)), numeric(2))))
