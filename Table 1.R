library(vegan)

# Set the working directory and input files
com1.f <- "networked_community.rds"
treat.file <- "metadata.csv"

# Read community data and match sample metadata
com.data = readRDS(com1.f)

comm.all = com.data$networked_abundance
treat.all = read.csv(treat.file, row.names = 1, header = TRUE, check.names = FALSE)
treat.all = treat.all[as.character(com.data$metadata$sample_id), , drop = FALSE]

stopifnot(identical(rownames(comm.all), as.character(com.data$metadata$sample_id)),
          identical(rownames(comm.all), rownames(treat.all)),
          all(treat.all$year == com.data$metadata$year),
          all(treat.all$block == com.data$metadata$block),
          all(treat.all$combined_treat == com.data$metadata$group),
          all(treat.all$Warm == ifelse(com.data$metadata$group == "W", "warming", "unwarming")),
          all(is.finite(comm.all)), all(comm.all >= 0),
          identical(comm.all, com.data$raw_abundance * com.data$network_membership))

# Community groups and dissimilarity measures
prefix.m = c("Bac", "Fungi", "Pro", "Arc", "Nem")
community.names = c("Bacteria", "Fungi", "Protists", "Archaea", "Nematodes")

nperm = 999L
set.seed(20261117L)
# Removing other distance tests changes the random-number sequence.
# Compare permutation P values with the original analysis before publication.

# Remove samples and taxa with zero total abundance
comm.list = list()
treat.list = list()
strata.list = list()
dist.list = list()
sample.inclusion = data.frame()

for (m in prefix.m) {
  comm = comm.all[, startsWith(colnames(comm.all), m), drop = FALSE]
  keep = rowSums(comm) > 0
  comm = comm[keep, colSums(comm) > 0, drop = FALSE]
  treat = treat.all[rownames(comm), , drop = FALSE]

  comm.list[[m]] = comm
  treat.list[[m]] = treat
  strata.list[[m]] = as.factor(paste(treat$year, treat$block, sep = "."))

  dist.bray = vegdist(comm, method = "bray")
  stopifnot(all(is.finite(dist.bray)),
            identical(attr(dist.bray, "Labels"), rownames(treat)))
  dist.list[[m]] = dist.bray

  sample.inclusion = rbind(sample.inclusion,
                          data.frame(Taxon = m, Sample_ID = rownames(comm.all),
                                     Warm = treat.all$Warm, Block = treat.all$block,
                                     Year = treat.all$year, Included = keep))
}

# PERMANOVA (Adonis): unrestricted permutations and sequential tests
adonis.result = data.frame()
for (m in prefix.m) {
  treat = treat.list[[m]]
  dist.comm = dist.list[[m]]
  adonis.fit = adonis2(dist.comm ~ Warm + block * year, data = treat,
                       permutations = nperm, by = "terms")
  adonis.result = rbind(adonis.result,
                       data.frame(Taxon = m, Distance = "Bray-Curtis", N = nrow(treat),
                                  Term = rownames(adonis.fit), Df = adonis.fit$Df,
                                  SumOfSqs = adonis.fit$SumOfSqs, R2 = adonis.fit$R2,
                                  F = adonis.fit$F, P = adonis.fit[["Pr(>F)"]],
                                  Permutations = nrow(attr(adonis.fit, "F.perm"))))
}

# ANOSIM: permutations restricted within year and block
anosim.result = data.frame()
for (m in prefix.m) {
  treat = treat.list[[m]]
  dist.comm = dist.list[[m]]
  anosim.fit = anosim(dist.comm, treat$Warm, permutations = nperm,
                      strata = strata.list[[m]])
  anosim.result = rbind(anosim.result,
                       data.frame(Taxon = m, Distance = "Bray-Curtis", N = nrow(treat),
                                  R = anosim.fit$statistic, P = anosim.fit$signif,
                                  Permutations = anosim.fit$permutations))
}

# MRPP: permutations restricted within year and block
mrpp.result = data.frame()
for (m in prefix.m) {
  treat = treat.list[[m]]
  dist.comm = dist.list[[m]]
  mrpp.fit = mrpp(dist.comm, treat$Warm, permutations = nperm,
                  strata = strata.list[[m]])
  mrpp.result = rbind(mrpp.result,
                     data.frame(Taxon = m, Distance = "Bray-Curtis", N = nrow(treat),
                                A = mrpp.fit$A, Observed_delta = mrpp.fit$delta,
                                Expected_delta = mrpp.fit$E.delta, P = mrpp.fit$Pvalue,
                                Permutations = mrpp.fit$permutations))
}

# Table 1: warming effects based on Bray-Curtis dissimilarities
adonis.bray = subset(adonis.result, Term == "Warm")
anosim.bray = anosim.result
mrpp.bray = mrpp.result

stopifnot(nrow(adonis.result) == 30L,
          nrow(anosim.result) == 5L,
          nrow(mrpp.result) == 5L,
          identical(adonis.bray$N, anosim.bray$N),
          identical(adonis.bray$N, mrpp.bray$N),
          identical(anosim.bray$Permutations, mrpp.bray$Permutations),
          length(unique(anosim.bray$Permutations[prefix.m != "Nem"])) == 1L,
          identical(adonis.bray$Taxon, prefix.m),
          identical(anosim.bray$Taxon, prefix.m),
          identical(mrpp.bray$Taxon, prefix.m),
          identical(adonis.bray$N, c(56L, 54L, 56L, 56L, 31L)))

table1 = data.frame(Community = community.names,
                    Adonis_F = adonis.bray$F, Adonis_P = adonis.bray$P,
                    ANOSIM_R = anosim.bray$R, ANOSIM_P = anosim.bray$P,
                    MRPP_delta = mrpp.bray$Observed_delta, MRPP_P = mrpp.bray$P)

stopifnot(all(is.finite(as.matrix(table1[, -1]))))

# Export results
write.csv(adonis.result, "adonis_all_groups.csv", row.names = FALSE)
write.csv(anosim.result, "anosim_all_groups.csv", row.names = FALSE)
write.csv(mrpp.result, "mrpp_all_groups.csv", row.names = FALSE)
write.csv(sample.inclusion, "sample_inclusion.csv", row.names = FALSE)
write.csv(table1, "Table_1_Bray_Curtis.csv", row.names = FALSE)
writeLines(c("Seed 20261117", capture.output(sessionInfo())), "session_info.txt")
print(table1, row.names = FALSE)
