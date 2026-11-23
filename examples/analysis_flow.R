# PhytoOmics Studio: the RNA-seq flow as function calls
# (the app runs the same functions behind its buttons)

library(PhytoOmicsStudio)

# 1. Quantify: Salmon index (with genome decoys) and quant per sample
plan <- salmon_plan("Araport11_cdna.fa.gz",
                    find_fastq_samples("fastq/"),
                    "salmon_quant/",
                    genome = "TAIR10_genome.fa.gz")   # decoy-aware index
run_salmon_plan(plan)              # or: writeLines(salmon_script(plan), "run_salmon.sh")

# 2. Gene-level counts (tximport) and sample groups from the sample names
d  <- read_salmon_dir("salmon_quant/")
sh <- infer_sample_sheet(colnames(d$counts))          # WT_Cold_1 -> WT_Cold

# 3. Filter and fit DESeq2 (species detected from the gene IDs)
dds <- run_deseq(d, sh, factor = "group")

# 4. Test one contrast; shrunken fold changes for plots
res <- get_de_results(dds, "WT_Cold", "WT_NoCold", shrink = "apeglm")
res <- classify_de(res, padj_cut = 0.05, lfc_cut = 1)

# 5. Enrichment, background = genes that were tested
up  <- res$annot_id[res$direction == "Up"]
bg  <- res$annot_id[!is.na(res$padj)]
go  <- simplify_go(run_go_enrichment(up, bg, species = dds@metadata$species), ont = "BP")

# 6. qPCR reference gene stability (geNorm, NormFinder, BestKeeper, delta-Ct)
ref <- reference_gene_stability(dds)

# 7. Methods paragraph and reference list that match what was run
txt <- methods_text(dds, res, go, refgenes = ref)
cat(txt)
cat(methods_references(txt), sep = "\n")
