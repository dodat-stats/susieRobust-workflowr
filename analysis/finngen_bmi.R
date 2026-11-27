# module load R/4.2.0
# .libPaths()[1]
# "/home/pcarbo/R_libs_4_20"
library(data.table)
library(ggplot2)
library(cowplot)
fg_susie_res <-
  file.path("/project2/mstephens/finngen",
            "finemap_summary_finngen_R13_BMI_IRN.SUSIE.snp.filter.tsv.gz")
fg_susie_in <- fread(fg_susie_res,sep = "\t",header = TRUE)
class(fg_susie_in) <- "data.frame"
fg_susie_in <- fg_susie_in[c("region","v","cs","cs_specific_prob",
                             "chromosome","position","p","maf")]
names(fg_susie_in) <- c("region","v","cs","pip","chr","pos","pval","maf")
fg_susie_in <- subset(fg_susie_in,chr != "chr23")
fg_susie_in <- transform(fg_susie_in,
                         chr    = factor(chr),
                         region = factor(region),
                         cs     = factor(cs),
                         cs_id  = factor(paste(region,cs,sep = ":")))

# Number of fine-mapping regions.
print(nlevels(fg_susie_in$region))

# Number of CSs (i.e., causal SNPs) per region.
pdat <- data.frame(region = levels(fg_susie_in$region),
                   num_cs = with(fg_susie_in,
                                 tapply(cs,region,
                                        function (x) length(unique(x)))))
print(table(pdat$num_cs))

# >99% of the SNPs have MAF greater than 1%.
print(mean(fg_susie_in$maf > 0.01))
