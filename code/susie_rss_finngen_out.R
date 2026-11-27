# Script to finemap BMI using the FinnGen summary statistics.
#
# See
# finngen.gitbook.io/documentation/methods/genotype-imputation/ld-estimation
# for information on the LD matrices.
#
# "It is not preferred to use these LD estimate files for
# e.g. fine-mapping, since many of the fine-mapping methods
# (e.g. SuSiE) require in-sample LD information for good results!"
#
# sinteractive ...
# module load R/4.2.0
# .libPaths()[1]
# "/home/pcarbo/R_libs_4_20"
#
library(data.table)
library(susieR)
fg_susie_res <-
  file.path("/project2/mstephens/finngen",
            "finemap_summary_finngen_R13_BMI_IRN.SUSIE.snp.filter.tsv.gz")
finngen_data_file <- file.path("/project2/mstephens/finngen",
                               "summary_stats_finngen_R13_BMI_IRN.gz")

# Get the fine-mapping regions.
dat <- fread(fg_susie_res,sep = "\t",header = TRUE)
class(dat) <- "data.frame"
dat  <- dat$region
dat  <- levels(factor(dat))
dat  <- strsplit(dat,":")
chr  <- sapply(dat,"[[",1)
chr  <- substr(chr,4,5)
dat  <- sapply(dat,"[[",2)
dat  <- strsplit(dat,"-")
pos0 <- as.numeric(sapply(dat,"[[",1))
pos1 <- as.numeric(sapply(dat,"[[",2))
finemap_regions <- data.frame(chr  = chr,
                              pos0 = pos0,
                              pos1 = pos1)
finemap_regions <- subset(finemap_regions,chr != "X")
finemap_regions <- transform(finemap_regions,
                             chr = as.numeric(chr))
rows            <- with(finemap_regions,order(chr,pos0))
finemap_regions <- finemap_regions[rows,]
rm(dat,chr,pos0,pos1,rows)

# Import the summary data.
fg_dat <- fread(finngen_data_file,sep = "\t",header = TRUE,verbose = TRUE)
class(fg_dat) <- "data.frame"
fg_dat <- fg_dat[c("#chrom","pos","rsids","pval","beta","sebeta","af_alt")]
names(fg_dat)[1] <- "chr"
fg_dat <- subset(fg_dat,chr != 23)
fg_dat <- transform(fg_dat,chr = factor(chr))
