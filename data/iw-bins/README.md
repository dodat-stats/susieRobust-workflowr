# Tutorial 6 example

`example.rds` contains one simulated association vector `v`, in-sample and
reference LD matrices `R` and `R0`, sample sizes `N` and `N0`, heritability
`h2`, and one-based causal SNP indices `causal`. The study and reference
samples are nonoverlapping draws from the same population. The example was
selected to illustrate recovery of an additional causal SNP.

This is locus 4, trait 30 of the 1 Mb reference-size simulations
(`iw-gaussian-independent-v1`). The ancestry, mutation and sample-split
seeds were 1592462606, 1944490285 and 779694685. The architecture and
noise seeds were 817830802 and 681959236.

The [tutorial](../../analysis/06-iw-bins.Rmd) runs directly from this file
with susieRobust [aede33f](https://github.com/stephenslab/susieRobust/commit/aede33f61e9e92a29c37923533b8a7eafbdaccf7)
and susieR 0.16.6. From the project root in a fresh R session, run

```r
workflowr::wflow_build("analysis/06-iw-bins.Rmd", view=FALSE, local=TRUE)
```
