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

The [tutorial](../../analysis/06-iw-bins.Rmd) uses this file and the
[double shrinkage helper](../../code/iw-bins/double-shrinkage.R)
with susieRobust [aede33f](https://github.com/stephenslab/susieRobust/commit/aede33f61e9e92a29c37923533b8a7eafbdaccf7)
and susieR 0.16.6. From the project root in a fresh R session, run

```r
workflowr::wflow_build("analysis/06-iw-bins.Rmd", view=FALSE, local=TRUE)
```

The helper estimates the nonlinear Ledoit–Wolf spectrum from the reference
eigenvalues and `N0`, then fits the identity weight and IW concentration
using `v`. It uses internal functions from the pinned package revision.
The helper expects a reference matrix with a null space, as in this
example. Neither the study LD matrix nor the causal indices enter the fit.
