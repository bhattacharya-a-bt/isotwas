# isotwas

Welcome to isotwas, a package that facilitates isoform-level transcriptome 
wide association studies (TWAS). 
This package contains models to train multivariate predictive models of isoform-level expression and run isoform-level trait mapping to identify genetic associations with complex traits.

To install: `devtools::install_github("bhattacharya-a-bt/isotwas")`

## Training and association defaults

[Training](articles/pipeline.html) uses plain cross-validation. Set
`cv_mode = "nested"` to retune inside each outer training fold.

[Association testing](articles/stageassoc.html) uses full-window permutations.
Supply `window = list(snp, z, R)` in training-panel coding. Without it,
the permutation P-value is missing. Use `perm_method = "selected"` to
shuffle weights only among retained model SNPs.
