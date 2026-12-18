script projet
================

title: “projet ADM” output: github_document — commande bash dans le
terminal: ls= list show, montre ce qu’il y a dans le dossier (dans le
terminal) \|= (le « pipe ») envoie cette sortie à la commande suivante
wc=word count (word count, option -l pour lines) compte le nombre de
lignes reçues , -l= lignes, ls \| wc -l

``` r
library(dada2); packageVersion("dada2")
```

    ## Loading required package: Rcpp

    ## [1] '1.40.0'

``` r
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install("ShortRead", version = "3.23") 
```

    ## 'getOption("repos")' replaces Bioconductor standard repositories, see
    ## 'help("repositories", package = "BiocManager")' for details.
    ## Replacement repositories:
    ##     CRAN: https://p3m.dev/cran/__linux__/noble/latest

    ## Bioconductor version 3.23 (BiocManager 1.30.27), R 4.6.1 (2026-06-24)

    ## Warning: package(s) not installed when version(s) same as or greater than current; use
    ##   `force = TRUE` to re-install: 'ShortRead'

    ## Installation paths not writeable, unable to update packages
    ##   path: /usr/local/lib/R/library
    ##   packages:
    ##     class, cluster, foreign, KernSmooth, lattice, MASS, Matrix, mgcv, nlme,
    ##     nnet, spatial, survival

    ## Old packages: 'arrow', 'BH', 'BiocParallel', 'conflicted', 'curl', 'DBI',
    ##   'dbplyr', 'duckdb', 'ggplot2', 'haven', 'jpeg', 'matrixStats', 'openssl',
    ##   'permute', 'processx', 'purrr', 'ragg', 'RcppArmadillo', 'RcppEigen',
    ##   'RcppParallel', 'RMariaDB', 'roxygen2', 'RPostgres', 'rprojroot', 'RSQLite',
    ##   'rvest', 'S7', 'sass', 'selectr', 'shiny', 'systemfonts', 'textshaping',
    ##   'tinytex', 'vctrs', 'vegan', 'xfun'

``` r
metadata <- read.csv("SraRunTable.csv", header = TRUE, sep=",")
#View(metadata)
```

``` r
path <- "/home/rstudio/Projet ADM/Script projet/data projet"
```

``` r
fnFs <- sort(list.files(path, pattern="_1.fastq.gz", full.names = TRUE))
fnRs <- sort(list.files(path, pattern="_2.fastq.gz", full.names = TRUE))
```

``` r
sample.names <- sapply(strsplit(basename(fnFs), "_"), `[`, 1)
```

``` r
plotQualityProfile(fnFs[1:2])
```

![](script-projet_files/figure-gfm/unnamed-chunk-7-1.png)<!-- -->

``` r
plotQualityProfile(fnRs[1:2])
```

![](script-projet_files/figure-gfm/unnamed-chunk-8-1.png)<!-- -->

On obtient les profils de qualité des séquences forward et reverse. très
bonne qualité des séquences forward (R1) avec Q \> 30 jusqu’à 280
cycles. Les sèquences reverses (R2) sont moins bonnes, Q \> 30 jusqu’à
180 cycles puis une dégradation de la qulaité assez rapide. D’après ce
que j’ai vu c’est normal et ça vient de l’épuisement des réactifs et du
déphasage cumulé quand on séquence avec Illumina, puisqu’on séquence les
reverses après les forward. Les données sont bonnes pour utiliser un
amplicon V4, ce qui est fait dns l’article.

``` r
filtFs <- file.path(path, "filtered", paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path(path, "filtered", paste0(sample.names, "_R_filt.fastq.gz"))
names(filtFs) <- sample.names
names(filtRs) <- sample.names
```

``` r
length(fnFs); length(fnRs)
```

    ## [1] 27

    ## [1] 27

``` r
length(filtFs); length(filtRs)
```

    ## [1] 27

    ## [1] 27

``` r
# Comparer les noms d'échantillons
sample.names.F <- sapply(strsplit(basename(fnFs), "_"), `[`, 1)
sample.names.R <- sapply(strsplit(basename(fnRs), "_"), `[`, 1)
identical(sample.names.F, sample.names.R)
```

    ## [1] TRUE

``` r
# Voir ce qui diffère
setdiff(sample.names.F, sample.names.R)
```

    ## character(0)

``` r
setdiff(sample.names.R, sample.names.F)
```

    ## character(0)

``` r
path <- "/home/rstudio/Projet ADM/Script projet/data projet"

fnFs <- sort(list.files(path, pattern = "_1.fastq.gz", full.names = TRUE))
fnRs <- sort(list.files(path, pattern = "_2.fastq.gz", full.names = TRUE))

sample.names <- sapply(strsplit(basename(fnFs), "_"), `[`, 1)

filtFs <- file.path(path, "filtered", paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path(path, "filtered", paste0(sample.names, "_R_filt.fastq.gz"))
names(filtFs) <- sample.names
names(filtRs) <- sample.names
```

``` r
list.files(path)   # regardez à quoi ressemblent les noms de fichiers
```

    ##  [1] "ena-file-download-read_run-PRJNA818343-fastq_ftp-20261007-0636.sh"
    ##  [2] "filtered"                                                         
    ##  [3] "SRR18403977_1.fastq.gz"                                           
    ##  [4] "SRR18403977_2.fastq.gz"                                           
    ##  [5] "SRR18403978_1.fastq.gz"                                           
    ##  [6] "SRR18403978_2.fastq.gz"                                           
    ##  [7] "SRR18403979_1.fastq.gz"                                           
    ##  [8] "SRR18403979_2.fastq.gz"                                           
    ##  [9] "SRR18403980_1.fastq.gz"                                           
    ## [10] "SRR18403980_2.fastq.gz"                                           
    ## [11] "SRR18403981_1.fastq.gz"                                           
    ## [12] "SRR18403981_2.fastq.gz"                                           
    ## [13] "SRR18403982_1.fastq.gz"                                           
    ## [14] "SRR18403982_2.fastq.gz"                                           
    ## [15] "SRR18403983_1.fastq.gz"                                           
    ## [16] "SRR18403983_2.fastq.gz"                                           
    ## [17] "SRR18403984_1.fastq.gz"                                           
    ## [18] "SRR18403984_2.fastq.gz"                                           
    ## [19] "SRR18403985_1.fastq.gz"                                           
    ## [20] "SRR18403985_2.fastq.gz"                                           
    ## [21] "SRR18403986_1.fastq.gz"                                           
    ## [22] "SRR18403986_2.fastq.gz"                                           
    ## [23] "SRR18403987_1.fastq.gz"                                           
    ## [24] "SRR18403987_2.fastq.gz"                                           
    ## [25] "SRR18403988_1.fastq.gz"                                           
    ## [26] "SRR18403988_2.fastq.gz"                                           
    ## [27] "SRR18403989_1.fastq.gz"                                           
    ## [28] "SRR18403989_2.fastq.gz"                                           
    ## [29] "SRR18403990_1.fastq.gz"                                           
    ## [30] "SRR18403990_2.fastq.gz"                                           
    ## [31] "SRR18403991_1.fastq.gz"                                           
    ## [32] "SRR18403991_2.fastq.gz"                                           
    ## [33] "SRR18403992_1.fastq.gz"                                           
    ## [34] "SRR18403992_2.fastq.gz"                                           
    ## [35] "SRR18403993_1.fastq.gz"                                           
    ## [36] "SRR18403993_2.fastq.gz"                                           
    ## [37] "SRR18403994_1.fastq.gz"                                           
    ## [38] "SRR18403994_2.fastq.gz"                                           
    ## [39] "SRR18403995_1.fastq.gz"                                           
    ## [40] "SRR18403995_2.fastq.gz"                                           
    ## [41] "SRR18403996_1.fastq.gz"                                           
    ## [42] "SRR18403996_2.fastq.gz"                                           
    ## [43] "SRR18403997_1.fastq.gz"                                           
    ## [44] "SRR18403997_2.fastq.gz"                                           
    ## [45] "SRR18403998_1.fastq.gz"                                           
    ## [46] "SRR18403998_2.fastq.gz"                                           
    ## [47] "SRR18403999_1.fastq.gz"                                           
    ## [48] "SRR18403999_2.fastq.gz"                                           
    ## [49] "SRR18404000_1.fastq.gz"                                           
    ## [50] "SRR18404000_2.fastq.gz"                                           
    ## [51] "SRR18404001_1.fastq.gz"                                           
    ## [52] "SRR18404001_2.fastq.gz"                                           
    ## [53] "SRR18404002_1.fastq.gz"                                           
    ## [54] "SRR18404002_2.fastq.gz"                                           
    ## [55] "SRR18404003_1.fastq.gz"                                           
    ## [56] "SRR18404003_2.fastq.gz"

``` r
basename(fnFs)
```

    ##  [1] "SRR18403977_1.fastq.gz" "SRR18403978_1.fastq.gz" "SRR18403979_1.fastq.gz"
    ##  [4] "SRR18403980_1.fastq.gz" "SRR18403981_1.fastq.gz" "SRR18403982_1.fastq.gz"
    ##  [7] "SRR18403983_1.fastq.gz" "SRR18403984_1.fastq.gz" "SRR18403985_1.fastq.gz"
    ## [10] "SRR18403986_1.fastq.gz" "SRR18403987_1.fastq.gz" "SRR18403988_1.fastq.gz"
    ## [13] "SRR18403989_1.fastq.gz" "SRR18403990_1.fastq.gz" "SRR18403991_1.fastq.gz"
    ## [16] "SRR18403992_1.fastq.gz" "SRR18403993_1.fastq.gz" "SRR18403994_1.fastq.gz"
    ## [19] "SRR18403995_1.fastq.gz" "SRR18403996_1.fastq.gz" "SRR18403997_1.fastq.gz"
    ## [22] "SRR18403998_1.fastq.gz" "SRR18403999_1.fastq.gz" "SRR18404000_1.fastq.gz"
    ## [25] "SRR18404001_1.fastq.gz" "SRR18404002_1.fastq.gz" "SRR18404003_1.fastq.gz"

``` r
basename(fnRs)
```

    ##  [1] "SRR18403977_2.fastq.gz" "SRR18403978_2.fastq.gz" "SRR18403979_2.fastq.gz"
    ##  [4] "SRR18403980_2.fastq.gz" "SRR18403981_2.fastq.gz" "SRR18403982_2.fastq.gz"
    ##  [7] "SRR18403983_2.fastq.gz" "SRR18403984_2.fastq.gz" "SRR18403985_2.fastq.gz"
    ## [10] "SRR18403986_2.fastq.gz" "SRR18403987_2.fastq.gz" "SRR18403988_2.fastq.gz"
    ## [13] "SRR18403989_2.fastq.gz" "SRR18403990_2.fastq.gz" "SRR18403991_2.fastq.gz"
    ## [16] "SRR18403992_2.fastq.gz" "SRR18403993_2.fastq.gz" "SRR18403994_2.fastq.gz"
    ## [19] "SRR18403995_2.fastq.gz" "SRR18403996_2.fastq.gz" "SRR18403997_2.fastq.gz"
    ## [22] "SRR18403998_2.fastq.gz" "SRR18403999_2.fastq.gz" "SRR18404000_2.fastq.gz"
    ## [25] "SRR18404001_2.fastq.gz" "SRR18404002_2.fastq.gz" "SRR18404003_2.fastq.gz"

``` r
fichiers <- list.files(path, pattern = "\\.fastq\\.gz$")
runs <- unique(sub("_[12]\\.fastq\\.gz$", "", fichiers))
attendus <- c(paste0(runs, "_1.fastq.gz"), paste0(runs, "_2.fastq.gz"))
setdiff(attendus, fichiers)
```

    ## character(0)

``` r
library(dada2)

path <- "/home/rstudio/Projet ADM/Data-projet-ADM/data"   # à adapter

# 1. Lister les fichiers (sans aller dans le dossier filtered/)
fnFs <- sort(list.files(path, pattern = "_1.fastq.gz$", full.names = TRUE))
fnRs <- sort(list.files(path, pattern = "_2.fastq.gz$", full.names = TRUE))

# 2. Noms d'échantillons
sample.names.F <- sapply(strsplit(basename(fnFs), "_"), `[`, 1)
sample.names.R <- sapply(strsplit(basename(fnRs), "_"), `[`, 1)

# 3. Vérifications : tout doit être OK avant de continuer
length(fnFs); length(fnRs)                     # deux nombres identiques
```

    ## [1] 27

    ## [1] 27

``` r
identical(sample.names.F, sample.names.R)      # TRUE
```

    ## [1] TRUE

``` r
stopifnot(identical(sample.names.F, sample.names.R))

sample.names <- sample.names.F

# 4. Fichiers de sortie filtrés
filtFs <- file.path(path, "filtered", paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path(path, "filtered", paste0(sample.names, "_R_filt.fastq.gz"))
names(filtFs) <- sample.names
names(filtRs) <- sample.names

# 5. Filtrage
out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs,
                     truncLen = c(260, 260),
                     maxN = 0, maxEE = c(2, 2), truncQ = 2,
                     rm.phix = TRUE, compress = TRUE, multithread = FALSE)
head(out)
```

    ##                        reads.in reads.out
    ## SRR18403977_1.fastq.gz    48995     34218
    ## SRR18403978_1.fastq.gz    48855     34127
    ## SRR18403979_1.fastq.gz    40901     27738
    ## SRR18403980_1.fastq.gz    70649     51756
    ## SRR18403981_1.fastq.gz    38016     27293
    ## SRR18403982_1.fastq.gz    45523     30791

``` r
errF <- learnErrors(filtFs, multithread=TRUE)
```

    ## 108191460 total bases in 416121 reads from 12 samples will be used for learning the error rates.

``` r
errR <- learnErrors(filtRs, multithread=TRUE)
```

    ## 108191460 total bases in 416121 reads from 12 samples will be used for learning the error rates.

``` r
plotErrors(errF, nominalQ=TRUE)
```

    ## Warning in scale_y_log10(): log-10 transformation introduced infinite values.

    ## Warning: Removed 164 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 164 rows containing missing values or values outside the scale range
    ## (`geom_line()`).

![](script-projet_files/figure-gfm/unnamed-chunk-15-1.png)<!-- -->

Le graphe de taux d’erreur estimé de changement de base montre une
décroissance régulière avec des courbes plutôt lisses et des bons
ajustements de points. Le taux d’erreur observé reste au dessus de la
ligne rouge même à Q élevé (A2C, A2G, A2T par exemple) ce qui signifie
que le taux d’erreur réel est légèrement plus élevé que le Q annoncé.

``` r
dadaFs <- dada(filtFs, err=errF, multithread=TRUE)
```

    ## Sample 1 - 34218 reads in 14971 unique sequences.
    ## Sample 2 - 34127 reads in 14551 unique sequences.
    ## Sample 3 - 27738 reads in 9745 unique sequences.
    ## Sample 4 - 51756 reads in 15755 unique sequences.
    ## Sample 5 - 27293 reads in 9409 unique sequences.
    ## Sample 6 - 30791 reads in 9590 unique sequences.
    ## Sample 7 - 34483 reads in 16160 unique sequences.
    ## Sample 8 - 41408 reads in 16375 unique sequences.
    ## Sample 9 - 33291 reads in 15827 unique sequences.
    ## Sample 10 - 34329 reads in 19256 unique sequences.
    ## Sample 11 - 32945 reads in 16609 unique sequences.
    ## Sample 12 - 33742 reads in 18013 unique sequences.
    ## Sample 13 - 31104 reads in 9148 unique sequences.
    ## Sample 14 - 36495 reads in 14775 unique sequences.
    ## Sample 15 - 34020 reads in 17268 unique sequences.
    ## Sample 16 - 29040 reads in 9693 unique sequences.
    ## Sample 17 - 29425 reads in 10247 unique sequences.
    ## Sample 18 - 28589 reads in 9493 unique sequences.
    ## Sample 19 - 36341 reads in 14383 unique sequences.
    ## Sample 20 - 37048 reads in 14167 unique sequences.
    ## Sample 21 - 36902 reads in 16017 unique sequences.
    ## Sample 22 - 33855 reads in 14486 unique sequences.
    ## Sample 23 - 31999 reads in 14583 unique sequences.
    ## Sample 24 - 42933 reads in 16445 unique sequences.
    ## Sample 25 - 34156 reads in 14000 unique sequences.
    ## Sample 26 - 39815 reads in 18573 unique sequences.
    ## Sample 27 - 36542 reads in 18110 unique sequences.

``` r
dadaRs <- dada(filtRs, err=errR, multithread=TRUE)
```

    ## Sample 1 - 34218 reads in 23791 unique sequences.
    ## Sample 2 - 34127 reads in 23677 unique sequences.
    ## Sample 3 - 27738 reads in 17273 unique sequences.
    ## Sample 4 - 51756 reads in 27557 unique sequences.
    ## Sample 5 - 27293 reads in 16131 unique sequences.
    ## Sample 6 - 30791 reads in 17798 unique sequences.
    ## Sample 7 - 34483 reads in 23803 unique sequences.
    ## Sample 8 - 41408 reads in 26497 unique sequences.
    ## Sample 9 - 33291 reads in 23733 unique sequences.
    ## Sample 10 - 34329 reads in 27610 unique sequences.
    ## Sample 11 - 32945 reads in 24340 unique sequences.
    ## Sample 12 - 33742 reads in 26584 unique sequences.
    ## Sample 13 - 31104 reads in 17672 unique sequences.
    ## Sample 14 - 36495 reads in 23313 unique sequences.
    ## Sample 15 - 34020 reads in 25630 unique sequences.
    ## Sample 16 - 29040 reads in 17534 unique sequences.
    ## Sample 17 - 29425 reads in 18287 unique sequences.
    ## Sample 18 - 28589 reads in 17594 unique sequences.
    ## Sample 19 - 36341 reads in 23522 unique sequences.
    ## Sample 20 - 37048 reads in 23673 unique sequences.
    ## Sample 21 - 36902 reads in 25193 unique sequences.
    ## Sample 22 - 33855 reads in 22982 unique sequences.
    ## Sample 23 - 31999 reads in 22726 unique sequences.
    ## Sample 24 - 42933 reads in 27563 unique sequences.
    ## Sample 25 - 34156 reads in 22903 unique sequences.
    ## Sample 26 - 39815 reads in 29003 unique sequences.
    ## Sample 27 - 36542 reads in 27770 unique sequences.

``` r
dadaFs[[1]]
```

    ## dada-class: object describing DADA2 denoising results
    ## 693 sequence variants were inferred from 14971 input unique sequences.
    ## Key parameters: OMEGA_A = 1e-40, OMEGA_C = 1e-40, BAND_SIZE = 16

On applique l’algorithme d’interférence des core échantillons à la
sequence de données qu’on a filtré et recoupé plus tot

``` r
mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs, verbose=TRUE)
```

    ## 19781 paired-reads (in 927 unique pairings) successfully merged out of 29080 (in 5840 pairings) input.

    ## 19709 paired-reads (in 1039 unique pairings) successfully merged out of 28975 (in 5586 pairings) input.

    ## 18522 paired-reads (in 713 unique pairings) successfully merged out of 24183 (in 3360 pairings) input.

    ## 36761 paired-reads (in 1859 unique pairings) successfully merged out of 46980 (in 8225 pairings) input.

    ## 18884 paired-reads (in 773 unique pairings) successfully merged out of 24484 (in 3636 pairings) input.

    ## 21829 paired-reads (in 962 unique pairings) successfully merged out of 27448 (in 3527 pairings) input.

    ## 19367 paired-reads (in 1066 unique pairings) successfully merged out of 29790 (in 7295 pairings) input.

    ## 24518 paired-reads (in 1178 unique pairings) successfully merged out of 35601 (in 7530 pairings) input.

    ## 18217 paired-reads (in 809 unique pairings) successfully merged out of 28479 (in 6112 pairings) input.

    ## 14774 paired-reads (in 672 unique pairings) successfully merged out of 27608 (in 7574 pairings) input.

    ## 17566 paired-reads (in 695 unique pairings) successfully merged out of 27789 (in 6206 pairings) input.

    ## 15245 paired-reads (in 694 unique pairings) successfully merged out of 27205 (in 6780 pairings) input.

    ## 22273 paired-reads (in 753 unique pairings) successfully merged out of 27884 (in 3341 pairings) input.

    ## 22296 paired-reads (in 1340 unique pairings) successfully merged out of 32010 (in 7193 pairings) input.

    ## 16659 paired-reads (in 773 unique pairings) successfully merged out of 28309 (in 6631 pairings) input.

    ## 19750 paired-reads (in 793 unique pairings) successfully merged out of 25832 (in 3896 pairings) input.

    ## 20399 paired-reads (in 780 unique pairings) successfully merged out of 26119 (in 3225 pairings) input.

    ## 19151 paired-reads (in 765 unique pairings) successfully merged out of 24793 (in 3430 pairings) input.

    ## 23233 paired-reads (in 1016 unique pairings) successfully merged out of 31746 (in 5778 pairings) input.

    ## 23689 paired-reads (in 1121 unique pairings) successfully merged out of 32298 (in 6003 pairings) input.

    ## 22362 paired-reads (in 1081 unique pairings) successfully merged out of 32049 (in 6336 pairings) input.

    ## 20116 paired-reads (in 894 unique pairings) successfully merged out of 29130 (in 6017 pairings) input.

    ## 18528 paired-reads (in 796 unique pairings) successfully merged out of 27264 (in 5652 pairings) input.

    ## 26818 paired-reads (in 1233 unique pairings) successfully merged out of 37930 (in 8043 pairings) input.

    ## 20260 paired-reads (in 980 unique pairings) successfully merged out of 29161 (in 5702 pairings) input.

    ## 19672 paired-reads (in 1330 unique pairings) successfully merged out of 33360 (in 9209 pairings) input.

    ## 18390 paired-reads (in 934 unique pairings) successfully merged out of 30161 (in 7037 pairings) input.

``` r
# Inspect the merger data.frame from the first sample
head(mergers[[1]])
```

    ##                                                                                                                                                                                                                                                                                                                                                                                                                                                                                           sequence
    ## 1 CTTCCAACTCCTACGGGAGGCAGCAGTGGGGAATCTTGCGCAATGGGCGAAAGCCTGACGCAGCGACGCCGCGTGCGGGAAGAAGGCCTTCGGGTTGTAAACCGCTTTCAGGAGGGACGAAGCCACTCAGGTTAATAGCCGAGAGGGTGACGGTACCTCCAGAAGAAGCCCCGGCTAACTACGTGCCAGCAGCCGCGGTAATACGTAGGGGGCAAGCGTTGTCCGGATTTATTGGGCGTAAAGAGCGTGTAGGCGGCCAGATAGGTCTGCTGTGAAAACTCGAGGCTCAACCTCGAGCTGTCGGCGGAAACCATTTGGCTAGAGTCCGGAAGAGGAAAGCGGAATTCCTGGTGTAGCGGTGAAATGCGCAGATATCAGGAAGAACACCCGTGGCGAAGGCGGCTTTCTGGGACGGTACTGACGCTGAGACGCGAAAGCGTGGGGAGCGAACAGGATTAGAAACCCCTGTAGTCCTAAGGC
    ## 2                         CTTCCAACTCCTACGGGAGGCAGCAGTCGGGAATTTTGCGCAATGGACGAAAGTCTGACGCAGCAACGCCGCGTGAGGGATGAAGGCCTTCGGGTTGTAAACCTCTTTTGTCAGGGAAGATAATGACGGTACCTGGCGAATAAGCCACGGCTAACTACGTGCCAGCAGCCGCGGTAATACGTAGGTGGCAAGCGTTGTCCGGATTTACTGGGCGTAAAGAGCGCGCAGGCGGTCGACCAAGTCGCGTGTGAAAGCCCCCGGCTCAACTGGGGAGGGTCACGCGATACTGATCGACTCGAAGGCAGGAGAGGGAAGTGGAATTCCCGGTGTAGTGGTGAAATGCGTAGATATCGGGAGGAACACCAGTGGCGAAGGCGACTTCCTGGCCTGTTCTTGACGCTGAGGCGCGAAAGCTAGGGGAGCAAACGGGATTAGATACCCTAGTAGTCCTAAGGC
    ## 3                         CTTCCAACTCCTACGGGAGGCAGCAGTCGGGAATTTTGCGCAATGGGCGAAAGCCTGACGCAGCAACGCCGCGTGAGGGACGAAGGCCTTCGGGTCGTAAACCTCTTTTCTCAGGGAAGATGATGACGGTACCTGAGGAAGAAGCCACGGCTAACTACGTGCCAGCAGCCGCGGTAATACGTAGGTGGCGAGCGTTGTCCGGATTTACTGGGCGTAAAGAGCGCGCAGGCGGTTGGTCAAGTCGAATGTGAAAGCCCCCGGCTCAACTGGGGAGGGTCATTCGATACTGGTCGACTCGAAGGCAGGAGAGGGACGTGGAATTCCCGGTGTAGTGGTGAAATGCGTAGATATCGGGAGGAACACCAGTGGCGAAGGCGGCGTCCTGGCCTGTTCTTGACGCTGAGGCGCGAAAGCCAGGGGAGCGAACGGGATTAGAAACCCGAGTAGTCCTAAGGC
    ## 4                       CTTCCAACTCCTACGGGAGGCAGCAGCAAGGAATCTTGGGCAATGGGCGAAAGCCTGACCCAGCGACGCCGCGTGAGGGATGAAGGCCTTCGGGTCGTAAACCTCTTTTATGGGGGAAGAAGTTCTGACGGTACCCCATGAATAAGCCACGGCTAACTACGTGCCAGCAGCCGCGGTAATACGTAGGTGGCAAGCGTTGTCCGGATTTACTGGGCGTAAAGGGCTTGTAGGCGGTCCGTTAAGTCTGGTGTGAAATCTCCCGGCTCAACTGGGAGGGGTCATCGGATACTGGCGGACTTGAGGTAGGTAGAGGAAAGCAGAATTCCTGGTGTAGCGGTGAAATGCGTAGATATCAGGAGGAATACCAGTGGCGAAGGCGGCTTTCTGGGCCTATCCTGACGCTGAGGAGCGAAAGCGTGGGGAGCAAACCGGATTAGATACCCCAGTAGTCCTAAGGC
    ## 5                         CTTCCAACTCCTACGGGAGGCAGCAGTGGGGAATATTGGACAATGGGCGCAAGCCTGATCCAGCCATGCCGCGTGAGTGATGAAGGCCCTAGGGTTGTAAAGCTCTTTTGTGCGGGAAGATAATGACGGTACCGCAAGAATAAGCCCCGGCTAACTTCGTGCCAGCAGCCGCGGTAATACGAAGGGGGCTAGCGTTGCTCGGAATCACTGGGCGTAAAGGGTGCGTAGGCGGGTCTTTAAGTCAGGGGTGAAATCCTGGAGCTCAACTCCAGAACTGCCTTTGATACTGAGGATCTTGAGTTCGGGAGAGGTGAGTGGAACTGCGAGTGTAGAGGTGAAATTCGTAGATATTCGCAAGAACACCAGTGGCGAAGGCGGCTCACTGGCCCGATACTGACGCTGAGGCACGAAAGCGTGGGGAGCAAACAGGATTAGAAACCCTAGTAGTCCTAAGGC
    ## 6                   CTTCCAACTCCTACGGGAGGCAGCAGTGGGGAATATTGCGCTAATGCGCGAAAGCGTGACGCAGCGACGCCGCGTGGGGGATGAAGGCCCTCGGGTCGTAAACCCCTTTCGCCAGGGACGAAGGGAAACTGACGGTACCTGGAGAAGAAGTCCCGGCTAACTACGTGCCAGCAGCCGCGGTAACACGTAGGGGACGAGCGTTGTCCGGAATTATTGGGCGTAAAGCGCGCGTAGGCGGTCGTGCAAGTCGGATGTGAAAATCCCGGGCTCAACCCGGGACCTGCACCCGATACTGCTCGACTCGAGGTAGGTAGGGGAGATCGGAATTCCTGGTGTAGCGGTGAAATGCGCAGATATCAGGAGGAACACCGGTGGCGAAGGCGGATCTCTGGGCCTTACCTGACGCTGAGGCGCGAAAGCTAGGGGAGCGAACAGGATTAGAAACCCTTGTAGTCCTAAGGC
    ##   abundance forward reverse nmatch nmismatch nindel prefer accept
    ## 1       180      17      60     40         0      0      1   TRUE
    ## 2       172      15     186     64         0      0      1   TRUE
    ## 3       162      22      81     64         0      0      1   TRUE
    ## 4       155      11      30     62         0      0      1   TRUE
    ## 5       154      25      20     64         0      0      1   TRUE
    ## 6       149       7     254     58         0      0      1   TRUE

on fusionne les sequences forward et reverse qu’on a débruité au niveau
des sequences chevauchantes

``` r
seqtab <- makeSequenceTable(mergers)
dim(seqtab)
```

    ## [1]    27 25976

``` r
# Inspect distribution of sequence lengths
table(nchar(getSequences(seqtab)))
```

    ## 
    ##  275  434  455  456  457  458  459  460  461  462  463  464  465  466  468  469 
    ##    2    2   22 4595 2740 1939  444  714 2588  349   57   22   15    1   14    5 
    ##  470  471  472  473  474  475  476  477  478  479  480  481  482  483  484  500 
    ##  190   27  110  248   19 1288  361    3    3  107 1102 7054 1908    4   20    2 
    ##  501  503  507 
    ##    5    7    9

on construit une table d’amplicon sequence variant (ASV). la table est
une matrice où les lignes correspondent aux échantillons et les colonnes
correspondent aux variants de sequences. On a 27 échantillons avec 25976
ASV en prenant en compte les chimères sur la région V3-V4 du 16S
amplifié.

``` r
seqtab.nochim <- removeBimeraDenovo(seqtab, method="consensus", multithread=TRUE, verbose=TRUE)
```

    ## Identified 13794 bimeras out of 25976 input sequences.

``` r
dim(seqtab.nochim)
```

    ## [1]    27 12182

``` r
sum(seqtab.nochim)/sum(seqtab)
```

    ## [1] 0.7926567

On enlève les chimères. les sequences chimériques sont idéentifiées si
elles peuvent être reconstruites en combinant les segments gauches et
droits de 2 sequences “parentales”, ces sequences ne peuvent pas exister
dans la nature mais sont créées lors de la formation des ASV. On a
finalement que 12 182 ASV, soit environ 53% des ASV de base qui étaient
des chimères. Ratio de 0.79 qui indique que 21% des reads étaient des
chimères qui ont été retirées.

``` r
getN <- function(x) sum(getUniques(x))
track <- cbind(out, sapply(dadaFs, getN), sapply(dadaRs, getN), sapply(mergers, getN), rowSums(seqtab.nochim))
# If processing a single sample, remove the sapply calls: e.g. replace sapply(dadaFs, getN) with getN(dadaFs)
colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
rownames(track) <- sample.names
head(track)
```

    ##             input filtered denoisedF denoisedR merged nonchim
    ## SRR18403977 48995    34218     31916     30644  19781   15871
    ## SRR18403978 48855    34127     32045     30382  19709   16092
    ## SRR18403979 40901    27738     26206     25215  18522   15410
    ## SRR18403980 70649    51756     49778     48533  36761   27210
    ## SRR18403981 38016    27293     26151     25287  18884   15485
    ## SRR18403982 45523    30791     29402     28312  21829   16126

``` r
taxa <- assignTaxonomy(
  seqtab.nochim,
  "/home/rstudio/Projet ADM/Data-projet-ADM/silva_nr99_v138.1_train_set.fa.gz",
  multithread = TRUE
)
```

``` r
taxa.print <- taxa # Removing sequence rownames for display only
rownames(taxa.print) <- NULL
head(taxa.print)
```

    ##      Kingdom    Phylum             Class            Order          
    ## [1,] "Bacteria" "Actinobacteriota" "Actinobacteria" "Micrococcales"
    ## [2,] "Bacteria" "Actinobacteriota" "Actinobacteria" "Micrococcales"
    ## [3,] "Bacteria" "Actinobacteriota" "Actinobacteria" "Micrococcales"
    ## [4,] "Bacteria" "Actinobacteriota" "Actinobacteria" "Micrococcales"
    ## [5,] "Bacteria" "Actinobacteriota" "Actinobacteria" "Micrococcales"
    ## [6,] "Bacteria" "Actinobacteriota" "Actinobacteria" "Micrococcales"
    ##      Family           Genus              
    ## [1,] "Micrococcaceae" NA                 
    ## [2,] "Micrococcaceae" NA                 
    ## [3,] "Micrococcaceae" "Pseudarthrobacter"
    ## [4,] "Micrococcaceae" NA                 
    ## [5,] "Micrococcaceae" NA                 
    ## [6,] "Micrococcaceae" NA

Ici on met en évidendce la classification des organismes présents dans
les échantillons jusqu’au genre si possible.

Partie PHYLOSEQ:

coller ceci dans le terminal : sudo apt update && sudo apt install -y
libglpk-dev

``` r
install.packages("igraph", type = "source") 
```

    ## Installing package into '/usr/local/lib/R/site-library'
    ## (as 'lib' is unspecified)

``` r
BiocManager::install("phyloseq", update = FALSE, force = TRUE)
```

    ## 'getOption("repos")' replaces Bioconductor standard repositories, see
    ## 'help("repositories", package = "BiocManager")' for details.
    ## Replacement repositories:
    ##     CRAN: https://p3m.dev/cran/__linux__/noble/latest

    ## Bioconductor version 3.23 (BiocManager 1.30.27), R 4.6.1 (2026-06-24)

    ## Installing package(s) 'phyloseq'

``` r
library(phyloseq); packageVersion("phyloseq")
```

    ## [1] '1.56.0'

``` r
library(Biostrings); packageVersion("Biostrings")
```

    ## Loading required package: BiocGenerics

    ## Loading required package: generics

    ## 
    ## Attaching package: 'generics'

    ## The following objects are masked from 'package:base':
    ## 
    ##     as.difftime, as.factor, as.ordered, intersect, is.element, setdiff,
    ##     setequal, union

    ## 
    ## Attaching package: 'BiocGenerics'

    ## The following objects are masked from 'package:stats':
    ## 
    ##     IQR, mad, sd, var, xtabs

    ## The following objects are masked from 'package:base':
    ## 
    ##     anyDuplicated, aperm, append, as.data.frame, basename, cbind,
    ##     colnames, dirname, do.call, duplicated, eval, evalq, Filter, Find,
    ##     get, grep, grepl, is.unsorted, lapply, Map, mapply, match, mget,
    ##     order, paste, pmax, pmax.int, pmin, pmin.int, Position, rank,
    ##     rbind, Reduce, rownames, sapply, saveRDS, table, tapply, unique,
    ##     unsplit, which.max, which.min

    ## Loading required package: S4Vectors

    ## Loading required package: stats4

    ## 
    ## Attaching package: 'S4Vectors'

    ## The following object is masked from 'package:utils':
    ## 
    ##     findMatches

    ## The following objects are masked from 'package:base':
    ## 
    ##     expand.grid, I, unname

    ## Loading required package: IRanges

    ## 
    ## Attaching package: 'IRanges'

    ## The following object is masked from 'package:phyloseq':
    ## 
    ##     distance

    ## Loading required package: XVector

    ## Loading required package: Seqinfo

    ## 
    ## Attaching package: 'Biostrings'

    ## The following object is masked from 'package:base':
    ## 
    ##     strsplit

    ## [1] '2.80.2'

``` r
library(ggplot2); packageVersion("ggplot2")
```

    ## [1] '4.0.4'

``` r
samples.out <- rownames(seqtab.nochim)
subject <- sapply(strsplit(samples.out, "D"), `[`, 1)
gender <- substr(subject,1,1)
subject <- substr(subject,2,999)
day <- as.integer(sapply(strsplit(samples.out, "D"), `[`, 2))
samdf <- data.frame(Subject=subject, Gender=gender, Day=day)
samdf$When <- "Early"
samdf$When[samdf$Day>100] <- "Late"
rownames(samdf) <- samples.out
```

``` r
ps <- phyloseq(otu_table(seqtab.nochim, taxa_are_rows=FALSE),
               sample_data(samdf),
               tax_table(taxa))
ps <- prune_samples(sample_names(ps) != "Mock", ps) # Remove mock sample
```

``` r
dna <- Biostrings::DNAStringSet(taxa_names(ps))
names(dna) <- taxa_names(ps)
ps <- merge_phyloseq(ps, dna)
taxa_names(ps) <- paste0("ASV", seq(ntaxa(ps)))
ps
```

    ## phyloseq-class experiment-level object
    ## otu_table()   OTU Table:         [ 12182 taxa and 27 samples ]
    ## sample_data() Sample Data:       [ 27 samples by 4 sample variables ]
    ## tax_table()   Taxonomy Table:    [ 12182 taxa by 6 taxonomic ranks ]
    ## refseq()      DNAStringSet:      [ 12182 reference sequences ]

Les sequences d’ADN de chaque ASV sont stockées et renommées, puis
affichée en aperçu grâce à “ps”.

``` r
sample_names(ps)
```

    ##  [1] "SRR18403977" "SRR18403978" "SRR18403979" "SRR18403980" "SRR18403981"
    ##  [6] "SRR18403982" "SRR18403983" "SRR18403984" "SRR18403985" "SRR18403986"
    ## [11] "SRR18403987" "SRR18403988" "SRR18403989" "SRR18403990" "SRR18403991"
    ## [16] "SRR18403992" "SRR18403993" "SRR18403994" "SRR18403995" "SRR18403996"
    ## [21] "SRR18403997" "SRR18403998" "SRR18403999" "SRR18404000" "SRR18404001"
    ## [26] "SRR18404002" "SRR18404003"

``` r
sample_data(ps)
```

    ##                Subject Gender Day  When
    ## SRR18403977 RR18403977      S  NA Early
    ## SRR18403978 RR18403978      S  NA Early
    ## SRR18403979 RR18403979      S  NA Early
    ## SRR18403980 RR18403980      S  NA Early
    ## SRR18403981 RR18403981      S  NA Early
    ## SRR18403982 RR18403982      S  NA Early
    ## SRR18403983 RR18403983      S  NA Early
    ## SRR18403984 RR18403984      S  NA Early
    ## SRR18403985 RR18403985      S  NA Early
    ## SRR18403986 RR18403986      S  NA Early
    ## SRR18403987 RR18403987      S  NA Early
    ## SRR18403988 RR18403988      S  NA Early
    ## SRR18403989 RR18403989      S  NA Early
    ## SRR18403990 RR18403990      S  NA Early
    ## SRR18403991 RR18403991      S  NA Early
    ## SRR18403992 RR18403992      S  NA Early
    ## SRR18403993 RR18403993      S  NA Early
    ## SRR18403994 RR18403994      S  NA Early
    ## SRR18403995 RR18403995      S  NA Early
    ## SRR18403996 RR18403996      S  NA Early
    ## SRR18403997 RR18403997      S  NA Early
    ## SRR18403998 RR18403998      S  NA Early
    ## SRR18403999 RR18403999      S  NA Early
    ## SRR18404000 RR18404000      S  NA Early
    ## SRR18404001 RR18404001      S  NA Early
    ## SRR18404002 RR18404002      S  NA Early
    ## SRR18404003 RR18404003      S  NA Early

``` r
meta <- as.data.frame(metadata)
rownames(meta) <- meta$Run

all(sample_names(ps) %in% rownames(meta))   # doit afficher TRUE
```

    ## [1] TRUE

``` r
sample_data(ps) <- sample_data(meta[sample_names(ps), ])

head(meta)
```

    ##                     Run Assay.Type AvgSpotLen    Bases  BioProject    BioSample
    ## SRR18403977 SRR18403977   AMPLICON        602 29494990 PRJNA818343 SAMN26856092
    ## SRR18403978 SRR18403978   AMPLICON        602 29410710 PRJNA818343 SAMN26856091
    ## SRR18403979 SRR18403979   AMPLICON        602 24622402 PRJNA818343 SAMN26856090
    ## SRR18403980 SRR18403980   AMPLICON        602 42530698 PRJNA818343 SAMN26856089
    ## SRR18403981 SRR18403981   AMPLICON        602 22885632 PRJNA818343 SAMN26856088
    ## SRR18403982 SRR18403982   AMPLICON        602 27404846 PRJNA818343 SAMN26856087
    ##                          BioSampleModel    Bytes              Center.Name
    ## SRR18403977 Metagenome or environmental 17206854 HARBIN NORMAL UNIVERSITY
    ## SRR18403978 Metagenome or environmental 17052977 HARBIN NORMAL UNIVERSITY
    ## SRR18403979 Metagenome or environmental 14489631 HARBIN NORMAL UNIVERSITY
    ## SRR18403980 Metagenome or environmental 24327259 HARBIN NORMAL UNIVERSITY
    ## SRR18403981 Metagenome or environmental 13344017 HARBIN NORMAL UNIVERSITY
    ## SRR18403982 Metagenome or environmental 15885077 HARBIN NORMAL UNIVERSITY
    ##             Collection_Date Consent DATASTORE.filetype DATASTORE.provider
    ## SRR18403977      2019-09-20  public   fastq,sra,run.zq         gs,s3,ncbi
    ## SRR18403978      2019-09-20  public   sra,run.zq,fastq         gs,ncbi,s3
    ## SRR18403979      2019-09-20  public   sra,run.zq,fastq         gs,s3,ncbi
    ## SRR18403980      2019-09-20  public   run.zq,fastq,sra         ncbi,gs,s3
    ## SRR18403981      2019-09-20  public   sra,run.zq,fastq         s3,gs,ncbi
    ## SRR18403982      2019-09-20  public   run.zq,sra,fastq         ncbi,s3,gs
    ##                                 DATASTORE.region  Experiment
    ## SRR18403977 ncbi.public,s3.us-east-1,gs.us-east1 SRX14537886
    ## SRR18403978 ncbi.public,gs.us-east1,s3.us-east-1 SRX14537885
    ## SRR18403979 ncbi.public,gs.us-east1,s3.us-east-1 SRX14537884
    ## SRR18403980 s3.us-east-1,gs.us-east1,ncbi.public SRX14537883
    ## SRR18403981 s3.us-east-1,ncbi.public,gs.us-east1 SRX14537882
    ## SRR18403982 s3.us-east-1,gs.us-east1,ncbi.public SRX14537881
    ##             geo_loc_name_country geo_loc_name_country_continent geo_loc_name
    ## SRR18403977                China                           Asia  China: mohe
    ## SRR18403978                China                           Asia  China: mohe
    ## SRR18403979                China                           Asia  China: mohe
    ## SRR18403980                China                           Asia  China: mohe
    ## SRR18403981                China                           Asia  China: mohe
    ## SRR18403982                China                           Asia  China: mohe
    ##                Host     Instrument isolation_source          lat_lon
    ## SRR18403977 missing Illumina MiSeq      soil sample 53.22 N 122.22 E
    ## SRR18403978 missing Illumina MiSeq      soil sample 53.22 N 122.23 E
    ## SRR18403979 missing Illumina MiSeq      soil sample 53.22 N 122.27 E
    ## SRR18403980 missing Illumina MiSeq      soil sample 53.22 N 122.25 E
    ## SRR18403981 missing Illumina MiSeq      soil sample 53.21 N 122.25 E
    ## SRR18403982 missing Illumina MiSeq      soil sample 53.21 N 122.29 E
    ##             Library.Name LibraryLayout LibrarySelection LibrarySource
    ## SRR18403977          B10        PAIRED              PCR   METAGENOMIC
    ## SRR18403978           B9        PAIRED              PCR   METAGENOMIC
    ## SRR18403979           B8        PAIRED              PCR   METAGENOMIC
    ## SRR18403980           B7        PAIRED              PCR   METAGENOMIC
    ## SRR18403981           B6        PAIRED              PCR   METAGENOMIC
    ## SRR18403982           B5        PAIRED              PCR   METAGENOMIC
    ##                    Organism Platform          ReleaseDate          create_date
    ## SRR18403977 soil metagenome ILLUMINA 2022-03-22T00:00:00Z 2022-03-21T22:40:00Z
    ## SRR18403978 soil metagenome ILLUMINA 2022-03-22T00:00:00Z 2022-03-21T22:39:00Z
    ## SRR18403979 soil metagenome ILLUMINA 2022-03-22T00:00:00Z 2022-03-21T22:39:00Z
    ## SRR18403980 soil metagenome ILLUMINA 2022-03-22T00:00:00Z 2022-03-21T22:48:00Z
    ## SRR18403981 soil metagenome ILLUMINA 2022-03-22T00:00:00Z 2022-03-21T22:40:00Z
    ## SRR18403982 soil metagenome ILLUMINA 2022-03-22T00:00:00Z 2022-03-21T22:45:00Z
    ##             version Sample.Name SRA.Study
    ## SRR18403977       1         B10 SRP365138
    ## SRR18403978       1          B9 SRP365138
    ## SRR18403979       1          B8 SRP365138
    ## SRR18403980       1          B7 SRP365138
    ## SRR18403981       1          B6 SRP365138
    ## SRR18403982       1          B5 SRP365138

``` r
meta$Groupe <- sub("[0-9]+$", "", meta$Sample.Name)
rownames(meta) <- meta$Run

sample_data(ps) <- sample_data(meta[sample_names(ps), ])

table(sample_data(ps)$Groupe)   
```

    ## 
    ##  B 
    ## 27

Les 3 chunks de code au dessus sont pour retrouver la variable “groupe”
pour le chunk suivant avec le plot_richness, qui était vide parce que je
mettais les mauvaises données dedans.

``` r
library(ggplot2)

num <- as.integer(sub("B", "", sample_data(ps)$Sample.Name))

couche <- (num - 1) %/% 3 + 1    

sample_data(ps)$Couche <- factor(paste0("B", couche), levels = paste0("B", 1:9))
sample_data(ps)$Horizon <- ifelse(couche <= 5, "Couche active", "Pergélisol")

# Par profondeur
plot_richness(ps, x = "Couche", measures = c("Shannon", "Simpson"), color = "Horizon") 
```

    ## Warning: `aes_string()` was deprecated in ggplot2 3.0.0.
    ## ℹ Please use tidy evaluation idioms with `aes()`.
    ## ℹ See also `vignette("ggplot2-in-packages")` for more information.
    ## ℹ The deprecated feature was likely used in the phyloseq package.
    ##   Please report the issue at <https://github.com/joey711/phyloseq/issues>.
    ## This warning is displayed once per session.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

![](script-projet_files/figure-gfm/unnamed-chunk-34-1.png)<!-- -->

Calcul de l’alpha-diversité avec les indices de Shannon (diversité
spécifique) et de Simpson dans les 27 échantillons avec les boxplot qui
permettent de résumer la distribution de la diversité. Contrairement à
l’article où on a un indice de Shannon significativement plus élevé dans
la couche active que dans le pergélisol, ici on a pas de différence
visible entre la couche active et le pergélisol, que ce soit pour
l’indice de Shannon ou de Simpson. On n’observe pas de diminution nette
de la diversité avec la profondeur.

``` r
ps.prop <- transform_sample_counts(ps, function(otu) otu/sum(otu))
ord.nmds.bray <- ordinate(ps.prop, method="NMDS", distance="bray")
```

    ## Run 0 stress 0 
    ## Run 1 stress 0 
    ## ... Procrustes: rmse 0.1909279  max resid 0.5799982 
    ## Run 2 stress 0 
    ## ... Procrustes: rmse 0.1868404  max resid 0.5979757 
    ## Run 3 stress 0 
    ## ... Procrustes: rmse 0.1859788  max resid 0.5619026 
    ## Run 4 stress 0 
    ## ... Procrustes: rmse 0.1851298  max resid 0.5420606 
    ## Run 5 stress 0 
    ## ... Procrustes: rmse 0.1861779  max resid 0.5390933 
    ## Run 6 stress 0 
    ## ... Procrustes: rmse 0.1869651  max resid 0.5873478 
    ## Run 7 stress 0 
    ## ... Procrustes: rmse 0.1799108  max resid 0.5571764 
    ## Run 8 stress 0 
    ## ... Procrustes: rmse 0.188996  max resid 0.5911612 
    ## Run 9 stress 0 
    ## ... Procrustes: rmse 0.1900016  max resid 0.5641582 
    ## Run 10 stress 0 
    ## ... Procrustes: rmse 0.1801384  max resid 0.5108451 
    ## Run 11 stress 0 
    ## ... Procrustes: rmse 0.1808209  max resid 0.5093177 
    ## Run 12 stress 0 
    ## ... Procrustes: rmse 0.1912732  max resid 0.5796689 
    ## Run 13 stress 0 
    ## ... Procrustes: rmse 0.1846811  max resid 0.5533651 
    ## Run 14 stress 0 
    ## ... Procrustes: rmse 0.1896635  max resid 0.5839207 
    ## Run 15 stress 0 
    ## ... Procrustes: rmse 0.189269  max resid 0.591499 
    ## Run 16 stress 0 
    ## ... Procrustes: rmse 0.1900633  max resid 0.5654209 
    ## Run 17 stress 0 
    ## ... Procrustes: rmse 0.185333  max resid 0.5485405 
    ## Run 18 stress 0 
    ## ... Procrustes: rmse 0.1916156  max resid 0.5772776 
    ## Run 19 stress 0 
    ## ... Procrustes: rmse 0.1875322  max resid 0.5681927 
    ## Run 20 stress 0 
    ## ... Procrustes: rmse 0.1880706  max resid 0.5562924 
    ## *** Best solution was not repeated -- monoMDS stopping criteria:
    ##     20: stress < smin

    ## Warning in metaMDS(veganifyOTU(physeq), distance, ...): stress is (nearly)
    ## zero: you may have insufficient data

    ## Warning in postMDS(out$points, dis, plot = max(0, plot - 1), ...): skipping
    ## half-change scaling: too few points below threshold

Transforme les données en abondance relative. On fait une ordination
basée sur les distances Bray-Curtis, qui correspondent à la
dissimilarité de composition entre échantillons.

``` r
plot_ordination(ps.prop, ord.nmds.bray, color = "Horizon", title="Bray NMDS")
```

![](script-projet_files/figure-gfm/unnamed-chunk-36-1.png)<!-- --> Le
graphique d’ordination NMDS (Non-Metric Multidimensionnal scaling) basé
sur les distances Bray-Curtis. Chaque point est un échantillon, plus 2
points sont proches plus leurs communautés bactériennes se ressemblent.
On aurait tendance à penser que les communautés de la couche active et
du pergélisol sont significativement différentes, et que les points
correspondant à la couche active soient proches les uns des autres et
soient plus éloignés de ceux du pergélisol. On voit bel et bien que les
communautés de la couche active ont tendance à se clusteriser, mais
certaines communautés du pergélisol sont très semblables à celles de la
couche active. Les plus grandes dissimilarité entre communautés sont
cependant des communautés du pergélisol.

``` r
top20 <- names(sort(taxa_sums(ps), decreasing=TRUE))[1:20]
ps.top20 <- transform_sample_counts(ps, function(OTU) OTU/sum(OTU))
ps.top20 <- prune_taxa(top20, ps.top20)
plot_bar(ps.top20, x="Couche", fill="Family") + facet_wrap(~Horizon, scales="free_x")
```

![](script-projet_files/figure-gfm/unnamed-chunk-37-1.png)<!-- -->

En selectionnant les 20 ASV les plus abondantes, on se rend compte
qu’elles appartiennent presque toutes à la famille des Micrococcaceae,
pour le reste elles appartiennent à un taxon non assigné. Les auteurs
font leurs analyses au niveau du phylum et du genre. De plus ils ne
travaillent pas à partir des ASV, leurs données sont regroupées en OTU
et par taxon. Pour la suite des analyses j’essaierai de passer en OTU et
de travailler au niveau du phylum, leurs données au niveau des genres
est moins pertinente à cause du groupe “others” qui prend une part
importante du graphe d’abondance relative.
