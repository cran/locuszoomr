## ----eval=FALSE---------------------------------------------------------------
# # FTP download full summary statistics (308 MB) from SLE GWAS from
# # https://www.ebi.ac.uk/gwas/studies/GCST003156
# library(data.table)
# SLE_gwas <- fread('../bentham_2015_26502338_sle_efo0002690_1_gwas.sumstats.tsv')

## ----eval=FALSE---------------------------------------------------------------
# library(locuszoomr)
# library(EnsDb.Hsapiens.v75)
# 
# zoom(SLE_gwas, ens_db = "EnsDb.Hsapiens.v75")

## ----out.width='100%', echo=FALSE---------------------------------------------
knitr::include_graphics("zoom1a.png")
knitr::include_graphics("zoom1b.png")

## ----eval=FALSE---------------------------------------------------------------
# library(rtracklayer)
# recomb.hg19 <- import.bw("/../hapMapRelease24CombinedRecombMap.bw")
# 
# zoom(SLE_gwas, ens_db = "EnsDb.Hsapiens.v75", recomb = recomb.hg19)

## ----eval=FALSE---------------------------------------------------------------
# zoom(SLE_gwas, ens_db = "EnsDb.Hsapiens.v75", recomb = recomb.hg19, ld_token = "my_token")

## ----out.width='100%', echo=FALSE---------------------------------------------
knitr::include_graphics("zoom_ld.png")

## ----out.width='100%', echo=FALSE---------------------------------------------
knitr::include_graphics("zoom_eqtl.png")

## ----eval=FALSE---------------------------------------------------------------
# download_gwas_catalog()
# zoom(SLE_gwas, ens_db = "EnsDb.Hsapiens.v75", recomb = recomb.hg19,
#      gwas_catalog = TRUE, ld_token = "my_token")

## ----out.width='100%', echo=FALSE---------------------------------------------
knitr::include_graphics("zoom_gcat.png")

## ----eval=FALSE---------------------------------------------------------------
# gcat <- load_gwas_catalog()
# loc <- locus(SLE_gwas, gene = "IRF5", flank = 5e5, ens_db = "EnsDb.Hsapiens.v75")
# loc <- link_gwas_catalog(loc, gcat)
# locus_plotly(loc)

## ----eval=FALSE---------------------------------------------------------------
# # load ensembl Homo sapiens database v113
# library(AnnotationHub)
# ah <- AnnotationHub()
# query(ah, c("EnsDb", "Homo sapiens"))  # shows latest versions
# ensDb_v113 <- ah[["AH119325"]]
# 
# # load hg38 recombination rate data downloaded from UCSC
# recomb1000G <- import.bw("/../recomb1000GAvg.bw")
# 
# # double GWAS, eQTL first
# zoom(eqtlres, data2 = RA_gwas, ens_db = ensDb_v113,
#      eqtl_gene = "gene", beta = c("beta", NA),
#      recomb = recomb1000G, ld_token = "my_token")

## ----out.width='100%', echo=FALSE---------------------------------------------
knitr::include_graphics("dbl_gwas_manh.png")
knitr::include_graphics("dbl_loc_eqtl.png")

## ----eval=FALSE---------------------------------------------------------------
# library(locuszoomr)
# library(EnsDb.Hsapiens.v75)
# 
# loc <- locus(SLE_gwas, seqname = "7", xrange = c(128083877, 129083877),
#              ens_db = "EnsDb.Hsapiens.v75", chrom = "chrom", pos = "pos",
#              p = "p", labs = "rsid", index_snp = "rs35000415")
# loc <- link_LD(loc, token = Sys.getenv("LDLINK_TOKEN"), pop = "EUR")
# gcat <- load_gwas_catalog()
# loc <- link_gwas_catalog(loc, gcat)
# 
# oldpar <- set_layers(2)
# scatter_plot(loc, xticks = FALSE, r2_min = 0.5)
# trait_plot(loc, r2_min = 0.5,
#            size_by_r2 = FALSE)
# genetracks(loc, maxrows = 8)
# par(oldpar)

