Endospore_article
================
2026-11-18

### Pipeline DADA2 appliqué à l’article “Metabolic responses of thermophilic endospores to sudden heat-induced perturbation in marine sediment samples”

## Contexte

L’article étudient des sédiments froids d’un fjord arctique qui
contiennent des endospores de bactéries thermophiles dormantes. Les
sédiments sont pasteurisés (80°C, 1h), puis incubés à 50°C pendant 216h,
avec ou sans ajout d’un mélange d’acides gras volatils (VFA). Les
auteurs suivent la germination de ces spores et la succession des
populations, des Clostridia fermentaires apparaissent d’abord, puis des
Desulfotomaculia sulfato-réductrices.

Le gène de l’ARNr 16S (région V3-V4) a été séquencé en MiSeq. L’étude
compte 27 librairies : 3 réplicats de sédiment non chauffé (0 h), puis 1
librairie par traitement (sans ajout ou VFA) à chacun des 12 temps
d’incubation, de 12 à 216 h.

## Préparation du DADA2

``` r
library(dada2)
```

    ## Loading required package: Rcpp

``` r
ech = read.table ("SraRunTable(1).csv", header=TRUE, dec=".", stringsAsFactors=TRUE, sep=";")
head (ech)
```

    ##                                                                                                                                                                                                                                                                                    Run.amendment.Assay.Type.AvgSpotLen.Bases.BioProject.BioSample.BioSampleModel.Bytes.Center.Name.Collection_Date.Consent.DATASTORE.filetype.DATASTORE.provider.DATASTORE.region.Depth.elevation.env_broad_scale.env_local_scale.env_medium.Experiment.geo_l ...
    ## 1    SRR19449578,Succinate,AMPLICON,600,16685426,PRJNA843862,SAMN28771827,MIMS.me,MIGS/MIMS/MIMARKS.sediment,10629769,UNIVERSITY OF CALGARY,2007-08,public,fastq,sra,run.zq,s3,ncbi,gs,s3.us-east-1,ncbi.public,gs.us-east1,210 m,not applicable,Marine sediment biome,Sea floor,Sediment,SRX15502721,Norway,Europe,Norway: Svalbard,Yes,Illumina MiSeq,79.43 N 11.05 E,=A11&", SSUV34",PAIRED,PCR,METAGENOMIC,marine sediment metagenome,ILLUMINA,2022-05-31T00:00:00Z,Replicate 1,2022-05-31T01:43:00Z,1,Haps corer,StnJ-SUC-24h,SRP377683,24 h
    ## 2    SRR19449579,Succinate,AMPLICON,600,16520437,PRJNA843862,SAMN28771826,MIMS.me,MIGS/MIMS/MIMARKS.sediment,10611263,UNIVERSITY OF CALGARY,2007-08,public,sra,run.zq,fastq,gs,s3,ncbi,ncbi.public,s3.us-east-1,gs.us-east1,210 m,not applicable,Marine sediment biome,Sea floor,Sediment,SRX15502720,Norway,Europe,Norway: Svalbard,Yes,Illumina MiSeq,79.43 N 11.05 E,=A10&", SSUV34",PAIRED,PCR,METAGENOMIC,marine sediment metagenome,ILLUMINA,2022-05-31T00:00:00Z,Replicate 1,2022-05-31T01:43:00Z,1,Haps corer,StnJ-SUC-12h,SRP377683,12 h
    ## 3 SRR19449580,Propionate,AMPLICON,600,110906918,PRJNA843862,SAMN28771825,MIGS/MIMS/MIMARKS.sediment,MIMS.me,77149353,UNIVERSITY OF CALGARY,2007-08,public,sra,fastq,run.zq,gs,ncbi,s3,ncbi.public,s3.us-east-1,gs.us-east1,210 m,not applicable,Marine sediment biome,Sea floor,Sediment,SRX15502719,Norway,Europe,Norway: Svalbard,Yes,Illumina MiSeq,79.43 N 11.05 E,=A9&", SSUV34",PAIRED,PCR,METAGENOMIC,marine sediment metagenome,ILLUMINA,2022-05-31T00:00:00Z,Replicate 1,2022-05-31T01:44:00Z,1,Haps corer,StnJ-PRO-144h,SRP377683,144 h
    ## 4    SRR19449581,Lactate,AMPLICON,600,131238428,PRJNA843862,SAMN28771824,MIMS.me,MIGS/MIMS/MIMARKS.sediment,89384543,UNIVERSITY OF CALGARY,2007-08,public,sra,fastq,run.zq,ncbi,gs,s3,gs.us-east1,ncbi.public,s3.us-east-1,210 m,not applicable,Marine sediment biome,Sea floor,Sediment,SRX15502718,Norway,Europe,Norway: Svalbard,Yes,Illumina MiSeq,79.43 N 11.05 E,=A8&", SSUV34",PAIRED,PCR,METAGENOMIC,marine sediment metagenome,ILLUMINA,2022-05-31T00:00:00Z,Replicate 1,2022-05-31T01:44:00Z,1,Haps corer,StnJ-LAC-144h,SRP377683,144 h
    ## 5 SRR19449582,Unamended,AMPLICON,600,243038283,PRJNA843862,SAMN28771823,MIMS.me,MIGS/MIMS/MIMARKS.sediment,162805393,UNIVERSITY OF CALGARY,2007-08,public,fastq,run.zq,sra,ncbi,gs,s3,gs.us-east1,ncbi.public,s3.us-east-1,210 m,not applicable,Marine sediment biome,Sea floor,Sediment,SRX15502717,Norway,Europe,Norway: Svalbard,No,Illumina MiSeq,79.43 N 11.05 E,=A7&", SSUV34",PAIRED,PCR,METAGENOMIC,marine sediment metagenome,ILLUMINA,2022-05-31T00:00:00Z,Replicate 3,2022-05-31T01:44:00Z,1,Haps corer,StnJ-insitu-rep3,SRP377683,0 h
    ## 6   SRR19449583,VFA mix,AMPLICON,600,30747024,PRJNA843862,SAMN28771861,MIMS.me,MIGS/MIMS/MIMARKS.sediment,19599703,UNIVERSITY OF CALGARY,2007-08,public,sra,fastq,run.zq,ncbi,s3,gs,s3.us-east-1,gs.us-east1,ncbi.public,210 m,not applicable,Marine sediment biome,Sea floor,Sediment,SRX15502716,Norway,Europe,Norway: Svalbard,Yes,Illumina MiSeq,79.43 N 11.05 E,=A45&", SSUV34",PAIRED,PCR,METAGENOMIC,marine sediment metagenome,ILLUMINA,2022-05-31T00:00:00Z,Replicate 1,2022-05-31T01:43:00Z,1,Haps corer,StnJ-VFA6-216h,SRP377683,216 h

``` r
path <- "/home/rstudio/tutoriel_dada2/Endospore/data_endospore"
list.files(path)
```

    ##  [1] "ena-file-download-read_run-PRJNA843862-fastq_ftp-20261118-1329.sh"
    ##  [2] "filtered"                                                         
    ##  [3] "SRR19449578_1.fastq.gz"                                           
    ##  [4] "SRR19449578_2.fastq.gz"                                           
    ##  [5] "SRR19449579_1.fastq.gz"                                           
    ##  [6] "SRR19449579_2.fastq.gz"                                           
    ##  [7] "SRR19449580_1.fastq.gz"                                           
    ##  [8] "SRR19449580_2.fastq.gz"                                           
    ##  [9] "SRR19449581_1.fastq.gz"                                           
    ## [10] "SRR19449581_2.fastq.gz"                                           
    ## [11] "SRR19449582_1.fastq.gz"                                           
    ## [12] "SRR19449582_2.fastq.gz"                                           
    ## [13] "SRR19449583_1.fastq.gz"                                           
    ## [14] "SRR19449583_2.fastq.gz"                                           
    ## [15] "SRR19449584_1.fastq.gz"                                           
    ## [16] "SRR19449584_2.fastq.gz"                                           
    ## [17] "SRR19449585_1.fastq.gz"                                           
    ## [18] "SRR19449585_2.fastq.gz"                                           
    ## [19] "SRR19449586_1.fastq.gz"                                           
    ## [20] "SRR19449586_2.fastq.gz"                                           
    ## [21] "SRR19449587_1.fastq.gz"                                           
    ## [22] "SRR19449587_2.fastq.gz"                                           
    ## [23] "SRR19449588_1.fastq.gz"                                           
    ## [24] "SRR19449588_2.fastq.gz"                                           
    ## [25] "SRR19449589_1.fastq.gz"                                           
    ## [26] "SRR19449589_2.fastq.gz"                                           
    ## [27] "SRR19449590_1.fastq.gz"                                           
    ## [28] "SRR19449590_2.fastq.gz"                                           
    ## [29] "SRR19449591_1.fastq.gz"                                           
    ## [30] "SRR19449591_2.fastq.gz"                                           
    ## [31] "SRR19449592_1.fastq.gz"                                           
    ## [32] "SRR19449592_2.fastq.gz"                                           
    ## [33] "SRR19449593_1.fastq.gz"                                           
    ## [34] "SRR19449593_2.fastq.gz"                                           
    ## [35] "SRR19449594_1.fastq.gz"                                           
    ## [36] "SRR19449594_2.fastq.gz"                                           
    ## [37] "SRR19449595_1.fastq.gz"                                           
    ## [38] "SRR19449595_2.fastq.gz"                                           
    ## [39] "SRR19449596_1.fastq.gz"                                           
    ## [40] "SRR19449596_2.fastq.gz"                                           
    ## [41] "SRR19449597_1.fastq.gz"                                           
    ## [42] "SRR19449597_2.fastq.gz"                                           
    ## [43] "SRR19449598_1.fastq.gz"                                           
    ## [44] "SRR19449598_2.fastq.gz"                                           
    ## [45] "SRR19449599_1.fastq.gz"                                           
    ## [46] "SRR19449599_2.fastq.gz"                                           
    ## [47] "SRR19449600_1.fastq.gz"                                           
    ## [48] "SRR19449600_2.fastq.gz"                                           
    ## [49] "SRR19449601_1.fastq.gz"                                           
    ## [50] "SRR19449601_2.fastq.gz"                                           
    ## [51] "SRR19449602_1.fastq.gz"                                           
    ## [52] "SRR19449602_2.fastq.gz"                                           
    ## [53] "SRR19449603_1.fastq.gz"                                           
    ## [54] "SRR19449603_2.fastq.gz"                                           
    ## [55] "SRR19449604_1.fastq.gz"                                           
    ## [56] "SRR19449604_2.fastq.gz"                                           
    ## [57] "SRR19449605_1.fastq.gz"                                           
    ## [58] "SRR19449605_2.fastq.gz"                                           
    ## [59] "SRR19449606_1.fastq.gz"                                           
    ## [60] "SRR19449606_2.fastq.gz"                                           
    ## [61] "SRR19449607_1.fastq.gz"                                           
    ## [62] "SRR19449607_2.fastq.gz"                                           
    ## [63] "SRR19449608_1.fastq.gz"                                           
    ## [64] "SRR19449608_2.fastq.gz"                                           
    ## [65] "SRR19449609_1.fastq.gz"                                           
    ## [66] "SRR19449609_2.fastq.gz"                                           
    ## [67] "SRR19449610_1.fastq.gz"                                           
    ## [68] "SRR19449610_2.fastq.gz"                                           
    ## [69] "SRR19449611_1.fastq.gz"                                           
    ## [70] "SRR19449611_2.fastq.gz"                                           
    ## [71] "SRR19449612_1.fastq.gz"                                           
    ## [72] "SRR19449612_2.fastq.gz"                                           
    ## [73] "SRR19449613_1.fastq.gz"                                           
    ## [74] "SRR19449613_2.fastq.gz"                                           
    ## [75] "SRR19449614_1.fastq.gz"                                           
    ## [76] "SRR19449614_2.fastq.gz"                                           
    ## [77] "SRR19449615_1.fastq.gz"                                           
    ## [78] "SRR19449615_2.fastq.gz"                                           
    ## [79] "SRR19449616_1.fastq.gz"                                           
    ## [80] "SRR19449616_2.fastq.gz"                                           
    ## [81] "SRR19449617_1.fastq.gz"                                           
    ## [82] "SRR19449617_2.fastq.gz"                                           
    ## [83] "SRR19449618_1.fastq.gz"                                           
    ## [84] "SRR19449618_2.fastq.gz"                                           
    ## [85] "SRR19449619_1.fastq.gz"                                           
    ## [86] "SRR19449619_2.fastq.gz"                                           
    ## [87] "SRR19449620_1.fastq.gz"                                           
    ## [88] "SRR19449620_2.fastq.gz"                                           
    ## [89] "SRR19449621_1.fastq.gz"                                           
    ## [90] "SRR19449621_2.fastq.gz"

## 1 - Profils de qualité

# Profils qualité des reads forward

``` r
fnFs <- sort(list.files(path, pattern="_1.fastq.gz", full.names = TRUE))
fnRs <- sort(list.files(path, pattern="_2.fastq.gz", full.names = TRUE))

sample.names <- sapply(strsplit(basename(fnFs), "_"), `[`, 1)

plotQualityProfile (fnFs[1:2])
```

![](article_endospore_files/figure-gfm/unnamed-chunk-2-1.png)<!-- -->

La ligne verte est la qualité moyenne, et les lignes orange sont la
médiane (trait plein) et les quartiles (pointillés). La ligne rouge est
la proportion de reads qui atteignent ce cycle. « Reads : 27766 » est le
nombre de reads utilisés pour le graphique, donc ici tous ceux de
l’échantillon.

La qualité est excellente au début, avec une moyenne autour de Q37-38
jusqu’à environ 150 cycles. Les quartiles inférieurs se détachent vers
200-250 cycles. C’est le signe qu’une partie des reads se dégrade avant
la moyenne. La ligne rouge est constante (100%), ce qui signifie que
tout les reads font 300nt comme attendu pour du Illumina.

Couper les forward à 250 permet de garder la zone où la qualité est
encore correcte, et c’est aussi la valeur de l’article.

# Profils qualité des reads reverse

``` r
plotQualityProfile(fnRs[1:2])
```

![](article_endospore_files/figure-gfm/unnamed-chunk-3-1.png)<!-- -->

Les reverse sont nettement moins bons mais reste normal en Illumina. La
moyenne passe sous Q30 dès 160 cycles. Les quartiles inférieurs tombent
vers Q10 autour de 220 cycles, là ou la troncature va se faire.

La qualité des reverses chute vite, donc la coupure doit être effectué
plus tôt. Mais il faut que forward et reverse se chevauchent encore pour
être fusionnés. La valeur de 220 est celle de l’article, qui conserve
ainsi les nucléotides nécessaires au recouvrement.

## 2 - Filtration

``` r
filtFs <- file.path(path, "filtered", paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path(path, "filtered", paste0(sample.names, "_R_filt.fastq.gz"))
names(filtFs) <- sample.names
names(filtRs) <- sample.names

length(fnFs); length(fnRs)
```

    ## [1] 44

    ## [1] 44

``` r
data.frame(F = basename(fnFs), R = basename(fnRs))
```

    ##                         F                      R
    ## 1  SRR19449578_1.fastq.gz SRR19449578_2.fastq.gz
    ## 2  SRR19449579_1.fastq.gz SRR19449579_2.fastq.gz
    ## 3  SRR19449580_1.fastq.gz SRR19449580_2.fastq.gz
    ## 4  SRR19449581_1.fastq.gz SRR19449581_2.fastq.gz
    ## 5  SRR19449582_1.fastq.gz SRR19449582_2.fastq.gz
    ## 6  SRR19449583_1.fastq.gz SRR19449583_2.fastq.gz
    ## 7  SRR19449584_1.fastq.gz SRR19449584_2.fastq.gz
    ## 8  SRR19449585_1.fastq.gz SRR19449585_2.fastq.gz
    ## 9  SRR19449586_1.fastq.gz SRR19449586_2.fastq.gz
    ## 10 SRR19449587_1.fastq.gz SRR19449587_2.fastq.gz
    ## 11 SRR19449588_1.fastq.gz SRR19449588_2.fastq.gz
    ## 12 SRR19449589_1.fastq.gz SRR19449589_2.fastq.gz
    ## 13 SRR19449590_1.fastq.gz SRR19449590_2.fastq.gz
    ## 14 SRR19449591_1.fastq.gz SRR19449591_2.fastq.gz
    ## 15 SRR19449592_1.fastq.gz SRR19449592_2.fastq.gz
    ## 16 SRR19449593_1.fastq.gz SRR19449593_2.fastq.gz
    ## 17 SRR19449594_1.fastq.gz SRR19449594_2.fastq.gz
    ## 18 SRR19449595_1.fastq.gz SRR19449595_2.fastq.gz
    ## 19 SRR19449596_1.fastq.gz SRR19449596_2.fastq.gz
    ## 20 SRR19449597_1.fastq.gz SRR19449597_2.fastq.gz
    ## 21 SRR19449598_1.fastq.gz SRR19449598_2.fastq.gz
    ## 22 SRR19449599_1.fastq.gz SRR19449599_2.fastq.gz
    ## 23 SRR19449600_1.fastq.gz SRR19449600_2.fastq.gz
    ## 24 SRR19449601_1.fastq.gz SRR19449601_2.fastq.gz
    ## 25 SRR19449602_1.fastq.gz SRR19449602_2.fastq.gz
    ## 26 SRR19449603_1.fastq.gz SRR19449603_2.fastq.gz
    ## 27 SRR19449604_1.fastq.gz SRR19449604_2.fastq.gz
    ## 28 SRR19449605_1.fastq.gz SRR19449605_2.fastq.gz
    ## 29 SRR19449606_1.fastq.gz SRR19449606_2.fastq.gz
    ## 30 SRR19449607_1.fastq.gz SRR19449607_2.fastq.gz
    ## 31 SRR19449608_1.fastq.gz SRR19449608_2.fastq.gz
    ## 32 SRR19449609_1.fastq.gz SRR19449609_2.fastq.gz
    ## 33 SRR19449610_1.fastq.gz SRR19449610_2.fastq.gz
    ## 34 SRR19449611_1.fastq.gz SRR19449611_2.fastq.gz
    ## 35 SRR19449612_1.fastq.gz SRR19449612_2.fastq.gz
    ## 36 SRR19449613_1.fastq.gz SRR19449613_2.fastq.gz
    ## 37 SRR19449614_1.fastq.gz SRR19449614_2.fastq.gz
    ## 38 SRR19449615_1.fastq.gz SRR19449615_2.fastq.gz
    ## 39 SRR19449616_1.fastq.gz SRR19449616_2.fastq.gz
    ## 40 SRR19449617_1.fastq.gz SRR19449617_2.fastq.gz
    ## 41 SRR19449618_1.fastq.gz SRR19449618_2.fastq.gz
    ## 42 SRR19449619_1.fastq.gz SRR19449619_2.fastq.gz
    ## 43 SRR19449620_1.fastq.gz SRR19449620_2.fastq.gz
    ## 44 SRR19449621_1.fastq.gz SRR19449621_2.fastq.gz

``` r
data.frame(F = basename(fnFs), sizeF = file.size(fnFs),
           R = basename(fnRs), sizeR = file.size(fnRs))
```

    ##                         F    sizeF                      R    sizeR
    ## 1  SRR19449578_1.fastq.gz  3898076 SRR19449578_2.fastq.gz  5359155
    ## 2  SRR19449579_1.fastq.gz  4168132 SRR19449579_2.fastq.gz  5558496
    ## 3  SRR19449580_1.fastq.gz 31120326 SRR19449580_2.fastq.gz 39670760
    ## 4  SRR19449581_1.fastq.gz 36002057 SRR19449581_2.fastq.gz 45149412
    ## 5  SRR19449582_1.fastq.gz 70249346 SRR19449582_2.fastq.gz 87397417
    ## 6  SRR19449583_1.fastq.gz  7235339 SRR19449583_2.fastq.gz 10044567
    ## 7  SRR19449584_1.fastq.gz  6414397 SRR19449584_2.fastq.gz  8890714
    ## 8  SRR19449585_1.fastq.gz 40898501 SRR19449585_2.fastq.gz 51459227
    ## 9  SRR19449586_1.fastq.gz  7891993 SRR19449586_2.fastq.gz 10782191
    ## 10 SRR19449587_1.fastq.gz 48297412 SRR19449587_2.fastq.gz 59677600
    ## 11 SRR19449588_1.fastq.gz  4029573 SRR19449588_2.fastq.gz  5481760
    ## 12 SRR19449589_1.fastq.gz  8146321 SRR19449589_2.fastq.gz 10726878
    ## 13 SRR19449590_1.fastq.gz  7935483 SRR19449590_2.fastq.gz 10733099
    ## 14 SRR19449591_1.fastq.gz 10700111 SRR19449591_2.fastq.gz 14755729
    ## 15 SRR19449592_1.fastq.gz  6701006 SRR19449592_2.fastq.gz  8589781
    ## 16 SRR19449593_1.fastq.gz  5709525 SRR19449593_2.fastq.gz  7973558
    ## 17 SRR19449594_1.fastq.gz  4713959 SRR19449594_2.fastq.gz  6439163
    ## 18 SRR19449595_1.fastq.gz  6728804 SRR19449595_2.fastq.gz  8916672
    ## 19 SRR19449596_1.fastq.gz  6152779 SRR19449596_2.fastq.gz  8639197
    ## 20 SRR19449597_1.fastq.gz  6124007 SRR19449597_2.fastq.gz  8547600
    ## 21 SRR19449598_1.fastq.gz 56781785 SRR19449598_2.fastq.gz 71040294
    ## 22 SRR19449599_1.fastq.gz 45451020 SRR19449599_2.fastq.gz 57005371
    ## 23 SRR19449600_1.fastq.gz  1107135 SRR19449600_2.fastq.gz  1562062
    ## 24 SRR19449601_1.fastq.gz  6302408 SRR19449601_2.fastq.gz  8639016
    ## 25 SRR19449602_1.fastq.gz  7499626 SRR19449602_2.fastq.gz 10319265
    ## 26 SRR19449603_1.fastq.gz  7377120 SRR19449603_2.fastq.gz 10209709
    ## 27 SRR19449604_1.fastq.gz  4620491 SRR19449604_2.fastq.gz  6376138
    ## 28 SRR19449605_1.fastq.gz  5984834 SRR19449605_2.fastq.gz  8526283
    ## 29 SRR19449606_1.fastq.gz  1716711 SRR19449606_2.fastq.gz  2412173
    ## 30 SRR19449607_1.fastq.gz  7682463 SRR19449607_2.fastq.gz 10522887
    ## 31 SRR19449608_1.fastq.gz  5956599 SRR19449608_2.fastq.gz  7996329
    ## 32 SRR19449609_1.fastq.gz 43347783 SRR19449609_2.fastq.gz 54773430
    ## 33 SRR19449610_1.fastq.gz  3541915 SRR19449610_2.fastq.gz  4749720
    ## 34 SRR19449611_1.fastq.gz  5605129 SRR19449611_2.fastq.gz  7493191
    ## 35 SRR19449612_1.fastq.gz 37842056 SRR19449612_2.fastq.gz 48232864
    ## 36 SRR19449613_1.fastq.gz  2561801 SRR19449613_2.fastq.gz  3422083
    ## 37 SRR19449614_1.fastq.gz  2596453 SRR19449614_2.fastq.gz  3527541
    ## 38 SRR19449615_1.fastq.gz  5424725 SRR19449615_2.fastq.gz  6958273
    ## 39 SRR19449616_1.fastq.gz  3385269 SRR19449616_2.fastq.gz  4552447
    ## 40 SRR19449617_1.fastq.gz  5356852 SRR19449617_2.fastq.gz  7042291
    ## 41 SRR19449618_1.fastq.gz  3361457 SRR19449618_2.fastq.gz  4747046
    ## 42 SRR19449619_1.fastq.gz  3976259 SRR19449619_2.fastq.gz  5417433
    ## 43 SRR19449620_1.fastq.gz 61101166 SRR19449620_2.fastq.gz 78621777
    ## 44 SRR19449621_1.fastq.gz 40971356 SRR19449621_2.fastq.gz 52180931

``` r
out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs, truncLen=c(250,220), #valeur de l'article
              maxN=0, maxEE=c(2,2), truncQ=2, rm.phix=TRUE,
              compress=TRUE, multithread=FALSE) 
head(out)
```

    ##                        reads.in reads.out
    ## SRR19449578_1.fastq.gz    27766     18763
    ## SRR19449579_1.fastq.gz    27501     18468
    ## SRR19449580_1.fastq.gz   184667     71688
    ## SRR19449581_1.fastq.gz   218599     98634
    ## SRR19449582_1.fastq.gz   404608    216781
    ## SRR19449583_1.fastq.gz    51168     34937

Sur les six premiers échantillons, 40 à 68 % des reads sont conservés.
(par exemple 27 766 –\> 18 763 pour le premier).

## 3 - Modèle d’erreur

``` r
errF <- learnErrors(filtFs, multithread=TRUE, nbases = 10000) #On essaye avec ca car beug'
```

    ## 4690750 total bases in 18763 reads from 1 samples will be used for learning the error rates.

``` r
errR <- learnErrors(filtRs, multithread=TRUE)
```

    ## 101039620 total bases in 459271 reads from 6 samples will be used for learning the error rates.

``` r
plotErrors(errF, nominalQ=TRUE)
```

    ## Warning in scale_y_log10(): log-10 transformation introduced infinite values.

    ## Warning: Removed 164 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 164 rows containing missing values or values outside the scale range
    ## (`geom_line()`).

![](article_endospore_files/figure-gfm/unnamed-chunk-6-1.png)<!-- -->

La ligne noire décroît globalement quand le score Q augmente, de 10⁻¹
vers 10⁻³. Les points observés restent proches de la ligne noire.

La courbe est un peu ondulée, elle remonte légèrement à Q35-40 au lieu
de continuer à baisser. Avec peu de données, c’est un signe d’ajustement
fragile. Néanmoins, le modèle reste acceptable.

## 4 - Inférence

``` r
dadaFs <- dada(filtFs, err=errF, multithread=TRUE)
```

    ## Sample 1 - 18763 reads in 5598 unique sequences.
    ## Sample 2 - 18468 reads in 6550 unique sequences.
    ## Sample 3 - 71688 reads in 17690 unique sequences.
    ## Sample 4 - 98634 reads in 23056 unique sequences.
    ## Sample 5 - 216781 reads in 57264 unique sequences.
    ## Sample 6 - 34937 reads in 10159 unique sequences.
    ## Sample 7 - 30847 reads in 9275 unique sequences.
    ## Sample 8 - 115151 reads in 29808 unique sequences.
    ## Sample 9 - 37660 reads in 11498 unique sequences.
    ## Sample 10 - 143184 reads in 42993 unique sequences.
    ## Sample 11 - 19108 reads in 6546 unique sequences.
    ## Sample 12 - 38447 reads in 11799 unique sequences.
    ## Sample 13 - 37149 reads in 10870 unique sequences.
    ## Sample 14 - 53143 reads in 15155 unique sequences.
    ## Sample 15 - 30783 reads in 10352 unique sequences.
    ## Sample 16 - 27551 reads in 8557 unique sequences.
    ## Sample 17 - 22475 reads in 7569 unique sequences.
    ## Sample 18 - 30029 reads in 10974 unique sequences.
    ## Sample 19 - 29148 reads in 8204 unique sequences.
    ## Sample 20 - 27843 reads in 8058 unique sequences.
    ## Sample 21 - 155743 reads in 46914 unique sequences.
    ## Sample 22 - 120992 reads in 32461 unique sequences.
    ## Sample 23 - 5038 reads in 1857 unique sequences.
    ## Sample 24 - 28766 reads in 8741 unique sequences.
    ## Sample 25 - 33830 reads in 10358 unique sequences.
    ## Sample 26 - 35638 reads in 10709 unique sequences.
    ## Sample 27 - 21635 reads in 6862 unique sequences.
    ## Sample 28 - 27425 reads in 8211 unique sequences.
    ## Sample 29 - 7768 reads in 2781 unique sequences.
    ## Sample 30 - 34731 reads in 10636 unique sequences.
    ## Sample 31 - 27649 reads in 9082 unique sequences.
    ## Sample 32 - 116547 reads in 28328 unique sequences.
    ## Sample 33 - 16304 reads in 4534 unique sequences.
    ## Sample 34 - 23614 reads in 6342 unique sequences.
    ## Sample 35 - 99492 reads in 21944 unique sequences.
    ## Sample 36 - 11158 reads in 3151 unique sequences.
    ## Sample 37 - 11918 reads in 3474 unique sequences.
    ## Sample 38 - 21009 reads in 6230 unique sequences.
    ## Sample 39 - 15003 reads in 4551 unique sequences.
    ## Sample 40 - 23869 reads in 7145 unique sequences.
    ## Sample 41 - 16038 reads in 4933 unique sequences.
    ## Sample 42 - 19316 reads in 5719 unique sequences.
    ## Sample 43 - 169421 reads in 34510 unique sequences.
    ## Sample 44 - 115872 reads in 26502 unique sequences.

``` r
dadaRs <- dada(filtRs, err=errR, multithread=TRUE)
```

    ## Sample 1 - 18763 reads in 9925 unique sequences.
    ## Sample 2 - 18468 reads in 11454 unique sequences.
    ## Sample 3 - 71688 reads in 42455 unique sequences.
    ## Sample 4 - 98634 reads in 55864 unique sequences.
    ## Sample 5 - 216781 reads in 135960 unique sequences.
    ## Sample 6 - 34937 reads in 18900 unique sequences.
    ## Sample 7 - 30847 reads in 17044 unique sequences.
    ## Sample 8 - 115151 reads in 70626 unique sequences.
    ## Sample 9 - 37660 reads in 21123 unique sequences.
    ## Sample 10 - 143184 reads in 93523 unique sequences.
    ## Sample 11 - 19108 reads in 11340 unique sequences.
    ## Sample 12 - 38447 reads in 20592 unique sequences.
    ## Sample 13 - 37149 reads in 20102 unique sequences.
    ## Sample 14 - 53143 reads in 28571 unique sequences.
    ## Sample 15 - 30783 reads in 17053 unique sequences.
    ## Sample 16 - 27551 reads in 15488 unique sequences.
    ## Sample 17 - 22475 reads in 13261 unique sequences.
    ## Sample 18 - 30029 reads in 18652 unique sequences.
    ## Sample 19 - 29148 reads in 16211 unique sequences.
    ## Sample 20 - 27843 reads in 16087 unique sequences.
    ## Sample 21 - 155743 reads in 107090 unique sequences.
    ## Sample 22 - 120992 reads in 72903 unique sequences.
    ## Sample 23 - 5038 reads in 3401 unique sequences.
    ## Sample 24 - 28766 reads in 16364 unique sequences.
    ## Sample 25 - 33830 reads in 19568 unique sequences.
    ## Sample 26 - 35638 reads in 20236 unique sequences.
    ## Sample 27 - 21635 reads in 12644 unique sequences.
    ## Sample 28 - 27425 reads in 16433 unique sequences.
    ## Sample 29 - 7768 reads in 4985 unique sequences.
    ## Sample 30 - 34731 reads in 19936 unique sequences.
    ## Sample 31 - 27649 reads in 15809 unique sequences.
    ## Sample 32 - 116547 reads in 67313 unique sequences.
    ## Sample 33 - 16304 reads in 8287 unique sequences.
    ## Sample 34 - 23614 reads in 12184 unique sequences.
    ## Sample 35 - 99492 reads in 56710 unique sequences.
    ## Sample 36 - 11158 reads in 5819 unique sequences.
    ## Sample 37 - 11918 reads in 6329 unique sequences.
    ## Sample 38 - 21009 reads in 10924 unique sequences.
    ## Sample 39 - 15003 reads in 8158 unique sequences.
    ## Sample 40 - 23869 reads in 12273 unique sequences.
    ## Sample 41 - 16038 reads in 9122 unique sequences.
    ## Sample 42 - 19316 reads in 10160 unique sequences.
    ## Sample 43 - 169421 reads in 95683 unique sequences.
    ## Sample 44 - 115872 reads in 68167 unique sequences.

``` r
dadaFs[[1]]
```

    ## dada-class: object describing DADA2 denoising results
    ## 314 sequence variants were inferred from 5598 input unique sequences.
    ## Key parameters: OMEGA_A = 1e-40, OMEGA_C = 1e-40, BAND_SIZE = 16

5 598 séquences uniques en 314 variants vrais (ASV) pour SRR19449578
(forward).

## 5 - Fusion

``` r
mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs, verbose=TRUE)
```

    ## 11908 paired-reads (in 221 unique pairings) successfully merged out of 16873 (in 869 pairings) input.

    ## 5814 paired-reads (in 111 unique pairings) successfully merged out of 15989 (in 1074 pairings) input.

    ## 45906 paired-reads (in 453 unique pairings) successfully merged out of 67484 (in 2134 pairings) input.

    ## 61794 paired-reads (in 794 unique pairings) successfully merged out of 93764 (in 3335 pairings) input.

    ## 64544 paired-reads (in 625 unique pairings) successfully merged out of 205134 (in 6891 pairings) input.

    ## 22067 paired-reads (in 442 unique pairings) successfully merged out of 32065 (in 1778 pairings) input.

    ## 19006 paired-reads (in 390 unique pairings) successfully merged out of 28404 (in 1639 pairings) input.

    ## 62775 paired-reads (in 798 unique pairings) successfully merged out of 108861 (in 4346 pairings) input.

    ## 21295 paired-reads (in 473 unique pairings) successfully merged out of 34382 (in 2295 pairings) input.

    ## 38088 paired-reads (in 436 unique pairings) successfully merged out of 132891 (in 5156 pairings) input.

    ## 10412 paired-reads (in 227 unique pairings) successfully merged out of 16898 (in 1095 pairings) input.

    ## 22725 paired-reads (in 493 unique pairings) successfully merged out of 34976 (in 2225 pairings) input.

    ## 23158 paired-reads (in 399 unique pairings) successfully merged out of 34029 (in 1874 pairings) input.

    ## 30217 paired-reads (in 624 unique pairings) successfully merged out of 48900 (in 2999 pairings) input.

    ## 17139 paired-reads (in 361 unique pairings) successfully merged out of 27619 (in 1814 pairings) input.

    ## 15854 paired-reads (in 313 unique pairings) successfully merged out of 24723 (in 1534 pairings) input.

    ## 11562 paired-reads (in 210 unique pairings) successfully merged out of 19853 (in 1312 pairings) input.

    ## 10204 paired-reads (in 189 unique pairings) successfully merged out of 26042 (in 2075 pairings) input.

    ## 19727 paired-reads (in 272 unique pairings) successfully merged out of 26814 (in 1273 pairings) input.

    ## 18697 paired-reads (in 255 unique pairings) successfully merged out of 25599 (in 1271 pairings) input.

    ## 42941 paired-reads (in 450 unique pairings) successfully merged out of 144637 (in 6404 pairings) input.

    ## 59837 paired-reads (in 777 unique pairings) successfully merged out of 113464 (in 5997 pairings) input.

    ## 3032 paired-reads (in 58 unique pairings) successfully merged out of 4235 (in 213 pairings) input.

    ## 17687 paired-reads (in 250 unique pairings) successfully merged out of 26270 (in 1457 pairings) input.

    ## 19714 paired-reads (in 299 unique pairings) successfully merged out of 30610 (in 1829 pairings) input.

    ## 20488 paired-reads (in 362 unique pairings) successfully merged out of 32304 (in 2013 pairings) input.

    ## 12767 paired-reads (in 187 unique pairings) successfully merged out of 19272 (in 1179 pairings) input.

    ## 15528 paired-reads (in 197 unique pairings) successfully merged out of 24671 (in 1387 pairings) input.

    ## 4369 paired-reads (in 63 unique pairings) successfully merged out of 6627 (in 360 pairings) input.

    ## 19271 paired-reads (in 267 unique pairings) successfully merged out of 31400 (in 1892 pairings) input.

    ## 13142 paired-reads (in 173 unique pairings) successfully merged out of 24554 (in 1520 pairings) input.

    ## 69995 paired-reads (in 810 unique pairings) successfully merged out of 110926 (in 4168 pairings) input.

    ## 11097 paired-reads (in 190 unique pairings) successfully merged out of 14977 (in 693 pairings) input.

    ## 16042 paired-reads (in 236 unique pairings) successfully merged out of 21937 (in 976 pairings) input.

    ## 59899 paired-reads (in 677 unique pairings) successfully merged out of 95060 (in 3008 pairings) input.

    ## 7968 paired-reads (in 134 unique pairings) successfully merged out of 10196 (in 449 pairings) input.

    ## 8002 paired-reads (in 160 unique pairings) successfully merged out of 10793 (in 573 pairings) input.

    ## 13702 paired-reads (in 254 unique pairings) successfully merged out of 19157 (in 1076 pairings) input.

    ## 9660 paired-reads (in 210 unique pairings) successfully merged out of 13389 (in 754 pairings) input.

    ## 15003 paired-reads (in 338 unique pairings) successfully merged out of 21670 (in 1289 pairings) input.

    ## 10065 paired-reads (in 184 unique pairings) successfully merged out of 14257 (in 817 pairings) input.

    ## 12559 paired-reads (in 244 unique pairings) successfully merged out of 17446 (in 883 pairings) input.

    ## 109986 paired-reads (in 1383 unique pairings) successfully merged out of 163187 (in 5534 pairings) input.

    ## 66196 paired-reads (in 720 unique pairings) successfully merged out of 110471 (in 3612 pairings) input.

``` r
head(mergers[[1]])
```

    ##                                                                                                                                                                                                                                                                                                                                                                                                                                                   sequence
    ## 1 CCTACGGGAGGCAGCAGTGGGGAATATTGCACAATGGGGGAAACCCTGATGCAGCAACGCCGCGTGAGCGAAGAAGGCTTTCGAGTCGTAAAGCTCTGTCCTAAGGGAAGAAACCTGACGGTACCTTAGGAGGAAGCCCCGGCTAACTACGTGCCAGCAGCCGCGGTAATACGTAGGGGGCGAGCGTTATCCGGAATCACTGGGCGTAAAGGGTGCGTAGGCGGCTAATCAAGCCAGGGGTGAAAGGCTACGGCTTAACCGTAGTAAGCCCTTGGAACTGAATAGCTTGAGTGCAGGAGAGGAGAGTGGAATTCCTAGTGTAGCGGTGAAATGCGTAGATATTAGGAGGAACACCAGTGGCGAAGGCGACTCTCTGGACTGTAACTGACGCTGAGGCACGAAAGCGTGGGGAGCAAACAGGATTAGATACCCTGGTAGTC
    ## 2  CCTACGGGAGGCAGCAGTGGGGAATATTGCACAATGGGCGAAAGCCTGATGCAGCGACGCCGCGTGAGCGAAGAAGGCCTTCGGGTCGTAAAGCTCTGTCCTAAGGGAAGAAAAGGACGGTACCTTAGGAGGAAGCCCCGGCTAACTACGTGCCAGCAGCCGCGGTAATACGTAGGGGGCGAGCGTTATCCGGAATTACTGGGCGTAAAGGGTGCGTAGGCGGCCTTTTAAGTCAGATGTGAAAGGCTACGGCTTAACCGTAGTTAGCATTTGAAACTAGAAGGCTTGAGTGCAGGAGAGGAGAGTGGAATTCCTAGTGTAGCGGTGAAATGCGTAGATATTAGGAGGAACACCAGTGGCGAAGGCGACTCTCTGGACTGCAACTGACGCTGAGGCACGAAAGCGTGGGGAGCGAACAGGATTAGATACCCTGGTAGTC
    ## 3  CCTACGGGAGGCAGCAGTGGGGAATATTGCACAATGGGCGAAAGCCTGATGCAGCGACGCCGCGTGAGCGAAGAAGGCCTTCGGGTCGTAAAGCTCTGTCCTAAGGGAAGAAAAGGACGGTACCTTAGGAGGAAGCCCCGGCTAACTACGTGCCAGCAGCCGCGGTAATACGTAGGGGGCGAGCGTTATCCGGAATTACTGGGCGTAAAGGGTGCGTAGGCGGCCTTTTAAGTCAGATGTGAAAGGCTACGGCTTAACCGTAGTTAGCATTTGAAACTAGAAGGCTTGAGTGCAGGAGAGGAGAGTGGAATTCCTAGTGTAGCGGTGAAATGCGTAGATATTAGGAGGAACACCAGTGGCGAAGGCGACTCTCTGGACTGCAACTGACGCTGAGGCACGAAAGCGTGGGGAGCGAACAGGATTAGATACCCTTGTAGTC
    ## 4  CCTACGGGAGGCAGCAGTGGGGAATATTGCACAATGGGCGAAAGCCTGATGCAGCGACGCCGCGTGAGCGAAGAAGGCCTTCGGGTCGTAAAGCTCTGTCCTAAGGGAAGAAAAGGACGGTACCTTAGGAGGAAGCCCCGGCTAACTACGTGCCAGCAGCCGCGGTAATACGTAGGGGGCGAGCGTTATCCGGAATTACTGGGCGTAAAGGGTGCGTAGGCGGCCTTTTAAGTCAGATGTGAAAGGCTACGGCTTAACCGTAGTTAGCATTTGAAACTAGAAGGCTTGAGTGCAGGAGAGGAGAGTGGAATTCCTAGTGTAGCGGTGAAATGCGTAGATATTAGGAGGAACACCAGTGGCGAAGGCGACTCTCTGGACTGCAACTGACGCTGAGGCACGAAAGCGTGGGGAGCGAACAGGATTAGATACCCTAGTAGTC
    ## 5 CCTACGGGAGGCAGCAGTGGGGAATATTGCACAATGGGGGAAACCCTGATGCAGCAACGCCGCGTGAGCGAAGAAGGCTTTCGAGTCGTAAAGCTCTGTCCTAAGGGAAGAAACCTGACGGTACCTTAGGAGGAAGCCCCGGCTAACTACGTGCCAGCAGCCGCGGTAATACGTAGGGGGCGAGCGTTATCCGGAATCACTGGGCGTAAAGGGTGCGTAGGCGGCTAATCAAGCCAGGGGTGAAAGGCTACGGCTTAACCGTAGTAAGCCCTTGGAACTGAATAGCTTGAGTGCAGGAGAGGAGAGTGGAATTCCTAGTGTAGCGGTGAAATGCGTAGATATTAGGAGGAACACCAGTGGCGAAGGCGACTCTCTGGACTGTAACTGACGCTGAGGCACGAAAGCGTGGGGAGCAAACAGGATTAGATACCCTAGTAGTC
    ## 6 CCTACGGGAGGCAGCAGTGGGGAATATTGCACAATGGGGGAAACCCTGATGCAGCAACGCCGCGTGAGCGAAGAAGGCTTTCGAGTCGTAAAGCTCTGTCCTAAGGGAAGAAACCTGACGGTACCTTAGGAGGAAGCCCCGGCTAACTACGTGCCAGCAGCCGCGGTAATACGTAGGGGGCGAGCGTTATCCGGAATCACTGGGCGTAAAGGGTGCGTAGGCGGCTAATCAAGCCAGGGGTGAAAGGCTACGGCTTAACCGTAGTAAGCCCTTGGAACTGAATAGCTTGAGTGCAGGAGAGGAGAGTGGAATTCCTAGTGTAGCGGTGAAATGCGTAGATATTAGGAGGAACACCAGTGGCGAAGGCGACTCTCTGGACTGTAACTGACGCTGAGGCACGAAAGCGTGGGGAGCAAACAGGATTAGATACCCTTGTAGTC
    ##   abundance forward reverse nmatch nmismatch nindel prefer accept
    ## 1       547       2       1     30         0      0      1   TRUE
    ## 2       541       1       3     31         0      0      1   TRUE
    ## 3       492       1       2     31         0      0      1   TRUE
    ## 4       452       1       5     31         0      0      1   TRUE
    ## 5       430       2      11     30         0      0      1   TRUE
    ## 6       425       2       4     30         0      0      1   TRUE

“nmatch” est la longueur du recouvrement, ici 30-31 nt. Avec 0 mismatch
et indels, ce qui signifie que les fusions sont propres. Le recouvrement
est un peu court.

## 6 - Table de séquences et chimères

``` r
seqtab <- makeSequenceTable(mergers)
dim(seqtab)
```

    ## [1]   44 5665

La table contient 44 échantillons et 5 665 ASV avant le retrait des
chimères.

``` r
table(nchar(getSequences(seqtab)))
```

    ## 
    ##  264  270  273  277  287  288  349  350  362  364  366  378  382  387  391  395 
    ##    1    1    1    1   15   27    1    4    3    2    7    1    1    2    1    3 
    ##  400  410  411  418  422  423  424  428  429  437  439  440  441  442  443  444 
    ##    1    1    5    2    1    2    2    1    1    1  538 1933 1084  748 1028   50 
    ##  445  446  447  448  449  450  451  452  453  454  455  456  457  458 
    ##   36    9   12    2    2    3    3   58    1    3   15   22   12   18

``` r
seqtab.nochim <- removeBimeraDenovo(seqtab, method="consensus", multithread=TRUE, verbose=TRUE)
```

    ## Identified 3284 bimeras out of 5665 input sequences.

``` r
dim(seqtab.nochim)
```

    ## [1]   44 2381

Sur 5 665 séquences, 3 284 sont identifiées comme chimères, et il reste
2 381 ASV pour les 44 échantillons.

``` r
sum(seqtab.nochim)/sum(seqtab)
```

    ## [1] 0.856269

Cette valeur correspond à la part des reads conservée après le retrait
des chimères : environ 86 % sont gardés, et donc 14 % retirés.

## 7 - Suivi des reads

``` r
getN <- function(x) sum(getUniques(x))
track <- cbind(out, sapply(dadaFs, getN), sapply(dadaRs, getN), sapply(mergers, getN), rowSums(seqtab.nochim)) 
colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
rownames(track) <- sample.names
head(track)
```

    ##              input filtered denoisedF denoisedR merged nonchim
    ## SRR19449578  27766    18763     17732     17309  11908   10138
    ## SRR19449579  27501    18468     17265     16422   5814    4830
    ## SRR19449580 184667    71688     69940     68246  45906   40490
    ## SRR19449581 218599    98634     96606     94848  61794   53678
    ## SRR19449582 404608   216781    212591    207408  64544   53212
    ## SRR19449583  51168    34937     33350     32861  22067   18229

- Filtration :perte d’une bonne partie des reads (27766 –\> 18763),
  probablement dû à la mauvaise qualité de la fin des reverse.
- Le débruitage, presque rien n’est perdu, donc le modèle d’erreur et
  l’inférence fonctionnent bien.
- La fusion : perte d’un tiers des reads pour presque tout les
  échantillons, du probablement au chevauchement entre forward et
  reverse qui serait trop court.
- Les chimères : la perte est modérée.

## 8 - Taxonomie

``` r
taxa <- assignTaxonomy(seqtab.nochim, "/home/rstudio/tutoriel_dada2/Endospore/silva_nr99_v138.2_toGenus_trainset.fa.gz", multithread=FALSE) #compare chaque ASV à la base de référence SILVA
taxa.print <- taxa # Copie dont on enlève les noms de lignes pour l'affichage
rownames(taxa.print) <- NULL
head(taxa.print)
```

    ##      Kingdom    Phylum            Class           
    ## [1,] "Bacteria" "Bacillota"       "Clostridia"    
    ## [2,] "Bacteria" "Bacillota"       "Clostridia"    
    ## [3,] "Bacteria" "Bacillota"       "Clostridia"    
    ## [4,] "Bacteria" "Cyanobacteriota" "Cyanobacteriia"
    ## [5,] "Bacteria" "Cyanobacteriota" "Cyanobacteriia"
    ## [6,] "Bacteria" "Cyanobacteriota" "Cyanobacteriia"
    ##      Order                                 Family             Genus          
    ## [1,] "Peptostreptococcales-Tissierellales" "Proteiniboraceae" "Proteiniborus"
    ## [2,] "Peptostreptococcales-Tissierellales" "Proteiniboraceae" "Proteiniborus"
    ## [3,] "Peptostreptococcales-Tissierellales" "Proteiniboraceae" "Proteiniborus"
    ## [4,] "Chloroplast"                         NA                 NA             
    ## [5,] "Chloroplast"                         NA                 NA             
    ## [6,] "Chloroplast"                         NA                 NA

Les 6 premiers ASV (les plus abondants) se répartissent en deux groupes.
Trois sont des Bacillota de la classe Clostridia (ordre
Peptostreptococcales-Tissierellales), appartenant au genre
Proteiniborus, comme l’ASV 1 de l’article. Les trois autres sont des
chloroplastes (Cyanobacteriota).

## 9 - Phyloseq

``` r
library(phyloseq)
library(Biostrings)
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

``` r
library(ggplot2)
theme_set(theme_bw())
```

``` r
# Métadonnées issues de la SraRunTable
sra <- read.csv("/home/rstudio/tutoriel_dada2/Endospore/SraRunTable(1).csv")

samdf <- data.frame(Run = sra$Run, stringsAsFactors = FALSE)
samdf$Hours <- as.numeric(gsub("[^0-9]", "", sra$Subsampling_interval))
samdf$Treatment <- ifelse(sra$amendment == "VFA mix", "VFA",
                   ifelse(sra$amendment == "Unamended" & samdf$Hours == 0, "Unheated",
                   ifelse(sra$amendment == "Unamended", "Unamended", NA)))

# On garde seulement les runs de l'article (27)
samdf <- samdf[!is.na(samdf$Treatment), ]
samdf$Treatment <- factor(samdf$Treatment, levels = c("Unheated", "Unamended", "VFA"))
rownames(samdf) <- samdf$Run
table(samdf$Treatment, samdf$Hours)   # contrôle : 3 Unheated à 0 h, puis 1 par temps
```

    ##            
    ##             0 12 24 30 36 48 51 54 72 96 144 168 216
    ##   Unheated  3  0  0  0  0  0  0  0  0  0   0   0   0
    ##   Unamended 0  1  1  1  1  1  1  1  1  1   1   1   1
    ##   VFA       0  1  1  1  1  1  1  1  1  1   1   1   1

``` r
# Même sélection dans la table de séquences et la taxonomie
seqtab.art <- seqtab.nochim[rownames(samdf), ]
seqtab.art <- seqtab.art[, colSums(seqtab.art) > 0]   # retire les ASV absents des 27 runs
taxa.art   <- taxa[colnames(seqtab.art), ]
samdf      <- samdf[rownames(seqtab.art), ]
stopifnot(identical(rownames(samdf), rownames(seqtab.art)))

# Objet phyloseq
ps <- phyloseq(otu_table(seqtab.art, taxa_are_rows = FALSE),
               sample_data(samdf),
               tax_table(taxa.art))

dna <- Biostrings::DNAStringSet(taxa_names(ps))
names(dna) <- taxa_names(ps)
ps <- merge_phyloseq(ps, dna)
taxa_names(ps) <- paste0("ASV", seq(ntaxa(ps)))
ps
```

    ## phyloseq-class experiment-level object
    ## otu_table()   OTU Table:         [ 1848 taxa and 27 samples ]
    ## sample_data() Sample Data:       [ 27 samples by 3 sample variables ]
    ## tax_table()   Taxonomy Table:    [ 1848 taxa by 6 taxonomic ranks ]
    ## refseq()      DNAStringSet:      [ 1848 reference sequences ]

Tableau de contrôle : Il contient 3 échantillons Unheated à 0 h, puis 1
échantillon Unamended et 1 échantillon VFA à chacun des 12 temps (12-216
h).

Il contient 708 ASV, 27 échantillons et 3 variables (Run, Hours,
Treatment). Les 27 échantillons, la taxonomie à 6 rangs et les séquences
de référence sont cohérents entre eux.
