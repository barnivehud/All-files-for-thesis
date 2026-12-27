# Load the bioconductor installer. 
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("RTCGA")

# Install the clinical and mRNA gene expression data packages
BiocManager::install("RTCGA.clinical")
BiocManager::install("RTCGA.mRNA")
BiocManager::install("RTCGA.rnaseq")

BiocManager::install("tidyr")
BiocManager::install("survminer")

BiocManager::install("S4Vectors")
BiocManager::install("TCGAbiolinks")

BiocManager::install("GSVA")

install.packages("BSDA")
# install.packages("ggrepel")
library(ggrepel)
library(BSDA)

library(tidyr)
library(survminer)
library(survival)

library(S4Vectors)
# library(TCGAbiolinks) #

library(magrittr)
library(stringr)


packageVersion("S4Vectors")

##
# From the URL:
# https://bioconnector.github.io/workshops/r-survival.html#tcga
##
library(RTCGA)
infoTCGA()

library(RTCGA.clinical)
?clinical

library(RTCGA.mRNA)
?mRNA
library(RTCGA.rnaseq)
?rnaseq

library(tibble)

library(GSVA)

library(dplyr)

##
# Be careful with View() here – with so many columns, depending on which version
# of RStudio you have that may or may not have fixed this issue, 
# Viewing a large dataset like this may lock up your RStudio.
##
dim(LAML.clinical)
names(LAML.clinical)
# View(LAML.clinical)

# Create the clinical data
clin <- survivalTCGA(LAML.clinical, 
                     extract.cols=c("admin.disease_code", "patient.age_at_initial_pathologic_diagnosis"))
# Show the first few lines
head(clin)

# So how many patients do we have?
table(clin$admin.disease_code)

# Generate the survival curve object:
sfit <- survfit(Surv(times, patient.vital_status)~admin.disease_code, data=clin)
summary(sfit, times=seq(0,365*5,365))

# Plot the survival curve:
ggsurvplot(sfit, conf.int=TRUE, pval=TRUE)


##
# Load and process the RNAseq data:
##
dim(LAML.rnaseq)
LAML.rnaseq[1:5, 1:5]
LAML.rnaseqOld <- LAML.rnaseq
rnaseqTemp <- as.data.frame(LAML.rnaseqOld)
rnaseqTemp <- rnaseqTemp[grep("^\\?+", names(rnaseqTemp), invert = TRUE)]
rnaseqLAML_colnames <- colnames(rnaseqTemp)
colnames(rnaseqTemp) <- stringr::str_replace(rnaseqLAML_colnames, "\\|\\d*\\s*$", "")
rnaseqTemp[1:5, 1:5]

LAML.rnaseq <- rnaseqTemp

expr <- expressionsTCGA(LAML.rnaseq,
                        extract.cols = c("RPL13A", "RPS13", "RPL27"))
head(expr)
table(expr$dataset)
ggplot(expr, aes(dataset, RPL27, fill=dataset)) + geom_violin()
# Log tarnsform (natural log):
rnaseqTemp <- rnaseqTemp |> column_to_rownames(var = 'bcr_patient_barcode')
log_LAML.rnaseq <- log1p(rnaseqTemp)

###
# Factor the reads to match scRNAseq values and log transform:
###
factor_value <- 0.005
rnaseqTemp_sc_normalized <- rnaseqTemp
rnaseqTemp_sc_normalized[] <- lapply(rnaseqTemp_sc_normalized, FUN = function(x) {
  if (is.numeric(x)) {
    return(x * factor_value)
  } else {
    return(x)
  }
})
log_LAML_sc_normalized <- log1p(rnaseqTemp_sc_normalized)
###


###############
# Tests:
###############
expr <- expressionsTCGA(log_LAML.rnaseq,
                        extract.cols = c("ERG", "TMEM200A", "CD109"))
head(expr)
table(expr$dataset)
ggplot(expr, aes(dataset, ERG, fill=dataset)) + geom_violin()
ggplot(expr, aes(dataset, TMEM200A, fill=dataset)) + geom_violin()
ggplot(expr, aes(dataset, CD109, fill=dataset)) + geom_violin()

expr <- expressionsTCGA(log_LAML.rnaseq,
                        extract.cols = c("RPL13A", "RPS13", "RPL27"))
head(expr)
table(expr$dataset)
ggplot(expr, aes(dataset, RPL13A, fill=dataset)) + geom_violin()
ggplot(expr, aes(dataset, RPS13, fill=dataset)) + geom_violin()
ggplot(expr, aes(dataset, RPL27, fill=dataset)) + geom_violin()

expr <- expressionsTCGA(log_LAML_sc_normalized,
                        extract.cols = c("RPL13A", "RPS13", "RPL27"))
head(expr)
table(expr$dataset)
ggplot(expr, aes(dataset, RPL13A, fill=dataset)) + geom_violin()
ggplot(expr, aes(dataset, RPS13, fill=dataset)) + geom_violin()
ggplot(expr, aes(dataset, RPL27, fill=dataset)) + geom_violin()

# ggplot(expr, aes(dataset, RPL27, fill=dataset)) + geom_histogram()


###############
# End of tests ^
###############

##############
# RES DEGs:
##############

# A list of 70 DEGs in Res vs. NT sorted on log2FC:
# res_LSC_genes ----
res_LSC_genes <- c("AL356599.1",
                   "PRKN",
                   "ATP1A1-AS1",
                   "AC046134.2",
                   "AL365295.1",
                   "AL590705.1",
                   "AL050309.1",
                   "KLHDC1",
                   "AC009315.1",
                   "LINC02328",
                   "BBS9",
                   "AC079142.1",
                   "DTWD2",
                   "TMOD2",
                   "EVI2B",
                   "GABBR1",
                   "LINC02021",
                   "RORA-AS1",
                   "AC104389.5",
                   "LCMT1-AS1",
                   "NBEA",
                   "AC008105.3",
                   "TNXB",
                   "HMGA1P4",
                   "LINC01376",
                   "AC110769.2",
                   "ZFYVE16",
                   "ZC4H2",
                   "MAML2",
                   "C21orf62-AS1",
                   "LARGE1",
                   "TSGA10",
                   "CPS1",
                   "SCARB2",
                   "ZNF69",
                   "DMXL2",
                   "TMEM200A",
                   "ICA1L",
                   "CCDC146",
                   "AC027682.4",
                   "ZC3H6",
                   "FAM122C",
                   "AL035530.2",
                   "EXPH5",
                   "CCSER2",
                   "ANKRD26",
                   "MEGF9",
                   "ZKSCAN2-DT",
                   "LINC02615",
                   "BCAS3",
                   "DOC2A",
                   "CCDC102B",
                   "ATP8B1",
                   "APPL2",
                   "CCDC144A",
                   "TBC1D19",
                   "CPQ",
                   "SUGCT",
                   "AC007038.1",
                   "EXOC6B",
                   "SLC8A3",
                   "KIF16B",
                   "AC025159.1",
                   "ARHGAP12",
                   "GAS2",
                   "APLF",
                   "AC092944.1",
                   "AC130324.2",
                   "HLF",
                   "TMSB15B-AS1",
                   "AC026471.4",
                   "CACNA1C",
                   "AL354696.2",
                   "AC078881.1",
                   "BTN3A1",
                   "LINC01117",
                   "FAM106A",
                   "HOXA3",
                   "PHKA1",
                   "GABPB1-AS1",
                   "GANC",
                   "VLDLR-AS1",
                   "TMTC2",
                   "RAD51-AS1",
                   "MGAM",
                   "BDNF-AS",
                   "AC022784.1",
                   "DISP1",
                   "ZKSCAN7-AS1",
                   "EPB41L5",
                   "SLFNL1-AS1",
                   "LMF1",
                   "ZNF91",
                   "EXT1",
                   "ICK",
                   "FAM102A",
                   "TMEM243",
                   "CA3",
                   "SRGAP3",
                   "GKAP1",
                   "PIGZ",
                   "IGHM",
                   "GPR82",
                   "HLX",
                   "CRYBG1",
                   "SOX4",
                   "PADI2",
                   "MIF",
                   "CD53",
                   "ZNF608",
                   "PSMA7",
                   "H2AFZ",
                   "PSME2",
                   "EIF4EBP1",
                   "MPZL2",
                   "PNRC1",
                   "H2AFY",
                   "YBX1",
                   "CCT5",
                   "HSP90AA1",
                   "LAIR1",
                   "EBNA1BP2",
                   "CNTNAP2",
                   "HSPD1",
                   "HSPE1",
                   "RANBP1",
                   "MALAT1",
                   "TOX",
                   "SNRPD1",
                   "DCTPP1",
                   "CYTIP",
                   "NCL",
                   "RGS6",
                   "TSC22D1",
                   "SNRPB",
                   "HIST1H2AC",
                   "EGFL7",
                   "CYP1B1",
                   "ARHGAP25",
                   "TPM3",
                   "ATP5MC1",
                   "TYMS",
                   "TUBA1B",
                   "BANF1",
                   "ZBTB16",
                   "NDUFS6",
                   "TXN",
                   "TMEM65",
                   "SLC39A3",
                   "CALR",
                   "LAT",
                   "CLNK",
                   "CENPV",
                   "CD180",
                   "DUT",
                   "GPR68",
                   "CKB",
                   "PNP",
                   "BAZ2B",
                   "RAB31",
                   "PFN1",
                   "CYTH4",
                   "STON2",
                   "PDLIM1",
                   "NME1",
                   "DCXR",
                   "KLHL24",
                   "DNMT1",
                   "NDUFAB1",
                   "CHCHD2",
                   "FABP5",
                   "GTF3A",
                   "NFIB",
                   "IARS",
                   "PFDN2",
                   "EPRS",
                   "SERBP1",
                   "PTEN",
                   "TMEM163",
                   "NUTF2",
                   "ENO1",
                   "LY6E",
                   "NDUFB8",
                   "RAN",
                   "RUNX1",
                   "LPIN1",
                   "GLIPR1",
                   "PGK1",
                   "GTF3C6",
                   "CTTNBP2",
                   "PA2G4",
                   "C1QBP",
                   "PPAN",
                   "CYCS",
                   "GMPR",
                   "TCF4",
                   "LSM7",
                   "ODC1",
                   "RERE",
                   "MRPL3",
                   "CTSG",
                   "NPM3",
                   "ID2")

res_LSC_ERG_H_genes <- c("AL356599.1",
                         "PRKN",
                         "ATP1A1-AS1",
                         "AC046134.2",
                         "AL365295.1",
                         "AL590705.1",
                         "AL050309.1",
                         "KLHDC1",
                         "AC009315.1",
                         "LINC02328",
                         "BBS9",
                         "AC079142.1",
                         "DTWD2",
                         "TMOD2",
                         "EVI2B",
                         "GABBR1",
                         "LINC02021",
                         "RORA-AS1",
                         "AC104389.5",
                         "LCMT1-AS1",
                         "NBEA",
                         "AC008105.3",
                         "TNXB",
                         "HMGA1P4",
                         "LINC01376",
                         "AC110769.2",
                         "ZFYVE16",
                         "ZC4H2",
                         "MAML2",
                         "C21orf62-AS1",
                         "LARGE1",
                         "TSGA10",
                         "CPS1",
                         "SCARB2",
                         "ZNF69",
                         "DMXL2",
                         "TMEM200A",
                         "ICA1L",
                         "CCDC146",
                         "AC027682.4",
                         "ZC3H6",
                         "FAM122C",
                         "AL035530.2",
                         "EXPH5",
                         "CCSER2",
                         "ANKRD26",
                         "MEGF9",
                         "ZKSCAN2-DT",
                         "LINC02615",
                         "BCAS3",
                         "DOC2A",
                         "CCDC102B",
                         "ATP8B1",
                         "APPL2",
                         "CCDC144A",
                         "TBC1D19",
                         "CPQ",
                         "SUGCT",
                         "AC007038.1",
                         "EXOC6B",
                         "SLC8A3",
                         "KIF16B",
                         "AC025159.1",
                         "ARHGAP12",
                         "GAS2",
                         "APLF",
                         "AC092944.1",
                         "AC130324.2",
                         "HLF",
                         "TMSB15B-AS1",
                         "AC026471.4",
                         "CACNA1C",
                         "AL354696.2",
                         "AC078881.1",
                         "BTN3A1",
                         "LINC01117",
                         "FAM106A",
                         "HOXA3",
                         "PHKA1",
                         "GABPB1-AS1",
                         "GANC",
                         "VLDLR-AS1",
                         "TMTC2",
                         "RAD51-AS1",
                         "MGAM",
                         "BDNF-AS",
                         "AC022784.1",
                         "DISP1",
                         "ZKSCAN7-AS1",
                         "EPB41L5",
                         "SLFNL1-AS1",
                         "LMF1",
                         "ZNF91",
                         "EXT1",
                         "ICK",
                         "FAM102A",
                         "TMEM243",
                         "CA3",
                         "SRGAP3",
                         "GKAP1",
                         "PIGZ")

res_LSC_ERG_L_genes <- c("IGHM",
                         "GPR82",
                         "HLX",
                         "CRYBG1",
                         "SOX4",
                         "PADI2",
                         "MIF",
                         "CD53",
                         "ZNF608",
                         "PSMA7",
                         "H2AFZ",
                         "PSME2",
                         "EIF4EBP1",
                         "MPZL2",
                         "PNRC1",
                         "H2AFY",
                         "YBX1",
                         "CCT5",
                         "HSP90AA1",
                         "LAIR1",
                         "EBNA1BP2",
                         "CNTNAP2",
                         "HSPD1",
                         "HSPE1",
                         "RANBP1",
                         "MALAT1",
                         "TOX",
                         "SNRPD1",
                         "DCTPP1",
                         "CYTIP",
                         "NCL",
                         "RGS6",
                         "TSC22D1",
                         "SNRPB",
                         "HIST1H2AC",
                         "EGFL7",
                         "CYP1B1",
                         "ARHGAP25",
                         "TPM3",
                         "ATP5MC1",
                         "TYMS",
                         "TUBA1B",
                         "BANF1",
                         "ZBTB16",
                         "NDUFS6",
                         "TXN",
                         "TMEM65",
                         "SLC39A3",
                         "CALR",
                         "LAT",
                         "CLNK",
                         "CENPV",
                         "CD180",
                         "DUT",
                         "GPR68",
                         "CKB",
                         "PNP",
                         "BAZ2B",
                         "RAB31",
                         "PFN1",
                         "CYTH4",
                         "STON2",
                         "PDLIM1",
                         "NME1",
                         "DCXR",
                         "KLHL24",
                         "DNMT1",
                         "NDUFAB1",
                         "CHCHD2",
                         "FABP5",
                         "GTF3A",
                         "NFIB",
                         "IARS",
                         "PFDN2",
                         "EPRS",
                         "SERBP1",
                         "PTEN",
                         "EVI2B",
                         "TMEM163",
                         "NUTF2",
                         "ENO1",
                         "LY6E",
                         "NDUFB8",
                         "RAN",
                         "RUNX1",
                         "LPIN1",
                         "GLIPR1",
                         "PGK1",
                         "GTF3C6",
                         "CTTNBP2",
                         "PA2G4",
                         "C1QBP",
                         "PPAN",
                         "CYCS",
                         "GMPR",
                         "TCF4",
                         "LSM7",
                         "ODC1",
                         "RERE",
                         "MRPL3",
                         "CTSG",
                         "NPM3",
                         "ID2")

res_genes_all_phases <- c("ASS1",
                          "VLDLR-AS1",
                          "DDIT4",
                          "TIAM1",
                          "ANK2",
                          "DST",
                          "BATF3",
                          "SPIRE1",
                          "WARS",
                          "PSAT1",
                          "PHGDH",
                          "CCPG1",
                          "HLA-B",
                          "MTHFD2",
                          "EIF4EBP1",
                          "RSL24D1",
                          "MT-ND3",
                          "RPL34",
                          "RPL37",
                          "HLA-A",
                          "RPS18",
                          "RPS12",
                          "TPT1",
                          "RPL26",
                          "RPL39",
                          "RPS8",
                          "RPL37A",
                          "RPL32",
                          "RPS23",
                          "RPLP1",
                          "RPS19",
                          "RPL36A",
                          "RPS27",
                          "RPL9",
                          "SLC7A11",
                          "EIF1",
                          "RPL3",
                          "OSBPL6",
                          "EXPH5",
                          "GARS",
                          "RPS15A",
                          "GAS5",
                          "RPL12",
                          "RPL38",
                          "RPS24",
                          "NAALADL2",
                          "NBEA",
                          "SNHG5",
                          "RPL35",
                          "NDUFA4L2",
                          "FAM107B",
                          "RPL35A",
                          "FAM81A",
                          "EDA",
                          "ZFAS1",
                          "BEX3",
                          "BEND6",
                          "SLC4A7",
                          "PYCR1",
                          "GPT2",
                          "RPL36",
                          "MARS",
                          "RPS28",
                          "SLC7A5",
                          "RCN1",
                          "RPS21",
                          "SLC38A2",
                          "PCK2",
                          "CHAC1",
                          "SNHG32",
                          "CRNDE",
                          "TANC2",
                          "EPB41L2",
                          "MT-ATP6",
                          "PCDH11X",
                          "IARS",
                          "MTHFD1L",
                          "RPL13",
                          "RPL31",
                          "ANKRD11",
                          "PPM1L",
                          "ALCAM",
                          "S100P",
                          "RPL17",
                          "RPL10A",
                          "PLXDC2",
                          "TXNIP",
                          "RPL27",
                          "AARS",
                          "NPW",
                          "AKT3",
                          "RPL10",
                          "EEF1B2")

res_genes <- c("OSBPL6",
                     "ANK2",
                     "DST",
                     "KLF12",
                     "BEX3",
                     "EPB41L2",
                     "FAM81A",
                     "ASS1",
                     "VLDLR-AS1",
                     "BATF3",
                     "TIAM1",
                     "BEND6",
                     "SPIRE1",
                     "PCDH11X",
                     "NDUFA4L2",
                     "ADAMTS17",
                     "CDK14",
                     "EXPH5",
                     "SLC4A7",
                     "DCBLD2",
                     "DDIT4",
                     "CHAC1",
                     "NAALADL2",
                     "DMXL2",
                     "PRKCE",
                     "NBEA",
                     "AKT3",
                     "SCD5",
                     "CACNA1C",
                     "MIR99AHG",
                     "TBC1D16",
                     "PSAT1",
                     "LINC02609",
                     "DYNC1I1",
                     "DLL3",
                     "TMTC2",
                     "TTC28",
                     "KCNMB4",
                     "SLC7A11",
                     "PTK7",
                     "WARS",
                     "KHDRBS3",
                     "PHGDH",
                     "GPT2",
                     "MDK",
                     "CACHD1",
                     "ALCAM",
                     "VLDLR",
                     "SLC8A3",
                     "PLEKHA1",
                     "EDA",
                     "TANC2",
                     "ZFYVE28",
                     "SESN2",
                     "VEGFA",
                     "LINC01117",
                     "APOL6",
                     "ME3",
                     "CRYBG3",
                     "TGFBR3L",
                     "SUGCT",
                     "PCNX2",
                     "MFGE8",
                     "PPM1L",
                     "HES6",
                     "CAST",
                     "GAS2",
                     "CST7",
                     "RAB3IP",
                     "MYO1E")

res_genes_short <- c("DDIT4",
                     "BEX3",
                     "SPIRE1",
                     "PHGDH",
                     "ALCAM",
                     "GAS2",
                     "KLF12",
                     "EPB41L2",
                     "TIAM1",
                     "PRKCE",
                     "NBEA",
                     "SCD5",
                     "PSAT1",
                     "DYNC1I1",
                     "SLC7A11",
                     "GPT2",
                     "CACHD1",
                     "EDA",
                     "MFGE8",
                     "RAB3IP",
                     "EXPH5",
                     "CHAC1",
                     "AKT3",
                     "TTC28",
                     "PTK7",
                     "WARS",
                     "PLEKHA1",
                     "ME3",
                     "MYO1E")

##############
# TODO:
# Run some GSEA on the RNAseq dataframe (after I normalize and log transform it)
# Subset the patients on enrichment scores
# Refer to their clinical data and assess differences between these subsets (e.g. survival)
##############
# DTP DEGs long ----
dtp_DEGs_long <- c("ABAT",
                   "ACVR2B",
                   "ADAM22",
                   "ADAMTS6",
                   "ADARB2",
                   "ADGRA3",
                   "AGAP1",
                   "AHI1",
                   "AK9",
                   "AKAP11",
                   "AKAP6",
                   "AKAP7",
                   "ALCAM",
                   "ALMS1",
                   "ALPK1",
                   "AMZ1",
                   "ANKAR",
                   "ANKMY1",
                   "ANKRD36",
                   "ANKRD36B",
                   "ANKRD44",
                   "APLF",
                   "APOLD1",
                   "ARHGAP25",
                   "ARMCX4",
                   "ARNTL2-AS1",
                   "ARSB",
                   "ATP1A1-AS1",
                   "AUTS2",
                   "BAALC-AS1",
                   "BBS9",
                   "BCAS3",
                   "BCKDHB",
                   "BCL11A",
                   "BCL2",
                   "BCL2L2-PABPN1",
                   "BDNF-AS",
                   "BICD1",
                   "BRCA2",
                   "BRIP1",
                   "BTBD9",
                   "BTRC",
                   "C11orf65",
                   "C11orf80",
                   "C15orf41",
                   "C2",
                   "C20orf203",
                   "C21orf62-AS1",
                   "C2CD5",
                   "C3orf35",
                   "C4orf47",
                   "C8orf37-AS1",
                   "CA3",
                   "CASK",
                   "CCDC102B",
                   "CCDC138",
                   "CCDC146",
                   "CCDC171",
                   "CCDC30",
                   "CCDC7",
                   "CD53",
                   "CDK6",
                   "CDRT4",
                   "CEMIP",
                   "CENPP",
                   "CEP128",
                   "CEP192",
                   "CEP83",
                   "CFAP44",
                   "CFAP47",
                   "CIT",
                   "CKMT2-AS1",
                   "CMTM1",
                   "CMTM4",
                   "CNTLN",
                   "COG6",
                   "COX10-AS1",
                   "CRIM1",
                   "CTNND1",
                   "CYP1B1-AS1",
                   "CYP4A22-AS1",
                   "DDHD1",
                   "DDX58",
                   "DDX60",
                   "DIAPH3",
                   "DIRC3",
                   "DIS3L2",
                   "DISC1FP1",
                   "DLG2",
                   "DLGAP4-AS1",
                   "DMXL2",
                   "DNAH14",
                   "DNAJC13",
                   "DNHD1",
                   "DOCK3",
                   "DPYD",
                   "DSE",
                   "DYNC2H1",
                   "DZIP3",
                   "EDA",
                   "EFCAB12",
                   "EFCAB13",
                   "EHBP1",
                   "ENOX2",
                   "ENTPD1-AS1",
                   "EPM2A",
                   "ERG",
                   "ERP27",
                   "EXOC4",
                   "EXOC6B",
                   "EXT1",
                   "EXT2",
                   "FAAH2",
                   "FAM135A",
                   "FAM13A-AS1",
                   "FBXL17",
                   "FBXO10",
                   "FIRRE",
                   "FKTN",
                   "FLT3",
                   "FRMD4B",
                   "FSD1L",
                   "FSIP2-AS1",
                   "GABPB1-AS1",
                   "GAS2",
                   "GEN1",
                   "GLCCI1",
                   "GPC5",
                   "GPR135",
                   "GPRIN3",
                   "GREB1",
                   "HCG17",
                   "HCG18",
                   "HCP5",
                   "HEATR5A",
                   "HIF1AN",
                   "HIST1H1D",
                   "HIST1H1E",
                   "HIVEP2",
                   "HLF",
                   "HOXA3",
                   "HOXA6",
                   "ICE1",
                   "IFT88",
                   "IGF1R",
                   "IGHM",
                   "IL12RB2",
                   "IMMP2L",
                   "INVS",
                   "IRGM",
                   "ITPR2",
                   "KAT2B",
                   "KATNAL1",
                   "KAZN",
                   "KCNIP1",
                   "KCNMB4",
                   "KIAA0087",
                   "KIAA0319L",
                   "KIAA1328",
                   "KIF9-AS1",
                   "LARS2",
                   "LDB2",
                   "LEKR1",
                   "LINC00159",
                   "LINC00630",
                   "LINC01117",
                   "LIPE-AS1",
                   "LPP",
                   "LRRC1",
                   "LRRC63",
                   "LY75",
                   "MAGI3",
                   "MALT1",
                   "MAML2",
                   "MAPKBP1",
                   "MCPH1-AS1",
                   "MDGA2",
                   "MEF2C-AS1",
                   "MFHAS1",
                   "MGAM",
                   "MIA3",
                   "MID1",
                   "MIR181A1HG",
                   "MMRN1",
                   "MRTFB",
                   "MSH2",
                   "MT-ND6",
                   "MTMR1",
                   "MTMR8",
                   "MYOM1",
                   "N4BP2",
                   "NAALADL2",
                   "NBEA",
                   "NHSL1",
                   "NIFK-AS1",
                   "NIPAL2",
                   "NR3C2",
                   "OAS2",
                   "ODF2L",
                   "PAM",
                   "PBX3",
                   "PDSS2",
                   "PLCB1",
                   "PLEKHA5",
                   "PLS1",
                   "PMFBP1",
                   "PNPLA7",
                   "POT1-AS1",
                   "PPARA",
                   "PRELID2",
                   "PRH1",
                   "PRIMPOL",
                   "PRKN",
                   "PRR5L",
                   "PTPN13",
                   "PXDNL",
                   "QSER1",
                   "RAB9B",
                   "RAD51B",
                   "RALGAPA1",
                   "RANBP17",
                   "RAPGEF4",
                   "RBM44",
                   "RFC3",
                   "RFTN1",
                   "RFX3-AS1",
                   "RMDN2-AS1",
                   "RNF144A",
                   "RORA-AS1",
                   "RPAP2",
                   "RPL34-AS1",
                   "RTTN",
                   "RYR2",
                   "SACS",
                   "SAMD3",
                   "SATB1-AS1",
                   "SATB2",
                   "SCAPER",
                   "SCARB2",
                   "SCGB2B2",
                   "SFMBT1",
                   "SIK2",
                   "SIPA1L1",
                   "SLC38A9",
                   "SLC4A7",
                   "SMC5-AS1",
                   "SNHG14",
                   "SOBP",
                   "SPATA5",
                   "SPICE1",
                   "SPTLC3",
                   "ST8SIA4",
                   "STARD9",
                   "STX18-AS1",
                   "SUMF1",
                   "SYCP2L",
                   "TANC2",
                   "TARBP1",
                   "TAS2R4",
                   "TASP1",
                   "TBC1D32",
                   "TBCK",
                   "TCF7L2",
                   "TCP11L2",
                   "TDRD7",
                   "TIAM2",
                   "TLR1",
                   "TMEM117",
                   "TMEM182",
                   "TMEM200A",
                   "TMEM9B-AS1",
                   "TMTC2",
                   "TMTC3",
                   "TNNI3K",
                   "TRAF5",
                   "TRBVB",
                   "TRIM26",
                   "TSGA10",
                   "TTC21B",
                   "TTN-AS1",
                   "TUSC8",
                   "TVP23C",
                   "TXNIP",
                   "UBA6-AS1",
                   "UBE3D",
                   "UFL1-AS1",
                   "UMAD1",
                   "UNC13B",
                   "UNC79",
                   "USP49",
                   "UTRN",
                   "VSIG10",
                   "WDPCP",
                   "WWOX",
                   "XRCC2",
                   "YLPM1",
                   "YPEL1",
                   "ZBTB21",
                   "ZC4H2",
                   "ZDHHC21",
                   "ZFP30",
                   "ZNF117",
                   "ZNF175",
                   "ZNF235",
                   "ZNF248",
                   "ZNF37A",
                   "ZNF407",
                   "ZNF445",
                   "ZNF462",
                   "ZNF471",
                   "ZNF519",
                   "ZNF587B",
                   "ZNF609",
                   "ZNF718",
                   "ZNF730",
                   "ZNF75D",
                   "ZNF782",
                   "ZNF804A",
                   "ZNF91",
                   "ZRANB2-AS2",
                   "ZRANB3")

# DTP DEGs short (survival related) ----
dtp_low_survival_genes <- c("TMEM200A",
                            "CD109",
                            "HOXA3",
                            "ALCAM",
                            "TANC2",
                            "CA3",
                            "GLCCI1",
                            "APOLD1",
                            "GPRIN3",
                            "SCAPER",
                            "DSE",
                            "KAZN",
                            "N4BP2",
                            "AMZ1",
                            "MTMR1",
                            "RFTN1",
                            "BCL2",
                            "PRR5L",
                            "ALPK1",
                            "PLCB1",
                            "HIST1H1D",
                            "SNX10",
                            "PPARA",
                            "MAGI3",
                            "HLF",
                            "FLT3")
lsc17_genes <- c("DNMT3B", "GPR56", "NGFRAP1", "CD34", "DPYSL3", "SOCS2", "MMRN1", 
                 "KIAA0125", "EMP1", "NYNRIN", "LAPTM4B", "ARHGAP22", "SMIM24", 
                 "CPXM1", "ZBTB46", "AKR1C3", "CDK6")
# Saving the lists ----
dtp_low_survival_genes_backup <- dtp_low_survival_genes
dtp_low_survival_genes <- dtp_DEGs_long
dtp_low_survival_genes <- res_genes_short
dtp_low_survival_genes <- res_genes_all_phases
dtp_low_survival_genes <- res_LSC_genes
dtp_low_survival_genes <- res_LSC_ERG_H_genes
dtp_low_survival_genes <- res_LSC_ERG_L_genes
dtp_low_survival_genes <- d70_ergL_LSC_genes
dtp_low_survival_genes <- d70_ergH_LSC_genes
dtp_low_survival_genes <- dtp_low_survival_genes_backup
#
list_geneset <- list(lsc17_genes)
list_geneset <- list(dtp_low_survival_genes)
t_log_LAML <- t(log_LAML_sc_normalized)
gsvaPar <- gsvaParam(as.matrix(t_log_LAML)[!duplicated(rownames(t_log_LAML)), ], list_geneset)
gsva_results <- gsva(gsvaPar, verbose = FALSE)
# gsva_results <- gsva(
#   as.matrix(t_log_LAML), 
#   list_geneset, 
#   method = "gsva", # or "ssgsea", "zscore", "plage"
#   kcdf = "Gaussian", # Recommended for log-transformed data
#   min.sz = 15, 
#   max.sz = 500,
#   verbose = FALSE
# )
# 
gs_enrichment_df <- as.data.frame(gsva_results)
colnames(gs_enrichment_df) <- sub("^([^-]*-[^-]*-[^-]*).*$", "\\1", colnames(gs_enrichment_df))
gs_enrichment_df <- t(gs_enrichment_df)
gs_enrichment_df <- as.data.frame(gs_enrichment_df)

custom_percentiles <- c(0, 0.5, 0.51, 1)
es_thresholds <- quantile(gs_enrichment_df$V1, probs = custom_percentiles)
print(es_thresholds)

test <- ggplot(gs_enrichment_df, aes(x=V1))
test + geom_histogram() + 
  geom_vline(xintercept = es_thresholds[2], color="red") +
  geom_vline(xintercept = es_thresholds[3], color="red")

gs_enrichment_4merge <- rownames_to_column(gs_enrichment_df, var = "bcr_patient_barcode")
clin_enriched <- left_join(clin, gs_enrichment_4merge, by = "bcr_patient_barcode") %>%
  mutate(V1 = coalesce(V1, 0))
colnames(clin_enriched)[which(names(clin_enriched) == "V1")] <- "dtp_low_survival_genes_ES"

clin_enriched$DTP_gs_enrichment <- cut(clin_enriched$dtp_low_survival_genes_ES, 
                               breaks = es_thresholds, 
                               labels = c("Low", "Intermediate", "High"),
                               include.lowest = TRUE)

######
# For alternative cutoffs etc...
######
clin_enriched_filtered = subset(clin_enriched,
                                as.numeric(patient.age_at_initial_pathologic_diagnosis) < 60 &
                                  as.numeric(patient.age_at_initial_pathologic_diagnosis) > 0)
clin_enriched_full <- clin_enriched
clin_enriched <- clin_enriched_filtered
clin_enriched <- clin_enriched_full

custom_percentiles <- c(0, 0.25, 0.75, 1)
custom_percentiles <- c(0, 0.5, 0.5001, 1)
es_thresholds <- quantile(clin_enriched$dtp_low_survival_genes_ES, probs = custom_percentiles)

print(es_thresholds)
# clin_enriched <- left_join(clin, gs_enrichment_4merge, by = "bcr_patient_barcode") %>%
#   mutate(V1 = coalesce(V1, 0))
# colnames(clin_enriched)[which(names(clin_enriched) == "V1")] <- "dtp_low_survival_genes_ES"

clin_enriched$DTP_gs_enrichment <- cut(clin_enriched$dtp_low_survival_genes_ES, 
                                       breaks = es_thresholds, 
                                       labels = c("Low", "Intermediate", "High"),
                                       include.lowest = TRUE)
#
# End of alt. cutoffs ...^
#

# Make new survival fit:
sfit <- survfit(Surv(times, patient.vital_status)~DTP_gs_enrichment, 
                data = subset(clin_enriched, DTP_gs_enrichment != "Intermediate"))
summary(sfit, times=seq(0,365*5,365))

# Plot the survival curve:
ggsurvplot(sfit, xscale = "d_y", conf.int=TRUE, pval=TRUE)

###
# With age stratification:
###
# Make new survival fit:
sfit <- survfit(Surv(times, patient.vital_status)~DTP_gs_enrichment, 
                data = subset(clin_enriched, DTP_gs_enrichment != "Intermediate" &
                              as.numeric(patient.age_at_initial_pathologic_diagnosis) < 60 &
                                as.numeric(patient.age_at_initial_pathologic_diagnosis) > 0))
summary(sfit, times=seq(0,365*5,365))

# Plot the survival curve:
ggsurvplot(sfit, xscale = "d_y", conf.int=TRUE, pval=TRUE, palette = c("blue", "red"),
           risk.table = "absolute", break.time.by = 182.5, conf.int.style = "ribbon",
           surv.median.line = "hv", 
           title = "Survival of LAML patients\n(Age<60, by DTP GS enrichment score)\n(Score cutoff values: High>50, Low<50)")
ggsurvplot(sfit, xscale = "d_y", conf.int=TRUE, pval=TRUE, palette = c("blue", "red"),
           risk.table = TRUE, break.time.by = 182.5, conf.int.style = "ribbon",
           surv.median.line = "hv", 
           title = "Survival of LAML patients\n(Age<60, by DTP GS enrichment score)\n(Score cutoff values: High>50, Low<50)")

# Prepare and plot violin plots of enrichment score by survival status:
filtered_clin_enriched = subset(clin_enriched, DTP_gs_enrichment != "Intermediate" &
                                  as.numeric(patient.age_at_initial_pathologic_diagnosis) < 60 &
                                  as.numeric(patient.age_at_initial_pathologic_diagnosis) > 0)
filtered_clin_enriched <- filtered_clin_enriched %>%
  mutate(vital_status = case_when(
    patient.vital_status == 1 ~ "Deceased",
    patient.vital_status == 0 ~ "Survived",
    TRUE ~ "NA" # Default for any other value (4 and 5 in this case)
  ))
colors_with_alpha <- alpha(c("red", "blue"), 0.5)
ggplot(filtered_clin_enriched, aes(x=vital_status,
                                   y=dtp_low_survival_genes_ES,
                                   color = vital_status,
                                   fill = vital_status,
                                   fill_alpha(0.5)))  + 
  geom_violin(draw_quantiles = c(0.25, 0.5, 0.75), width = 0.5, linewidth = 1) +
  scale_color_manual(values = c("red", "blue")) + scale_fill_manual(values = colors_with_alpha) +
  geom_jitter(height = 0, width = 0.1) +
  labs(title = "Gene Set Enrichment Score vs. Survival Status",
       subtitle = "Age<60",
       x = "Patient survival")

###############
# BeatAML survival analyses:
###############
BEATAML.clinical <- readr::read_csv("D:\\user\\Documents\\Files4Analyses\\beatAML_filtered_RNA_clinical.csv")
BEATAML.rnaseq <- readr::read_csv("D:\\user\\Documents\\Files4Analyses\\beataml_waves1to4_norm_exp_dbgap.csv")

beat_rnaseq_colnames <- colnames(BEATAML.rnaseq)
colnames(BEATAML.rnaseq) <- stringr::str_replace(beat_rnaseq_colnames, "^display_label", "")
BEATAML.rnaseq <- as.data.frame(BEATAML.rnaseq)
rownames(BEATAML.rnaseq) <- BEATAML.rnaseq[, 1]
BEATAML.rnaseq <- BEATAML.rnaseq[, -1]

beat_rna <- as.matrix(BEATAML.rnaseq)

gsvaPar_beat <- gsvaParam(as.matrix(BEATAML.rnaseq)[!duplicated(rownames(BEATAML.rnaseq)), ], list_geneset)
gsva_results_beat <- gsva(gsvaPar_beat, verbose = FALSE) # get the enrichment scores for our gene set

# Format the enrichment scores as df:
gs_enrichment_df <- as.data.frame(gsva_results_beat)
colnames(gs_enrichment_df) <- sub("^([^-]*-[^-]*-[^-]*).*$", "\\1", colnames(gs_enrichment_df))
gs_enrichment_df <- t(gs_enrichment_df)
gs_enrichment_df <- as.data.frame(gs_enrichment_df)

# Set thresholds for the survival analysis:
custom_percentiles <- c(0, 0.5, 0.51, 1)
es_thresholds <- quantile(gs_enrichment_df$V1, probs = custom_percentiles)
print(es_thresholds)

# Display histogram of thresholds:
test <- ggplot(gs_enrichment_df, aes(x=V1))
test + geom_histogram() + 
  geom_vline(xintercept = es_thresholds[2], color="red") +
  geom_vline(xintercept = es_thresholds[3], color="red")

# Create merged dataset from the clinical data and the enrichment scores:
BEATAML.clinical_edited <- BEATAML.clinical
colnames(BEATAML.clinical_edited)[which(names(BEATAML.clinical_edited) == "dbgap_rnaseq_sample")] <- "patient.bcr_patient_barcode"
colnames(BEATAML.clinical_edited)[which(names(BEATAML.clinical_edited) == "vitalStatus")] <- "patient.vital_status"
BEATAML.clinical_edited <- BEATAML.clinical_edited %>% mutate(patient.vital_status = tolower(patient.vital_status))
colnames(BEATAML.clinical_edited)[which(names(BEATAML.clinical_edited) == "overallSurvival")] <- "patient.days_to_death"
BEATAML.clinical_edited <- BEATAML.clinical_edited %>% mutate(patient.days_to_last_followup = patient.days_to_death)
clin <- survivalTCGA(BEATAML.clinical_edited, 
                     extract.cols=c("diseaseStageAtSpecimenCollection", "ageAtSpecimenAcquisition",
                                    "ELN2017", "consensus_sex", "inferred_ethnicity"))

gs_enrichment_4merge <- rownames_to_column(gs_enrichment_df, var = "bcr_patient_barcode")

clin_enriched <- left_join(clin, gs_enrichment_4merge, by = "bcr_patient_barcode") %>%
  mutate(V1 = coalesce(V1, 0))
colnames(clin_enriched)[which(names(clin_enriched) == "V1")] <- "LSC17_genes_ES"
colnames(clin_enriched)[which(names(clin_enriched) == "LSC17_genes_ES")] <- "dtp_low_survival_genes_ES"
colnames(clin_enriched)[which(names(clin_enriched) == "V1")] <- "dtp_low_survival_genes_ES"

clin_enriched$DTP_gs_enrichment <- cut(clin_enriched$dtp_low_survival_genes_ES, 
                                       breaks = es_thresholds, 
                                       labels = c("Low", "Intermediate", "High"),
                                       include.lowest = TRUE)

# Make new survival fit:
sfit <- survfit(Surv(times, patient.vital_status)~DTP_gs_enrichment, 
                data = subset(clin_enriched, DTP_gs_enrichment != "Intermediate" &
                                as.numeric(ageAtSpecimenAcquisition) < 60 &
                                as.numeric(ageAtSpecimenAcquisition) > 0))
summary(sfit, times=seq(0,365*5,365))

sfit <- survfit(Surv(times, patient.vital_status)~DTP_gs_enrichment, 
                data = subset(clin_enriched, DTP_gs_enrichment != "Intermediate" &
                                diseaseStageAtSpecimenCollection == "Relapse"))
summary(sfit, times=seq(0,365*5,365))

# Plot the survival curve:
ggsurvplot(sfit, xscale = "d_m", conf.int=TRUE, pval=TRUE, palette = c("blue", "red"),
           risk.table = "absolute", break.time.by = 365.25, conf.int.style = "ribbon",
           surv.median.line = "hv", 
           title = "Survival of AML patients\n(BeatAML all ages, by DTP 26 GS enrichment score)\n(Score cutoff values: High>50, Low<50)")

ggsurvplot(sfit, xscale = "d_m", conf.int=TRUE, pval=TRUE, palette = c("blue", "red"),
           risk.table = "absolute", break.time.by = 365.25, conf.int.style = "ribbon",
           surv.median.line = "hv", 
           title = "Survival of AML patients\n(BeatAML age<60, by DTP 26 GS enrichment score)
           (Score cutoff values: High>50, Low<50, based on entire cohort)")

ggsurvplot(sfit, xscale = "d_m", conf.int=TRUE, pval=TRUE, palette = c("blue", "red"),
           risk.table = "absolute", break.time.by = 365.25, conf.int.style = "ribbon",
           surv.median.line = "hv", 
           title = "Survival of AML patients\n(BeatAML age<60, by LSC17 GS enrichment score)
           (Score cutoff values: High>50, Low<50, based on entire cohort)")

###
# To produce the median enrichment score and the subsequent survival data and
# plot - only for patients within the age specific cohort:
###
clin_enriched_U60 <- subset(clin_enriched, as.numeric(ageAtSpecimenAcquisition) < 60 & as.numeric(ageAtSpecimenAcquisition) > 0)
es_thresholds_U60 <- quantile(clin_enriched_U60$dtp_low_survival_genes_ES, probs = custom_percentiles)
print(es_thresholds)
print(es_thresholds_U60)
if (es_thresholds_U60[2] == es_thresholds_U60[3]) {
  es_thresholds_U60[2] = es_thresholds_U60[2] - 0.001
}
clin_enriched_U60$DTP_gs_enrichment <- cut(clin_enriched_U60$dtp_low_survival_genes_ES, 
                                           breaks = es_thresholds_U60, 
                                           labels = c("Low", "Intermediate", "High"),
                                           include.lowest = TRUE)

sfit <- survfit(Surv(times, patient.vital_status)~DTP_gs_enrichment, 
                data = subset(clin_enriched_U60, DTP_gs_enrichment != "Intermediate" &
                                as.numeric(ageAtSpecimenAcquisition) < 160))
summary(sfit, times=seq(0,365*5,365))
# Plot the survival curve:
ggsurvplot(sfit, xscale = "d_m", conf.int=TRUE, pval=TRUE, palette = c("blue", "red"),
           risk.table = "absolute", break.time.by = 365.25, conf.int.style = "ribbon",
           surv.median.line = "hv", 
           title = "Survival of AML patients\n(BeatAML age<60, by DTP GS enrichment score)\n(Score cutoff values: High>50, Low<50)")

###
# For drug sensitivity prediction:
# TODO:
# load the drug sensitivity table (low AUC -> sensitive to drug)
# join the enrichment score values to it (would repeat for each drug in each patient)
# make sure I cut null values off both tables (patient-drug doublets w/o entrichment or enrichment w/o drug tests)
# for each drug we can get ES vs AUC, for each half of ES we can get avg AUC for each drug
###
BEATAML.drugs <- readr::read_csv("D:\\user\\Documents\\Files4Analyses\\beataml_probit_curve_fits_v4_dbgap.csv")

colnames(BEATAML.drugs)[which(names(BEATAML.drugs) == "dbgap_rnaseq_sample")] <- "bcr_patient_barcode"
BEATAML.drugs <- left_join(BEATAML.drugs, gs_enrichment_4merge, by = "bcr_patient_barcode") %>%
  mutate(V1 = coalesce(V1, 0))
colnames(BEATAML.drugs)[which(names(BEATAML.drugs) == "V1")] <- "dtp_low_survival_genes_ES"

BEATAML.drugs$DTP_gs_enrichment <- cut(BEATAML.drugs$dtp_low_survival_genes_ES, 
                                  breaks = es_thresholds, 
                                  labels = c("Low", "Intermediate", "High"),
                                  include.lowest = TRUE)

ages_df <- BEATAML.clinical_edited %>% select(patient.bcr_patient_barcode, ageAtSpecimenAcquisition)
colnames(ages_df)[which(names(ages_df) == "patient.bcr_patient_barcode")] <- "bcr_patient_barcode"
BEATAML.drugs <- BEATAML.drugs %>% left_join(ages_df, by = "bcr_patient_barcode")

inhibitors <- c("JQ1")
# inhibitor_1 <- "17-AAG (Tanespimycin)"
# test_subset <- subset(BEATAML.drugs , inhibitor == inhibitor_1)
# test_subset$auc_z <- scale(test_subset$auc)

inhibitors <- unique(BEATAML.drugs$inhibitor)
BEATAML.drugs$auc_z <- 0
BEATAML.drugs$auc_z <- (-1)*scale(BEATAML.drugs$auc)

drugs_normalized <- BEATAML.drugs[0,]
for (inhibitor_i in inhibitors) {
  test_subset <- subset(BEATAML.drugs , inhibitor == inhibitor_i)
  test_subset$auc_z <- (-1)*scale(test_subset$auc)
  drugs_normalized <- rbind(drugs_normalized, test_subset)
  # BEATAML.drugs$auc_z <- ifelse(BEATAML.drugs$inhibitor == inhibitor_i, test_subset$auc_z, BEATAML.drugs$auc_z)
}
inhibitors_df <- as.data.frame(inhibitors)
inhibitors_df$t <- 0
inhibitors_df$p_value <- 0
inhibitors_df$mean_diff <- 0
inhibitors_df$lower <- 0
inhibitors_df$upper <- 0
inhibitors_df$lower_size <- 0
inhibitors_df$upper_size <- 0
inhibitors_df$display_label <- ""
for (inhibitor_i in inhibitors) {
  test_subset_H <- subset(drugs_normalized, inhibitor == inhibitor_i & DTP_gs_enrichment == "High")
  test_subset_L <- subset(drugs_normalized, inhibitor == inhibitor_i & DTP_gs_enrichment == "Low")
  inhibitors_df$lower_size[inhibitors_df$inhibitors == inhibitor_i] <- count(test_subset_L)
  inhibitors_df$upper_size[inhibitors_df$inhibitors == inhibitor_i] <- count(test_subset_H)
  if (count(test_subset_L) > 9 & count(test_subset_H) > 9) {
    temp <- t.test(test_subset_H$auc_z, test_subset_L$auc_z, var.equal = FALSE)
    inhibitors_df$t[inhibitors_df$inhibitors == inhibitor_i] <- temp$statistic
    inhibitors_df$p_value[inhibitors_df$inhibitors == inhibitor_i] <- temp$p.value
    inhibitors_df$mean_diff[inhibitors_df$inhibitors == inhibitor_i] <- temp$estimate[1] - temp$estimate[2]
    inhibitors_df$upper[inhibitors_df$inhibitors == inhibitor_i] <- temp$conf.int[2]
    inhibitors_df$lower[inhibitors_df$inhibitors == inhibitor_i] <- temp$conf.int[1]
  }
}
inhibitors_df$FDR <- p.adjust(inhibitors_df$p_value, method = "BH")
inhibitors_df$neg_log10FDR <- -log10(inhibitors_df$FDR)
inhibitors_df <- inhibitors_df[inhibitors_df$t != 0, ]
inhibitors_df$display_label <- ifelse(inhibitors_df$neg_log10FDR > 0.5 |
                                        abs(inhibitors_df$mean_diff) > 0.25, 
                                      inhibitors_df$inhibitors, "")
# For the larger DEG list:
inhibitors_df$display_label <- ifelse(inhibitors_df$neg_log10FDR > 1 |
                                        abs(inhibitors_df$mean_diff) > 0.25, 
                                      inhibitors_df$inhibitors, "")

ggplot(inhibitors_df, aes(x=mean_diff,
                     y=neg_log10FDR,
                     label = display_label)) + geom_point() + 
  geom_text_repel(max.overlaps=nrow(inhibitors_df)) +
  labs(title = "Drug sensitivity AUC z-mean difference",
       subtitle = "All ages",
       x = "AUC z-mean difference (d70 ERG-Low LSC 314 genes high vs. low)") # Toggle between 321 and 26 genes according to the analysis used!!!!

####
# Save dataframes as csv files:
####
write_csv(inhibitors_df, "D:\\user\\Documents\\Files4Analyses\\inhibitors_df_d70_ergL_LSC_GS.csv")

test_subset_H <- subset(BEATAML.drugs, inhibitor == "Venetoclax" & DTP_gs_enrichment == "High")
test_subset_L <- subset(BEATAML.drugs, inhibitor == "Venetoclax" & DTP_gs_enrichment == "Low")
temp <- t.test(test_subset_H$auc, test_subset_L$auc, var.equal = FALSE)
zemp <- z.test(test_subset_H$auc, test_subset_L$auc, 
               sigma.x=sd(test_subset_H$auc), sigma.y=sd(test_subset_L$auc))
scaled <- scale(test_subset_H$auc)

JQ1_data <- subset(BEATAML.drugs, inhibitor == "JQ1" & DTP_gs_enrichment != "Intermediate")
ggplot(JQ1_data, aes(x=dtp_low_survival_genes_ES,
                     y=auc_z)) + geom_point()
Alisertib_data <- subset(BEATAML.drugs, inhibitor == "Alisertib (MLN8237)")
ggplot(Alisertib_data, aes(x=dtp_low_survival_genes_ES,
                     y=auc)) + geom_point()
Venetoclax_data <- subset(BEATAML.drugs, inhibitor == "Venetoclax")
ggplot(Venetoclax_data, aes(x=dtp_low_survival_genes_ES,
                            y=auc_z)) + geom_point()
ggplot(Venetoclax_data, aes(x=DTP_gs_enrichment,
                            y=auc_z,
                            color = DTP_gs_enrichment,
                            fill = DTP_gs_enrichment,
                            fill_alpha(0.5)))  + 
  geom_violin(draw_quantiles = c(0.25, 0.5, 0.75), width = 0.5, linewidth = 1)
ggplot(Venetoclax_data, aes(x=DTP_gs_enrichment,
                            y=auc_z,
                            color = DTP_gs_enrichment,
                            fill = DTP_gs_enrichment,
                            fill_alpha(0.5)))  + 
  geom_scatter(draw_quantiles = c(0.25, 0.5, 0.75), width = 0.5, linewidth = 1)
Baiclein_data <- subset(BEATAML.drugs, inhibitor == "Baiclein")
ggplot(Baiclein_data, aes(x=dtp_low_survival_genes_ES,
                            y=auc_z)) + geom_point()
ggplot(Baiclein_data, aes(x=DTP_gs_enrichment,
                            y=auc_z,
                            color = DTP_gs_enrichment,
                            fill = DTP_gs_enrichment,
                            fill_alpha(0.5)))  + 
  geom_violin(draw_quantiles = c(0.25, 0.5, 0.75), width = 0.5, linewidth = 1)
JQ1_data <- subset(BEATAML.drugs, inhibitor == "JQ1")
JQ1_data$DTP_gs_enrichment <- cut(JQ1_data$dtp_low_survival_genes_ES, 
                                           breaks = es_thresholds, 
                                           labels = c("Low", "Intermediate", "High"),
                                           include.lowest = TRUE)
ggplot(JQ1_data, aes(x=dtp_low_survival_genes_ES,
                     y=auc)) + geom_point()
ggplot(JQ1_data, aes(x=DTP_gs_enrichment,
                     y=auc)) + geom_point()
ggplot(JQ1_data, aes(x=DTP_gs_enrichment,
                     y=auc_z,
                     group = DTP_gs_enrichment)) +
  geom_jitter(width = .05, alpha = .4) +
  stat_summary(fun.y = median, geom = "crossbar", width = 0.5, color = "red") +
  labs(title = "JQ1")

JQ1_data_U60 <- subset(BEATAML.drugs, inhibitor == "JQ1" & DTP_gs_enrichment != "Intermediate" & ageAtSpecimenAcquisition < 60)
ggplot(JQ1_data_U60, aes(x=DTP_gs_enrichment,
                     y=auc,
                     group = DTP_gs_enrichment)) +
  geom_jitter(width = .05, alpha = .4) +
  stat_summary(fun.y = median, geom = "crossbar", width = 0.5, color = "red") +
  labs(title = "JQ1 (Age < 60)")

# Generate a list of plots of AUC_Z of select drugs in GTP_GS enriched vs. not enriched patients:
# Please note which gene set is in use ATM (321 genes vs. 26 genes)
inhibitors_list <- c("Venetoclax", "BMS-754807", "Ranolazine", "Erlotinib", 
                     "Panobinostat", "Rapamycin", "GSK-2879552", "NF-kB Activation Inhibitor")
for (inhib in inhibitors_list) {
  temp_data <- subset(BEATAML.drugs, inhibitor == inhib & DTP_gs_enrichment != "Intermediate")
  p <- ggplot(temp_data, aes(x=DTP_gs_enrichment,
                       y=auc_z,
                       group = DTP_gs_enrichment)) +
    geom_jitter(width = .05, alpha = .4) +
    stat_summary(fun.y = median, geom = "crossbar", width = 0.5, color = "red") +
    labs(title = inhib)
  print(p)
}


# Venetoclax, BMS-754807, Ranolazine, Erlotinib, Panobinostat, Rapamycin, GSK-2879552, NF-kB Activation Inhibitor

ggplot(JQ1_data, aes(x=DTP_gs_enrichment,
                                   y=auc,
                                   color = DTP_gs_enrichment,
                                   fill = DTP_gs_enrichment,
                                   fill_alpha(0.5)))  + 
  geom_violin(draw_quantiles = c(0.25, 0.5, 0.75), width = 0.5, linewidth = 1) +
  scale_color_manual(values = c("red", "blue")) + scale_fill_manual(values = colors_with_alpha) +
  geom_jitter(height = 0, width = 0.1) +
  labs(title = "Gene Set Enrichment Score vs. Survival Status",
       subtitle = "Age<60",
       x = "Patient survival")
# TODO: extract, form the paper Michael sent, the methods they used to compute the
#       predicted drugs, including the statistical methods.
# 1. Create dataframe clin_enriched_drugs
# 2. extract the AUC for each drug
# 
# 1. Add, to BEATAML.drugs a column for DTP enrichment group (high vs. low)
# 2. Generate new dataframe with columns: inhibitor, AUC-Z-score for low and high enrichment,
#    FDR etc.
# 3. For each drug, calculate the average differences in AUC between low and high groups
# 4. Use Benjamini-Hochberg correction for FDR?

###############
# From here on it's junk used to test stuff on the go:
###############


median_os_values <- summary(sfit)$table[, "median"]

ggplot(clin_enriched, aes(x=ageAtSpecimenAcquisition,
                          y=dtp_low_survival_genes_ES,
                          color = as.factor(patient.vital_status))) + geom_point() +
  scale_color_manual(values = c("blue", "red"))
ggplot(clin_enriched, aes(x=ELN2017,
                          y=dtp_low_survival_genes_ES,
                          color = as.factor(patient.vital_status))) + geom_point() +
  scale_color_manual(values = c("blue", "red"))
ggplot(clin_enriched, aes(x=ELN2017,
                          fill = DTP_gs_enrichment)) + geom_bar() +
  scale_fill_manual(values = c("blue4", "yellow2", "tomato3"))
ggplot(clin_enriched, aes(x=diseaseStageAtSpecimenCollection,
                          fill = DTP_gs_enrichment)) + geom_bar() +
  scale_fill_manual(values = c("blue4", "yellow2", "tomato3"))

ggplot(clin_enriched, aes(x=patient.age_at_initial_pathologic_diagnosis,
                          y=dtp_low_survival_genes_ES,
                          color = as.factor(patient.vital_status))) + geom_point() +
  scale_color_manual(values = c("blue", "red"))

per_patient_totalcount <- rep(0, length(LAML.rnaseq$bcr_patient_barcode))
for (patient in 1:length(LAML.rnaseq$bcr_patient_barcode)) {
  per_patient_totalcount[patient] <- sum(LAML.rnaseq[patient, -1])
}


stringr::str_replace(rnaseqLAML_colnames, "\\|\\d*\\s*$", "")

temp3<- rnaseqTemp[grep("^d\\?+\\|{1}", names(rnaseqTemp), invert = TRUE)]
temp3 %>%
  select(-matches("^\\?+"))
bob <- names(rnaseqTemp)[29:35]
bobby <- rnaseqTemp[,29:35]
grep("^\\?+", names(bob), invert = TRUE)

dim(BRCA.mRNA)
BRCA.mRNA[1:1, 1:5]


TCGAbiolinks:::getProjectSummary("TCGA-LAML")
