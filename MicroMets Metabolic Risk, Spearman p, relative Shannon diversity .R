library(tidyverse)
library(ggplot2)
if (!require("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install("ComplexHeatmap")
library(ComplexHeatmap)
library(car)
library(RColorBrewer)
library(circlize)
library(factoextra)
library(ggfortify)
library(umap)
library(reshape2)
BiocManager::install("mixOmics")
library(mixOmics)
BiocManager::install("FELLA")
library(FELLA)
library(igraph)
library(readxl)
install.packages("umap")
library(umap)

data <- read_csv("/cloud/project/PAMPer Metabolome.csv")
setwd("/cloud/project")
set.seed(123)

#### Cleaning ####
{
  metabolites <- data$BIOCHEMICAL
  kegg <- dplyr::select(data, c(2, 12))
  pathways <- dplyr::select(data, c(2:4))
  data <- dplyr::select(data, -c(1:13)) %>%
    t() %>%
    data.frame()
  data[,1] <- replace(data[,1], is.na(data[,1]), 0)
  colnames(data) <- metabolites
  colnames(data)[1] <- "TIME"
}
#### Clinical data####
{
CClusters <- read_xlsx("/cloud/project/Clinical Layer Responder Cluster.xlsx") %>%
  mutate(RESPONDER = case_when(
    !is.na(Tdiff) & Tdiff <= 3 ~ "EarlyNon-Survivors",
    (!is.na(Tdiff) & Tdiff > 3) | icu_los >= 7 ~ "NonResolvers",
    is.na(Tdiff) ~ "Resolvers"
  ))
data_row_names <- substr(rownames(data), 1, 8)
matching_rows <- match(data_row_names, CClusters$`Study ID`)
data$RESPONDER <- NA  # Initialize RESPONDER column with NA
matching_indices <- !is.na(matching_rows)
data$RESPONDER[matching_indices] <- CClusters$RESPONDER[matching_rows[matching_indices]]
Responder <- data$RESPONDER

data <- data[,-c(900:901)] %>%
  mutate(STATUS = case_when(
    startsWith(rownames(data), "M") ~ "Control",
    startsWith(rownames(data), "P") ~ "Trauma")) %>%
  mutate(GROUP = ifelse(STATUS == "Control", "HC", "Trauma")) %>%
  mutate(GROUP = ifelse(STATUS == "Trauma" & TIME == 0, "T0", GROUP)) %>%
  mutate(GROUP = ifelse(STATUS == "Trauma" & TIME == 24, "T24", GROUP)) %>%
  mutate(GROUP = ifelse(STATUS == "Trauma" & TIME == 72, "T72", GROUP)) %>%
  dplyr::select(-c(1, 900))
groups <- data$GROUP
data <- data[, -c(899)]%>%
  log2() %>%
  scale() %>%
  t() %>%
  data.frame()
}
microbial <- data %>%
  as.data.frame %>%
  rownames_to_column() %>%
  left_join(pathways, by = c("rowname" = "BIOCHEMICAL")) %>%
  filter(rowname %in% c(
    "(N(1) + N(8))-acetylspermidine",
    "1-hydroxy-2-naphthalenecarboxylate",
    "1,3,7-trimethylurate",
    "1,6-anhydroglucose",
    "13-HODE + 9-HODE",
    "2-hydroxyhippurate (salicylurate)",
    "2-isopropylmalate",
    "2,3-dihydroxyisovalerate",
    "2,4-di-tert-butylphenol",
    "3-(3-hydroxyphenyl)propionate",
    "3-(4-hydroxyphenyl)lactate (HPLA)",
    "3-aminoisobutyrate",
    "3-formylindole",
    "3-hydroxybutyrate (BHBA)",
    "3-hydroxyhippurate",
    "3-hydroxyisobutyrate",
    "3-hydroxylaurate",
    "3-indoxyl sulfate",
    "3-methylxanthine",
    "3-phenylpropionate (hydrocinnamate)",
    "3,4-dihydroxybutyrate",
    "4-chlorobenzoic acid",
    "4-ethylphenyl sulfate",
    "4-hydroxyglutamate",
    "4-hydroxyhippurate",
    "5-methyluridine (ribothymidine)",
    "5,6-dihydrothymine",
    "6-hydroxyindole sulfate",
    "6-oxopiperidine-2-carboxylate",
    "acetylcarnitine (C2)",
    "aconitate [cis or trans]",
    "alliin",
    "allo-threonine",
    "alpha-hydroxycaproate",
    "alpha-hydroxyisocaproate",
    "alpha-tocopherol",
    "arabinose",
    "arabitol/xylitol",
    "arabonate/xylonate",
    "azelate (C9-DC)",
    "benzoate",
    "beta-cryptoxanthin",
    "caproate (6:0)",
    "cholate",
    "citramalate",
    "creatinine",
    "cysteine s-sulfate",
    "cytosine",
    "delta-tocopherol",
    "deoxycholate",
    "deoxycholic acid 12-sulfate*",
    "deoxycholic acid glucuronide",
    "dihydroferulate",
    "dimethyl sulfone",
    "dimethylglycine",
    "ectoine",
    "eicosenoate (20:1n9 or 1n11)",
    "ergothioneine",
    "erythritol",
    "fructosyllysine",
    "gamma-tocopherol/beta-tocopherol",
    "glucuronate",
    "glutarate (C5-DC)",
    "glycerol 3-phosphate",
    "glyco-beta-muricholate",
    "glycochenodeoxycholate",
    "glycochenodeoxycholate 3-sulfate",
    "glycochenodeoxycholate glucuronide (1)",
    "glycocholate",
    "glycocholenate sulfate*",
    "glycodeoxycholate",
    "glycodeoxycholate 3-sulfate",
    "glycohyocholate",
    "glycolithocholate sulfate*",
    "glycoursodeoxycholate",
    "glycoursodeoxycholic acid sulfate (1)",
    "heptanoate (7:0)",
    "hippurate",
    "homoarginine",
    "homostachydrine*",
    "hydroquinone sulfate",
    "imidazole propionate",
    "indolelactate",
    "indolepropionate",
    "isoleucine",
    "isoursodeoxycholate",
    "isoursodeoxycholate sulfate (1)",
    "isovalerate (C5)",
    "kynurenate",
    "lactose",
    "lithocholate sulfate (1)",
    "lithocholic acid sulfate (2)",
    "lyxonate",
    "malate",
    "maleate",
    "malonylcarnitine",
    "maltotriose",
    "mannitol/sorbitol",
    "methionine sulfoxide",
    "methyl indole-3-acetate",
    "N-(2-furoyl)glycine",
    "N-acetyl-cadaverine",
    "N-acetylalanine",
    "N-acetylcitrulline",
    "N-acetylphenylalanine",
    "N-formylmethionine",
    "N-methylproline",
    "N6-acetyllysine",
    "N6-carbamoylthreonyladenosine",
    "nonadecanoate (19:0)",
    "o-cresol sulfate",
    "oleate/vaccenate (18:1)",
    "oxalate (ethanedioate)",
    "p-cresol sulfate",
    "palmitoleate (16:1n7)",
    "pantoate",
    "pentadecanoate (15:0)",
    "pentose acid*",
    "phenylacetylglutamine",
    "phenyllactate (PLA)",
    "phosphate",
    "piperine",
    "pseudouridine",
    "quinate",
    "S-1-pyrroline-5-carboxylate",
    "S-methylcysteine",
    "salicylate",
    "sebacate (C10-DC)",
    "stachydrine",
    "taurochenodeoxycholic acid 3-sulfate",
    "taurocholate",
    "taurocholenate sulfate*",
    "taurodeoxycholic acid 3-sulfate",
    "taurolithocholate 3-sulfate",
    "tauroursodeoxycholate",
    "tauroursodeoxycholic acid sulfate (1)",
    "theophylline",
    "thiamin (Vitamin B1)",
    "threonate",
    "trimethylamine N-oxide",
    "tryptophan betaine",
    "ursodeoxycholate",
    "valine"
  ))

microbial.metabolites <- microbial$rowname
microbial <- microbial[,-1] 
microbial <- microbial %>%
  dplyr::select(-c(504:505)) %>%
  t() %>%
  data.frame()
colnames(microbial) <- microbial.metabolites
microbial$GROUP <- groups
microbial$RESPONDER <- Responder

new <- microbial %>%
  filter(GROUP == "T0" & RESPONDER == "Resolvers")
nrow(new)

####MRS plot and ORs####

ALL_R_splsda <- microbial %>%
  filter(GROUP == "T24", RESPONDER == "Resolvers")%>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column(var = "Metabolite")

MRS_R_ALL <- actual %>%
  rownames_to_column(var = "Metabolite") %>%
  left_join(ALL_R_splsda, by = "Metabolite")

ALL_R_MRS <- MRS_R_ALL[,-c(3:6,8:10)] %>%
  filter(GroupContrib == "NonResolvers") %>%
  mutate(across(-c(Metabolite, NonResolvers, GroupContrib), 
                ~ as.numeric(.) * as.numeric(NonResolvers), 
                .names = "weighted_{.col}")) %>%
  summarise(across(starts_with("weighted_"), sum, .names = "{col}_Total"))

ALL_N_splsda <- microbial %>%
  filter(GROUP == "T24", RESPONDER == "NonResolvers")%>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column(var = "Metabolite")

MRS_N_ALL <- actual %>%
  rownames_to_column(var = "Metabolite") %>%
  left_join(ALL_N_splsda, by = "Metabolite")

ALL_N_MRS <- MRS_N_ALL[,-c(3:6,8:10)] %>%
  filter(GroupContrib == "NonResolvers") %>%
  mutate(across(-c(Metabolite, NonResolvers, GroupContrib), 
                ~ as.numeric(.) * as.numeric(NonResolvers), 
                .names = "weighted_{.col}")) %>%
  summarise(across(starts_with("weighted_"), sum, .names = "{col}_Total"))

NR_MRS <- t(ALL_N_MRS) %>%
  as.data.frame() %>%
  mutate(Outcome = 1) 

R_MRS <- t(ALL_R_MRS) %>%
  as.data.frame() %>%
  mutate(Outcome = 0) 
combined_MRS <- bind_rows(NR_MRS, R_MRS)
combined_MRS <- bind_rows(
  NR_MRS %>% mutate(Cluster = "NonResolvers"),
  R_MRS %>% mutate(Cluster = "Resolvers")
)

model <- glm(Outcome ~ V1, data = combined_MRS, family = "binomial")
summary(model)

ORs <- exp(coef(model))
print(ORs)
exp(confint(model))

plot <- ggplot(combined_MRS, aes(x = Cluster, y = V1, fill = Cluster)) +
  geom_boxplot(width = 0.25, outlier.shape = NA) +
  geom_jitter(aes(color = Cluster), width = 0.15, size = 2, alpha = 0.7) +
  scale_fill_manual(values = c("Resolvers" = "#0099b4", "NonResolvers" = "#42b540")) +
  scale_color_manual(values = c("Resolvers" = "#0099b4", "NonResolvers" = "#42b540")) +
  labs(title = "MRS by Outcome", x = "Outcome", y = "Metabolic Risk Score") +
  scale_y_continuous(expand = expansion(mult = c(0.4, 0.1)))
theme_minimal()
print(plot)

combined_MRS %>%
  group_by(Cluster) %>%
  summarise(
    count = n(),
    mean_MRS = mean(V1, na.rm = TRUE),
    median_MRS = median(V1, na.rm = TRUE),
    sd_MRS = sd(V1, na.rm = TRUE),
    IQR_MRS = IQR(V1, na.rm = TRUE),
    min_MRS = min(V1, na.rm = TRUE),
    max_MRS = max(V1, na.rm = TRUE)
  )

#### Spearmans rho####
MMimportance <- read_excel("Met with spearman -HC.xlsx")
MMimportance <- MMimportance[, c("metabolites", "Imortance", "GroupContrib")]
MMimportance$Metabolite <- (MMimportance$metabolites)


micromets <- c("(N(1) + N(8))-acetylspermidine", "1,3,7-trimethylurate", "1,6-anhydroglucose", "13-HODE + 9-HODE",
               "2-hydroxyhippurate (salicylurate)", "2-isopropylmalate", "3-(4-hydroxyphenyl)lactate (HPLA)", "3-aminoisobutyrate",
               "3-formylindole", "3-hydroxybutyrate (BHBA)", "3-hydroxyhippurate", "3-hydroxyisobutyrate", "3-hydroxylaurate",
               "3-methylxanthine", "3-phenylpropionate (hydrocinnamate)", "4-chlorobenzoic acid", "4-ethylphenylsulfate",
               "4-hydroxyhippurate", "5-methyluridine (ribothymidine)", "5,6-dihydrothymine", "6-hydroxyindole sulfate",
               "6-oxopiperidine-2-carboxylate", "acetylcarnitine (C2)", "aconitate [cis or trans]", "alliin",
               "alpha-hydroxyisocaproate", "arabinose", "arabitol/xylitol", "arabonate/xylonate", "benzoate", "creatinine",
               "cysteine s-sulfate", "delta-tocopherol", "deoxycholic acid 12-sulfate*", "deoxycholic acid glucuronide",
               "dimethyl sulfone", "dimethylglycine", "eicosenoate (20:1n9 or 1n11)", "erythritol", "fructosyllysine",
               "gamma-tocopherol/beta-tocopherol", "glucuronate", "glutarate (C5-DC)", "glycerol 3-phosphate",
               "glycochenodeoxycholate", "glycochenodeoxycholate 3-sulfate", "glycochenodeoxycholate glucuronide (1)",
               "glycocholate", "glycocholenate sulfate*", "glycodeoxycholate 3-sulfate", "glycohyocholate",
               "glycolithocholate sulfate*", "glycoursodeoxycholic acid sulfate (1)", "heptanoate (7:0)", "hippurate",
               "homostachydrine*", "hydroquinone sulfate", "imidazole propionate", "indolelactate", "indolepropionate",
               "isoursodeoxycholate", "kynurenate", "lactose", "lithocholic acid sulfate (2)", "malate", "maleate",
               "malonylcarnitine", "maltotriose", "mannitol/sorbitol", "methyl indole-3-acetate", "N-(2-furoyl)glycine",
               "N-acetyl-cadaverine", "N-acetylalanine", "N-acetylcitrulline", "N-acetylphenylalanine", "N-formylmethionine",
               "N-methylproline", "N6-acetyllysine", "N6-carbamoylthreonyladenosine", "nonadecanoate (19:0)", "o-cresol sulfate",
               "oleate/vaccenate (18:1)", "p-cresol sulfate", "palmitoleate (16:1n7)", "pantoate", "pentadecanoate (15:0)",
               "phenylacetylglutamine", "phenyllactate (PLA)", "phosphate", "piperine", "pseudouridine", "quinate",
               "S-1-pyrroline-5-carboxylate", "sebacate (C10-DC)", "taurochenodeoxycholic acid 3-sulfate", "taurocholate",
               "taurocholenate sulfate*", "taurodeoxycholic acid 3-sulfate", "taurolithocholate 3-sulfate", "tauroursodeoxycholate",
               "thiamin (Vitamin B1)", "trimethylamine N-oxide", "tryptophan betaine", "valine",
               "1-hydroxy-2-naphthalenecarboxylate", "2,3-dihydroxyisovalerate", "2,4-di-tert-butylphenol",
               "3-(3-hydroxyphenyl)propionate", "3-indoxyl sulfate", "3,4-dihydroxybutyrate", "4-hydroxyglutamate",
               "allo-threonine", "alpha-hydroxycaproate", "alpha-tocopherol", "azelate (C9-DC)", "beta-cryptoxanthin",
               "caproate (6:0)", "cholate", "citramalate", "cytosine", "deoxycholate", "dihydroferulate", "ectoine",
               "ergothioneine", "glyco-beta-muricholate", "glycodeoxycholate", "glycoursodeoxycholate", "homoarginine",
               "isoleucine", "isovalerate (C5)", "lithocholate sulfate (1)", "lyxonate", "methionine sulfoxide",
               "oxalate (ethanedioate)", "pentose acid*", "S-methylcysteine", "salicylate", "stachydrine",
               "tauroursodeoxycholate", "theophylline", "threonate", "ursodeoxycholate")
gutsyPs <- read_csv("Supplementary Table 6 (1).csv")
filtered_gutsy <- gutsyPs[gutsyPs$Metabolite %in% micromets, ]

gutsy_outcome <- merge(filtered_gutsy, MMimportance, by = "Metabolite") %>%
  group_by(`Metagenomic species`, Metabolite) %>%
  summarise(`Spearman's rho` = mean(as.numeric(`Spearman's rho`), na.rm = TRUE), .groups = "drop")

heatmap <- gutsy_outcome %>%
  pivot_wider(
    names_from = Metabolite,
    values_from = `Spearman's rho`,
    values_fill = list(`Spearman's rho` = 0)
  ) %>%
  column_to_rownames("Metagenomic species")

top_species <- heatmap %>%
  dplyr::mutate(SD = apply(., 1, sd, na.rm = TRUE)) %>%
  dplyr::arrange(desc(SD)) %>%
  dplyr::slice(1:20) %>%
  dplyr::select(-SD)

top_heatmap <- top_species %>%
  t() %>%
  as.data.frame() %>%
  dplyr::mutate(SD = apply(., 1, sd, na.rm = TRUE)) %>%
  dplyr::arrange(desc(SD)) %>%
  dplyr::slice(1:20) %>%     # choose your top N metabolites
  dplyr::select(-SD) %>%
  t() %>%
  as.matrix()

## Heatmap
library(ComplexHeatmap)
library(circlize)

col_fun <- colorRamp2(c(-0.4, 0, 0.4), c("blue", "white", "red"))

groups <- MMimportance %>%
  dplyr::select(Metabolite, GroupContrib) %>%
  filter(Metabolite %in% colnames(top_heatmap)) %>%
  distinct() %>%
  column_to_rownames("Metabolite")

column_split_vector <- groups$Group
names(column_split_vector) <- rownames(groups)

column_split_vector <- column_split_vector[colnames(top_heatmap)]

column_ha <- HeatmapAnnotation(
  Group = column_split_vector,
  col = list(Group = c("Resolvers" = "#0099b4", "NonResolvers" = "#42b540")),
  show_annotation_name = TRUE
)

## Plot with split and annotation
Heatmap(
  top_heatmap,
  name = "Spearman's ρ",
  col = col_fun,
  top_annotation = column_ha,
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  show_row_names = TRUE,
  show_column_names = TRUE,
  column_split = column_split_vector,
  row_names_gp = gpar(fontsize = 6),
  column_names_gp = gpar(fontsize = 6)
)

#### Relative Shannon diversity index from Gutsy####
MetShannon <- read_csv("Supplementary Table 4 (2).csv")
mapped_mets <- intersect(colnames(microbial), MetShannon$Metabolite)
microbial_sub <- microbial[, mapped_mets]

rho <- MetShannon %>%
  filter(Metabolite %in% mapped_mets) %>%
  arrange(match(Metabolite, mapped_mets)) %>%
  pull("Spearman's rho")

weighted <- sweep(microbial_sub, 2, rho, FUN = "*")
predicted_shannon <- rowSums(weighted, na.rm = TRUE)

predicted_shannon_df <- data.frame(
  PatientID = rownames(microbial_sub),
  PredictedShannon = predicted_shannon)

predicted_shannon_df$Group <- microbial[rownames(predicted_shannon_df), "RESPONDER"]
predicted_shannon_df$Time <- microbial[rownames(predicted_shannon_df), "GROUP"]
predicted_shannon_df <- predicted_shannon_df %>%
  filter((Time %in% c("T24", "HC"))) %>%
  mutate(Group = ifelse(Time == "HC", "HC", Group)) %>%
  filter(!is.na(Group))    

##outlier removal 
predicted_shannon_df_clean <- predicted_shannon_df %>%
  group_by(Group) %>%
  filter({
    Q1 <- quantile(PredictedShannon, 0.25, na.rm = TRUE)
    Q3 <- quantile(PredictedShannon, 0.75, na.rm = TRUE)
    IQR_val <- Q3 - Q1
    lower_bound <- Q1 - 1.5 * IQR_val
    upper_bound <- Q3 + 1.5 * IQR_val
    PredictedShannon >= lower_bound & PredictedShannon <= upper_bound
  }) %>%
  ungroup()

lancet_cols <- get_palette("lancet", 3)
plot <- ggplot(predicted_shannon_df_clean, aes(x = Group, y = PredictedShannon, fill = Group)) +
  geom_boxplot(width = 0.3, outlier.shape  = NA, position = position_dodge(width = 0.9), colour = "black", size = 0.4) +
  geom_jitter(aes(color = Group), size = 1.8, alpha = 0.5, position = position_jitterdodge(
    dodge.width  = 0.9, jitter.width = 0.2, jitter.height= 0)) +
  scale_fill_manual(values = c("Resolvers" = "#0099b4", "NonResolvers" = "#42b540", "HC" = "#ed0000")) +
  scale_color_manual(values = c("Resolvers" = "#0099b4", "NonResolvers" = "#42b540", "HC" = "#ed0000")) +
  labs(x = NULL, y = "Abundance", title = "Comparison of Abundance by TBI Status Across Timepoints") +
  theme_minimal()

anova_result <- aov(PredictedShannon ~ Group, data = predicted_shannon_df_clean)
summary(anova_result)
TukeyHSD(anova_result)

kw <- kruskal.test(PredictedShannon ~ Group, data = predicted_shannon_df_clean)
dunn_res <- dunnTest(PredictedShannon ~ Group, 
                     data = predicted_shannon_df_clean, 
                     method = "holm")
dunn_res$res
