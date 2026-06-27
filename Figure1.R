library(readr)
library(phyloseq)
library(ggsci)
library(ggplot2)
library(dplyr)
library(forcats)

##Read data
ps.16s <- read_rds("ps.16s_0105_new7.rds") |>
  subset_samples(!is.na(Phenotype))
meta <- sample_data(ps.16s)
cc.study <- read_tsv("/case_control_study_1112.txt")

###Delete non-respiratory diseases

exclude_diseases <- c(
  "Alcohol Abuse", "HIV Infection", "Granulomatosis with Polyangiitis",
  "Parkinsonian Disorder", "Rheumatoid Arthritis", "Heart Failure",
  "IGA Glomerulonephritis", "Membranous Glomerulonephritis",
  "Atopic Dermatitis", "Laryngopharyngeal Reflux",
  "Extremely Preterm Infant", "Immunoglobulin A Nephropathy", "Otitis Media","Acinar Cell Carcinoma",
  "Adenocarcinoma",
  "Admission To Intensive Care Unit",
  "Alcohol Abuse",
  "Anti-neutrophil Cytoplasmic Antibody-associated Vasculitis",
  "Athletes",
  "Atopic Dermatitis",
  "Atopy",
  "Brain Injury",
  "Cervical Spinal Canal Stenosis",
  "Common Variable Immunodeficiency",
  "Crohn's Disease",
  "Diabetic Nephropathy",
  "Environmental Tobacco Smoke Exposure Measurement",
  "Event Death",
  "Extremely Preterm Infant",
  "Gastroesophageal Reflux Disease",
  "Heart Failure",
  "Hematologic Disease",
  "Homosexuality",
  "IGA Glomerulonephritis",
  "Immunoglobulin A Nephropathy",
  "Membranous Glomerulonephritis",
  "Parkinsonian Disorder",
  "Preterm Premature Rupture of the Membranes",
  "Rheumatoid Arthritis",
  "Signet Ring Cell Carcinoma",
  "Solid Carcinoma",
  "Squamous Cell Carcinoma",
  "Systemic Inflammatory Response Syndrome",
  "Type 2 Diabetes Mellitus",
  "Unprotected Sexual Intercourse",
  "Alcohol Abuse", "HIV Infection", "Granulomatosis with Polyangiitis", "Parkinsonian Disorder", "Rheumatoid Arthritis","Heart Failure","IGA Glomerulonephritis","Membranous Glomerulonephritis","Atopic Dermatitis","Laryngopharyngeal Reflux","Extremely Preterm Infant","Immunoglobulin A Nephropathy","Otitis Media","Otitis Media With Effusion","Atopy","Diabetic Nephropathy","Common Variable Immunodeficiency"
  ,"Gastroesophageal Reflux Disease"
)

meta <- microbiome::meta(ps.16s)
meta <- meta %>%
  filter(!Phenotype %in% exclude_diseases)

ps.clean <- prune_samples(meta$Run, ps.16s)
meta1 <- sample_data(ps.clean)

###Fig1B
##Age
#Age group set
meta1$Age_Group_new <- dplyr::case_when(
  meta1$Age_Group %in% c("0-3") ~ "0-3",
  meta1$Age_Group %in% c("3-18") ~ "3-18",
  meta1$Age_Group %in% c("18-35", "35-45", "45-60") ~ "18-60",
  meta1$Age_Group %in% c("65-75", "75+") ~ "60+",
  TRUE ~ NA_character_  # NA
)
data <- as.data.frame(table(meta1$Age_Group_new,useNA = "ifany"))
names(data) <- c("Age", "Count")
data$Age <- as.character(data$Age) 
data$Age[is.na(data$Age)] <- "NA"
data$Age <- fct_explicit_na(data$Age, na_level = "NA")
data$Age <- factor(data$Age, levels = c("NA", "0-3", "3-18", "18-60", "60+"))
data <- data %>%
  arrange(Age) %>%
  mutate(
    Fraction = Count / sum(Count),
    ymax = cumsum(Fraction),
    ymin = lag(ymax, default = 0),
    Percent = paste0(round(Fraction*100,1), "%")
  )
ggplot(data, aes(ymax=ymax, ymin=ymin, xmax=4, xmin=3, fill=Age)) +
  geom_rect() +
  coord_polar(theta="y") +
  xlim(c(2, 4)) +
  theme_void() +
  geom_text(aes(x=3.5, y=(ymin+ymax)/2, label=paste0(Age, "\n(", Count, ")\n", Percent)),
            color="black", size=4) +
  scale_fill_manual(values=c("#D7DBDD","#E7EAF6FF","#C5CAE9FF","#9FA7D9FF", "#7985cbff")) +
  theme(legend.position = "none") +
  annotate("text", x=2, y=0.5, label="Age", size=5, fontface="bold")

###Fig1C
##Sex
library(ggplot2)
library(dplyr)
data <- as.data.frame(table(meta1$Sex,useNA = "ifany"))
names(data) <- c("Sex", "Count")
data$Sex <- as.character(data$Sex) 
data$Sex[is.na(data$Sex)] <- "N/A"
data <- data %>%
  mutate(
    Fraction = Count / sum(Count),
    Percent = paste0(round(Fraction * 100, 1), "%"),
    ymax = cumsum(Fraction),
    ymin = c(0, head(ymax, n=-1))
  )
# paint
ggplot(data, aes(ymax=ymax, ymin=ymin, xmax=4, xmin=3, fill=Sex)) +
  geom_rect() +
  coord_polar(theta="y") +
  xlim(c(2, 4)) +
  theme_void() +
  geom_text(aes(x=3.5, y=(ymin+ymax)/2, label=paste0(Sex, "\n(", Count, ")\n", Percent)),
            color="black", size=4) +
  scale_fill_manual(values=c("#5DADE2", "#F5B041", "#D7DBDD")) +
  theme(legend.position = "none") +
  annotate("text", x=2, y=0.5, label="Sex", size=5, fontface="bold")

###Fig1D
##Area
library(ggplot2)
library(dplyr)
data <- as.data.frame(table(meta1$Continent,useNA = "ifany"))
names(data) <- c("Area", "Count")
data$Area <- as.character(data$Area) 
data$Area[is.na(data$Area)] <- "NA"
data <- data %>%
  mutate(
    Fraction = Count / sum(Count),
    Percent = paste0(round(Fraction * 100, 1), "%"),
    ymax = cumsum(Fraction),
    ymin = c(0, head(ymax, n=-1))
  )
##paint
ggplot(data, aes(ymax=ymax, ymin=ymin, xmax=4, xmin=3, fill=Area)) +
  geom_rect() +
  coord_polar(theta="y") +
  xlim(c(2, 4)) +
  theme_void() +
  geom_text(aes(x=3.5, y=(ymin+ymax)/2,
                label=paste0(Area, "\n(", Count, ")\n", Percent)),
            color="black", size=4) +
  scale_fill_manual(values=c("Africa"="#CC0C0099", "Asia"="#5C88DA99","Europe"="#84BD0099","North America"="#FFCD0099","Oceania"="#00B5E299","South America"="#00AF6699", "N/A"="#D7DBDD")) +
  theme(legend.position = "none") +
  annotate("text", x=2, y=0.5, label="Continent", size=5, fontface="bold")

###Fig1E
##Site
data <- as.data.frame(table(meta1$Body_Site,useNA = "ifany"))
names(data) <- c("Site", "Count")
data <- data %>%
  mutate(
    Fraction = Count / sum(Count),
    Percent = paste0(round(Fraction * 100, 1), "%"),
    ymax = cumsum(Fraction),
    ymin = c(0, head(ymax, n=-1))
  )
data$Site <- fct_reorder(data$Site, data$Fraction)
###paint
ggplot(data, aes(x = Fraction, y = Site)) +
  geom_col(fill = "#6C85A3", width = 0.8) +
  geom_text(aes(label = Percent), 
            hjust = -0.1, size = 3.5, color = "black") +
  labs(x = "Proportion", y = NULL) +
  theme_bw() + 
  theme(
    plot.tag = element_text(size = 12, face = "bold"),
    plot.tag.position = c(0.02, 0.98), 
    axis.text = element_text(color = "black", size = 11),
    axis.title.x = element_text(color = "black", size = 13, vjust = -1),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, size = 1),
    axis.ticks = element_line(color = "black")
  ) +
  theme(aspect.ratio = 1)

###Fig1F
##Phenotype
data <- as.data.frame(table(meta1$Phenotype,useNA = "ifany"))
names(data) <- c("Phenotype", "Count")
data <- data %>%
  mutate(
    Fraction = Count / sum(Count),
    Percent = paste0(round(Fraction * 100, 1), "%"),
    ymax = cumsum(Fraction),
    ymin = c(0, head(ymax, n=-1))
  )
data$Phenotype <- as.character(data$Phenotype)
data_new <- data %>%
  mutate(Phenotype = ifelse(Fraction < 0.02, "Other",Phenotype)) %>%
  group_by(Phenotype) %>%
  summarise(
    Count = sum(Count),
    Fraction = sum(Fraction),
    .groups = "drop"
  ) %>%
  arrange(desc(Fraction)) %>%
  mutate(
    Percent = paste0(round(Fraction * 100, 1), "%"),
    ymax = cumsum(Fraction),
    ymin = lag(ymax, default = 0)
  ) %>%
  as.data.frame()
data_new$Phenotype <- fct_reorder(data_new$Phenotype, data_new$Fraction)
#paint
ggplot(data_new, aes(x = Fraction, y = Phenotype)) +
  geom_col(fill = "#6C85A3", width = 0.8) +
  geom_text(aes(label = Percent), 
            hjust = -0.1, size = 3.5, color = "black") +
  labs(x = "Proportion", y = NULL) +
  theme_bw() + 
  theme(
    plot.tag = element_text(size = 12, face = "bold"),
    plot.tag.position = c(0.02, 0.98), 
    axis.text = element_text(color = "black", size = 11),
    axis.title.x = element_text(color = "black", size = 13, vjust = -1),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, size = 1),
    axis.ticks = element_line(color = "black")
  ) +
  theme(aspect.ratio = 1)

###Fig1G
##16s rRNA region
region <- read.table("16s_region.csv",header = T,sep = ",",stringsAsFactors = FALSE) 
meta1_df <- data.frame(meta1)    
region_unique <- region[!duplicated(region$BioSample), ]
meta2_df <- merge(meta1_df, region_unique, by="BioSample", all.x = TRUE)
library(ggplot2)
library(dplyr)
data <- as.data.frame(table(meta2_df$X16sRegion,useNA = "ifany"))
names(data) <- c("region", "Count")
data$region <- as.character(data$region) 
data$region[is.na(data$region)] <- "NA"
data <- data %>%
  mutate(
    Fraction = Count / sum(Count),
    Percent = paste0(round(Fraction * 100, 1), "%"),
    ymax = cumsum(Fraction),
    ymin = c(0, head(ymax, n=-1))
  )
data_new <- data %>%
  mutate(region = ifelse(Fraction < 0.006, "Other", region)) %>%
  group_by(region) %>%
  summarise(
    Count = sum(Count),
    Fraction = sum(Fraction),
    .groups = "drop"
  ) %>%
  arrange(desc(Fraction)) %>%
  mutate(
    Percent = paste0(round(Fraction * 100, 1), "%"),
    ymax = cumsum(Fraction),
    ymin = lag(ymax, default = 0)
  ) %>%
  as.data.frame()
data_new$region <- fct_reorder(data_new$region, data_new$Fraction)
#paint
ggplot(data_new, aes(x = Fraction, y = region)) +
  geom_col(fill = "#6C85A3", width = 0.8) +
  geom_text(aes(label = Percent), 
            hjust = -0.1, size = 3.5, color = "black") +
  labs(x = "Proportion", y = NULL) +
  theme_bw() + 
  theme(
    plot.tag = element_text(size = 12, face = "bold"),
    plot.tag.position = c(0.02, 0.98), 
    axis.text = element_text(color = "black", size = 11),
    axis.title.x = element_text(color = "black", size = 13, vjust = -1),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, size = 1),
    axis.ticks = element_line(color = "black")
  ) +
  theme(aspect.ratio = 1)
