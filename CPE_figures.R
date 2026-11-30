#bin/R/!
# R script for creating figures for Ljungquist et al. 2023
# Tested using R v.4.2.2
# By Anna K. Pøntinen (AKP, not ML) 08/2022-


# Input in data folder: 
## Metadata files for each figure in csv format
## Trees for figure 4AB in newick format


# PACKAGES  
##  
install.packages("ggplot2")  
install.packages("ggthemes")  
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("ggtree")
install.packages("ggbreak")
install.packages("dplyr")
install.packages("ggsci")
install.packages("tidyr")
install.packages("phytools")
install.packages("tibble")
install.packages("gridExtra")
install.packages("ggplotify")
install.packages("cowplot")
install.packages("svglite")
install.packages("ggpubr")
install.packages("forcats")
install.packages("data.table")
install.packages("purrr")
# fhidata installed from R archive https://cran.r-project.org/src/contrib/Archive/fhidata/fhidata_2019.8.27.tar.gz

## Libraries
library(ggplot2)
library(ggthemes)
library(ggtree)
library(ggbreak)
library(dplyr)
library(ggsci)
library(tidyr)
library(phytools)
library(tibble)
library(gridExtra)
library(ggplotify)
library(cowplot)
library(svglite)
library(ggpubr)
library(forcats)
library(data.table)
library(purrr)
library(fhidata)

# Change path to the 'main' directory with folders 'data' and 'figures'
setwd("~/Desktop/main/")


# METADATA
# Import metadata && add column names
## Fig. 1A. Incidence of CPE cases in Norway 2007-2021
data_inc <- read.csv("data/data_incidence.csv", header = T, stringsAsFactors = F, sep = ",", row.names = NULL)
colnames(data_inc)[1] <- 'Year'
data_inc$Year <- as.character(data_inc$Year)

## Fig. 1B. CPE cases by age groups
data_age <- read.csv("data/data_age_intervals.csv", header = T, stringsAsFactors = F, sep = ",", row.names = NULL)
colnames(data_age)[1] <- 'Age'

## Fig. 1C. Distribution of CPE isolates by sample type in Norway 2015-2021
data_distr <- read.csv("data/data_distribution.csv", header = T, stringsAsFactors = F, sep = ",", row.names = NULL)
colnames(data_distr)[1] <- 'Year'
### Convert to long format
data_distr_long <- gather(data_distr, Type, Count, All_samples:Colonisation, na.rm = FALSE)
data_distr_long$Year <- as.character(data_distr_long$Year)

## Fig. 1D. Distribution of CPE in relation to health care regions in Norway
data_norway <- data.frame(
  group=c("North", "Central", "West", "South-East"),
  value=c(6, 9, 22, 63),
  percentage=c("6%","9%","22%","63%")
)

## Fig. 1E. Annual rate of CPE isolates with known travel association
data_travel <- read.csv("data/data_travel_rate.csv", header = T, stringsAsFactors = F, sep = ",", row.names = NULL)
colnames(data_travel)[1] <- 'Year'
data_travel$Year <- as.character(data_travel$Year)

## Fig. 2A. Annual distribution of species
data_species <- read.csv("data/data_species.csv", header = T, stringsAsFactors = F, sep = ",", row.names = NULL)
colnames(data_species)[1] <- 'Year'
### Convert to long format
data_species_long <- gather(data_species, Species, Count, Escherichia_coli:Kluyvera_spp, na.rm = FALSE)
data_species_long$Year <- as.character(data_species_long$Year)
### Convert species to factor && reorder
data_species_long$Species.f <- factor(data_species_long$Species,
                                      levels = c("Citrobacter_spp", "Enterobacter_spp", "Escherichia_coli", "Klebsiella_oxytoca", "Klebsiella_michiganensis", "Klebsiella_pneumoniae", "Kluyvera_spp", "Morganella_morganii", "Proteus_mirabilis", "Providencia_stuartii",  "Serratia_marcescens"))
data_species_long$Species.f <- fct_reorder(data_species_long$Species.f, data_species_long$Count)

## Fig. 2B. Annual distribution of carbapenemase variants in Norway 2015-2021
data_carba <- read.csv("data/data_carbapenemase.csv", header = T, stringsAsFactors = F, sep = ",", row.names = NULL)
colnames(data_carba)[1] <- 'Year'
### Convert to long format
data_carba_long <- gather(data_carba, Carbapenemase, Count, OXA48:NDM_IMP, na.rm = FALSE)
data_carba_long$Year <- as.character(data_carba_long$Year)
### Convert Carbapenemase to factor (&& reorder)
data_carba_long$Carbapenemase.f <- factor(data_carba_long$Carbapenemase,
                                      levels = c("OXA48", "NDM", "KPC", "NDM_OXA48_like", "VIM", "IMI_NMC_A", "NDM_KPC", "GES", "NDM_IMP"))
#data_carba_long$Carbapenemase.f <- fct_reorder(data_carba_long$Carbapenemase.f, data_carba_long$Count)

## Fig. 3. Meropenem MICs related to different carbapenemases
data_mero <- read.csv("data/data_meropenem.csv", header = T, stringsAsFactors = F, sep = ",", row.names = NULL)
colnames(data_mero)[1] <- 'MIC'
### Convert to long format
data_mero_long <- gather(data_mero, Carbapenemase, Count, NDM:NDM_IMP, na.rm = FALSE)
data_mero_long$MIC <- as.character(data_mero_long$MIC)
### Convert Carbapenemase to factor (&& reorder)
data_mero_long$Carbapenemase.f <- factor(data_mero_long$Carbapenemase,
                                          levels = c("OXA48_group", "NDM", "KPC", "NDM_OXA48_group", "VIM", "IMI", "NDM_KPC", "GES",  "NDM_IMP", "NMC"))
#data_mero_long$Carbapenemase.f <- fct_reorder(data_mero_long$Carbapenemase.f, data_mero_long$Count)

## Fig. 4A. E. coli phylogeny && carbapenem resistance
meta_e <- read.csv("data/CPE-ecoli-data.csv", header = T, stringsAsFactors = F, sep = ",", row.names = NULL)
colnames(meta_e)[1] <- 'Strain'
### Create data frame for carbapenem resistance
meta_e$carba.f <- factor(meta_e$Carbapenemase, 
                         levels = c("blaKPC-like", "blaNDM-like", "blaOXA-48-like", "blaVIM-like", "NDM- and OXA-48-like"))
df_CPE_e <- data.frame("carba.f" = meta_e[,c("carba.f")])
rownames(df_CPE_e) <- meta_e$Strain
### Import phylogeny && midpoint root
tree_e <- read.tree('data/CPE-ecoli-core-aln-RAxML.tre')
tree_mid_e <- midpoint.root(tree_e)
 
## Fig. 4B. K. pneumoniae phylogeny && carbapenem resistance
meta_k <- read.csv("data/CPE-klebsiella-data.csv", header = T, stringsAsFactors = F, sep = ",", row.names = NULL)
colnames(meta_k)[1] <- 'Strain'
### Create data frame for carbapenem resistance
meta_k$carba.f <- factor(meta_k$Carbapenemase, 
                         levels = c("blaKPC-like", "blaNDM-like", "blaOXA-48-like", "blaVIM-like", "NDM- and OXA-48-like", "NDM- and KPC-like"))
df_CPE_k <- data.frame("carba.f" = meta_k[,c("carba.f")])
rownames(df_CPE_k) <- meta_k$Strain
### Import phylogeny && midpoint root
tree_k <- read.tree('data/CPE-klebsiella-core-aln-RAxML.tre')
tree_mid_k <- midpoint.root(tree_k)


# FIGURES
# Create figures && check the outcome (comment in optional title line if needed)
## Fig. 1A.
fig1A <- ggplot(data_inc, aes(x = Year, y = Incidence, group = 1)) + 
  geom_line(colour = "darkblue", size = 2) + 
  ggtitle("A") +
  theme(plot.title = element_text(size = 16, family = "Times")) +
#  ggtitle("Annual incidence of CPE cases in Norway 2007-2021") + 
  #scale_x_continuous(name = "Year", 
   #                  limits = c(2007, 2021), breaks = seq(2007, 2021, 1))  + 
  ylab("Incidence rate per 100 000 person-years") + 
  theme_tufte() + 
  theme(axis.text.y = element_text(size=12, 
                                  family="Times"), 
        axis.text.x = element_text(size=12, 
                                  family="Times", 
                                   angle = 45, hjust = 1),  
        axis.title.y = element_text(size=14, 
                                  family="Times"), 
        axis.title.x  = element_text(size=14, 
                                  family="Times"), 
        plot.title = element_text(size=18, 
                                  family="Times"),  
        axis.line = element_line(colour = "black")) + 
  ylim(0,1.5) + 
  theme(plot.margin = unit(c(1,1,1,1), "cm"))
fig1A


## Fig. 1B. 
fig1B <- ggplot(data_age) + 
  geom_col(aes(x=Age, y=Cases), color="#69b3a2", fill="#69b3a2") + 
  ggtitle("B") +
  theme(plot.title = element_text(size = 16, family = "Times")) +
  # ggtitle("CPE cases by age groups") + 
  xlab("Age group") + 
  scale_y_continuous(name = "No. of cases", limits = c(0, 80), breaks = seq(0, 80, 10)) +
  theme_tufte() + 
  theme(axis.text.y = element_text(size=12, 
                                  family="Times"), 
        axis.text.x = element_text(size=12, 
                                  family="Times", 
                                   angle = 45, hjust = 1),  
        axis.title.y = element_text(size=14, 
                                  family="Times"), 
        axis.title.x  = element_text(size=14, 
                                  family="Times"), 
        plot.title = element_text(size=18, 
                                  family="Times"),  
        axis.line = element_line(colour = "black")) + 
  theme(plot.margin = unit(c(1,1,1,1), "cm"))
fig1B


## Fig. 1C.  
fig1C <- ggplot(data=data_distr_long, 
               aes(x = Year, y = Count, fill = Type)) + 
  geom_bar(stat = "identity", 
           position = position_dodge(width = 0.8)) + 
  ggtitle("C") +
  theme(plot.title = element_text(size = 16, family = "Times")) +
  #  ggtitle("Distribution of CPE sample types in Norway 2015-2021") + 
  scale_fill_manual(name = "Sample type", 
                    values = c("navy", "plum3", "darkturquoise"),
                    breaks = c("All_samples", "Colonisation", "Infection"),
                    labels = c("All samples", "Colonisation", "Infection")) + 
  theme_tufte() + 
  xlab("Year") + 
  scale_y_continuous(name = "No. of isolates", limits = c(0, 90), breaks = seq(0, 90, 10)) +  
  theme_tufte() + 
  theme(axis.text.y = element_text(size=12, 
                                    family="Times"), 
        axis.text.x = element_text(size=12, 
                                    family="Times"),  
        axis.title.y = element_text(size=14, 
                                    family="Times"), 
        axis.title.x  = element_text(size=14, 
                                    family="Times"), 
        plot.title = element_text(size=18, 
                                    family="Times"),  
        axis.line = element_line(colour = "black")) + 
  theme(legend.position = "bottom", 
        legend.title = element_text(size = 14), 
        legend.text = element_text(size = 12)) + 
  theme(plot.margin = unit(c(1,1,1,1), "cm"))
fig1C


## Fig. 1D.
### Check the contents of fhidata
data(package = "fhidata") %>% 
  pluck("results") %>% 
  as_tibble() %>% 
  select(Item,Title) %>% 
  print()

### Check county names
county_names <- fhidata::norway_locations_current %>% 
  distinct(county_code, county_name) %>%
  print()

### County names and labels
#1:            Østfold county01 South-East 
#2:           Akershus county02 South-East
#3:               Oslo county03 South-East
#4:            Hedmark county04 South-East
#5:            Oppland county05 South-East
#6:           Buskerud county06 South-East
#7:           Vestfold county07 South-East
#8:           Telemark county08 South-East
#9:         Aust-Agder county09 South-East
#10:         Vest-Agder county10 South-East
#11:           Rogaland county11 West
#12:          Hordaland county12 West
#13:   Sogn-og-fjordane county14 West
#14:    Møre-og-Romsdal county15 Central
#15:           Nordland county18 North
#16:              Troms county19 North
#17: Finnmark-Finnmarku county20 North
#18:          Trøndelag county50 Central

### Combine counties into health regions in fhidata::norway_map_counties
df_norway <- fhidata::norway_map_counties

df_norway <- df_norway %>%
  mutate(region = case_when(
    grepl("01", location_code) ~ "South-East",
    grepl("02", location_code) ~ "South-East",
    grepl("03", location_code) ~ "South-East",
    grepl("04", location_code) ~ "South-East",
    grepl("05", location_code) ~ "South-East",
    grepl("06", location_code) ~ "South-East",
    grepl("07", location_code) ~ "South-East",
    grepl("08", location_code) ~ "South-East",
    grepl("09", location_code) ~ "South-East",
    grepl("10", location_code) ~ "South-East",
    grepl("11", location_code) ~ "West",
    grepl("12", location_code) ~ "West",
    grepl("14", location_code) ~ "West",
    grepl("15", location_code) ~ "Central",
    grepl("50", location_code) ~ "Central",
    grepl("18", location_code) ~ "North",
    grepl("19", location_code) ~ "North",
    grepl("20", location_code) ~ "North"
  ))

fig_map <- ggplot(mapping = aes(x = long, y = lat, group = group, fill = region)) + 
  geom_polygon(data = df_norway) + 
  theme_void() + 
  coord_quickmap() + 
  ggtitle("D") +
  theme(plot.title = element_text(size = 16, 
                                  family = "Times",
                                  vjust = -5,
                                  hjust = 0.01)) +
  scale_fill_futurama(name = "Health region",
                      breaks = c("North", "Central", "West", "South-East"),
                      labels = c("North", "Central", "West", "South-East")) +
  theme(legend.position = "left", 
        legend.title = element_text(size = 14,
                                    family = "Times"),
        legend.text = element_text(size = 12,
                                   family = "Times"))
fig_map

## Piechart
### Compute the position of labels
data_norway <- data_norway %>% 
  arrange(desc(group)) %>%
  mutate(prop = value / sum(data_norway$value) *100) %>%
  mutate(ypos = cumsum(prop)- 0.5*prop )

pie <- ggplot(data_norway, aes(x="", y=prop, fill=group)) +
  geom_bar(stat="identity", width=1, color="white") +
  coord_polar("y", start=0) +
  theme_void() + 
  theme(legend.position="none") +
  geom_text(aes(y = ypos, label = percentage), color = "black", size=3) +
  scale_fill_futurama()
pie

### Combine figures
g <- ggplotGrob(pie)
fig1D <- fig_map + 
  annotation_custom(grob = g,
                    xmax = 33,
                    xmin = 16,
                    ymax = 72,
                    ymin = 53
  )
fig1D


## Fig. 1E. 
fig1E <- ggplot(data_travel, 
               aes(x = Year, y = rate, group = 1)) + 
  geom_line(colour = "darkblue", size = 2) + 
  ggtitle("E") +
  theme(plot.title = element_text(size = 16, 
                                 family = "Times")) +
  # ggtitle("Annual rate of CPE isolates with known travel association") + 
  xlab("Year") + 
  scale_y_continuous(name = "Annual proportion (%)", 
                     limits = c(0, 85), breaks = seq(0, 85, 10)) + 
  #ylab("Annual rate (%)") + 
  theme_tufte() + 
  theme(axis.text.y = element_text(size=12, 
                                    family="Times"), 
        axis.text.x = element_text(size=12, 
                                    family="Times"),  
        axis.title.y = element_text(size=14, 
                                    family="Times"), 
        axis.title.x  = element_text(size=14, 
                                    family="Times"), 
        plot.title = element_text(size=18, 
                                    family="Times"),  
        axis.line = element_line(colour = "black")) +
  #ylim(0,85) + 
  #scale_y_break(c(1, 30), scales = 20) +
  theme(plot.margin = unit(c(1,1,1,1), "cm"))
fig1E


## Fig. 2A. 
fig2A <- ggplot(data=data_species_long, 
               aes(x = Year, y = Count, fill = Species.f)) + 
  geom_bar(stat = "identity") + 
  ggtitle("A") +
  theme(plot.title = element_text(size = 16, family = "Times")) +
  scale_fill_futurama(name = "Species",
                      breaks = c("Klebsiella_pneumoniae", "Escherichia_coli", "Citrobacter_spp", "Enterobacter_spp", "Klebsiella_oxytoca", "Morganella_morganii", "Proteus_mirabilis", "Providencia_stuartii",  "Serratia_marcescens", "Klebsiella_michiganensis", "Kluyvera_spp"),
                      labels = c(expression(italic('Klebsiella pneumoniae')),
                                 expression(italic('Escherichia coli')),
                                 expression(italic('Citrobacter')~spp.),
                                 expression(italic('Enterobacter')~spp.),
                                 expression(italic('Klebsiella oxytoca')),
                                 expression(italic('Morganella morganii')), 
                                 expression(italic('Proteus mirabilis')), 
                                 expression(italic('Providencia stuartii')), 
                                 expression(italic('Serratia marcescens')),
                                 expression(italic('Klebsiella michiganensis')),
                                 expression(italic('Kluyvera')~ spp.))) + 
  theme_tufte() + 
  #  ggtitle("Distribution of CPE species 2015-2021") + 
  xlab("Year") + 
  scale_y_continuous(name = "No. of isolates", 
                     limits = c(0, 90), breaks = seq(0, 90, 10)) +  
  theme(axis.text.y = element_text(size=12, 
                                    family="Times"), 
        axis.text.x = element_text(size=12, 
                                    family="Times"), 
        axis.title.y = element_text(size=14, 
                                    family="Times"), 
        axis.title.x  = element_text(size=14, 
                                    family="Times"), 
        plot.title = element_text(size=18, 
                                    family="Times"),
        axis.line = element_line(colour = "black")) + 
  theme(legend.position = "right", 
        legend.title = element_text(size = 14), 
        legend.text = element_text(size = 12),
        legend.text.align = 0) +
  theme(plot.margin = unit(c(1,1,1,1), "cm"))
fig2A


## Fig. 2B. 
fig2B <- ggplot(data=data_carba_long, 
               aes(x = Year, y = Count, fill = Carbapenemase.f)) + 
  geom_bar(stat = "identity") + 
  ggtitle("B") +
  theme(plot.title = element_text(size = 16, family = "Times")) +
  scale_fill_futurama(name = "Carbapenemase",
                      breaks = c("OXA48", "NDM", "KPC", "NDM_OXA48_like", "VIM", "IMI_NMC_A", "NDM_KPC", "GES", "NDM_IMP"),
                      labels = c("OXA-48", "NDM", "KPC", "NDM + OXA-48-like", "VIM",  "IMI/ NMC-A", "NDM + KPC", "GES", "NDM + IMP")) + 
  theme_tufte() + 
 # ggtitle("Distribution of carbapenemase variants in Norway 2015-2021") + 
  xlab("Year") + 
  scale_y_continuous(name = "No. of isolates", 
                     limits = c(0, 90), breaks = seq(0, 90, 10)) +  
  theme(axis.text.y = element_text(size=12, 
                                   family="Times"), 
        axis.text.x = element_text(size=12, 
                                   family="Times"), 
        axis.title.y = element_text(size=14, 
                                    family="Times"), 
        axis.title.x  = element_text(size=14, 
                                     family="Times"), 
        plot.title = element_text(size=18, 
                                  family="Times"),  
        axis.line = element_line(colour = "black")) + 
  theme(legend.position = "right", 
        legend.title = element_text(size = 14), 
        legend.text = element_text(size = 12)) +
  theme(plot.margin = unit(c(1,1,1,1), "cm"))
fig2B


## Fig. 3. 
fig3 <- ggplot(data=data_mero_long, 
               aes(x = MIC, y = Count, fill = Carbapenemase.f)) + 
  geom_bar(stat = "identity") + 
  scale_fill_futurama(name = "Carbapenemase",
                      breaks = c("OXA48_group", "NDM", "KPC", "NDM_OXA48_group", "VIM", "IMI",  "NDM_KPC", "GES", "NMC", "NDM_IMP"),
                      labels = c("OXA-48-like", "NDM", "KPC", "NDM + OXA-48-like", "VIM", "IMI", "NDM + KPC", "GES", "NMC", "NDM + IMP")) + 
  theme_tufte() + 
#  ggtitle("Meropenem MICs related to different carbapenemases") + 
  scale_x_discrete(name = "MIC (mg/L)", 
                   limits = c("0.06", "0.125", "0.25", "0.5", "1", "2", "4", "8", "16", ">16")) +
  scale_y_continuous(name = "No. of isolates", 
                     limits = c(0,80), breaks = seq(0, 80, 10)) +  
  theme(axis.text.y = element_text(size=12, 
                                   family="Times"), 
        axis.text.x = element_text(size=12, 
                                   family="Times"),  
        axis.title.y = element_text(size=14, 
                                    family="Times"), 
        axis.title.x  = element_text(size=14, 
                                     family="Times"), 
        plot.title = element_text(size=18, 
                                  family="Times"),  
        axis.line = element_line(colour = "black")) + 
  theme(legend.position = "right", 
        legend.title = element_text(size = 14), 
        legend.text = element_text(size = 12)) +
  theme(plot.margin = unit(c(1,1,1,1), "cm"))
fig3


# Fig. 4A. 
## Collect nodes for largest STs (n ≥ 5)
### ST38
MRCA(as_tibble(tree_mid_e), 'KresCPE0060', 'KresCPE0120')
####325

### ST167
MRCA(as_tibble(tree_mid_e),"KresCPE0191","KresCPE0332")
####217

### ST410
MRCA(as_tibble(tree_mid_e),"KresCPE0158","KresCPE0364")
####288

### ST405
MRCA(as_tibble(tree_mid_e),"KresCPE0174","KresCPE0083")
####313

### ST648
MRCA(as_tibble(tree_mid_e),"KresCPE0270","KresCPE0082")
####377

### ST156
MRCA(as_tibble(tree_mid_e),"KresCPE0181","KresCPE0056")
####272

### ST69
MRCA(as_tibble(tree_mid_e),"KresCPE0245","KresCPE0382")
####370

### ST131
MRCA(as_tibble(tree_mid_e),"KresCPE0373","KresCPE0152")
####198

### ST940
MRCA(as_tibble(tree_mid_e),"KresCPE0201","KresCPE0283")
####261

### ST361
MRCA(as_tibble(tree_mid_e),"KresCPE0142","KresCPE0256")
####250

### ST46
MRCA(as_tibble(tree_mid_e),"KresCPE0212","KresCPE0225")
####254

## Highlight && label major STs 
hilight_e <- ggtree(tree_mid_e, layout = 'circular') +
  geom_hilight(node=300, fill="blue", alpha=0.5) +
  geom_hilight(node=203, fill="blue", alpha=0.5) +
  geom_hilight(node=277, fill="blue", alpha=0.5) +
  geom_hilight(node=345, fill="blue", alpha=0.5) +
  geom_hilight(node=377, fill="blue", alpha=0.5) +
  geom_hilight(node=250, fill="blue", alpha=0.5) +
  geom_hilight(node=358, fill="blue", alpha=0.5) +
  geom_hilight(node=369, fill="blue", alpha=0.5) +
  geom_hilight(node=270, fill="blue", alpha=0.5) +
  geom_hilight(node=237, fill="blue", alpha=0.5) +
  geom_hilight(node=241, fill="blue", alpha=0.5) +
  geom_cladelabel(node=300, label="ST38",
                  color='black', fontsize=3.5,  offset.text=0.009, family="Times") +
  geom_cladelabel(node=203, label="ST167",  
                  color='black', fontsize=3.5,  offset.text=0.009, family="Times") +
  geom_cladelabel(node=277, label="ST410", 
                  color='black', fontsize=3.5,  offset.text=0.002, family="Times") +
  geom_cladelabel(node=345, label="ST405", 
                  color='black', fontsize=3.5,  offset.text=0.002, family="Times") +
  geom_cladelabel(node=377, label="ST648", 
                  color='black', fontsize=3.5,  offset.text=0.003, family="Times") +
  geom_cladelabel(node=250, label="ST156", 
                  color='black', fontsize=3.5,  offset.text=0.001, family="Times") +
  geom_cladelabel(node=358, label="ST69",
                  color='black', fontsize=3.5,  offset.text=0.002, family="Times") +
  geom_cladelabel(node=369, label="ST131", 
                  color='black', fontsize=3.5,  offset.text=0.0005, family="Times") +
  geom_cladelabel(node=270, label="ST940", 
                  color='black', fontsize=3.5,  offset.text=0.002, family="Times") +
  geom_cladelabel(node=237, label="ST361", 
                  color='black', fontsize=3.5,  offset.text=0.014, family="Times") +
  geom_cladelabel(node=241, label="ST46", 
                  color='black', fontsize=3.5,  offset.text=0.014, family='Times')

## Add heatmap with CPE classes
fig4A <-  gheatmap(hilight_e, df_CPE_e,                               
                      width = 0.1, colnames = FALSE, offset = 0.015) +
  scale_fill_manual(name = "Carbapenem \nresistance",                       
                    values = c("plum3", "navy", "darkturquoise", "pink", "firebrick3"),
                    breaks = c("blaKPC-like", "blaNDM-like", "blaOXA-48-like", "blaVIM-like", "NDM- and OXA-48-like"),
                    labels = c(expression(italic(bla)[KPC]), 
                               expression(italic(bla)[NDM]), 
                               expression(italic(bla)[OXA-48-like]), 
                               expression(italic(bla)[VIM]), 
                               expression(italic(bla)[NDM] ~ and ~ italic(bla)[OXA-48-like]), 
                               expression(italic(bla)[NDM] ~ and ~ italic(bla)[KPC]))) + 
  ggtitle("A") +
  theme(plot.title = element_text(vjust = -10, hjust = 0.1, size = 16, family = "Times")) +
  theme(legend.position = "none")
  #+ theme(legend.position = "right",
        #legend.title = element_text(size = 14),
        #legend.text = element_text(size = 12), 
        #legend.text.align = 0,
        #legend.box = "horizontal", 
        #legend.margin = margin()) +
  #theme(text = element_text(family = 'Times')) +
  #theme(plot.margin = unit(c(1,1,1,1), "cm"))
fig4A


#Fig. 4B. 
## Collect nodes for largest STs (n ≥ 5)
### ST147
MRCA(as_tibble(tree_mid_k), "KresCPE0189","KresCPE0215")
####222

### ST392
MRCA(as_tibble(tree_mid_k),"KresCPE0322","KresCPE0126")
####243

### ST101
MRCA(as_tibble(tree_mid_k),"KresCPE0385","KresCPE0237")
####176

### ST231
MRCA(as_tibble(tree_mid_k),"KresCPE0090","KresCPE0085")
####184

### ST22
MRCA(as_tibble(tree_mid_k),"KresCPE0355","KresCPE0336")
####277

### ST16
MRCA(as_tibble(tree_mid_k),"KresCPE0008","KresCPE0077")
####285

### ST15
MRCA(as_tibble(tree_mid_k),"KresCPE0108","KresCPE0054")
####160

### ST11
MRCA(as_tibble(tree_mid_k),"KresCPE0255","KresCPE0023")
####217

### ST14
MRCA(as_tibble(tree_mid_k),"KresCPE0002","KresCPE0139")
####168

## Highlight && label major STs (n ≥ 5) 
hilight_k <- ggtree(tree_mid_k, layout = 'circular') +
  geom_hilight(node=222, fill="blue", alpha=0.5) +
  geom_hilight(node=243, fill="blue", alpha=0.5) +
  geom_hilight(node=176, fill="blue", alpha=0.5) +
  geom_hilight(node=184, fill="blue", alpha=0.5) +
  geom_hilight(node=277, fill="blue", alpha=0.5) +
  geom_hilight(node=285, fill="blue", alpha=0.5) +
  geom_hilight(node=160, fill="blue", alpha=0.5) +
  geom_hilight(node=217, fill="blue", alpha=0.5) +
  geom_hilight(node=168, fill="blue", alpha=0.5) +
  geom_cladelabel(node=222, label="ST147",
                  color='black', fontsize=3.5,  offset.text=0.0005, family="Times") +
  geom_cladelabel(node=243, label="ST392",  
                  color='black', fontsize=3.5,  offset.text=0.001, family="Times") +
  geom_cladelabel(node=176, label="ST101", 
                  color='black', fontsize=3.5,  offset.text=0.0005, family="Times") +
  geom_cladelabel(node=184, label="ST231", 
                  color='black', fontsize=3.5,  offset.text=0.0005, family="Times") +
  geom_cladelabel(node=277, label="ST22", 
                  color='black', fontsize=3.5,  offset.text=0.002, family="Times") +
  geom_cladelabel(node=285, label="ST16", 
                  color='black', fontsize=3.5,  offset.text=0.002, family="Times") +
  geom_cladelabel(node=160, label="ST15",
                  color='black', fontsize=3.5,  offset.text=0.001, family="Times") +
  geom_cladelabel(node=217, label="ST11", 
                  color='black', fontsize=3.5,  offset.text=0.002, family="Times") +
  geom_cladelabel(node=168, label="ST14", 
                  color='black', fontsize=3.5,  offset.text=0.0015, family="Times")

## Add heatmap with CPE classes
fig4B <-  gheatmap(hilight_k, df_CPE_k,                               
                      width = 0.1, colnames = FALSE, offset = 0.003) +                               
  scale_fill_manual(name = "Carbapenem \nresistance",                       
                    values = c("plum3", "navy", "darkturquoise", "pink","firebrick3", "salmon"),
                    breaks = c("blaKPC-like", "blaNDM-like", "blaOXA-48-like", "blaVIM-like", "NDM- and OXA-48-like", "NDM- and KPC-like"),
                    labels = c(expression(italic(bla)[KPC]), 
                               expression(italic(bla)[NDM]), 
                               expression(italic(bla)[OXA-48-like]), 
                               expression(italic(bla)[VIM]), 
                               expression(italic(bla)[NDM] ~ and ~ italic(bla)[OXA-48-like]), 
                               expression(italic(bla)[NDM] ~ and ~ italic(bla)[KPC]))) + 
  ggtitle("B") +
  theme(plot.title = element_text(vjust = -10, hjust = 0.1, size = 16, family = "Times")) +
  theme(legend.position = "none") +
  #theme(legend.position = "right",
        #legend.title = element_text(size = 14),
        #legend.text = element_text(size = 12), 
        #legend.text.align = 0,
        #legend.box = "horizontal", legend.margin = margin())+
  theme(text = element_text(family = 'Times'))
  #+ theme(plot.margin = unit(c(1,1,1,1), "cm"))
fig4B

## Create figure for legend
fig4B_for_leg <-  gheatmap(hilight_k, df_CPE_k,                               
                   width = 0.1, colnames = FALSE, offset = 0.002) +                               
  scale_fill_manual(name = "Carbapenem \nresistance",                       
                    values = c("plum3", "navy", "darkturquoise", "pink","firebrick3", "salmon"),
                    breaks = c("blaKPC-like", "blaNDM-like", "blaOXA-48-like", "blaVIM-like", "NDM- and OXA-48-like", "NDM- and KPC-like"),
                    labels = c(expression(italic(bla)[KPC]), 
                               expression(italic(bla)[NDM]), 
                               expression(italic(bla)[OXA-48-like]), 
                               expression(italic(bla)[VIM]), 
                               expression(italic(bla)[NDM] ~ and ~ italic(bla)[OXA-48-like]), 
                               expression(italic(bla)[NDM] ~ and ~ italic(bla)[KPC]))) + 
  ggtitle("B") +
  theme(plot.title = element_text(vjust = -10, hjust = 0.1, size = 16)) +
  theme(legend.position = "right",
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 12), 
        legend.text.align = 0,
        legend.box = "horizontal", legend.margin = margin())+
  theme(text = element_text(family = 'Times'))
#+ theme(plot.margin = unit(c(1,1,1,1), "cm"))

## Separate fig4 legend
legend <- get_legend(fig4B_for_leg)
fig4_legend <- as.ggplot(legend) +
  theme(plot.margin = unit(c(1,1,1,1), "cm"))


# MULTIPANEL FIGURES
## Fig. 1AE.
fig1_AE <- grid.arrange(fig1A, fig1B, fig1C, fig1D, fig1E, ncol = 3,
                        layout_matrix = cbind(c(1,4), c(2,4), c(3,5)))
fig1_AE

## Fig. 2AB.
fig2_AB <- grid.arrange(fig2A, fig2B, ncol = 2)
fig2_AB

## Fig. 4AB.
fig4_AB <- grid.arrange(fig4A, fig4B, fig4_legend,
                        layout_matrix = matrix(c(1,1,2,2,3), ncol = 5))
fig4_AB


# OUTPUT
# Save figures as svg
## Fig. 1AD.
ggsave(plot = fig1_AE, file = "figures/Fig1_AE.svg", device = svg, width = 15, height = 10, bg = "white")

## Fig. 2AB.
ggsave(plot = fig2_AB, file = "figures/Fig2_AB.svg", device = svg, width = 14, height = 7, bg = "white")

## Fig. 3.
ggsave(plot = fig3, file = "figures/Fig3.svg", device = svg, width = 8, height = 8, bg = "white")

## Fig. 4AB.
ggsave(plot = fig4_AB, file = "figures/Fig4_AB.svg", device = svg, width = 14, height = 7, bg = "white")
