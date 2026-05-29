# Load required libraries
library(ggtree)
library(treeio)
library(ggplot2)
library(ggtree)
library(treeio)
library(tidytree)
library(dplyr)
library(ggplot2)
library(ggnewscale)
library(tibble)
library(ggpubr)
library(lubridate)
library(scales)
library(ape)
library(phytools)


### Lets get the colours sorted ####

## Going to do warm for RSVA, cool for RSVB

rsvaColourRamp <- c("#F03093","#F0454B","#F15A22","#FCAF17","#CBA52E") 
rsvbColourRamp <- c("#B975B7","#3193CC","#00B2E3","#49A7A2","#8DC63F") 

#### Looking at RSVA ####
# Let's load in the nexus tree now
rsva_wg_tree <- read.beast("../Beast/RSVA-BDMMPrime.nexus")

# Load metadata (CSV with columns: 'strain' and 'year')
rsva_metadata <- read.csv("../Data/rsva_metadata_mira.csv") |> mutate(year = as.numeric(year))

# Filter metadata to include only samples present in the tree
rsva_metadata_filtered <- rsva_metadata[rsva_metadata$label %in% rsva_wg_tree@phylo$tip.label, ]

# Getting the colours sorted out
rsvaColours <- colorRampPalette(rsvaColourRamp)(rsva_metadata_filtered |> pull(clade) |> unique() |> length())
names(rsvaColours) <- rsva_metadata_filtered |> pull(clade) |> unique() 

mrsd <- rsva_metadata_filtered |> tibble() |> mutate(date = as.Date(date)) |> filter(date == max(date)) |> pull(date) |> unique() |> as.Date()

rsvaWGSTree <- ggtree(rsva_wg_tree, right = T, mrsd = mrsd) %<+% rsva_metadata_filtered +
  theme_tree2() +
  geom_rootedge(0.5) +
  #geom_treescale(linesize = 1, offset = 2) +
  geom_tippoint(aes(color = factor(clade))) +  # Color tips by year
  #geom_nodelab(size = 2) +
  scale_colour_manual(values = rsvaColours, "Lineages") +  
  scale_x_continuous(breaks = breaks_pretty(5)) +
  guides(colour = guide_legend(nrow = 1, title.vjust = 0.5, title.hjust = 0.5)) +
  theme(legend.position = "bottom", legend.title.position = "top")

# We also want to get the distribution going

rsvaDistribution <- rsva_metadata_filtered |> filter(year > 2010) |> select(date, clade) |>
	mutate(Season = sapply(date, function(x){if_else(month(x) >= 9,
			       paste(year(x),year(x) + 1, sep = "/"),
			       paste(year(x) - 1,year(x), sep = "/")
	)})) |>
	mutate(Season = factor(Season, levels = c("2014/2015","2015/2016", "2016/2017", "2017/2018", "2018/2019","2019/2020",
						  "2020/2021", "2021/2022", "2022/2023"))) |>
	select(-date) |> group_by(Season, clade) |> count(name = "Genomes")  |>
	ggplot(aes(x = Season, y = Genomes, fill = clade)) +
	theme_classic() +
	geom_col() +
  	scale_fill_manual(values = rsvaColours, "Lineages")  +
	scale_x_discrete(drop = F) +
	scale_y_continuous(breaks = extended_breaks(5), limits = c(0,45)) +
	xlab("Year")

#### Looking at RSVB ####

# Reading in the RSVB data now
rsvb_wg_tree <- read.beast("../Beast/RSVB-BDMMPrime.nexus")
# Load phylogenetic tree 
rsvb_metadata <- read.csv("../Data/rsvb_metadata_mira.csv") |> mutate(year = as.numeric(year)) |>
	rename(label = strain)

# Filter metadata to include only samples present in the tree
rsvb_metadata_filtered <- rsvb_metadata[rsvb_metadata$label %in% rsvb_wg_tree@phylo$tip.label, ]

#plot clade tree
rsvbColours <- colorRampPalette(rsvbColourRamp)(rsvb_metadata_filtered |> pull(clade) |> unique() |> length())
names(rsvbColours) <- rsvb_metadata_filtered |> pull(clade) |> unique() 

mrsd <- rsvb_metadata_filtered |> tibble() |> mutate(date = as.Date(date)) |> filter(date == max(date)) |> pull(date) |> unique() |> as.Date()

rsvbWGSTree <- ggtree(rsvb_wg_tree, right = T, mrsd = mrsd) %<+% rsvb_metadata_filtered +
  theme_tree2() +
  geom_rootedge(0.5) +
  #geom_treescale(linesize = 1, offset = 2) +
  geom_tippoint(aes(color = factor(clade))) +  # Color tips by year
  #geom_nodelab(size = 2) +
  scale_colour_manual(values = rsvbColours, "Lineages") +  
  scale_x_continuous(breaks = breaks_pretty(5)) +
  guides(colour = guide_legend(nrow = 1, title.vjust = 0.5, title.hjust = 0.5)) +
  theme(legend.position = "bottom", legend.title.position = "top")

rsvbDistribution <- rsvb_metadata_filtered |> filter(year > 2010) |> select(date, clade) |>
	mutate(Season = sapply(date, function(x){if_else(month(x) >= 9,
			       paste(year(x),year(x) + 1, sep = "/"),
			       paste(year(x) - 1,year(x), sep = "/")
	)})) |>
	mutate(Season = factor(Season, levels = c("2014/2015","2015/2016", "2016/2017", "2017/2018", "2018/2019","2019/2020",
						  "2020/2021", "2021/2022", "2022/2023"))) |>
	select(-date) |> group_by(Season, clade) |> count(name = "Genomes")  |>
	ggplot(aes(x = Season, y = Genomes, fill = clade)) +
	theme_classic() +
	geom_col() +
  	scale_fill_manual(values = rsvbColours, "Lineages")  +
	scale_x_discrete(drop = F) +
	scale_y_continuous(breaks = extended_breaks(5), limits = c(0,45)) +
	theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)) +
	xlab("Season")

topPlot <- ggarrange(rsvaWGSTree, rsvaDistribution + theme(legend.position = "none", axis.text.x = element_blank(), axis.title.x = element_blank()),
	labels = "auto", align = "hv",common.legend =T, legend = "bottom")

botPlot <- ggarrange(rsvbWGSTree, rsvbDistribution + theme(legend.position = "none"),
	labels = c("c", "d"), align = "hv",common.legend =T, legend = "bottom")
ggarrange(topPlot, botPlot, ncol = 1, align = "hv")

ggsave("../Figures/Fig2.svg", width = 9, height = 6)

ggsave("../Figures/RSVATree.svg", rsvaWGSTree , width = 9, height = 6)
ggsave("../Figures/RSVBTree.svg", rsvbWGSTree , width = 9, height = 6)
