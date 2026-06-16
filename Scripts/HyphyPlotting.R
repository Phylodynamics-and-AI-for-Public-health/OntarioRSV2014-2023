#Copyright (C) 2025 – 2026 George S. Long

#This program is free software: you can redistribute it and/or modify
#it under the terms of the GNU General Public License as published by
#the Free Software Foundation, either version 3 of the License, or
#(at your option) any later version.

#This program is distributed in the hope that it will be useful,
#but WITHOUT ANY WARRANTY; without even the implied warranty of
#MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#GNU General Public License for more details.

#You should have received a copy of the GNU General Public License
#along with this program.  If not, see <https://www.gnu.org/licenses/>.

#Questions or concerns can be directed to: George.Long@oahpp.ca


library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(ggpubr)
library(rjson)
library(scales)
library(latex2exp)
library(svglite)
library(grid)

# Functions and colours
#setwd("../")
colour <- c("#3193CC", "#F0454B","#39B54A", "#B975B7", "#F15A22", "#CBA52E")

legendColours <- legendGrob(c("FEL", "FUBAR", "MEME"), hgap = unit(0.5, "lines"), vgap = unit(0.5, "lines"), pch = 19, gp = gpar(col = colour[c(1,2,4)], pch = 19, cex = 2/3), nrow = 1)
legendShape <- legendGrob(c("Negative", "Positive"), hgap = unit(0.5, "lines"), vgap = unit(0.5, "lines"), pch = c(1,19), gp = gpar(col = "black", cex = 2/3), nrow = 1)

FELParsing <- function(hyphyFile, subgroup){
	# Extracting the MLE results
	jsonFile <- fromJSON(file = hyphyFile)
	felData <- list2DF(jsonFile$MLE$content$`0`) |> t() |> as_tibble() # Getting the data
	headers <- jsonFile$MLE$headers |> unlist() # getting the headers
	headers <- headers[as.logical(1:length(headers) %% 2)]
	headers <- gsub(pattern = "=| |-|/", "", headers)
	
	colnames(felData) <- headers
	
	# Getting ready to plot the data
	felData$Codon <- 1:nrow(felData)
	felData$Subgroup <- subgroup 
	
	dNdSPlot <- felData |> filter(alpha > 0, LRT > 0) |> ggplot(aes(x = Codon, y = beta/alpha)) +
		geom_point() +
		#geom_pointrange(fatten = 2) +
		#geom_hline(yintercept = 1, lty = 2, colour = "black") +
		scale_x_continuous(breaks = extended_breaks(n = 10), limits = c(0, max(felData$Codon))) +
		theme_classic() +
		ylab("dN/dS")
	
	# We also want to pull out all the sites that are being affected by selection:
	felData$adjustedPval <- p.adjust(felData$pvalue, "fdr")
	#selectedSites <- felData #|> mutate(adjustedPval = p.adjust(pvalue, "bonferroni"))# |> filter(pvalue < 0.05)
	
	# Let's simplify the analyses down below 
	analyzed <- felData |> 
		filter(LRT > 0) |> mutate(Selection = ifelse(alpha > beta, "Negative", "Positive")) |>
		mutate(Significance = ifelse(pvalue < 0.05, "Significant", "Insignificant"),
		       adjustedSignificance = ifelse(adjustedPval < 0.05, "Significant", "Insignificant"),
		       adjustedSignificance = factor(adjustedSignificance, levels = c("Insignificant","Significant")),
		       Significance = factor(Significance, levels = c("Insignificant","Significant")),
		       Model= "FEL")  |>
		select(Subgroup, Codon, pvalue, Significance, adjustedPval, adjustedSignificance, Selection, Model)

	return(list("Plot" = dNdSPlot, "Selected" = felData, "Analyzed" = analyzed))
}
MEMEParsing <- function(hyphyFile, subgroup){
	# Extracting the MLE results
	jsonFile <- fromJSON(file = hyphyFile)
	memeData <- list2DF(jsonFile$MLE$content$`0`) |> t() |> as_tibble() # Getting the data
	headers <- jsonFile$MLE$headers |> unlist() # getting the headers
	headers <- headers[as.logical(1:length(headers) %% 2)]
	headers <- gsub(pattern = "=| |-|/|\\&|(<|</)sup>|;", "", headers)
	
	colnames(memeData) <- headers
	
	# Getting ready to plot the data
	memeData$Codon <- 1:nrow(memeData)
	memeData$Subgroup <- subgroup 
	
	memePlot <- memeData |>	filter(LRT > 0) |>
		ggplot(aes(x = Codon, y = -log10(pvalue), yend = -log10(pvalue), xend = Codon, colour = ifelse(pvalue < 0.05,"Sig", "Insig"))) +
		geom_hline(yintercept = -log10(0.05), lty = 2, colour = "black") +
		geom_point() +
		geom_segment(aes(y = 0)) +
		scale_colour_manual(values = c("Sig" = "#F0454B", "Insig" = "black"), "Significance") +
		scale_x_continuous(breaks = extended_breaks(n = 10), limits = c(0, max(memeData$Codon))) +
		theme_classic() +
		ylab(TeX("$-\\log_{10}(p)$"))

	# We also want to pull out all the sites that are being affected by selection:
	memeData$adjustedPval <- p.adjust(memeData$pvalue, "fdr")
	#selectedSites <- memeData #|> mutate(adjustedPval = p.adjust(pvalue, "bonferroni"))# |> filter(pvalue < 0.05)
	
	# Let's simplify the analyses down below 
	analyzed <- memeData |> 
		filter(LRT > 0) |> 
		mutate(Significance = ifelse(pvalue < 0.05, "Significant", "Insignificant"),
		       adjustedSignificance = ifelse(adjustedPval < 0.05, "Significant", "Insignificant"),
		       adjustedSignificance = factor(adjustedSignificance, levels = c("Insignificant","Significant")),
		       Significance = factor(Significance, levels = c("Insignificant","Significant")),
		       Selection = "Positive",Model= "MEME")  |>
		select(Subgroup, Codon, pvalue, Significance, adjustedPval, adjustedSignificance, Selection, Model)

	return(list("Plot" = memePlot, "Selected" = memeData, "Analyzed" = analyzed))
}
FUBARParsing <- function(hyphyFile, subgroup){
	# Extracting the MLE results
	jsonFile <- fromJSON(file = hyphyFile)
	fubarData <- list2DF(jsonFile$MLE$content$`0`) |> t() |> as_tibble() # Getting the data
	headers <- jsonFile$MLE$headers |> unlist() # getting the headers
	headers <- headers[as.logical(1:length(headers) %% 2)]
	headers <- gsub(pattern = "=| |-|/|\\&|(<|</)sup>|;", "", headers)
	
	fubarData <- fubarData[,1:length(headers)]
	colnames(fubarData) <- headers
	colnames(fubarData)[4:6] <- c("ProbNegative", "ProbPositive", "BFPositive")
	
	# Getting ready to plot the data
	fubarData$Codon <- 1:nrow(fubarData)
	fubarData$Subgroup <- subgroup 
	
	fubarPlot <- fubarData |> select(Codon, ProbPositive, ProbNegative) |> pivot_longer(-Codon, values_to = "PosteriorProbability", names_to = "Selection") |>
		mutate(Selection = gsub("Prob", "", Selection), Significance = ifelse(PosteriorProbability >= 0.9,"Significant", ifelse(PosteriorProbability >= 0.75, "Trending", "Insignificant")), Significance = factor(Significance, levels = c("Insignificant", "Trending", "Significant"))) |>
		group_by(Codon) |> #filter(PosteriorProbability == max(PosteriorProbability)) |>
		ggplot(aes(x = Codon, y = PosteriorProbability, yend = PosteriorProbability, xend = Codon, shape = Selection, label = ifelse(Significance %in% c("Significant","Trending"),Codon, NA) , 
			   colour = Significance)) +
		geom_hline(yintercept = c(0.9,0.75), lty = 2, colour = "black") +
		geom_point() +
		geom_text_repel(show.legend = F) +
		#geom_segment(aes(y = 0)) +
		scale_colour_manual(values = c("Significant" = "#F0454B", "Trending" = "black", "Insignificant" = "grey70"), "Significance") +
		scale_shape_manual(values = c("Positive" = 19 , "Negative" = 1)) +
		scale_x_continuous(breaks = extended_breaks(n = 10), limits = c(0, max(fubarData$Codon))) +
		scale_y_continuous(limits = c(0,1)) +
		theme_classic() +
		ylab(TeX("Posterior")) 
		#guides(colour = guide_none())


	# We also want to pull out all the sites that are being affected by selection:
	selectedSites <- fubarData# |> mutate(adjustedProbPostive = p.adjust(ProbPositive, "bonferroni"), adjustedProbNegative = p.adjust(ProbNegative, "bonferroni"))# |> filter(ProbPositive >= 0.9 | ProbNegative >= 0.9)
	
	# Let's simplify the analyses down below 
	analyzed <- fubarData |>
	select(Subgroup, Codon, ProbPositive, ProbNegative) |>
	pivot_longer(-c(Subgroup,Codon), values_to = "PosteriorProbability", names_to = "Selection") |>
	mutate(Selection = gsub("Prob", "", Selection), 
	       Significance = ifelse(PosteriorProbability >= 0.9,"Significant", "Insignificant"),
		       adjustedSignificance = ifelse(PosteriorProbability >= 0.9, "Significant", "Insignificant"),
		       adjustedSignificance = factor(adjustedSignificance, levels = c("Insignificant","Significant")),
	       Significance = factor(Significance, levels = c("Insignificant", "Significant"))) |>
	group_by(Subgroup,Codon) |> filter(PosteriorProbability == max(PosteriorProbability)) |>
	mutate(PosteriorProbability = 1-PosteriorProbability, Model = "FUBAR") |>
	rename(pvalue = PosteriorProbability) |>
	mutate(adjustedPval = pvalue) # This is being for plotting. Since these aren't pvalues but posterior probabilities, shouldn't need adjusting
	 


	return(list("Plot" = fubarPlot, "Sites" = fubarData, "Analyzed" = analyzed))
}

# Getting the F/G structures sorted

fStructure <- read.delim("../Data/FproteinSites.tab") |> tibble() |>
	mutate(Site = gsub(Site, pattern = " site| Site|Site | site", replacement = ""))

fStructure$Site <- factor(fStructure$Site, levels = unique(fStructure$Site))

fStructure <- fStructure |> arrange(Start) |> mutate(depth = c(rep(0.1,4), 0.15, rep(0.1,4), 0.15, 0.1, 0.15, rep(0.1,8), 0.15, 0.1))
fStructureColours <- c('Signal peptide' = '#7f7f7f',
			    'Ø' = '#1f77b4',
			    'I' = '#e377c2',
			    'II' = '#2ca02c',
			    'III' = '#ff7f0e',
			    'IV' = '#d62728',
			    'V' = '#17becf',
			    'p27' = '#bcbd22',
			    'Clesrovimab' = '#B975B7',
			    'Nirsevimab' = '#aec7e8',
			    'Palivizumab' = "#74bd67",
			    'Transmembrane domain' = '#8c564b')

gStructure <- read.delim("../Data/GproteinSites.tab") |> tibble() |>
	mutate(Site = gsub(Site, pattern = "Site | site", replacement = ""))

gStructure$Site <- factor(gStructure$Site, levels = unique(gStructure$Site))

gStructure <- gStructure |> arrange(Start) |> mutate(depth = c(rep(0.1,4), rep(0.15,3), 0.1))
gStructureColours <- c('CT' = '#7f7f7f',
			    'TM' = '#1f77b4',
			    'Mucin' = '#e377c2',
			    'CCD' = '#2ca02c',
			    'Conserved' = '#ff7f0e',
			    'CX3C' = '#d62728',
			    'HBD' = '#17becf')

# Loading in the data
files <- list.files("../HyphyData/", recursive = T, pattern = "*fel*", full.names = T, ignore.case = T)
analysisNames <- c("RSV-A_F", "RSV-A_G", "RSV-B_F", "RSV-B_G")
subgroupOrdering <- c("RSV-A", "RSV-A", "RSV-B", "RSV-B")

FelResults <- mapply(FELParsing, hyphyFile = files, subgroup = subgroupOrdering, SIMPLIFY = F, USE.NAMES = F)
names(FelResults) <- analysisNames

# Looking at MEME
files <- list.files("../HyphyData/", recursive = T, pattern = "*meme*", full.names = T, ignore.case = T)

MEMEResults <- mapply(MEMEParsing, hyphyFile = files, subgroup = subgroupOrdering, SIMPLIFY = F, USE.NAMES = F)
names(MEMEResults) <- analysisNames

# Looking at FUBAR
files <- list.files("../HyphyData/", recursive = T, pattern = "*fubar.json", full.names = T, ignore.case = T)

FUBARResults <- mapply(FUBARParsing, hyphyFile = files, subgroup = subgroupOrdering, SIMPLIFY = F, USE.NAMES = F)
names(FUBARResults) <- analysisNames

# Now, let's pull out all of the results for the RSV-A F gene
#FelResults[[1]]$Selected |> filter(pvalue < 0.05)
#MEMEResults[[1]]$Selected |> filter(pvalue < 0.05)
#FUBARResults[[1]]$Selected |> filter(ProbNegative >= 0.9 | ProbPositive >= 0.9)
#
#FelResults[[2]]$Selected |> filter(pvalue < 0.05) |> filter(beta > alpha)
#MEMEResults[[2]]$Selected |> filter(pvalue < 0.05)
#FUBARResults[[2]]$Selected |> filter(ProbNegative >= 0.9 | ProbPositive >= 0.9)
#
#FelResults[[3]]$Selected |> filter(pvalue < 0.05) |> filter(beta > alpha)
#MEMEResults[[3]]$Selected |> filter(pvalue < 0.05)
#FUBARResults[[3]]$Selected |> filter(ProbNegative >= 0.9 | ProbPositive >= 0.9)
#
#FelResults[[4]]$Selected |> filter(pvalue < 0.05) |> filter(beta > alpha)
#MEMEResults[[4]]$Selected |> filter(pvalue < 0.05)
#FUBARResults[[4]]$Selected |> filter(ProbNegative >= 0.9 | ProbPositive >= 0.9)


# Let's try plotting it by RSV subgroup
RSVAFGene_data <- FelResults[[1]]$Analyzed |> bind_rows(MEMEResults[[1]]$Analyzed) |> bind_rows(FUBARResults[[1]]$Analyzed)
RSVAGGene_data <- FelResults[[2]]$Analyzed |> bind_rows(MEMEResults[[2]]$Analyzed) |> bind_rows(FUBARResults[[2]]$Analyzed)
RSVBFGene_data <- FelResults[[3]]$Analyzed |> bind_rows(MEMEResults[[3]]$Analyzed) |> bind_rows(FUBARResults[[3]]$Analyzed)
RSVBGGene_data <- FelResults[[4]]$Analyzed |> bind_rows(MEMEResults[[4]]$Analyzed) |> bind_rows(FUBARResults[[4]]$Analyzed)

RSVAFGene <- RSVAFGene_data |> filter(adjustedSignificance == "Significant") |>
	ggplot(aes(x = Codon,y = adjustedPval, colour= Model, shape = Selection, label = ifelse(adjustedSignificance %in% c("Significant"),Codon, NA), alpha = Selection)) +
		theme_classic() +
		geom_rect(data = fStructure, inherit.aes = F, aes(xmin = Start, xmax = End, ymin = depth + 0.05, ymax = depth, fill = Site)) +
  		scale_fill_manual(values = fStructureColours, "Site") +
		geom_hline(yintercept = 0.05, lty = 2) +
		geom_hline(yintercept = 0.1, lty = 2, colour = colour[2]) +
		geom_point(show.legend = F) +
		scale_y_continuous(transform = c("log10", "reverse"), guide = "axis_logticks", breaks = log_breaks(n = 5, base = 10), labels = label_comma()) +
		scale_colour_manual(values = c("FEL" = colour[1], "FUBAR" = colour[2], "MEME" = colour[4]), drop = F) +
		scale_shape_manual(values = c("Positive" = 19, "Negative" = 1), drop = F) +
		scale_alpha_manual(values = c("Positive" = 1, "Negative" = 0.5)) +
		guides(custom = guide_custom(legendColours, title =  "Model"), custom = guide_custom(legendShape, title = "Selection")) +
		ylab(TeX("FDR(p Value)")) +
		theme(legend.position = "bottom", legend.title.position = "top")

RSVBFGene <- RSVBFGene_data |> filter(adjustedSignificance == "Significant") |>
	ggplot(aes(x = Codon,y = adjustedPval, colour= Model, shape = Selection,
		   label = ifelse(adjustedSignificance == "Significant" & Selection == "Positive",Codon, NA), alpha = Selection)) +
		theme_classic() +
		geom_rect(data = fStructure, inherit.aes = F, aes(xmin = Start, xmax = End, ymin = depth + 0.05, ymax = depth, fill = Site)) +
  		scale_fill_manual(values = fStructureColours, "Site") +
		geom_hline(yintercept = 0.05, lty = 2) +
		geom_hline(yintercept = 0.1, lty = 2, colour = colour[2]) +
		geom_point(show.legend = F) +
		geom_text_repel(show.legend = F) +
		scale_y_continuous(transform = c("log10", "reverse"), guide = "axis_logticks", breaks = log_breaks(n = 5, base = 10), labels = label_comma()) +
		scale_colour_manual(values = c("FEL" = colour[1], "FUBAR" = colour[2], "MEME" = colour[4])) +
		scale_shape_manual(values = c("Positive" = 19, "Negative" = 1)) +
		scale_alpha_manual(values = c("Positive" = 1, "Negative" = 0.5)) +
		guides(custom = guide_custom(legendColours, title =  "Model"), custom = guide_custom(legendShape, title = "Selection")) +
		ylab(TeX("FDR(p Value)")) +
		theme(legend.position = "bottom", legend.title.position = "top")

ggarrange(RSVAFGene + scale_y_continuous(transform = c("log10", "reverse"), guide = "axis_logticks", breaks = log_breaks(n = 5, base = 10),
					 labels = label_comma(), limits = c(0.2,min(FUBARResultsRSVBF$pvalue))),
	  RSVBFGene + xlim(c(0,max(FUBARResultsRSVAF$Codon))), common.legend = T, legend = "bottom", align = "hv", labels = "auto", ncol = 2)
ggsave("../Figures/FGeneHyphy_FDR.svg", width = 9, height = 6)

# Now to do the same thing with the G Gene

RSVAGGene <- RSVAGGene_data |> filter(adjustedSignificance == "Significant") |>
	ggplot(aes(x = Codon,y = pvalue, colour= Model, shape = Selection,
		   label = ifelse(adjustedSignificance == "Significant" & Selection == "Positive",Codon, NA), alpha = Selection)) +
		theme_classic() +
		geom_rect(data = gStructure, inherit.aes = F, aes(xmin = Start, xmax = End, ymin = depth + 0.05, ymax = depth, fill = Site)) +
  		scale_fill_manual(values = gStructureColours, "Site") +
		geom_hline(yintercept = 0.05, lty = 2) +
		geom_hline(yintercept = 0.1, lty = 2, colour = colour[2]) +
		geom_point(show.legend = F) +
		geom_text_repel(show.legend = F) +
		scale_y_continuous(transform = c("log10", "reverse"), guide = "axis_logticks", breaks = log_breaks(n = 5, base = 10), labels = label_comma()) +
		scale_colour_manual(values = c("FEL" = colour[1], "FUBAR" = colour[2], "MEME" = colour[4])) +
		scale_shape_manual(values = c("Positive" = 19, "Negative" = 1)) +
		scale_alpha_manual(values = c("Positive" = 1, "Negative" = 0.5)) +
		guides(custom = guide_custom(legendColours, title =  "Model"), custom = guide_custom(legendShape, title = "Selection")) +
		ylab(TeX("p Value")) +
		theme(legend.position = "bottom", legend.title.position = "top")

RSVBGGene <- RSVBGGene_data |> filter(adjustedSignificance == "Significant") |>
	ggplot(aes(x = Codon,y = pvalue, colour= Model, shape = Selection,
		   label = ifelse(adjustedSignificance == "Significant" & Selection == "Positive",Codon, NA), alpha = Selection)) +
		theme_classic() +
		geom_rect(data = gStructure, inherit.aes = F, aes(xmin = Start, xmax = End, ymin = depth + 0.05, ymax = depth, fill = Site)) +
  		scale_fill_manual(values = gStructureColours, "Site") +
		geom_hline(yintercept = 0.05, lty = 2) +
		geom_hline(yintercept = 0.1, lty = 2, colour = colour[2]) +
		geom_point(show.legend = F) +
		geom_text_repel(show.legend = F) +
		scale_y_continuous(transform = c("log10", "reverse"), guide = "axis_logticks", breaks = log_breaks(n = 5, base = 10), labels = label_comma()) +
		scale_colour_manual(values = c("FEL" = colour[1], "FUBAR" = colour[2], "MEME" = colour[4])) +
		scale_shape_manual(values = c("Positive" = 19, "Negative" = 1)) +
		scale_alpha_manual(values = c("Positive" = 1, "Negative" = 0.5)) +
		guides(custom = guide_custom(legendColours, title =  "Model"), custom = guide_custom(legendShape, title = "Selection")) +
		ylab(TeX("p Value")) +
		theme(legend.position = "bottom", legend.title.position = "top")

ggarrange(RSVAGGene, RSVBGGene + scale_y_continuous(transform = c("log10", "reverse"), guide = "axis_logticks", breaks = log_breaks(n = 5, base = 10),
					 labels = label_comma(), limits = c(0.2,min(FelResultsRSVAG$pvalue))),
	  common.legend = T, legend = "bottom", align = "hv", labels = "auto", ncol = 2)
ggsave("../Figures/GGeneHyphy_FDR.svg", width = 9, height = 6)


#Making the tables!
FELTable <- mapply(function(x,y){FelResults[[x]]$Selected |> mutate(Protein = y)}, seq_along(1:4), c("F","G","F","G"), SIMPLIFY = F) |>
	bind_rows()

FUBARTable <- mapply(function(x,y){FUBARResults[[x]]$Sites |> mutate(Protein = y)}, seq_along(1:4), c("F","G","F","G"), SIMPLIFY = F) |>
	bind_rows()

MEMETable <- mapply(function(x,y){MEMEResults[[x]]$Selected |> mutate(Protein = y)}, seq_along(1:4), c("F","G","F","G"), SIMPLIFY = F) |>
	bind_rows()

write.table(FELTable, "../Results/FELTable.tab", sep = "\t", row.names = F, quote = F)
write.table(FUBARTable, "../Results/FUBARTable.tab", sep = "\t", row.names = F, quote = F)
write.table(MEMETable, "../Results/MEMETable.tab", sep = "\t", row.names = F, quote = F)
