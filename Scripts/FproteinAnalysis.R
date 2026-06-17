library(tidyr)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(gtools)
library(ggnewscale)
library(lubridate)
library(ape)
library(phangorn)
library(car)

colourSubtypeLine <- c("RSV-B" = "#0369AC", "RSV-A" = "#D81A21")
colourSubtype <- c("RSV-B" = "#586BA4", "RSV-A" = "#F76C5E")

# First, we need to read the data
RSVdates <- read.delim("../rsva_dates.txt") |> bind_rows(read.delim("../rsvb_dates.txt")) |> tibble() |>
	rename(sample_id = name) |> mutate(date = as.Date(date), year = year(date))
#### Functions ####
read.aa <- function(file = file.choose(), bin = TRUE, filt = NULL){
	# from https://gist.github.com/shaunpwilkinson/2c4ded3c99a3fe8a08d01c8352bac012
	# Has been modified to create a dataframe if binary not requested.
	# Now also filters the positions for you if requested
  	x <- readLines(file)
  	namelines <- grepl("^>", x)
    	f <- cumsum(namelines)
    	res <- split(x, f)
   	resnames <- sapply(res, function(s) s[1])
      	resnames <- gsub("^>", "", resnames)
        resnames <- gsub("\\|.+", "", resnames) 
        res <- lapply(res, function(s) paste0(s[-1], collapse = ""))
	if(length(filt) > 1){
		res <- lapply(res, function(x) {
			resStrings <- strsplit(x,"") |> unlist()
			resStrings <- resStrings[filt] |> paste0(collapse = "")
			return(resStrings)})
	}
	names(res) <- resnames
	if(bin){
		res <- lapply(res, charToRaw)
		class(res) <- "AAbin"
		return(res)
	}

	res <- lapply(res, function(x) strsplit(x, "") |> unlist()) |> bind_rows() |> t() |> as.data.frame()

	# Finally, this is going to make the parsing easier
	colnames(res) <- 1:ncol(res)
	res$Genome <- gsub(":.*|(?<=Reference)_.*", "", rownames(res), perl = T)

	# Now to convert this into a dataframe
	return(res)
}

#### Let's load in the alignments ####
# Let's start with the RSV-A data
rsvaResults <- read.dna(file = "../BiancaAlignments/rsva_alignSamEdit.fasta" ,format = "fasta", as.character = T) |> as.data.frame()

rsvaResultsSimplified <- sapply(rsvaResults, function(x){
		y <- NULL
		for(i in 1:length(x)){
			y <- c(y,ifelse(x[i] == x[1], ".",x[i]))
		}
			return(y)
		}) |> as.data.frame()
rsvaResultsSimplified$Genome <- rownames(rsvaResults)

# Let's now filter out samples with > 10% Ns or gaps
rsvaFilter <- rsvaResultsSimplified |> pivot_longer(-Genome) |> filter(value %in% c("n","N","-")) |> group_by(Genome) |> count(value, name = "Gaps") |> 
	filter(Gaps >= 10) |> pull(Genome)

rsvaResultsSimplified <- rsvaResultsSimplified |> filter(!(Genome %in% c(rsvaResultsSimplified$Genome[1], rsvaFilter)))

# We now want to load in the AA alignment using the same method and filter. Should be easier this time around!
rsvaResultsAA <- read.aa(file = "../BiancaAlignments/rsva_alignSamEdit.faa", bin = F)
wtAARSVA <- rsvaResultsAA[1,]

rsvaResultsSimplifiedAA <- sapply(rsvaResultsAA[,1:(ncol(rsvaResultsAA) - 1)], function(x){
		y <- NULL
		for(i in 1:length(x)){
			y <- c(y,ifelse(x[i] == x[1], ".",x[i]))
		}
			return(y)
		}) |> as.data.frame()
rsvaResultsSimplifiedAA$Genome <- rsvaResultsAA$Genome
rsvaResultsSimplifiedAA <- rsvaResultsSimplifiedAA |> filter(!(Genome %in% c(rsvaResultsSimplifiedAA$Genome[1], rsvaFilter)))
#colnames(rsvaResultsSimplifiedAA) <- gsub(".*:","", rsvaResultsSimplifiedAA)

# Now let's do the same thing for rsvb

rsvbResults <- read.dna(file = "../BiancaAlignments/rsvb_alignSamEdit.fasta" ,format = "fasta", as.character = T) |> as.data.frame()

rsvbResultsSimplified <- sapply(rsvbResults, function(x){
		y <- NULL
		for(i in 1:length(x)){
			y <- c(y,ifelse(x[i] == x[1], ".",x[i]))
		}
			return(y)
		}) |> as.data.frame()
rsvbResultsSimplified$Genome <- rownames(rsvbResults)

# Let's now filter out samples with > 10% Ns or gaps
rsvbFilter <- rsvbResultsSimplified |> pivot_longer(-Genome) |> filter(value %in% c("n","N","-")) |> group_by(Genome) |> count(value, name = "Gaps") |> 
	filter(Gaps >= 10) |> pull(Genome)

rsvbResultsSimplified <- rsvbResultsSimplified |> filter(!(Genome %in% c(rsvbResultsSimplified$Genome[1], rsvbFilter)))

# We now want to load in the AA alignment using the same method and filter. Should be easier this time around!
rsvbResultsAA <- read.aa(file = "../BiancaAlignments/rsvb_alignSamEdit.faa", bin = F)
wtAARSVB <- rsvbResultsAA[1,]

rsvbResultsSimplifiedAA <- sapply(rsvbResultsAA[,1:(ncol(rsvbResultsAA) - 1)], function(x){
		y <- NULL
		for(i in 1:length(x)){
			y <- c(y,ifelse(x[i] == x[1], ".",x[i]))
		}
			return(y)
		}) |> as.data.frame()
rsvbResultsSimplifiedAA$Genome <- rsvbResultsAA$Genome
rsvbResultsSimplifiedAA <- rsvbResultsSimplifiedAA |> filter(!(Genome %in% c(rsvbResultsSimplifiedAA$Genome[1], rsvbFilter)))

# Simplifying future math
rsvCounts <- data.frame(Subgroup = c("RSV-A","RSV-B"), Genomes = c(nrow(rsvaResultsSimplifiedAA),nrow(rsvbResultsSimplifiedAA)))
#### Getting the location of the AA variants plotted ####

rsvResultsOverall <- rsvaResultsSimplified |> mutate(Subgroup = "RSV-A") |> bind_rows(rsvbResultsSimplified |> mutate(Subgroup = "RSV-B"))

fgeneSubs <- rsvResultsOverall |> pivot_longer(-c(Subgroup,Genome) , names_to = "Position", values_to = "Variant") |>
	mutate(Position = as.integer(gsub("V","",Position))) #|> filter(Variant != ".") 

rsvAAResultsOverall <- rsvaResultsSimplifiedAA |> mutate(Subgroup = "RSV-A") |> bind_rows(rsvbResultsSimplifiedAA |> mutate(Subgroup = "RSV-B"))

fproteinVariants <- rsvAAResultsOverall |> pivot_longer(-c(Subgroup,Genome) , names_to = "Position", values_to = "Variant") |>
	mutate(Position = as.integer(gsub("gene:","",Position))) #|> filter(Variant != ".") 

fproteinVariantProps <- rsvAAResultsOverall |> select(-Genome) |> pivot_longer(-Subgroup, names_to = "Position", values_to = "Variant") |>
	mutate(Position = as.integer(gsub("gene:","",Position))) |> filter(Variant != ".") |>
	group_by(Subgroup) |> count(Position, name = "Count") |> left_join(rsvCounts) |> 
	mutate(propVariants = Count/Genomes)

# Getting the locations for the sites correctly sorted
fStructure <- read.delim("../Data/FproteinSites.tab") |> tibble() |>
	mutate(Site = gsub(Site, pattern = " site| Site|Site | site", replacement = ""))

fStructure$Site <- factor(fStructure$Site, levels = unique(fStructure$Site))

fStructure <- fStructure |> arrange(Start) |> mutate(depth = c(rep(-10,4), -20, rep(-10,3), -20,-10, -20, -10, -20, rep(-10,7), -20, -10))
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
			    'Suptavumab' = "#F03093",
			    'Transmembrane domain' = '#8c564b')
# Making the plots
fproteinPlot <- fproteinVariantProps |> ggplot(aes(x = Position, y = Count, fill = Subgroup)) +
	theme_classic() +
	geom_col() +
  	scale_fill_manual(values = colourSubtype, "Subgroup")  +
	guides(fill = guide_legend(nrow = 2)) +
	new_scale_fill() +
	geom_rect(data = fStructure, inherit.aes = F, aes(xmin = Start, xmax = End, ymin = depth + 10, ymax = depth, fill = Site)) +
  	scale_fill_manual(values = fStructureColours, "Site") +
	guides(fill = guide_legend(nrow = 2)) +
	geom_hline(yintercept = 0) +
	ylab("Genomes") +
	xlab("AA Residue") +
	theme(legend.position = "bottom", legend.title.position = "top") 

#### Let's get the counts per antigenic site sorted out ####
antigenSitesList <- fStructure[c(2:6,8:20),1:3] |> apply(MARGIN = 1, function(x){
							     tmp <- x[2]:x[3]
							     names(tmp) <- rep(x[1], length(tmp))
							     return(tmp)
			    }) |> unlist()

antigenPosDF <- data.frame(Site = names(antigenSitesList), Position = antigenSitesList) |> tibble()


# Let's get those counts sorted now
wtAADF <- wtAARSVA |> pivot_longer(-Genome, names_to = "Position", values_to = "WT") |>
	mutate(Position = as.integer(gsub("gene:","",Position)), Subgroup = "RSV-A") |>
	bind_rows(wtAARSVB |> pivot_longer(-Genome, names_to = "Position", values_to = "WT") |> 
		  mutate(Position = as.integer(gsub("gene:","",Position)), Subgroup = "RSV-B")) |>
	select(-Genome)

countingAntigensCorrectly <- fproteinVariants |> left_join(antigenPosDF, relationship = "many-to-many") |> #filter(!is.na(Site)) |>
	left_join(RSVdates, by = c("Genome" = "sample_id")) |> left_join(wtAADF) |> 
	mutate(Position = as.integer(Position), Variant = replace(Variant, Variant == ".", NA)) |>
	filter(!is.na(Variant)) |>
	unite(PosVar, WT,Position,Variant, sep = "") 

countingAntigensCorrectly |> 
	group_by(Subgroup) |> 
	summarize(numSamples = length(unique(Genome)), uniqueVariants = length(unique(PosVar)))

countingAntigensCorrectly |>
	filter(!is.na(Site)) |> select(Subgroup, PosVar) |>
	distinct() |> group_by(Subgroup) |> count()

countingAntigensCorrectly |> 
	select(Genome, Subgroup, PosVar, Site) |>
	filter(!is.na(Site)) |> select(Subgroup, Site, PosVar) |>
	distinct() |> group_by(Subgroup, Site) |> count() |>
	pivot_wider(id_cols = Subgroup, names_from = Site, values_from = `n`)

countingAntigensCorrectly |> mutate(Season = sapply(date, function(x){if_else(month(x) >= 9,
			       paste(year(x),year(x) + 1, sep = "/"),
			       paste(year(x) - 1,year(x), sep = "/")
	)})) |>
	select(Subgroup, Season, Site, PosVar) |>
	filter(!is.na(Site)) |>
	group_by(Subgroup, Season, Site) |>
	count(PosVar, name = "Genomes", sort = T)  |>
	mutate(PosVar = ifelse(Genomes >= 5, paste0(PosVar, "^"), ifelse(Genomes == 1, paste0(PosVar,"⌄"), PosVar))) |>
	#filter(Genomes >= 5) |>
	pivot_wider(id_cols = c(Subgroup, Season), names_from = Site, values_from = PosVar, values_fn = ~ paste(unique(.x), collapse = ",")) |>
	arrange(Season) |> select(Subgroup, Season, Ø, I, III, IV , V, Suptavumab, Nirsevimab, Palivizumab) |>
	arrange(Subgroup, Season) |>
	write.table("../Results/FProteinVariants.tab", sep = "\t", row.names = F, quote = F)

countingAntigensCorrectly |> 
	select(Subgroup, Site, PosVar)  |>
	filter(Site %in% c("Nirsevimab", "Palivizumab")) |>
	group_by(Subgroup, Site, PosVar) |> count(PosVar)

write.table(countingAntigensCorrectly, file = "../Results/FproteinVariants.tab", sep = "\t", row.names = F, quote = F)

#### Want to show how the number of mutations has increased over time ####
# If we want to do this properly, we need to make a few changes here:
# • Remove the reference genome
# • Figure out the oldest sample
# • Compare to the oldest?

rsvaResults <- read.dna(file = "../BiancaAlignments/rsva_alignSamEdit.fasta" ,format = "fasta", as.character = T) |> as.data.frame()
rsvaResults <- rsvaResults[-1,] # Dropping the reference

minRSVA <- RSVdates |> filter(sample_id %in% rownames(rsvaResults[-1,])) |> mutate(date = decimal_date(date)) |>
	filter(date == min(date)) |> pull(sample_id) # Figuring out the reference sequences

rsvaResultsSimplified <- sapply(rsvaResults, function(x){ # Making the comparison now
		y <- NULL
		for(i in 1:length(x)){
			y <- c(y,ifelse(x[i] == x[which(rownames(rsvaResults) == minRSVA)], ".",x[i]))
		}
			return(y)
		}) |> as.data.frame()
rsvaResultsSimplified$Genome <- rownames(rsvaResults)

# Let's now filter out samples with > 10% Ns or gaps
rsvaFilter <- rsvaResultsSimplified |> pivot_longer(-Genome) |> filter(value %in% c("n","N","-")) |> group_by(Genome) |> count(value, name = "Gaps") |> 
	filter(Gaps >= 10) |> pull(Genome)

rsvaResultsSimplified <- rsvaResultsSimplified |> filter(!(Genome %in% rsvaFilter))

# We now want to load in the AA alignment using the same method and filter. Should be easier this time around!
rsvaResultsAA <- read.aa(file = "../BiancaAlignments/rsva_alignSamEdit.faa", bin = F)
rsvaResultsAA <- rsvaResultsAA[-1,] # Dropping the reference

rsvaResultsSimplifiedAA <- sapply(rsvaResultsAA[,1:(ncol(rsvaResultsAA) - 1)], function(x){
		y <- NULL
		for(i in 1:length(x)){
			y <- c(y,ifelse(x[i] == x[which(rownames(rsvaResultsAA) == minRSVA)], ".",x[i]))
		}
			return(y)
		}) |> as.data.frame()
rsvaResultsSimplifiedAA$Genome <- rsvaResultsAA$Genome
rsvaResultsSimplifiedAA <- rsvaResultsSimplifiedAA |> filter(!(Genome %in% rsvaFilter))
#colnames(rsvaResultsSimplifiedAA) <- gsub(".*:","", rsvaResultsSimplifiedAA)

# Now let's do the same thing for rsvb
rsvbResults <- read.dna(file = "../BiancaAlignments/rsvb_alignSamEdit.fasta" ,format = "fasta", as.character = T) |> as.data.frame()
rsvbResults <- rsvbResults[-1,] # Dropping the reference

minRSVB <- RSVdates |> filter(sample_id %in% rownames(rsvbResults[-1,])) |> mutate(date = decimal_date(date)) |>
	filter(date == min(date)) |> pull(sample_id) # Figuring out the reference sequences

rsvbResultsSimplified <- sapply(rsvbResults, function(x){
		y <- NULL
		for(i in 1:length(x)){
			y <- c(y,ifelse(x[i] == x[which(rownames(rsvbResults) == minRSVB)], ".",x[i]))
		}
			return(y)
		}) |> as.data.frame()
rsvbResultsSimplified$Genome <- rownames(rsvbResults)

# Let's now filter out samples with > 10% Ns or gaps
rsvbFilter <- rsvbResultsSimplified |> pivot_longer(-Genome) |> filter(value %in% c("n","N","-")) |> group_by(Genome) |> count(value, name = "Gaps") |> 
	filter(Gaps >= 10) |> pull(Genome)

rsvbResultsSimplified <- rsvbResultsSimplified |> filter(!(Genome %in% rsvbFilter))

# We now want to load in the AA alignment using the same method and filter. Should be easier this time around!
rsvbResultsAA <- read.aa(file = "../BiancaAlignments/rsvb_alignSamEdit.faa", bin = F)
rsvbResultsAA <- rsvbResultsAA[-1,] # Dropping the reference

rsvbResultsSimplifiedAA <- sapply(rsvbResultsAA[,1:(ncol(rsvbResultsAA) - 1)], function(x){
		y <- NULL
		for(i in 1:length(x)){
			y <- c(y,ifelse(x[i] == x[which(rownames(rsvbResultsAA) == minRSVB)], ".",x[i]))
		}
			return(y)
		}) |> as.data.frame()
rsvbResultsSimplifiedAA$Genome <- rsvbResultsAA$Genome
rsvbResultsSimplifiedAA <- rsvbResultsSimplifiedAA |> filter(!(Genome %in% rsvbFilter))

# Now to remake fgeneSubs
fgeneSubs <- rsvaResultsSimplified |> mutate(Subgroup = "RSV-A") |> bind_rows(rsvbResultsSimplified |> mutate(Subgroup = "RSV-B")) |>
	pivot_longer(-c(Subgroup,Genome) , names_to = "Position", values_to = "Variant") |>
	mutate(Position = as.integer(gsub("V","",Position))) #|> filter(Variant != ".") 

# Want to now look at the nucleotides to see how it changes over time
fgeneCounts <- fgeneSubs |> left_join(RSVdates, by = c("Genome" = "sample_id"), relationship = "many-to-many") |>
	group_by(Genome, Subgroup,year,date) |> summarize(numVar = sum(Variant != ".")) |>
	mutate(date = decimal_date(date), year = factor(year, levels = 2014:2023))

filteringPoisson <- fgeneCounts |> filter(numVar >= 50) |> pull(Genome)
poissonModel <- fgeneCounts |> filter(!(Genome %in% filteringPoisson)) |> glm(formula = numVar ~ Subgroup * date, family = "quasipoisson")

par(mfrow = c(2,2))
plot(poissonModel)
sink(file = "../Results/PoissonModelGene.txt",split = T)
summary(poissonModel) 
confint(poissonModel)
sink()
Anova(poissonModel, type = 3)

wholeProteinNT <- fgeneCounts |> filter(!(Genome %in% filteringPoisson)) |>
	ggplot(aes(x = date, y = numVar, colour = Subgroup,
					    fill = Subgroup)) +
	theme_classic() +
	geom_smooth(aes(x = date, y = numVar, group = Subgroup, colour = Subgroup, fill = Subgroup),
		    method.args = list(family = "quasipoisson"), method = "glm", se = T) +
	geom_point(pch = 21, colour = "black", alpha = 0.5) +
  	scale_fill_manual(values = colourSubtype, "Subgroup")  +
  	scale_colour_manual(values = colourSubtypeLine, "Subgroup")  +
	theme(legend.position = "bottom", legend.title.position = "top") +
	ylab("NT Variants") +
	xlab("Year") +
	guides(size = guide_legend(title = "Genomes"), shape = guide_none())

# Looking at the AA variants
fproteinVariants <- rsvaResultsSimplifiedAA |> mutate(Subgroup = "RSV-A") |> bind_rows(rsvbResultsSimplifiedAA |> mutate(Subgroup = "RSV-B")) |>
	pivot_longer(-c(Subgroup,Genome) , names_to = "Position", values_to = "Variant") |>
	mutate(Position = as.integer(gsub("gene:","",Position))) #|> filter(Variant != ".") 

fproteinCounts <- fproteinVariants |> left_join(RSVdates, by = c("Genome" = "sample_id"), relationship = "many-to-many") |>
	group_by(Genome, Subgroup,year,date) |> summarize(numVar = sum(Variant != ".")) |>
	mutate(date = decimal_date(date), year = factor(year, levels = 2014:2023))

# Attempting a model
poissonModel <- fproteinCounts |> filter(!(Genome %in% filteringPoisson)) |> glm(formula = numVar ~ Subgroup * date, family = "quasipoisson")

par(mfrow = c(2,2))
plot(poissonModel)
sink(file = "../Results/PoissonModel.txt",split = T)
summary(poissonModel) 
confint(poissonModel)
sink()
Anova(poissonModel, type = 3)

wholeProteinAA <- fproteinCounts |> filter(!(Genome %in% filteringPoisson)) |>
	ggplot(aes(x = date, y = numVar, colour = Subgroup,
					    fill = Subgroup)) +
	theme_classic() +
	geom_smooth(aes(x = date, y = numVar, group = Subgroup, colour = Subgroup, fill = Subgroup),
		    method.args = list(family = "quasipoisson"), method = "glm", se = T) +
	geom_point(pch = 21, colour = "black", alpha = 0.5) +
  	scale_fill_manual(values = colourSubtype, "Subgroup")  +
  	scale_colour_manual(values = colourSubtypeLine, "Subgroup")  +
	theme(legend.position = "bottom", legend.title.position = "top") +
	ylab("AA Variants") +
	xlab("Year") +
	guides(size = guide_legend(title = "Genomes"), shape = guide_none())

#### Now lets look at what's happening in the G Gene! ####

# Let's start with the RSV-A data
rsvaResults <- read.dna(file = "../HyphyData/SeqVar/rsva_g_gene_aligned.fasta.gz" ,format = "fasta", as.character = T) |> as.data.frame()

rsvaResultsSimplified <- sapply(rsvaResults, function(x){
		y <- NULL
		for(i in 1:length(x)){
			y <- c(y,ifelse(x[i] == x[1], ".",x[i]))
		}
			return(y)
		}) |> as.data.frame()
rsvaResultsSimplified$Genome <- rownames(rsvaResults)

# Let's now filter out samples with > 10% Ns or gaps
rsvaFilter <- rsvaResultsSimplified |> pivot_longer(-Genome) |> filter(value %in% c("n","N","-")) |> group_by(Genome) |> count(value, name = "Gaps") |> 
	filter(Gaps >= 10) |> pull(Genome)


rsvaResultsSimplified <- rsvaResultsSimplified |> filter(!(Genome %in% c(rsvaResultsSimplified$Genome[1], rsvaFilter)))

# We now want to load in the AA alignment using the same method and filter. Should be easier this time around!
rsvaResultsAA <- read.aa(file = "../HyphyData/SeqVar/rsva_g_gene_aligned.faa.gz", bin = F)
wtAARSVA <- rsvaResultsAA[1,]

rsvaResultsSimplifiedAA <- sapply(rsvaResultsAA[,1:(ncol(rsvaResultsAA) - 1)], function(x){
		y <- NULL
		for(i in 1:length(x)){
			y <- c(y,ifelse(x[i] == x[1], ".",x[i]))
		}
			return(y)
		}) |> as.data.frame()
rsvaResultsSimplifiedAA$Genome <- rsvaResultsAA$Genome
rsvaResultsSimplifiedAA <- rsvaResultsSimplifiedAA |> filter(!(Genome %in% c(rsvaResultsSimplifiedAA$Genome[1], rsvaFilter)))

# Now let's do the same thing for rsvb

rsvbResults <- read.dna(file = "../HyphyData/SeqVar/rsvb_g_gene_aligned.fasta.gz" ,format = "fasta", as.character = T) |> as.data.frame()

rsvbResultsSimplified <- sapply(rsvbResults, function(x){
		y <- NULL
		for(i in 1:length(x)){
			y <- c(y,ifelse(x[i] == x[1], ".",x[i]))
		}
			return(y)
		}) |> as.data.frame()
rsvbResultsSimplified$Genome <- rownames(rsvbResults)

# Let's now filter out samples with > 10% Ns or gaps
rsvbFilter <- rsvbResultsSimplified |> pivot_longer(-Genome) |> filter(value %in% c("n","N","-")) |> group_by(Genome) |> count(value, name = "Gaps") |> 
	filter(Gaps >= 10) |> pull(Genome)

rsvbResultsSimplified <- rsvbResultsSimplified |> filter(!(Genome %in% c(rsvbResultsSimplified$Genome[1], rsvbFilter)))

# We now want to load in the AA alignment using the same method and filter. Should be easier this time around!
rsvbResultsAA <- read.aa(file = "../HyphyData/SeqVar/rsvb_g_gene_aligned.faa.gz", bin = F)
wtAARSVB <- rsvbResultsAA[1,]

rsvbResultsSimplifiedAA <- sapply(rsvbResultsAA[,1:(ncol(rsvbResultsAA) - 1)], function(x){
		y <- NULL
		for(i in 1:length(x)){
			y <- c(y,ifelse(x[i] == x[1], ".",x[i]))
		}
			return(y)
		}) |> as.data.frame()
rsvbResultsSimplifiedAA$Genome <- rsvbResultsAA$Genome
rsvbResultsSimplifiedAA <- rsvbResultsSimplifiedAA |> filter(!(Genome %in% c(rsvbResultsSimplifiedAA$Genome[1], rsvbFilter)))

#### Getting the location of the AA variants plotted ####
rsvResultsOverall <- rsvaResultsSimplified |> mutate(Subgroup = "RSV-A") |> bind_rows(rsvbResultsSimplified |> mutate(Subgroup = "RSV-B"))

ggeneSubs <- rsvResultsOverall |> pivot_longer(-c(Subgroup,Genome) , names_to = "Position", values_to = "Variant") |>
	mutate(Position = as.integer(gsub("V","",Position))) #|> filter(Variant != ".") 

rsvAAResultsOverall <- rsvaResultsSimplifiedAA |> mutate(Subgroup = "RSV-A") |> bind_rows(rsvbResultsSimplifiedAA |> mutate(Subgroup = "RSV-B"))

gproteinVariants <- rsvAAResultsOverall |> pivot_longer(-c(Subgroup,Genome) , names_to = "Position", values_to = "Variant") |>
	mutate(Position = as.integer(gsub("gene:","",Position))) #|> filter(Variant != ".") 

gproteinVariantProps <- rsvAAResultsOverall |> select(-Genome) |> pivot_longer(-Subgroup, names_to = "Position", values_to = "Variant") |>
	mutate(Position = as.integer(gsub("gene:","",Position))) |> filter(Variant != ".") |>
	group_by(Subgroup) |> count(Position, name = "Count") |> left_join(rsvCounts) |> 
	mutate(propVariants = Count/Genomes)

## Now to merge the dataframes together and get the proportions
#fproteinVariantProps <- fproteinVariants |> bind_cols(expandedvariantsList) |>
#	select(-c(sample_id, clade, aaSubstitutions)) |>
#	pivot_longer(-subtype, names_to = "position", values_to = "variants") |>
#	group_by(subtype, position) |>
#	summarize(numVariants = sum(variants), propVariants = numVariants/length(variants)) |>
#	mutate(position = as.integer(position)) |> arrange(position)

# Getting the locations for the sites correctly sorted
gStructure <- read.delim("../Data/GproteinSites.tab") |> tibble() |>
	mutate(Site = gsub(Site, pattern = "Site | site", replacement = ""))

gStructure$Site <- factor(gStructure$Site, levels = unique(gStructure$Site))

gStructure <- gStructure |> arrange(Start) |> mutate(depth = c(rep(-10,4), rep(-20,3), -10))
gStructureColours <- c('CT' = '#7f7f7f',
			    'TM' = '#1f77b4',
			    'Mucin' = '#e377c2',
			    'CCD' = '#2ca02c',
			    'Conserved' = '#ff7f0e',
			    'CX3C' = '#d62728',
			    'HBD' = '#17becf')
# Making the plots
gproteinPlot <- gproteinVariantProps |> ggplot(aes(x = Position, y = Count, fill = Subgroup)) +
	theme_classic() +
	geom_col() +
  	scale_fill_manual(values = colourSubtype, "Subgroup")  +
	guides(fill = guide_legend(nrow = 2)) +
	new_scale_fill() +
	geom_rect(data = gStructure, inherit.aes = F, aes(xmin = Start, xmax = End, ymin = depth + 10, ymax = depth, fill = Site)) +
  	scale_fill_manual(values = gStructureColours, "Feature") +
	guides(fill = guide_legend(nrow = 2)) +
	geom_hline(yintercept = 0) +
	ylab("Genomes") +
	xlab("AA Residue") +
	theme(legend.position = "bottom", legend.title.position = "top") 

#### Let's get the G gene counts done ####

gStructureList <- gStructure |> apply(MARGIN = 1, function(x){
							     tmp <- x[2]:x[3]
							     names(tmp) <- rep(x[1], length(tmp))
							     return(tmp)
			    }) |> unlist()
gStructurePosDF <- data.frame(Site = names(gStructureList), Position = gStructureList)

# Let's get those counts sorted now
wtAADF <- wtAARSVA |> pivot_longer(-Genome, names_to = "Position", values_to = "WT") |>
	mutate(Position = as.integer(gsub("gene:","",Position)), Subgroup = "RSV-A") |>
	bind_rows(wtAARSVB |> pivot_longer(-Genome, names_to = "Position", values_to = "WT") |> 
		  mutate(Position = as.integer(gsub("gene:","",Position)), Subgroup = "RSV-B")) |>
	select(-Genome)

countingAntigensCorrectly <- gproteinVariants |> 
	left_join(RSVdates, by = c("Genome" = "sample_id"), relationship = "many-to-many") |> left_join(wtAADF, relationship = "many-to-many") |> 
	left_join(gStructurePosDF, relationship = "many-to-many") |>
	mutate(Position = as.integer(Position), Variant = replace(Variant, Variant == ".", NA)) |>
	filter(!is.na(Variant)) |>
	unite(PosVar, WT,Position,Variant, sep = "")  |>
	distinct()

gproteinVariants |> 
	left_join(RSVdates, by = c("Genome" = "sample_id")) |> left_join(wtAADF) |> 
	mutate(Position = as.integer(Position), Variant = replace(Variant, Variant == ".", NA)) |>
	select(Genome, Subgroup) |> distinct() |> count(Subgroup)

countingAntigensCorrectly |> 
	group_by(Subgroup) |> 
	summarize(numSamples = length(unique(Genome)), uniqueVariants = length(unique(PosVar)))

countingAntigensCorrectly |>
	filter(Site != "Mucin") |> select(Subgroup,Site, PosVar) |>
	distinct() |> group_by(Site, Subgroup) |> count()

countingAntigensCorrectly |> 
	select(Genome, Subgroup, PosVar, Site) |>
	filter(!is.na(Site)) |> select(Subgroup, Site, PosVar) |>
	distinct() |> group_by(Subgroup, Site) |> count() |>
	pivot_wider(id_cols = Subgroup, names_from = Site, values_from = `n`)

countingAntigensCorrectly |> 
	mutate(Season = sapply(date, function(x){if_else(month(x) >= 9,
		       paste(year(x),year(x) + 1, sep = "/"),
		       paste(year(x) - 1,year(x), sep = "/")
	)})) |>
	select(Subgroup, Season, Site, PosVar) |>
	filter(!is.na(Site)) |>
	group_by(Subgroup, Season, Site) |>
	count(PosVar, name = "Genomes", sort = T)  |>
	mutate(PosVar = ifelse(Genomes >= 5, paste0(PosVar, "^"), ifelse(Genomes == 1, paste0(PosVar,"⌄"), PosVar))) |>
	#filter(Genomes >= 5) |>
	pivot_wider(id_cols = c(Subgroup, Season), names_from = Site, values_from = PosVar, values_fn = ~ paste(unique(.x), collapse = ",")) |>
	arrange(Season) |> select(-Mucin) |>
	arrange(Subgroup, Season) |>
	write.table("../Results/GProteinVariants.tab", sep = "\t", row.names = F, quote = F)

countingAntigensCorrectly |> 
	select(Subgroup, Site, PosVar)  |>
	filter(Site %in% c("CCD", "HBD", "Conserved", "CT", "TM")) |>
	group_by(Subgroup, Site, PosVar) |> count(PosVar, sort = T)


write.table(countingAntigensCorrectly, file = "../Results/GproteinVariants.tab", sep = "\t", row.names = F, quote = F)

#### Now we need to make the same accumulation plots! ####
# If we want to do this properly, we need to make a few changes here:
# • Remove the reference genome
# • Figure out the oldest sample
# • Compare to the oldest?

rsvaResults <- read.dna(file = "../HyphyData/SequencesForVariantAnalyses/rsva_g_gene_aligned.fasta.gz" ,format = "fasta", as.character = T) |> as.data.frame()
rsvaResults <- rsvaResults[-1,] # Dropping the reference

minRSVA <- RSVdates |> filter(sample_id %in% rownames(rsvaResults[-1,])) |> mutate(date = decimal_date(date)) |>
	filter(date == min(date)) |> pull(sample_id) # Figuring out the reference sequences

rsvaResultsSimplified <- sapply(rsvaResults, function(x){ # Making the comparison now
		y <- NULL
		for(i in 1:length(x)){
			y <- c(y,ifelse(x[i] == x[which(rownames(rsvaResults) == minRSVA)], ".",x[i]))
		}
			return(y)
		}) |> as.data.frame()
rsvaResultsSimplified$Genome <- rownames(rsvaResults)

# Let's now filter out samples with > 10% Ns or gaps
rsvaFilter <- rsvaResultsSimplified |> pivot_longer(-Genome) |> filter(value %in% c("n","N","-")) |> group_by(Genome) |> count(value, name = "Gaps") |> 
	filter(Gaps >= 10) |> pull(Genome)

rsvaResultsSimplified <- rsvaResultsSimplified |> filter(!(Genome %in% rsvaFilter))

# We now want to load in the AA alignment using the same method and filter. Should be easier this time around!
rsvaResultsAA <- read.aa(file = "../HyphyData/SequencesForVariantAnalyses/rsva_g_gene_aligned.faa.gz", bin = F)
rsvaResultsAA <- rsvaResultsAA[-1,] # Dropping the reference

rsvaResultsSimplifiedAA <- sapply(rsvaResultsAA[,1:(ncol(rsvaResultsAA) - 1)], function(x){
		y <- NULL
		for(i in 1:length(x)){
			y <- c(y,ifelse(x[i] == x[which(rownames(rsvaResultsAA) == minRSVA)], ".",x[i]))
		}
			return(y)
		}) |> as.data.frame()
rsvaResultsSimplifiedAA$Genome <- rsvaResultsAA$Genome
rsvaResultsSimplifiedAA <- rsvaResultsSimplifiedAA |> filter(!(Genome %in% rsvaFilter))
#colnames(rsvaResultsSimplifiedAA) <- gsub(".*:","", rsvaResultsSimplifiedAA)

# Now let's do the same thing for rsvb
rsvbResults <- read.dna(file = "../HyphyData/SequencesForVariantAnalyses/rsvb_G_gene_aligned.fasta.gz" ,format = "fasta", as.character = T) |> as.data.frame()
rsvbResults <- rsvbResults[-1,] # Dropping the reference

minRSVB <- RSVdates |> filter(sample_id %in% rownames(rsvbResults[-1,])) |> mutate(date = decimal_date(date)) |>
	filter(date == min(date)) |> pull(sample_id) # Figuring out the reference sequences

rsvbResultsSimplified <- sapply(rsvbResults, function(x){
		y <- NULL
		for(i in 1:length(x)){
			y <- c(y,ifelse(x[i] == x[which(rownames(rsvbResults) == minRSVB)], ".",x[i]))
		}
			return(y)
		}) |> as.data.frame()
rsvbResultsSimplified$Genome <- rownames(rsvbResults)

# Let's now filter out samples with > 10% Ns or gaps
rsvbFilter <- rsvbResultsSimplified |> pivot_longer(-Genome) |> filter(value %in% c("n","N","-")) |> group_by(Genome) |> count(value, name = "Gaps") |> 
	filter(Gaps >= 10) |> pull(Genome)

rsvbResultsSimplified <- rsvbResultsSimplified |> filter(!(Genome %in% rsvbFilter))

# We now want to load in the AA alignment using the same method and filter. Should be easier this time around!
rsvbResultsAA <- read.aa(file = "../HyphyData/SequencesForVariantAnalyses/rsvb_g_gene_aligned.faa.gz", bin = F)
rsvbResultsAA <- rsvbResultsAA[-1,] # Dropping the reference

rsvbResultsSimplifiedAA <- sapply(rsvbResultsAA[,1:(ncol(rsvbResultsAA) - 1)], function(x){
		y <- NULL
		for(i in 1:length(x)){
			y <- c(y,ifelse(x[i] == x[which(rownames(rsvbResultsAA) == minRSVB)], ".",x[i]))
		}
			return(y)
		}) |> as.data.frame()
rsvbResultsSimplifiedAA$Genome <- rsvbResultsAA$Genome
rsvbResultsSimplifiedAA <- rsvbResultsSimplifiedAA |> filter(!(Genome %in% rsvbFilter))

# Now to remake ggeneSubs
ggeneSubs <- rsvaResultsSimplified |> mutate(Subgroup = "RSV-A") |> bind_rows(rsvbResultsSimplified |> mutate(Subgroup = "RSV-B")) |>
	pivot_longer(-c(Subgroup,Genome) , names_to = "Position", values_to = "Variant") |>
	mutate(Position = as.integer(gsub("V","",Position))) |> filter(!is.na(Variant)) #|> filter(Variant != ".") 

# Want to now look at the nucleotides to see how it changes over time
ggeneCounts <- ggeneSubs |> left_join(RSVdates, by = c("Genome" = "sample_id"), relationship = "many-to-many") |>
	group_by(Genome, Subgroup,year,date) |> summarize(numVar = sum(Variant != ".")) |>
	mutate(date = decimal_date(date), year = factor(year, levels = 2014:2023))

ggeneCounts$numVar |> hist()

filteringPoisson <- ggeneCounts |> filter(numVar >= 50) |> pull(Genome)
poissonModel <- ggeneCounts |> filter(!(Genome %in% filteringPoisson)) |> glm(formula = numVar ~ Subgroup + date, family = "quasipoisson")

par(mfrow = c(2,2))
plot(poissonModel)
sink(file = "../Results/PoissonModelGGene.txt",split = T)
summary(poissonModel) 
confint(poissonModel)
sink()
Anova(poissonModel, type = 3)

wholeGProteinNT <- ggeneCounts |> filter(!(Genome %in% filteringPoisson)) |>
	ggplot(aes(x = date, y = numVar, colour = Subgroup,
					    fill = Subgroup)) +
	theme_classic() +
	geom_smooth(aes(x = date, y = numVar, group = Subgroup, colour = Subgroup, fill = Subgroup),
		    method.args = list(family = "quasipoisson"), method = "glm", se = T) +
	geom_point(pch = 21, colour = "black", alpha = 0.5) +
  	scale_fill_manual(values = colourSubtype, "Subgroup")  +
  	scale_colour_manual(values = colourSubtypeLine, "Subgroup")  +
	theme(legend.position = "bottom", legend.title.position = "top") +
	ylab("NT Variants") +
	xlab("Year") +
	guides(size = guide_legend(title = "Genomes"), shape = guide_none())

# Looking at the AA variants
gproteinVariants <- rsvaResultsSimplifiedAA |> mutate(Subgroup = "RSV-A") |> bind_rows(rsvbResultsSimplifiedAA |> mutate(Subgroup = "RSV-B")) |>
	pivot_longer(-c(Subgroup,Genome) , names_to = "Position", values_to = "Variant") |>
	mutate(Position = as.integer(gsub(".*:","",Position))) |> filter(!(is.na(Variant))) 

gproteinCounts <- gproteinVariants |> left_join(RSVdates, by = c("Genome" = "sample_id"), relationship = "many-to-many") |>
	group_by(Genome, Subgroup,year,date) |> summarize(numVar = sum(Variant != ".", na.rm = T)) |>
	mutate(date = decimal_date(date), year = factor(year, levels = 2014:2023))

# Attempting a model
poissonModel <- gproteinCounts |> filter(!(Genome %in% filteringPoisson)) |> glm(formula = numVar ~ Subgroup + date, family = "quasipoisson")

par(mfrow = c(2,2))
plot(poissonModel)
sink(file = "../Results/PoissonModelG.txt",split = T)
summary(poissonModel) 
confint(poissonModel)
sink()
Anova(poissonModel, type = 3)

wholeGProteinAA <- gproteinCounts |> filter(!(Genome %in% filteringPoisson)) |>
	ggplot(aes(x = date, y = numVar, colour = Subgroup,
					    fill = Subgroup)) +
	theme_classic() +
	geom_smooth(aes(x = date, y = numVar, group = Subgroup, colour = Subgroup, fill = Subgroup),
		    method.args = list(family = "quasipoisson"), method = "glm", se = T) +
	geom_point(pch = 21, colour = "black", alpha = 0.5) +
  	scale_fill_manual(values = colourSubtype, "Subgroup")  +
  	scale_colour_manual(values = colourSubtypeLine, "Subgroup")  +
	theme(legend.position = "bottom", legend.title.position = "top") +
	ylab("AA Variants") +
	xlab("Year") +
	guides(size = guide_legend(title = "Genomes"), shape = guide_none())

#ggarrange(wholeProteinNT + theme(axis.title.x = element_blank(), axis.text.x = element_blank()), wholeProteinAA + theme(axis.title.x = element_blank(), axis.text.x = element_blank()),
#	  wholeGProteinNT, wholeGProteinAA, align = "hv", labels = c("auto"), common.legend = T, legend = "bottom")
ggarrange(fproteinPlot, ggarrange(wholeProteinNT, wholeProteinAA, nrow = 1, align = "hv", labels = c("b","c"), common.legend = T, legend = "bottom"), ncol = 1, labels = c("a",""))
ggsave("../Figures/Fig5.svg", width = 9, height = 6)

ggarrange(gproteinPlot, ggarrange(wholeGProteinNT, wholeGProteinAA, nrow = 1, align = "hv", labels = c("b","c"), common.legend = T, legend = "bottom"), ncol = 1, labels = c("a",""))
ggsave("../Figures/Fig6.svg", width = 9, height = 6)
