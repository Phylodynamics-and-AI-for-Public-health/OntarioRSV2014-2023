#Copyright (C) 2025  George S. Long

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

#setwd("../")
library(ape)
#library(pammtools)
library(dplyr)
library(tidyr)
library(ggplot2)
library(gplots)
library(ggridges)
library(ggpubr)
library(coda)
library(lubridate)
library(scales)
library(latex2exp)
library(pbapply)
library(bdskytools) # Installed from GitHub. Requires devtools
library(svglite)
library(cowplot)

# For Ali stuff only
#library(fitdistrplus)

setwd("../")
# Functions
kneedle <- function(x,guess=length(x)){
       	# This is an implementation by Zachery Dickson. Comes from https://raghavan.usc.edu/papers/kneedle-simplex11.pdf 
    if(is.na(guess) || guess > length(x) / 2){
        guess = length(x)/2
    }
    x = x[1:(guess*2)]
    y = lowess(x)$y
    y0 = y[1]
    yn= y[length(y)]
    x0=0
    xn=length(y)-1
    m = (yn-y0)/(xn-x0)
    b = y0
    d = abs(y - (m*(x0:xn) + b)) * asin(pi/4)
    return(which.max(d) + 1)
}

beastLogPartitioning <- function(logFile, partitionNames){ # For when trying to deal with all the possible partitions

	if(length(partitionNames) == 1){ # If there's only one partition!
		chainList <- list(logFile)
	}else{
		partitions <- lapply(colnames(logFile), function(x){# This is going to help me separate the two partitions. IMPORTANT the first three are columns are going to be the same for both!
			y <- strsplit(x, split = "\\.") |> unlist()
			return(y[2])
					})
		sharedColumns <- which(is.na(partitions))
		
		# Now we're getting the columns split into the requisite number of groups
		columnPartition <- unlist(partitions) |> factor()
		columnPartition <- split(seq_along(columnPartition), columnPartition) # The + 3 is because three of the variables are shared
		
		chainList <- list()
		for(i in 1:length(columnPartition)){ # This is going to be the final part of getting it to work
			tmp <- logFile[,c(sharedColumns, columnPartition[[i]])] # Splitting the DF
			colnames(tmp) <- colnames(tmp) |> sub(pattern = "\\.\\d",replacement = "")
			chainList[[i]] <- tmp
		}
		rm(tmp,i)

	}

	names(chainList) <- partitionNames	
	
	return(chainList)
}

BeastLogAnalysis <- function(files, partitionNames, burnInPeriod = NA, diagPlotting = T, plotting = T){
	if(!any(c(exists("files"),exists("protein")))){
		stop("Missing an argument!")
	}
	dir.create(path = "Results", showWarnings = F) # Only care if the folder doesn't exist. Don't warn otherwise
	dir.create(path = "Figures", showWarnings = F)

	clusterCount <- min(length(files), parallel:::detectCores() - 1) # How many cores should I use?

	cat("Reading the Beast Files\n")
	logFiles <- pblapply(files, cl = clusterCount,function(x){
				     df <- read.delim(x, comment.char = "#")
				     if(colnames(df)[1] == "state"){
					colnames(df)[1] <- "Sample"
				     }
				     return(df)
					})
	
	# Figuring out the burn-in
	maxSize <- logFiles[[1]]$Sample |> max()
	stateSize <- logFiles[[1]]$Sample[3] - logFiles[[1]]$Sample[2]
	if(is.na(burnInPeriod)){
		cat("Figuring out the burn-in with Kneedle\n")
		guessSize <- logFiles[[1]]$Sample[nrow(logFiles[[1]])] / stateSize
		
		burnInPeriod <- max(pbsapply(logFiles, cl = clusterCount, function(x){kneedle(x$joint, guess = guessSize) * stateSize})) # We want to choose the largest here
	# to make sure it's applicable to all our chains
	}else{
		if(burnInPeriod >= max(logFiles[[1]]$Sample)){
		       	errorCondition("The burnInPeriod is larger than the log size!")
		}
	}
	
	# Let's filter it down so that we remove the burn-in!
	beastLogs <- pblapply(logFiles, cl = clusterCount, function(x){x[which(x$Sample == burnInPeriod):nrow(x),]}) # the -1 here is removing the Samples column

	# Need to remove the monotonic sections as they're not interesting. Should be consistent across all runs so only looking at first
	ind <- sapply(beastLogs[[1]], function(x){
				    y <- ifelse(mean(x) == 0 | is.infinite(mean(x)) | is.na(mean(x)) | any(abs(x) > 1e100 | abs(x) < 1e-100), F, T)
				    return(y)
				})
	beastLogs <- lapply(beastLogs, function(x){return(x[ind])})
	
	cat("Converting the tibbles to mcmc. Also concatenating the chains\n")
	beastMCMCs <- pblapply(beastLogs, cl = clusterCount, function(x) x[,-1] |>
		  	        mcmc(start = burnInPeriod, end = max(logFiles[[1]]$Sample),thin = stateSize)) #|>
				#as.mcmc.list()
	combinedChain <- beastLogs |> bind_rows() |> select(-Sample) |> mcmc(thin = stateSize)
	combinedLogs <- combinedChain |> as_tibble()

	# It is at this point where I want to start separating the chains
	cat("Separating the partitions into a list of dataframes\n")
	logList <- beastLogPartitioning(combinedLogs, partitionNames)
	chainList <- beastLogPartitioning(combinedChain, partitionNames)

	#combinedChain <- append_chains(beastMCMCs |> unlist())
	cat("Calculating the ESS and other standard summary statistics\n")
	beastSummarizedList <- pblapply(chainList, cl = clusterCount, function(part){
		tmp <- tibble(Variable = colnames(part),
				  ESS = effectiveSize(part),
				  Mean = part |> as_tibble() |> sapply(mean),
				  SD = part |> as_tibble() |> sapply(sd), 
				  Median = part |> as_tibble() |> sapply(median), 
				  HPDLo = HPDinterval(part)[,1], 
				  HPDHi = HPDinterval(part)[,2])
		return(tmp)
		})

	 # This is going to print each partition separately. Easier this way to know what you're looking at. Going to combine this with the low ESS filter
	 # since I'd have to make an apply command there too
	for(protein in partitionNames){
		df <- beastSummarizedList[[protein]]
		write.table(df, paste0("Results/",protein,"_Summary.tab"), sep = "\t", quote = F, row.names =F) # Printing everything

		if(any(df$ESS < 200)){
			lowESS <- df$Variable[which(df$ESS < 200)]
			warn <- paste0("The following variables had an ESS less than 200: ", paste(lowESS, collapse = ", "), ". Please check the summary and trace files.")
			warning(warn)
		}
	}	
	rm(df)

	if(diagPlotting){
		cat("Plotting the traces of your chains. Can take a while...\n")
		multiSummarized <- pblapply(1:length(beastLogs), cl = clusterCount, function(x){
				y <- beastMCMCs[[x]]
				out <- 	tibble(Variable = colnames(y),
						  ESS = effectiveSize(y),
						  Mean = y |> as_tibble() |> sapply(mean),
						  SD = y |> as_tibble() |> sapply(sd), 
						  Median = y |> as_tibble() |> sapply(median), 
						  HPDLo = HPDinterval(y)[,1], 
						  HPDHi = HPDinterval(y)[,2],
						  Chain = x)
				return(out)
					  }) |> bind_rows() #|> t() |> as_tibble()

		# Now we need to separate variables again. This time its going to be rows and the chains need to be pulled apart and recombined again
		multiList <- split.data.frame(multiSummarized, f = multiSummarized$Chain)

		multiList <- lapply(multiList, function(x){
			y <- x[,-1] |> t() |> as.data.frame()
			colnames(y) <- x[,1] |> pull()

			z <- beastLogPartitioning(y, partitionNames) 
			return(z)
			 })

		multiSummarizedPartitioned <- list()
		for(i in partitionNames){
			tmp = NULL
			for(j in 1:length(multiList)){
				tmp <- tmp |> bind_rows(multiList[[j]][[i]] |> t() |> as.data.frame())
			}
			tmp <- tmp |> mutate(Variable = rownames(tmp), Variable = gsub("\\.\\..*", "", Variable))
			multiSummarizedPartitioned[[i]] <- tmp
		}
		rm(tmp)

		# This is making the caterpillar plots
		diagData <- lapply(1:length(beastLogs), function(x){beastLogs[[x]] |> mutate(Chain = x)}) |> bind_rows()
		diagDataList <- beastLogPartitioning(diagData, partitionNames)

		for(protein in partitionNames){
			cat(paste0("Trace Plot: ", protein, "\n"))
			tracePlot <- diagDataList[[protein]] |> pivot_longer(-c(Sample, Chain)) |> 
				ggplot(aes(x = Sample, y = value, colour = as.factor(Chain))) +
				facet_wrap("name", scales = "free_y") +
				scale_colour_manual(values = coloursChain, "Chain") +
				theme_classic() +
				geom_line(alpha = 0.5) +
				geom_smooth(se = F)
			ggsave(paste0("Figures/",protein,"_Trace.pdf"), tracePlot, width = 12, height = 9)
	
		# This is making the distribution plots
			cat(paste0("Distribution Plot: ", protein, "\n"))
			distPlot <- diagDataList[[protein]] |> pivot_longer(-c(Sample, Chain), names_to = "Variable") |>
	       			ggplot(aes(x = value, y = Chain, fill = as.factor(Chain))) +
				facet_wrap("Variable", scales = "free") +
				scale_fill_manual(values = coloursChain, "Chain") +
				scale_colour_manual(values = coloursChain, "Chain") +
				theme_classic() +
				geom_segment(multiSummarizedPartitioned[[protein]], inherit.aes = F,
					  mapping = aes(colour = as.factor(Chain),x= HPDLo, xend = HPDHi , y = Chain)) +
				geom_point(multiSummarizedPartitioned[[protein]], inherit.aes = F,
					  mapping = aes(colour = as.factor(Chain), x= Median , y = Chain)) +
				geom_density_ridges(alpha = 0.5, colour = NA) +
				theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
				#geom_smooth(se = F)
			ggsave(paste0("Figures/",protein,"Density.pdf"), distPlot, width = 12, height = 9)
		}
	}

	if(plotting){
		cat("Preparing the Phylogeny\n")
		cat("Currently limited to using log combiner and tree annotator\n")
		# Getting the files and folders ready
		#It's a little more complicated here since we now need to find *all* the trees present for the partitions
		fileStem <- basename(gsub(".log.gz", "", files)) |> unique()
		fileTrees <- list.files(path, pattern = paste0(".*",fileStem,".*trees"), recursive = T, full.names = T)
		
		# Now to split them into their partitions
		fileTrees <- lapply(partitionNames, function(x){
			       return(fileTrees[grepl(x, fileTrees)])
		})
		names(fileTrees) <- partitionNames
		

		tmp <- strsplit(fileTrees[[1]][[1]], "/")[[1]]
		combinedTreesFolder <- paste(paste(tmp[1:(length(tmp) - 2)], collapse = "/"), "Trees/", sep = "/")
		dir.create(path = combinedTreesFolder, showWarnings = F)

		# Getting the static variables ready for the logcombiner command
		startLogCombiner <- "logcombiner -log"
		resampleSize <- stateSize * 10
		logCombinerBurnIn <- ceiling(burnInPeriod/maxSize * 100) # Due to how they wrote the program, we need to round *up* to the nearest whole integer

		# Similar story for the treeannotator
		startTreeAnnotator <- "treeannotator -burnin 0 -file" # Note that the burnin is zero since the logcombiner will take care of that for us in our trees

		for(protein in partitionNames){
			cat(paste0("Creating the ", protein, " tree\n"))
			
			# Getting the log output ready
			fileOutLogCombiner <- paste0(combinedTreesFolder, protein, "Combined.trees") 
			
			# Now we need to get the files ready
			partFiles <- fileTrees[[protein]]
			logCombinerCommand <- paste(startLogCombiner, paste(partFiles, collapse = " -log "), "-b", logCombinerBurnIn, "-o", fileOutLogCombiner, "-resample", resampleSize)

			# Running the command
			system(logCombinerCommand)

			# Extracting the MCC
			fileOutAnnotator <- paste0(combinedTreesFolder, protein, ".nexus") 
			treeAnnotatorCommand <- paste(startTreeAnnotator, fileOutLogCombiner, fileOutAnnotator)

			# Running the command
			system(treeAnnotatorCommand)
			
			# Deleting the large trees file
			rmCommand <- paste("rm -f", fileOutLogCombiner)
			system(rmCommand)
		}
	}

	cat(paste0(rep("#",40), collapse = ""), "\n")
#	cat("Number of Intervals = ", intervals,"\n")
	cat("Burn-In = ", burnInPeriod,"\n")
	cat(paste0(rep("#",40), collapse = ""), "\n")
	cat("Diagnostic Plots = ", diagPlotting,"\n")
	cat("Extracted Phylogeny = ", plotting,"\n")
	cat(paste0(rep("#",40), collapse = ""), "\n")
	cat(paste0(rep("#",40), collapse = ""), "\n")
	return(list("LogFiles" = logList, "MCMCChain" = chainList, "Summarized" = beastSummarizedList))
}

ReCalculator <- function(beastOut, dates, partitionNames, period = "weeks"){
	if(!any(c(exists("beastOut"),exists("dates"),exists("partitionNames")))){
		stop("Missing an argument!")
	}
	
	# Running the BeastLogParser
	beastSummarizedList <- beastOut$Summarized
	#chainList <- BeastOut$LogFiles
	combinedLogs <- beastOut$LogFiles

	#### Here's where I attempt to get the skyline results
	# Getting the dates sorted out
	ReSummarized <- lapply(partitionNames, function(protein){ # Now we need to do this for every partition
		cat(paste0("Getting the reproductive numbers for ", protein,"\n"))
		combinedLogs <- combinedLogs[[protein]]
		datesProt <- dates |> filter(Partition == protein)

		cat("Calculating the number of intervals based on the dates\n")
		# Finding the origin and getting the dates
		originLoc <- combinedLogs[,grepl("origin", colnames(combinedLogs))] |> as.matrix()
		mostRecent <- datesProt$Date |> as_date() |> decimal_date() |> max()
		originDate <- (mostRecent - median(originLoc)) |> date_decimal() # This will be used to give us a rough estimate of the intervals
		intervals <- difftime(mostRecent |> date_decimal(), originDate, units = period) |> ceiling() |> as.numeric() 

		cat("Getting the Skyline Grid ready\n")
		tmrcaMed <- beastSummarizedList[[protein]]$Median[which(grepl("^Tree.*height$",beastSummarizedList[[protein]]$Variable))]

		gridTimes <- seq(0, tmrcaMed, length.out=intervals) # Getting how many intervals we're interested in
		
		Re_sky <- combinedLogs[,grepl("reproduc", colnames(combinedLogs))] |> as.matrix()
		#colnames(Re_sky)
		
		ReGridded <- mcmc(gridSkyline(Re_sky, originLoc, gridTimes)) # gridSkyline is coming from bdksytools. Still want to pull it out and make my own that's faster

		cat("Summarizing the results\n")
		ReSummarized <- tibble(Date = date_decimal(mostRecent - as.numeric(colnames(ReGridded))),
					  #ESS = coda:::effectiveSize(ReGridded),
					  Mean = ReGridded |> as_tibble() |> sapply(mean),
					  Median = ReGridded |> as_tibble() |> sapply(median), 
					  HPDLo95 = HPDinterval(ReGridded)[,1], 
					  HPDHi95 = HPDinterval(ReGridded)[,2],
					  HPDLo99 = HPDinterval(ReGridded,prob = 0.99)[,1], 
					  HPDHi99 = HPDinterval(ReGridded,prob = 0.99)[,2],
					  HPDLo80 = HPDinterval(ReGridded,prob = 0.80)[,1], 
					  HPDHi80 = HPDinterval(ReGridded,prob = 0.80)[,2])
		
		write.table(ReSummarized, paste0("Results/",protein,"_ReSummary.tab"), sep = "\t", quote = F, row.names =F)

		cat(paste0(rep("#",40), collapse = ""), "\n")
		cat("Number of Intervals = ", intervals,"\n")
		#cat("Burn-In = ", burnInPeriod,"\n")
		cat(paste0(rep("#",40), collapse = ""), "\n")
		return(ReSummarized)
		})
	
	names(ReSummarized) <- partitionNames
	return(ReSummarized)
}

bdmmReParsing <- function(bdmmPrimeResults, mrsd){

	# Finding the median of the origin
	originbdmmPrime <- bdmmPrimeResults |> filter(grepl("origin", Variable)) |> pull(Median)

	# We need to get the dates sorted out first
	Dates <- bdmmPrimeResults |> filter(grepl("ReSP.*_endtime", Variable)) |> select(Variable, Median) |> rename(Date = Median) |>
		mutate(Date = mrsd - (originbdmmPrime - Date)) |> mutate(End = as.Date(date_decimal(Date)))
	Dates$Start <- c(mrsd - originbdmmPrime, Dates$Date[1:(nrow(Dates)-1)])
	Dates <- Dates |> mutate(Start = as.Date(date_decimal(Start))) |> mutate(Variable = gsub("_endtime","", Variable))

	# This here will make sure we have the final era included
	lastEra <- gsub(".*i","",Dates$Variable) |> as.numeric() |> max() +1
	Dates[nrow(Dates) + 1,] <- list(Variable = paste0("ReSPEpi.i", lastEra), Date = mrsd,
					End = as.Date(date_decimal(mrsd)), Start = Dates[nrow(Dates),"End"] |> pull())
	
	# Now we need to merger the Re values with the dates that we just pulled out
	reResults <- bdmmPrimeResults |> filter(grepl("ReSPEpi.i\\d*$", Variable)) |> select(Variable, Median, HPDLo, HPDHi)
	reResults <- inner_join(Dates, reResults)

	return(reResults)
}

bdmmTrajectoryFileReading = function(filepath, burnin) {
  cat("\nReading in the BDMM Trajectory file. This can take a few minutes.\n")
  cat("Note: this is only reading the population size!\n")

  if(.Platform$OS.type != "unix"){
	  stop("This command uses awk to parse the file due to its typical large size. Please figure out another way to do this.")
  }

  command = paste0("zcat ", filepath, '| awk \'BEGIN{FS ="\\t"; OFS = "\\t"} /Sample/{print $0; next} {if($1 > ', burnin, ' && NF > 4 && $4 == "N") print $0}\' | gzip > tmp.tab.gz')

  cat("Running the awk command to summarize the dataframe\n")
  system(command, intern = F)# |> strsplit("\t") |> data.frame() |> t() |> tibble()
  cat("Loading in the filtered file\n")
  bdmmData <- read.delim(paste0("tmp.tab.gz"))

  system(paste0("rm tmp.tab.gz"))

  return(bdmmData)
}

bdmmTrajectoryParsing <- function(file, depth, mrsd, burnin){
	# Loading in the data
	if(length(file) == 1){
		cat("------------------\n")
		trajectories <- bdmmTrajectoryFileReading(file, burnin)
	}else{
		cat("------------------\n")
		trajectories <- pblapply(file, cl = 1,  function(i){
			       tmp <- bdmmTrajectoryFileReading(i,burnin) |> mutate(Run = i)
		}) |> bind_rows()
	}
		cat("------------------\n")

	# Getting the Population size
	# Interpolating between all the points
	cat("Getting the interpolations going\n")
	ages <- seq(0,depth, length.out = 1001)
	if(length(file) == 1){
		interpolated <- trajectories |> group_by(Sample) |> reframe(N = approx(age, value, ages, method = "constant", f = 0, yright = 0)$y, age = ages)
	}else{
		interpolated <- trajectories |> group_by(Run,Sample) |> reframe(N = approx(age, value, ages, method = "constant", f = 0, yright = 0)$y, age = ages)
	}

	# Translating the ages
	cat("Converting to years\n")
	interpolated$age <- (mrsd - interpolated$age) |> date_decimal()

	# Summarizing the results
	cat("Getting the final dataframe\n")
	interpolated <- interpolated |> mutate(age = as.Date(age))

	interpolated <- split(interpolated$N, interpolated$age) |> pbsapply(cl = 8, FUN = function(N){
				    return(list(low = quantile(N,0.025), med = median(N), hi = quantile(N, 0.975)))
			}) |> t() |> as.data.frame() |> mutate(low = as.numeric(low), med = as.numeric(med), hi = as.numeric(hi))
	interpolated$age <- as.Date(row.names(interpolated))
	return(interpolated)
}

NeCalculatorSkyGrid <- function(beastOut, dates, partitionNames){
	if(!any(c(exists("beastOut"),exists("dates"),exists("partitionNames")))){
		stop("Missing an argument!")
	}
	
	# Running the BeastLogParser
	beastSummarizedList <- beastOut$Summarized
	#chainList <- BeastOut$LogFiles
	combinedLogs <- beastOut$LogFiles

	#### Here's where I attempt to get the skyline results
	# Getting the dates sorted out
	NeSummarizedSkygrid <- lapply(partitionNames, function(protein){
	
	#ReSummarized <- lapply(partitionNames, function(protein){ # Now we need to do this for every partition
		cat(paste0("Getting the estimated population sizes for ", protein,"\n"))
		combinedLogs <- combinedLogs[[protein]]
		datesProt <- dates |> filter(Partition == protein)

		cat("Getting the dates and skygrid log size\n")
		# Finding the origin and getting the dates
		originLoc <- combinedLogs[,grepl("age.root.", colnames(combinedLogs))] |> as.matrix()
		mostRecent <- datesProt$Date |> as_date() |> decimal_date() |> max()
		originDate <- median(originLoc) # This will be used to give us a rough estimate of the intervals
		skygridPopSize <- combinedLogs[,grepl("logPopSize", colnames(combinedLogs))] |> as.matrix()
		cutOff <- combinedLogs[,grepl("skygrid.cutOff", colnames(combinedLogs))] |> unlist() |> unique() # What's our oldest point?
		skygridSize <- ncol(skygridPopSize) # How many points are we working with?

		cat("Getting the Skyline Grid ready\n")
		datesGrid <- seq(to = mostRecent - cutOff, from = mostRecent, length.out = skygridSize) # Need to go from most recent to oldest
		
		cat("Summarizing the results\n")
		skygridPopSizeMCMC <- skygridPopSize |> apply(MARGIN = 2, exp) |> as.mcmc() # Converting to real values

		NeSummarized <- tibble(Date = datesGrid,
					  Mean = skygridPopSizeMCMC |> as_tibble() |> sapply(mean),
					  Median = skygridPopSizeMCMC |> as_tibble() |> sapply(median), 
					  HPDLo95 = HPDinterval(skygridPopSizeMCMC)[,1], 
					  HPDHi95 = HPDinterval(skygridPopSizeMCMC)[,2],
					  HPDLo99 = HPDinterval(skygridPopSizeMCMC,prob = 0.99)[,1], 
					  HPDHi99 = HPDinterval(skygridPopSizeMCMC,prob = 0.99)[,2],
					  HPDLo80 = HPDinterval(skygridPopSizeMCMC,prob = 0.80)[,1], 
					  HPDHi80 = HPDinterval(skygridPopSizeMCMC,prob = 0.80)[,2])

		cat("Putting in the tMRCA so that it replicates what we're seeing in Tracer\n")
		tmp <- NeSummarized[nrow(NeSummarized),]
		tmp$Date = originDate
		NeSummarized[nrow(NeSummarized) + 1,] <- tmp
		
		write.table(NeSummarized, paste0("Results/",protein,"_NeSkyGrid.tab"), sep = "\t", quote = F, row.names =F)
		NeSummarized$Protein <- protein
		return(NeSummarized)
		})
	names(NeSummarizedSkygrid) <- partitionNames
	return(NeSummarizedSkygrid)

	}

bdskyReCalculator <- function(beastOutSummarized, mrsd){
	if(!any(c(exists("beastOut"),exists("mrsd")))){
		stop("Missing an argument!")
	}

	# Let's pull out the required rows from the beast summary table
	RequiredReValues <- beastOutSummarized |> filter(grepl("Tree.height|reproductiveNumber", Variable)) 

	# What's the median height of the tree?
	height <- RequiredReValues$Median[1]

	# We need to get the number of intervals for the height to be broken up into
	numIntervals <- nrow(RequiredReValues) - 1 # -1 since the tree height is included
	intervals <- height/numIntervals 

	# Calculating the dates where each dimension starts
	Dates <- rev(date_decimal(mrsd - intervals * 1:numIntervals)) # reversed so that the intervals are in the correct order
	
	# Making the dataframe!
	BDSKYReResults <- RequiredReValues[-1,] |> mutate(Start = Dates, End = c(Dates[-1],date_decimal(mrsd)))

	return(BDSKYReResults)
}

colourSubtypeLine <- c("RSV-B" = "#0369AC", "RSV-A" = "#D81A21", "EpiEstim" = "#92278F")
colourSegment <- c("NA" = "#F15A22", "HA" = "#49A7A2")
colourSubtype <- c("RSV-B" = "#586BA4", "RSV-A" = "#F76C5E", "EpiEstim" = "#B975B7")
#colourProteinLine <- c("HA" = "#0369AC", "NA" = "#D81A21")
#colourProtein <- c("HA" = "#DBE9F5", "NA" = "#FFE0E2")
coloursChain <- c("Black", "#3193CC", "#F0454B","#39B54A", "#B975B7", "#F15A22", "#CBA52E")

# Getting the dates sorted out
partitionNames <- c("RSV-A", "RSV-B")

alignmentFiles <- c("rsva_mira_107.mafft.fasta", "rsvb_mira.mafft.fasta")
#alignmentFiles <- c("G_Gene/Input/rsva_dataset_g_gene_130_mafft.fasta", "G_Gene/Input/rsvb_g_gene__156_dataset_mafft.fasta")
dates <- read.delim("rsva_dates.txt", header = T) |> bind_rows(read.delim("rsvb_dates.txt", header = T))
colnames(dates) <- c("Genome","Date")

seqNames <- lapply(1:length(alignmentFiles), function(f){
	seqNames <- read.FASTA(alignmentFiles[f]) |> names()
	data.frame(Genome = seqNames, Partition = rep(partitionNames[f], length(seqNames)))
	}) |> bind_rows()
datesSeqs <- seqNames |> left_join(dates)

mrsds <- datesSeqs |> group_by(Partition) |> mutate(Date = as.Date(Date) |> decimal_date()) |> select(-Genome) |>
	filter(Date == max(Date)) |> distinct() |> pull(Date, name = Partition)
path <- "Beast/Results"

#### Skygrid Analysis ####
# Getting the data sorted out
files <- list.files(path, pattern = ".*RSVA_Skygrid.*log.gz", recursive = T, full.names = T)
rsvaBeast <- BeastLogAnalysis(files, "RSV-A", diagPlotting =F, plotting = F, burnInPeriod = 6e6)
rsvaNeWGS <- NeCalculatorSkyGrid(rsvaBeast, datesSeqs, "RSV-A")

files <- list.files(path, pattern = ".*RSVB_Skygrid.*log.gz", recursive = T, full.names = T)
rsvbBeast <- BeastLogAnalysis(files, "RSV-B", diagPlotting =F, plotting = F, burnInPeriod = 6e6)
rsvbNeWGS <- NeCalculatorSkyGrid(rsvbBeast, datesSeqs, "RSV-B")

# Values for the paper
rsvaNeWGS[[1]] |> bind_rows(rsvbNeWGS[[1]]) |> filter(Date >= 2014, Date < 2018) |>
	group_by(Protein) |> summarize(Mean = mean(Median), SD = sd(Median),
				       SE = qnorm(0.95) * SD/sqrt(length(Median)),
				       CILo = Mean - SE, CIHi = Mean + SE) |>
	as.data.frame()

rsvaNeWGS[[1]] |> bind_rows(rsvbNeWGS[[1]]) |> filter(Date >= 2018, Date < 2020.25) |> 
	group_by(Protein) |> filter(Median == min(Median)) |>
	as.data.frame()

rsvaNeWGS[[1]] |> bind_rows(rsvbNeWGS[[1]]) |> filter(Date >= 2020.25, Date < 2022.75) |>
	group_by(Protein) |> summarize(Mean = mean(Median), SD = sd(Median),
				       SE = qnorm(0.95) * SD/sqrt(length(Median)),
				       CILo = Mean - SE, CIHi = Mean + SE) |>
	as.data.frame()

rsvaNeWGS[[1]] |> bind_rows(rsvbNeWGS[[1]]) |> filter(Date >= 2020.25, Date < 2022.75) |>
	group_by(Protein) |> filter(Median == max(Median)) |>
	as.data.frame()

rsvaNeWGS[[1]] |> bind_rows(rsvbNeWGS[[1]]) |> filter(Date >= 2020.25) |> 
	group_by(Protein) |> filter(Median == min(Median)) |>
	as.data.frame()

seasons <- data.frame(Start = as.Date(c("2014-08-31","2015-08-31","2016-08-31","2017-08-31","2018-08-31","2019-08-31","2021-08-31","2022-08-31")),
		End = as.Date(c("2015-02-28","2016-02-28","2017-02-28","2018-02-28","2019-02-28","2020-02-28","2022-02-28","2023-02-28")))

treeHeightSky <- rsvaBeast$Summarized[[1]][4,c(5:7)] |> mutate(Subgroup = "RSV-A") |>
	bind_rows(rsvbBeast$Summarized[[1]][4,c(5:7)] |> mutate(Subgroup = "RSV-B")) |>
	mutate(MRSD = mrsds) |> mutate(Median = MRSD - Median, HPDLo = MRSD - HPDLo, HPDHi = MRSD - HPDHi) |>
	mutate(Median = date_decimal(Median), HPDLo = date_decimal(HPDLo), HPDHi = date_decimal(HPDHi)) |>
	select(Subgroup, HPDLo, HPDHi) 
# Plotting the results
wgsPlot <- rsvaNeWGS[[1]] |> bind_rows(rsvbNeWGS[[1]]) |>
	mutate(Date = as.Date(date_decimal(Date))) |>
	ggplot(aes(x = Date, y = Median, ymin = HPDLo95, ymax = HPDHi95, colour = Protein, fill = Protein)) +
	geom_rect(data = treeHeightSky, inherit.aes = F, aes(fill = Subgroup, colour= Subgroup, xmin = HPDHi, xmax = HPDLo, ymin = 0, ymax = Inf), lty = 2, show.legend = F, alpha = 0.25) +
	geom_rect(inherit.aes = F, data = seasons, aes(xmin = Start, xmax = End, ymin = 0, ymax = Inf), colour = NA, fill = "grey80", alpha = 0.5) +
	geom_ribbon(alpha = 0.25, colour = NA) +
	geom_line() +
	scale_fill_manual(values = colourSubtype, "Subgroup") +
	scale_colour_manual(values = colourSubtypeLine, "Subgroup") +
	#facet_wrap(facets = "Protein") +
	#geom_hline(yintercept = 1, lty = 2) +
	scale_x_date(breaks = breaks_pretty(n = 10), limits = c(as.Date("2001-01-01"), as.Date("2023-06-01"))) +
	scale_y_log10(labels = label_comma()) +
	guides(y = guide_axis_logticks()) +
	theme_classic() +
	coord_cartesian(xlim = c(as.Date("2003-01-01"),as.Date("2023-03-01"))) +
	theme(legend.position = "bottom",legend.title.position = "top", axis.text.x  = element_text(angle = 45, hjust = 1, vjust = 1)) +
	ylab(TeX("$N_e$")) +
	xlab("Date") 

rsvaNeWGS[[1]] |> bind_rows(rsvbNeWGS[[1]]) |> write.table("Results/SkygridNE.tab", sep = "\t", row.names = F, quote = F)
#ggsave("Figures/SkyGridPlot.svg", wgsPlot, width = 6, height = 4)

##### BDSKY Analysis ####
## RSV-A
rsvaBDSKYfiles <- list.files(path, pattern = ".*RSVA_BDSKY.*Six.*.log.gz", recursive = T, full.names = T)
rsvaSkyline <- BeastLogAnalysis(rsvaBDSKYfiles, "RSV-A", diagPlotting = T, plotting =F, burnInPeriod = 6e6)
#rsvaSkylineRe <- ReCalculator(rsvaSkyline, datesSeqs, partitionNames = "RSV-A")[[1]] |> mutate(Subgroup = "RSV-A")
rsvaSkylineReDistinct <- bdskyReCalculator(rsvaSkyline$Summarized$`RSV-A`, mrsds["RSV-A"]) |> mutate(Subgroup = "RSV-A")

# RSV-B
rsvbBDSKYfiles <- list.files(path, pattern = ".*RSVB_BDSKY.*Six.*..log.gz", recursive = T, full.names = T)
rsvbSkyline <- BeastLogAnalysis(rsvbBDSKYfiles, "RSV-B", diagPlotting = T, plotting =F, burnInPeriod = 6e6)
#rsvbSkylineRe <- ReCalculator(rsvbSkyline, datesSeqs, partitionNames = "RSV-B")[[1]] |> mutate(Subgroup = "RSV-B")
rsvbSkylineReDistinct <- bdskyReCalculator(rsvbSkyline$Summarized$`RSV-B`, mrsds["RSV-B"]) |> mutate(Subgroup = "RSV-B")

# Now to plot the results
#continuousPlot <- rsvaSkylineRe |> bind_rows(rsvbSkylineRe) |>
#	ggplot(aes(x = Date, y = Median, ymin = HPDLo95, ymax = HPDHi95, fill = Subgroup, colour = Subgroup)) +
#	theme_classic() +
#	geom_hline(yintercept = 1, lty =2) +
#	geom_ribbon(colour = NA, alpha = 0.5) +
#	geom_line() +
#	scale_colour_manual(values = colourSubtypeLine) +
#	scale_fill_manual(values = colourSubtype) +
#	scale_x_datetime(breaks = breaks_pretty(20)) +
#	scale_y_continuous(breaks = extended_breaks(10)) +
#	ylab(TeX("$R_t$")) +
#	xlab("Date") +
#	theme(legend.position = "bottom", legend.title.position = "top", axis.text.x = element_text(angle = 45, hjust =1, vjust = 1))

finalStep <- rsvaSkylineReDistinct |> bind_rows(rsvbSkylineReDistinct) |> group_by(Subgroup) |> filter(End == max(End))
distinctPlot <- rsvaSkylineReDistinct |> bind_rows(rsvbSkylineReDistinct) |>
	ggplot(aes(x = Start, xend = End, xmin = Start, xmax = End, y = Median, ymin = HPDLo, ymax = HPDHi, colour = Subgroup, fill = Subgroup)) +
	theme_classic() +
	scale_x_datetime(breaks = breaks_pretty(10)) +
	scale_y_continuous(breaks = extended_breaks(n = 10)) +
	scale_fill_manual(values = colourSubtype) +
	scale_colour_manual(values = colourSubtypeLine) +
	#coord_cartesian(xlim = c(as.Date("2014-01-01"), as.Date("2023-12-31"))) +
	geom_hline(yintercept = 1, lty =2) +
	geom_vline(xintercept = as.Date("2021-10-01"), lty = 2) +
	facet_wrap(facets = "Subgroup") +
	#geom_smooth(se = F, alpha = 0.25, lty = 2) +
	geom_rect(colour = NA, alpha = 0.5) +
	geom_step() +
	geom_segment(data = finalStep) +
	ylab(TeX("$R_t$")) +
	xlab("Date") +
	theme(legend.position = "bottom", legend.title.position = "top", axis.text.x = element_text(angle = 45, hjust =1, vjust = 1))

#ggarrange(distinctPlot, wgsPlot, common.legend = T, legend = "bottom", align = "hv", labels = "auto", nrow = 2)
#ggsave("Figures/UpdatedBDSKY.svg", distinctPlot, width = 6, height = 4)
#
### BDMM Analysis ####
# RSV-A
files <- list.files(path, pattern = ".*RSVA-BDMM.*With2021.log.gz", recursive = T, full.names = T) 
rsvaBDMM <- BeastLogAnalysis(files, "RSV-A_BDMM", diagPlotting = F, plotting = F, burnInPeriod = 1e7)
rsvaReBDMM <- bdmmReParsing(rsvaBDMM$Summarized$`RSV-A_BDMM`, mrsds["RSV-A"]) |> mutate(Subgroup = "RSV-A")

#RSV-B
rsvbBDMMfiles <- list.files(path, pattern = ".*RSVB-BDMM.*With2021.log.gz", recursive = T, full.names = T)
rsvbBDMM <- BeastLogAnalysis(rsvbBDMMfiles, "RSV-B_BDMM", diagPlotting =F, plotting = F, burnInPeriod = 1e7)
rsvbReBDMM <- bdmmReParsing(rsvbBDMM$Summarized$`RSV-B_BDMM`, mrsds["RSV-B"]) |> mutate(Subgroup = "RSV-B")

rsvaBDMM$Summarized[[1]] |> filter(grepl("origin|height", Variable)) |> 
	mutate(across(c(Mean, Median, HPDLo, HPDHi), ~ mrsds["RSV-A"] - .x)) |> as.data.frame()

rsvbBDMM$Summarized[[1]] |> filter(grepl("clockRate", Variable)) |>  as.data.frame()

rsvbBDMM$Summarized[[1]] |> filter(grepl("origin|height", Variable)) |> 
	mutate(across(c(Mean, Median, HPDLo, HPDHi), ~ mrsds["RSV-B"] - .x)) |> as.data.frame()

rsvaReBDMM |> bind_rows(rsvbReBDMM) |> 
	group_by(Subgroup) |> summarize(Mean = mean(Median), SD = sd(Median), SE = qnorm(0.95) * SD/sqrt(length(Median)), CIHi = Mean + SE, CILo = Mean - SE) |>
	as.data.frame()

rsvaReBDMM |> bind_rows(rsvbReBDMM) |> select(-c(Variable, Date)) |> select(Subgroup, Start, End, Median, HPDLo, HPDHi) |> 
	write.table("Results/BDMMPrime_Re.tab", row.names = F, quote = F, sep = "\t")

treeHeight <- rsvaBDMM$Summarized[[1]][18,c(5:7)] |> mutate(Subgroup = "RSV-A") |>
	bind_rows(rsvbBDMM$Summarized[[1]][18,c(5:7)] |> mutate(Subgroup = "RSV-B")) |>
	mutate(MRSD = mrsds) |> mutate(Median = MRSD - Median, HPDLo = MRSD - HPDLo, HPDHi = MRSD - HPDHi) |>
	mutate(Median = date_decimal(Median), HPDLo = date_decimal(HPDLo), HPDHi = date_decimal(HPDHi)) |>
	select(Subgroup, HPDLo, HPDHi) 
	#pivot_longer(-Subgroup)


# Plotting the results
finalStep <- rsvaReBDMM |> bind_rows(rsvbReBDMM) |> group_by(Subgroup) |> filter(Date == max(Date))
bdmmPlot <- rsvaReBDMM |> bind_rows(rsvbReBDMM) |> 
	ggplot(aes(x = Start, xend = End, xmin = Start, xmax = End, y = Median, ymin = HPDLo, ymax = HPDHi, colour = Subgroup, fill = Subgroup)) +
	theme_classic() +
	scale_x_date(breaks = breaks_pretty(n = 10), limits = c(as.Date("2003-01-01"), as.Date("2023-06-01"))) +
	scale_y_continuous(breaks = extended_breaks(n = 10)) +
	scale_fill_manual(values = colourSubtype) +
	scale_colour_manual(values = colourSubtypeLine) +
	geom_rect(inherit.aes = F, data = seasons, aes(xmin = Start, xmax = End, ymin = -Inf, ymax = Inf), colour = NA, fill = "grey80", alpha = 0.5) +
	geom_hline(yintercept = 1, lty =2) +
	geom_rect(data = treeHeight, inherit.aes = F, aes(fill = Subgroup, colour= Subgroup, xmin = HPDHi, xmax = HPDLo, ymin = -Inf, ymax = Inf), lty = 2, show.legend = F, alpha = 0.25) +
	#facet_wrap(facets = "Subgroup") +
	#geom_smooth(se = F, alpha = 0.25, lty = 2) +
	geom_rect(colour = NA, alpha = 0.25) +
	geom_step() +
	geom_segment(data = finalStep) +
	ylab(TeX("$R_t$")) +
	xlab("Date") +
	theme(legend.position = "bottom", axis.text.x = element_blank(), legend.title.position = "top", axis.title.x  = element_blank())

#ggarrange(bdmmPlot, wgsPlot, common.legend = T, legend = "bottom", labels = "auto", align = "hv", nrow = 2)

#ggsave("Figures/BDMMSkygrid.svg", width = 9, height= 6)
#
#ggsave("Figures/BDMM.svg",bdmmPlot + theme(axis.text.x = element_text()), width = 6, height = 4)
#ggsave("Figures/Ne.svg",wgsPlot, width = 6, height = 4)

# Plotting the infections
files <- list.files(path, pattern = ".*RSVA-BDMM.*With2021.*.traj.gz", recursive = T, full.names = T) 
rsvaBDMMTraj <- bdmmTrajectoryParsing(files, 13, mrsds["RSV-A"], burnin = 1e7)

files <- list.files(path, pattern = ".*RSVB-BDMM.*With2021.*.traj.gz", recursive = T, full.names = T) 
rsvbBDMMTraj <- bdmmTrajectoryParsing(files, 13, mrsds["RSV-B"], 1e7)

trajPlotLog <- rsvaBDMMTraj |> mutate(Subgroup = "RSV-A") |> bind_rows(rsvbBDMMTraj |> mutate(Subgroup = "RSV-B")) |>
	ggplot(aes(x = age, y = med, ymin = low, ymax = hi, fill = Subgroup, colour = Subgroup)) +
	theme_classic() +
	geom_rect(inherit.aes = F, data = seasons, aes(xmin = Start, xmax = End, ymin = 0, ymax = Inf), colour = NA, fill = "grey80", alpha = 0.5) +
	geom_ribbon(alpha = 0.25, colour = NA) +
	geom_line() +
	ylab("Modelled\nInfections") +
	xlab("Date") +
	#facet_wrap("Subgroup") +
	scale_x_date(breaks = breaks_pretty(n = 10), limits = c(as.Date("2003-01-01"), as.Date("2023-06-01"))) +
	scale_y_log10(labels = label_comma(),guide = "axis_logticks") +
	scale_fill_manual(values = colourSubtype) +
	scale_colour_manual(values = colourSubtypeLine) +
	theme(legend.position = "bottom", axis.text.x = element_blank(), legend.title.position = "top", axis.title.x  = element_blank()) 

#rsvaBDMMTraj |> mutate(Subgroup = "RSV-A") |> bind_rows(rsvbBDMMTraj |> mutate(Subgroup = "RSV-B")) |> 
#	write.table(file = "Results/PopTraj.tab", sep = "\t", row.names = F, quote = F)

ggarrange(bdmmPlot, trajPlotLog, wgsPlot,  common.legend = T, legend = "bottom", labels = "auto", align = "hv", nrow = 3)
ggsave("Figures/Fig3_Inf.svg", width = 9, height = 6)

#ggsave("Figures/BDMM_traj.svg",trajPlotLog + theme(axis.text.x = element_text()), width = 6, height = 4)

#### Comparison of BDSKY vs BDMM ####
finalStep <- rsvbReBDMM |> bind_rows(rsvaReBDMM) |> mutate(Analysis = "BDMM") |> 
	bind_rows(rsvbSkylineReDistinct |> bind_rows(rsvaSkylineReDistinct) |>
	mutate(Analysis = "BDSKY") |> select(-c(ESS, Mean, SD))) |> 
	group_by(Analysis, Subgroup) |> filter(End == max(End))

bdmmvbdsky <- rsvbReBDMM |> bind_rows(rsvaReBDMM) |> mutate(Analysis = "BDMM") |> 
	bind_rows(rsvbSkylineReDistinct |> bind_rows(rsvaSkylineReDistinct) |>
	mutate(Analysis = "BDSKY") |> select(-c(ESS, Mean, SD))) |> 
	ggplot(aes(x = Start, xend = End, xmin = Start, xmax = End, y = Median, ymin = HPDLo, ymax = HPDHi, colour = Subgroup,
		   fill = Subgroup, lty = Analysis)) +
	theme_classic() +
	scale_x_date(breaks = breaks_pretty(n = 10)) +
	scale_y_continuous(breaks = extended_breaks(n = 10)) +
	scale_fill_manual(values = colourSubtype) +
	scale_colour_manual(values = colourSubtypeLine) +
	geom_rect(inherit.aes = F, data = seasons, aes(xmin = Start, xmax = End, ymin = 0, ymax = Inf), colour = NA, fill = "grey80", alpha = 0.5) +
	geom_hline(yintercept = 1, lty =2) +
	#geom_rect(colour = NA, alpha = 0.5) +
	geom_step() +
	geom_segment(data = finalStep) +
	facet_wrap("Subgroup") +
	ylab(TeX("$R_t$")) +
	xlab("Date") +
	theme(legend.position = "bottom", axis.text.x = element_text(angle = 45, hjust =1, vjust = 1), legend.title.position = "top")
ggsave("Figures/BDSKYvBDMM.svg", width = 9, height = 6)


# How to do different comparisons now...

monthlyData <- rsvbReBDMM |> bind_rows(rsvaReBDMM) |> mutate(Analysis = "BDMM") |> 
	bind_rows(rsvbSkylineReDistinct |> bind_rows(rsvaSkylineReDistinct) |>
	mutate(Analysis = "BDSKY") |> select(-c(ESS, Mean, SD))) |>
	group_by(Analysis, Subgroup) |>
	mutate(Months = interval(Start, End) %/% months(1)) |>
	apply(MARGIN = 1, function(x){
	      dates <- as_datetime(x[3]) |> floor_date("month") - months(0:as.integer(x[10])) 
	      data.frame(Analysis = x[9], Subgroup = x[8], Date = dates, Median = as.numeric(x[5]), HPDLo = as.numeric(x[6]), HPDHi = as.numeric(x[7]))
		#ymd(x[3]) - months(0:as.integer(x[10]))
	}) |> bind_rows() |> as_tibble()

# Note, in cases where there are two values (usually at the boundaries) I'm using the mean to simply things
monthlyData |> group_by(Subgroup, Analysis, Date) |> reframe(Median = Median, HPD = list(range(HPDLo, HPDHi)))

medianComps <- monthlyData |> pivot_wider(id_cols = c(Date, Subgroup), names_from = Analysis, values_from = c(Median, HPDLo, HPDHi), values_fn = mean) |>
	group_by(Date, Subgroup) |> summarize(bdmmvbdsky = Median_BDMM - Median_BDSKY,Signif = ifelse(HPDHi_BDMM < HPDLo_BDSKY | HPDHi_BDSKY < HPDLo_BDMM, T, F)) |>
	filter(!is.na(bdmmvbdsky))


signifPeriods <- split.data.frame(medianComps, medianComps$Subgroup) |> lapply(function(df){
		sig = F
		start = list()
		end = list()
		for(i in 1:length(df$Signif)){
			if(df$Signif[i]){
				if(sig == F){
					start[length(start) + 1] <- df$Date[i] |> decimal_date()
					sig = T
				}else{
					next
				}
			}else if(sig){
				end[length(end) + 1] <- df$Date[i - 1] |> decimal_date()
				sig = F
			}else if(sig == F){
				next
			}
		}

		if(sig){
			end[length(end) + 1]
		}
		df2 <- data.frame(Subgroup = df$Subgroup[1], Start = start |> unlist() |> unname(), End = end |> unlist() |> unname())
		return(df2)
	}) |> bind_rows() |> mutate(Start = date_decimal(Start), End = date_decimal(End))


medianCompsPlot <- medianComps |> filter(!is.na(bdmmvbdsky)) |> ggplot(aes(x = Date, y = bdmmvbdsky, fill = Subgroup, colour = Subgroup, group = Subgroup)) +
	theme_classic() +
	scale_x_date(breaks = breaks_pretty(n = 10)) +
	scale_y_continuous(breaks = extended_breaks(n = 10)) +
	scale_fill_manual(values = colourSubtype) +
	scale_colour_manual(values = colourSubtypeLine) +
	#scale_size_manual(values = c("Significant" = 2, "Insignificant" = 1)) +
	geom_hline(yintercept = 0, lty =2) +
	facet_wrap("Subgroup") +
	geom_rect(data = signifPeriods, inherit.aes = F, colour =NA, aes(fill= Subgroup, ymin = -Inf, ymax = Inf, xmin = Start, xmax = End), alpha = 0.25) +
	geom_line() +
	#geom_point() +
	theme(legend.position = "bottom", axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)) +
	ylab(TeX("$R_{t, BDMM} - R_{t, BDSKY}$"))
	#annotate(geom = "text", x = ymd("2006-06-01"), y = c(0.2,-0.2), label = c("BDMM", "BDSKY"))

ggarrange(bdmmvbdsky, medianCompsPlot, nrow = 2, labels = "auto")
ggsave("Figures/BDMMvBDSKY.svg", width = 9, height = 6)

tmp <- monthlyData |> distinct() |> pivot_wider(id_cols = c(Date, Subgroup), names_from = Analysis, values_from = Median, values_fn = mean)  |>
	filter(!is.na(BDSKY))

tmp |> lm(formula = BDMM ~ BDSKY * Subgroup) |> summary()

tmp |> ggplot(aes(x = BDSKY, y = BDMM, colour = Subgroup)) +
	theme_classic() +
	geom_abline(lty = 2) +
	geom_point() +
	geom_smooth(se = F, method = "lm") +
	scale_colour_manual(values = colourSubtypeLine) +
	scale_y_continuous(breaks = extended_breaks(10)) +
	scale_x_continuous(breaks = extended_breaks(10)) +
	theme(legend.position = "bottom")

split.data.frame(tmp, f = tmp$Subgroup) |> lapply(function(x){
							  y <- x |> as.data.frame()
							  cor.test(y$BDMM, y$BDSKY)
	})

