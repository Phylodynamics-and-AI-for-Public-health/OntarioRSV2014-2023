# Genomic epidemiology reveals a pandemic-associated population bottleneck and divergent transmission dynamics of Respiratory Syncytial Virus Subgroups in the Greater Toronto Area, 2014–2023

**NOTE**: The initial sequences downloaded from GISAID are not included in this repository due to the Terms of Use of GISAID. Please see the supplemental data for the list of sequences used in this study

This repository contains all R scripts and metadata required to perform the phylodynamic and genome analyses present in the study. In particular:
 - [Scripts/BeastPlotting.R](Scripts/BeastPlotting.R) will create the Rt, Ne, and modelled infected population plots
   - [Scripts/BDMMPrimeTrajectoryParsing.awk](Scripts/BDMMPrimeTrajectoryParsing.awk) is needed to run the R code
 - [Scripts/FproteinAnalysis.R](Scripts/FproteinAnalysis.R) will perform the variant accumulation analyses
 - [Scripts/HyphyPlotting.R](Scripts/HyphyPlotting.R) will show the results of the selection analyses
 - [Scripts/PhylogeneticPlotting.R](Scripts/PhylogeneticPlotting.R) will make the phylogenetic trees, and
 - [Scripts/SeasonalityAnalysis.R](Scripts/SeasonalityAnalysis.R) will determine the changes in the seasonal trends of RSV

The Beast logfiles, trees, etc. are excluded from the repository due to their size. The XML files, however, are provided so that the analyses can be repeated. Please see the [Beast README](Beast/README.md) for more details about running the phylodynamic analyses.

The genome sequences generated from this study are submitted to Pathoplexus, and are accessible from these DOIs 
SeqSets: RSV-A (https://doi.org/10.62599/PP_SS_2377.1) and RSV-B (https://doi.org/10.62599/PP_SS_2410.1).

