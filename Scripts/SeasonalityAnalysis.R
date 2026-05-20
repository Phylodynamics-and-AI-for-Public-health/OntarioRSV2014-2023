#RSV Subtype of sequences samples vs case count data 
library(ggplot2)
library(readxl)
library(dplyr)
library(tidyr)
library(lubridate)
library(scales)
library(mgcv)
library(ggpubr)
library(emmeans)

#### Functions ####
seasonCalc <- function(year, week){
	if(week >= 30){
		season = paste0(year - 2000, "/",year - 1999)
	}else{
		season = paste0(year - 2001, "/",year - 2000)
	}
}

#### Loading in the Data ####
rsv_data = read_xlsx('../Data/RSV_dataset_dates_clades.xlsx') |> 
	mutate(Date = as.Date(Date))

ON_data = read_xlsx('../Data/ontario_rsv_data.xlsx') |>
	mutate(Date = as.Date(Date)) |> mutate(Percent_pos = Percent_pos)

# Define the start and end dates
start_date <- as.Date("2014-09-01")  # Start of dataset
end_date <- as.Date("2023-04-01")    # End at March 2023

#colours <- c("grey", "#F0454B", "#3193CC", "#B975B7", "#39B54A", "#FCAF17", "#F03093")
colours <- c("15/16" ="#C1B28F", "16/17" = "#49A7A2", "17/18" = "#3193CC", "18/19" = "#B975B7", "19/20" = "#39B54A", "20/21" = "grey", "21/22" = "#F0454B", "22/23" = "#FCAF17")

#### Making the plot ####
fig1 <- ggplot(rsv_data, aes(x = Date, fill = Subtype)) +
  theme_classic() +
  geom_histogram(binwidth = 32, position = "stack", colour="white", lwd = 0.5) +
  geom_area(data = ON_data, inherit.aes = F, aes(x = Date, y = Percent_pos), fill = "grey", colour = "black", size = 0.3, alpha = 0.5) +
  scale_fill_manual(values = c("RSV-A" = "#F76C5E", "RSV-B" = "#586BA4"), "Subgroup") + # Set custom colors
  scale_colour_manual(c("Percent Positivity" = "black"), "") +
  scale_x_date(date_breaks = "6 months", date_labels = "%b %Y") +
  scale_y_continuous(
    name = "F(RSV Genomes)", 
    #limits = c(0, 0.25),  # Set primary y-axis limits
    breaks = extended_breaks(),  # Increments of 5
    sec.axis = sec_axis(~./100, name = "P(Positivity)",  breaks = extended_breaks())  # Secondary y-axis
  ) + 
	theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1), legend.position = "bottom", legend.title.position = "top") 

#ggsave("../../Figures/Figure1.svg", width = 9, height = 6)

#### Modeling the seasonal trajectories  ####
# Preparing the data

ON_data_modeling <- ON_data |> mutate(Year = epiyear(Date), Week = epiweek(Date), Percent_pos = Percent_pos/100) |> tibble()

ON_data_modeling$Season <- ON_data_modeling |> apply(MARGIN = 1, function(x){
				  seasonCalc(as.integer(x[6]), as.integer(x[7]))
  })
ON_data_modeling <- ON_data_modeling |> 
	mutate(Week = factor(Week, levels = c(30:52,1:29), ordered = T), Season = factor(Season)) |>
	mutate(Pandemic = ifelse(Year <= 2020, "Pre", "Post"), Pandemic = factor(Pandemic, levels = c("Pre", "Post"))) |>
	mutate(WeekModel = as.integer(Week))


list(ON_data_modeling) |> lapply(function(df){
	df2 <- data.frame(Season = df$Season, Pandemic = df$Pandemic, Week = df$Week, WeekModel = df$WeekModel, Percent_pos = df$Percent_pos, Diff =  c(0,diff(df$Percent_pos)))
  }) |> bind_rows() |>
	ggplot(aes(x = Week, y = Diff, group = Season, colour = Season, fill = Season)) +
	geom_rect(aes(xmin = 6, xmax =  38, ymin = -Inf, ymax = Inf), fill = "grey90", colour = NULL) +
	geom_hline(yintercept = 0, lty = 2, colour = "black") +
	geom_point( pch = 1) +
	scale_x_discrete(breaks = c(10,20,30,40,50)) +
	geom_smooth() +
	#scale_y_continuous(breaks = extended_breaks(3), limits = c(0,0.25)) +
	scale_fill_manual(values = colours) +
	scale_colour_manual(values = colours) +
	facet_wrap("Season") +
	theme_classic() +
	ylab("P(Positivity)") +
	theme(legend.position = "none", legend.title.position = "top")

ggsave("../Figures/PercPosDiff.svg", width = 6, height = 4)

# Making the model
gamAltogether <- gam(Percent_pos ~ Season + s(WeekModel, k = 21, bs = "ad") + s(WeekModel, by = Season, k = 21, bs = "ad"), family = "quasibinomial",
		     weights = ON_data_modeling |> filter(Week != 53) |> pull("Total number of tests") |> unlist(),
		     data = ON_data_modeling |> filter(Week != 53))

summary(gamAltogether)
anova(gamAltogether)

# Pulling out the predictions
predictedAll <- predict(gamAltogether, type = "response", se = T)

altogetherRegression <- ON_data_modeling |> filter(Week != 53) |>
	mutate(regLine = predictedAll$fit, regCILo = regLine - qnorm(0.95) * predictedAll$se.fit, regCIHi = regLine + qnorm(0.95) * predictedAll$se.fit) 

# We probably want to see where the modeled maximum for each season is
maxRegressionValues <- altogetherRegression |> group_by(Season) |> filter(regLine == max(regLine))

sfig1 <- altogetherRegression |>
	ggplot(aes(x = Week, group = Season, colour = Season, fill = Season)) +
	geom_rect(aes(xmin = 19, xmax =  32, ymin = -Inf, ymax = Inf), fill = "grey90", colour = NULL) +
	geom_hline(yintercept = 0, lty = 2, colour = "black") +
	geom_point(aes(y = Percent_pos), pch = 1) +
	geom_ribbon(aes(ymin = regCILo, ymax = regCIHi), colour = NA, alpha = 0.25) +
	geom_line(aes(y = regLine)) +
	geom_segment(data = maxRegressionValues, aes(xend = Week, y = 0, yend = regLine), lty = 2) +
	scale_x_discrete(breaks = c(10,20,30,40,50)) +
	scale_y_continuous(breaks = extended_breaks(3), limits = c(0,0.25)) +
	scale_fill_manual(values = colours) +
	scale_colour_manual(values = colours) +
	facet_wrap("Season") +
	theme_classic() +
	ylab("P(Positivity)") +
	theme(legend.position = "none", legend.title.position = "top")
ggsave("../Figures/SupFig1.svg",sfig1, width = 6, height = 4)

fig1b <- altogetherRegression |>
	ggplot(aes(x = Week, group = Season, colour = Season, fill = Season)) +
	geom_hline(yintercept = 0, lty = 2, colour = "grey") +
	#geom_point(aes(y = Percent_pos), pch = 1) +
	geom_rect(aes(xmin = 19, xmax =  32, ymin = -Inf, ymax = Inf), fill = "grey90", colour = NULL) +
	geom_ribbon(aes(ymin = regCILo, ymax = regCIHi), colour = NA, alpha = 0.25) +
	geom_line(aes(y = regLine)) +
	#geom_segment(data = maxRegressionValues, aes(xend = Week, y = 0, yend = regLine), lty = 2) +
	scale_x_discrete(breaks = c(10,20,30,40,50)) +
	scale_y_continuous(breaks = extended_breaks(3)) +
	scale_fill_manual(values = colours) +
	scale_colour_manual(values = colours) +
	theme_classic() +
	ylab("P(Positivity)") +
	theme(legend.position = "bottom", legend.title.position = "top")

# Pulling out the effects
confint <- confint.default(gamAltogether)
confint1sigma <- confint.default(gamAltogether, level = 0.66)

coefDF <- confint |> data.frame() |> mutate(Coef = rownames(confint)) |> 
	left_join(confint1sigma |> data.frame() |> mutate(Coef = rownames(confint1sigma))) |>
	tibble() |>
	rename(CILo = `X2.5..`, CIHi = `X97.5..`) |>
	rename(CILo66 = `X17..`, CIHi66 = `X83..`) |>
	mutate(Mean = coef(gamAltogether)) 

# Plotting the seasonal effects
#emmeans(gamAltogether, spec = "Season", by = "WeekModel") |> cld(alpha = 0.05, Letters = LETTERS) |>
#	ggplot(aes(x = Season, xmax = Season, y = emmean, ymin = lower.CL, ymax = upper.CL, colour = Season)) +
#	theme_classic() +
#	geom_hline(yintercept = 0, lty = 2, colour = "grey") +
#	#geom_segment(aes(y = CILo, yend = CIHi)) +
#	geom_text(aes(label = .group), nudge_x = 0.25, check_overlap = T, show.legend = F) +
#	geom_point(size = 2) +
#	geom_errorbar(width = 0.125) +
#	scale_colour_manual(values = colours) +
#	xlab("Season") +
#	ylab("Log-Odds") +
#	theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))

additivePlot <- coefDF |> filter(grepl("Season|Intercept", Coef), !grepl(":", Coef)) |> 
	mutate(Effect = ifelse(grepl("Week", Coef), "Season:s(Week)", "Season"), 
	       Coef = gsub("Season|:.*|_1","",Coef), Coef = gsub("D","/", Coef)) |>
	#filter(Coef != "20/21")  |> 
	mutate(CIHi = replace(CIHi, Coef == "(Intercept)", CIHi - Mean),
	       CILo = replace(CILo, Coef == "(Intercept)", CILo - Mean),
	       CIHi66 = replace(CIHi66, Coef == "(Intercept)", CIHi66 - Mean),
	       CILo66 = replace(CILo66, Coef == "(Intercept)", CILo66 - Mean),
	       Mean = replace(Mean, Coef == "(Intercept)", Mean - Mean),
	       Coef = gsub("\\(Intercept\\)", "15/16", Coef)) |>
	ggplot(aes(x = Coef, xmax = Coef, y = Mean, ymin = CILo, ymax = CIHi, colour = Coef)) +
	theme_classic() +
	geom_hline(yintercept = 0, lty = 2, colour = "grey") +
	#geom_segment(aes(y = CILo, yend = CIHi)) +
	geom_point(size = 2) +
	geom_errorbar(width = 0.125) +
	scale_colour_manual(values = colours) +
	xlab("Season") +
	ylab("Log-Odds") +
	theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))


#emtrends(gamAltogether, "Season", var = "WeekModel") |> cld()

#coefDF |> filter(grepl(":", Coef)) |> separate(Coef, into = c("Coef", "Knot"), sep = "\\.") |>
#	mutate(Coef = gsub("Season|.*:","",Coef), Knot = as.integer(Knot),
#	       Signif = ifelse(CILo > 0 | CIHi < 0, "*", NA)) |>
#	filter(Coef != "20/21") |>
#	ggplot(aes(x = Coef, y = Mean, ymin = CILo, ymax = CIHi,
#		   colour = Coef, group = Coef)) +
#	theme_classic() +
#	geom_hline(yintercept = 0, lty = 2, colour = "grey") +
#	geom_point() +
#	geom_text(aes(label = Signif), nudge_x = 0.25, check_overlap = T, show.legend = F) +
#	geom_errorbar(width = 0.25) +
#	facet_wrap("Knot") +
#	scale_colour_manual(values = colours, "Season") +
#	guides(alpha = guide_none()) +
#	theme(legend.position = "bottom", axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)) +
#	xlab("") +
#	ylab("Smoothing Coefficient")
#ggsave("../Figures/KnotFig.svg", width = 9, height = 6)

#gamAltogether$smooth[[1]]$knots



tmp <- ggarrange(fig1b, additivePlot, labels = c("b", "c"), align = "hv", common.legend = T, legend = "bottom")
ggarrange(fig1,tmp, ncol = 1, labels = "a", label.y = 1.025)
ggsave("../Figures/Figure1.svg", width = 9, height = 6)

ggsave("../Figures/Figure1bc.svg", tmp, width = 6, height = 4)
ggsave("../Figures/Figure1a.svg", fig1, width = 9, height = 6)
coefDF |> select(Coef, CILo, Mean, CIHi) |> write.table("../Results/ModelingCoefficients.tab", sep = "\t", quote = F, row.names = F)
