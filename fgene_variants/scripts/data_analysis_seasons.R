## merging dataframes with location and variant info 
# (relative to netherlands 2013 samples)
# using seasons as time intervals instead of years for data summaries




#setwd("~/RSVpaper")
library(tidyverse)
library(lubridate)

rsva_dates <- read_delim("rsva_dates.txt", skip = 1, 
                         col_names = c("ID", "date")) |>
  mutate(Season  =sapply(date, function(x){if_else(month(x) >= 9,
                                                   paste(year(x),year(x) + 1, sep = "/"),
                                                   paste(year(x) - 1, year(x), sep = "/"))}))

rsvb_dates <- read_delim("rsvb_dates.txt", skip = 1, 
                         col_names = c("ID", "date"))  |>
  mutate(Season  =sapply(date, function(x){if_else(month(x) >= 9,
                                                   paste(year(x),year(x) + 1, sep = "/"),
                                                   paste(year(x) - 1, year(x), sep = "/"))}))

rsva_vars <- read_delim("rsva_KX_vars.txt", col_names = c("ID","mut")) |> 
  filter(!str_detect(mut, "-")) |> 
  filter(!str_detect(mut, "\\*")) |> 
  filter(!str_detect(mut, "X"))
#

rsvb_vars <- read_delim("rsvb_KX_vars.txt", col_names = c("ID","mut")) |>
  filter(!str_detect(mut, "-")) |> 
  filter(!str_detect(mut, "\\*")) |> 
  filter(!str_detect(mut, "X"))

## filter to remove indels and X's
#rsva_vars_filt <- rsva_vars 
#rsvb_vars_filt <- rsvb_vars |> filter(!str_detect(mut, "-")) |> filter(!str_detect(mut, "\\*")) |> filter(!str_detect(mut, "X"))


rsva_join <- left_join(rsva_vars, rsva_dates, by = "ID") |>
  mutate(year = lubridate::year(date)) |> 
  mutate(pos  = as.integer(str_extract(mut, "\\d+"))) 

rsvb_join <- left_join(rsvb_vars, rsvb_dates, by  = "ID") |>
  mutate(year = lubridate::year(date)) |> 
  mutate(pos  = as.integer(str_extract(mut, "\\d+")))

### write to csv
write_csv(rsva_join, "rsva_KX_ref.csv")
write_csv(rsvb_join, "rsvb_KX_ref.csv")
#####
# modifying to incl binding site info!
####

# filter out poor sample 
rsva_vars <- rsva_vars |> 
  filter(ID !="ON-SHL-RSV00098")
rsva_join <- rsva_join |>
  filter(ID !="ON-SHL-RSV00098")

## function to annotate sites

annotate_sites <- function(pos) {
  tibble(
    antigenic_site = case_when(
      between(pos, 63, 96)  | between(pos, 195, 227)   ~ "Site0",
      between(pos, 26, 45)  | between(pos, 313, 319) | between(pos, 379, 390)  ~ "Site1",
      between(pos, 254, 277)    ~ "Site2",
      between(pos, 46, 54)  | between(pos, 301, 312) |
        between(pos, 345, 352) | between(pos, 367, 378)       ~ "Site3",
      between(pos, 422, 471)     ~ "Site4",
      between(pos, 55, 62)  | between(pos, 146, 194) |
        between(pos, 287, 300)               ~ "Site5",
      TRUE  ~ NA_character_
    ),
    mab_site = case_when(
      between(pos, 62, 69)  | between(pos, 196, 212) ~ "Nirsevimab",
      between(pos, 254, 277)                         ~ "Palivizumab",
      between(pos, 426, 447)                         ~ "Clesrovimab",
      between(pos, 161,188) ~ "Suptavumab",
      TRUE                                           ~ NA_character_
    )
  )
}

#### group by year, number
rsva_mut_counts <- rsva_join |> 
  filter(ID !="ON-SHL-RSV00098") |> # excess frameshift
  group_by(Season, mut) |>
  summarise(n=n(), .groups = "drop") |>
  mutate(
    pos  = as.integer(str_extract(mut, "\\d+"))
  ) %>%
  bind_cols(annotate_sites(.$pos))

rsvb_mut_counts <- rsvb_join |>
  group_by(Season, mut) |>
  summarise(n = n(), .groups = "drop") |>
  mutate(
    pos  = as.integer(str_extract(mut, "\\d+"))
  ) %>%
  bind_cols(annotate_sites(.$pos))


### dates and samples
## fasta headers
rsva_fai <- read_delim("rsva_f_gene_no_ref.fasta.fai", col_names = c("ID"))
rsvb_fai <- read_delim("rsvb_F_gene_cleaned_no_ref.fasta.fai", col_names = c("ID"))


samples_year_rsva<-rsva_dates |> 
  filter(ID%in%rsva_fai$ID) |>
  #mutate(year = lubridate::year(date)) |> group_by(year) |>
  group_by(Season) |>
  summarise(n=n())
sum(samples_year_rsva$n)
#129 total

samples_year_rsvb<-rsvb_dates |> 
  filter(ID%in%rsvb_fai$ID) |>
  group_by(Season) |>
  summarise(n=n())
sum(samples_year_rsvb$n)
#154 total

## how many have at least one variant (that isnt a del)
one_var_rsva<-rsva_vars |> 
  filter(ID !="ON-SHL-RSV00098") |> select(ID) |> distinct() |> nrow()
one_var_rsva
one_var_rsva/sum(samples_year_rsva$n)
#64.43%

one_var_rsvb<-rsvb_vars |> select(ID) |> distinct() |> nrow()
one_var_rsvb
one_var_rsvb/sum(samples_year_rsvb$n)
#98.70

## unique variants
uniq_rsva<-rsva_vars |> select(mut) |> distinct() |> nrow() # 56

uniq_rsvb<-rsvb_vars |> select(mut) |> distinct() |> nrow() # 80
## summarize by region

antigenic_counts_rsva <-rsva_mut_counts |> filter(!is.na(antigenic_site)) |> 
  select(mut, antigenic_site) |> distinct() |> group_by(antigenic_site) |> 
  summarise(n=n())#|> nrow()
antigenic_counts_rsva
# 14
sum(antigenic_counts_rsva$n)/sum(uniq_rsva)

antigenic_counts_rsvb<-rsvb_mut_counts |> filter(!is.na(antigenic_site)) |> 
  select(mut, antigenic_site) |> distinct() |> group_by(antigenic_site) |> 
  summarise(n=n())
sum(antigenic_counts_rsvb$n)/sum(uniq_rsvb)
#39/80
#48.75

## found together - mab binding sites only
rsva_join  %>% 
  bind_cols(annotate_sites(.$pos)) |>
  filter(!is.na(mab_site)) |>
  group_by(ID, Season, mab_site) |>
  summarise(
    mutations = paste(sort(unique(mut)), collapse = ", "),
    .groups = "drop"
  ) |>
  pivot_wider(
    names_from  = mab_site,
    values_from = mutations
  ) |> View()

rsvb_join %>%
  bind_cols(annotate_sites(.$pos)) |>
  filter(!is.na(mab_site)) |>
  group_by(ID, Season, mab_site) |>
  summarise(
    mutations = paste(sort(unique(mut)), collapse = ", "),
    .groups = "drop"
  ) |>
  pivot_wider(
    names_from  = mab_site,
    values_from = mutations
  ) |> View()


## summary table
rsvb_sites_samples <- rsvb_join %>%  bind_cols(annotate_sites(.$pos)) |>
  #filter(mab_site == "Suptavumab") |>
  filter(!is.na(mab_site)) |>
  group_by(Season,ID,mab_site) |>
  summarise(
    mutations = paste(sort(unique(mut)), collapse = ", "),
    .groups = "drop"
  ) |> 
  group_by(mutations,Season, mab_site) |>
  summarise(n=n())|> 
  left_join(samples_year_rsvb, by = "Season", suffix = c("_var","_samples")) 

rsvb_sites_samples |> mutate(percentage = n_var/n_samples*100) |> View()

rsva_join |>  filter(ID !="ON-SHL-RSV00098") %>% # excess frameshift %>% 
  bind_cols(annotate_sites(.$pos)) |>
  filter(!is.na(mab_site)) |>
  group_by(Season,ID) |>
  summarise(
    mutations = paste(sort(unique(mut)), collapse = ", "),
    .groups = "drop"
  ) |> 
  group_by(mutations,Season) |>
  summarise(n=n())|> View()

