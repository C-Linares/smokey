

#=============================================================================
# Script Name:    smokey.R
# Purpose:        build smokey data base and visualize
#
# Version:        1
#
# Author:         Carlos Linares
# Collaborator:   
# Created:        2026-04-10
# Contact:        carlosgarcialina@u.boisestate.edu
#
# Notes:
#   - original data stored at the barber lab BSU 
#
# Inputs:
# - paths to data
#
# Outputs:
#   - data bases cleaned for analysis
# =============================================================================
# 

# libraries ---------------------------------------------------------------

if(!require("pacman")) install.packages("pacman")
pacman::p_load(
  "tidyverse",
  "lubridate",
  "stringr",
  "ggplot2",
  "corrplot",
  "glmmTMB",
  "performance",
  "marginaleffects",
  "DHARMa",
  "sjPlot",
  "patchwork",
  "janitor"
)

# data --------------------------------------------------------------------

# first robomoth data paths

path_bat <- "data/grsm2025_sonobat_output/"   # single file

dates <- read_csv(file = "data/grsm2025_insectID_minibat_dates.csv") %>%
  clean_names() 
glimpse(dates)

# change names in the dates column to match the site names in the bat data base

dates <- dates %>%
  mutate(
    site_code = recode(
      minibat_name,
      "elkmont_deposition_field_dark_control" = "EDF",
      "tow_string_field_dark_control" = "TSF"    )
  )

# function -----------------------------------------------------------------
# function to read each txt file
read_buzz_file <- function(file) {
  read_tsv(
    file,
    show_col_types = FALSE,
    col_types = cols(.default = col_character())
  ) %>%
    clean_names() %>%
    mutate(
      source_file = basename(file),
      parent_folder = basename(dirname(file)),
      source_path = file
    )
}

# list all .txt files inside all subfolders
bat_files <- list.files(
  path = path_bat,
  pattern = "\\.[Tt][Xx][Tt]$",# chatches both .txt and .TXT
  full.names = TRUE,
  recursive = TRUE
)

length(bat_files)
head(bat_files)

# read all files and combine into one data frame

bat_db <- purrr::map_dfr(bat_files, read_buzz_file)

glimpse(bat_db)


# site 

# we create a site column by extracting the  path column name, which contains the site information

bat_db <- bat_db %>%
  mutate(
    site = stringr::str_extract(
      path,
      "[^\\\\]+(?=\\\\[0-9]+_\\d{8}_\\d{8}\\\\)"
    )
  )

# site code for 3 letters

bat_db <- bat_db %>%
  mutate(
    site_code = recode(
      site,
      "Elkmont_Deposition_Field_Dark_Control" = "EDF",
      "Tow_String_Field_Dark_Control" = "TSF",
      .default = site
    )
  )


# the spp_accp column has compound names on it. I don't know why but when being processed this must have been set wrong. to fix it I want to create a new sp column takin in consideraton just firet sp coded before the "/"

bat_db <- bat_db %>%
  mutate(
    sp = str_extract(spp_accp, "^[^/]+")
  )

unique(bat_db$sp)

# remove NAs

bat_db <- bat_db %>%
  filter(!is.na(sp))

# filter out HiF 
bat_db <- bat_db %>%
  filter(sp != "HiF")

# Create a date and time column. 

bat_db <- bat_db %>%
  mutate(
    date_str = stringr::str_extract(filename, "\\d{8}(?=_)"),
    time_str = stringr::str_extract(filename, "(?<=_)\\d{6}")
  )

bat_db <- bat_db %>%
  mutate(
    date = lubridate::ymd(date_str),
    time = hms::as_hms(
      paste0(
        substr(time_str, 1, 2), ":",
        substr(time_str, 3, 4), ":",
        substr(time_str, 5, 6)
      )
    )
  )

# join by date with the dates database to have the date lights changed at each site. 

str(dates)

dates_clean <- dates %>%
  mutate(
    day_light_change = dmy(day_light_change)
  ) %>%
  distinct(site_code, day_light_change, light_treatment)

dates_clean %>%
  count(site_code)

# join the clean table with the bat_db
bat_db <- bat_db %>%
  left_join(dates_clean, by = "site_code")

# create the before/after column and change day for when observations ocurre on the change day 
bat_db <- bat_db %>%
  mutate(
    treatment_period = case_when(
      date < day_light_change ~ "before",
      date > day_light_change ~ "after",
      date == day_light_change ~ "change_day",
      TRUE ~ NA_character_
    )
  )

# tally before and after by treatment 

table(bat_db$light_treatment, bat_db$treatment_period)
table(bat_db$site_code, bat_db$treatment_period)
# graphs ------------------------------------------------------------------

bat_sum <- bat_db %>%
  count(site_code, sp, name = "n_calls")

# Now we want to create a visualization

# i want to see number of calls by species in the spp_accp column by site in the x axis 

ggplot(bat_db, aes(x = site_code, fill = sp)) +
  geom_bar(position = "dodge") +
  labs(
    title = "Number of Calls by Species and Site",
    x = "Site",
    y = "Number of Calls",
    fill = "Species"
  ) +
  facet_wrap(~ sp) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )


ggplot(bat_sum, aes(x = site_code, y = n_calls)) +
  geom_col() +
  facet_wrap(~ sp, scales = "free_y") +
  labs(
    title = "Bat Call Activity by Species Across Sites",
    x = "Site",
    y = "Number of Calls"
  ) +
  theme_bw()


ggplot(bat_sum, aes(x = site_code, y = sp, fill = n_calls)) +
  geom_tile() +
  scale_fill_viridis_c(trans = "log1p") +
  labs(
    title = "Bat Activity Across Sites",
    x = "Site",
    y = "Species",
    fill = "Calls (log scale)"
  ) +
  theme_bw()



# first we merge the change day into after

bat_plot <- bat_db %>%
  filter(treatment_period %in% c("before", "after"))

bat_plot <- bat_db %>%
  mutate(
    treatment_period = if_else(treatment_period == "change_day", "after", treatment_period)
  )


#summarize counts

bat_sum <- bat_plot %>%
  count(treatment_period, site_code, sp, name = "n_calls")
  
bat_sum <- bat_sum %>%
  mutate(
    treatment_period = factor(treatment_period, levels = c("before", "after"))
  )

bat_plot <- bat_db %>%
  mutate(
    treatment_period = stringr::str_trim(treatment_period),
    treatment_period = tolower(treatment_period)
  ) %>%
  filter(treatment_period %in% c("before", "after"))

bat_sum <- bat_plot %>%
  count(treatment_period, site_code, sp, name = "n_calls")


bat_sum %>%
  count(sp, site_code, treatment_period) %>%
  filter(n > 1)

ggplot(
  bat_sum %>% filter(sp == "Luso"),
  aes(x = site_code, y = n_calls, fill = treatment_period)
) +
  geom_col(position = position_dodge(width = 0.9)) +
  geom_text(
    aes(label = treatment_period),
    position = position_dodge(width = 0.9),
    vjust = -0.3,
    size = 3
  ) +
  theme_bw()


ggplot(bat_sum, aes(x = site_code, y = n_calls)) +
  geom_col() +
  facet_grid(treatment_period ~ sp, scales = "free_y") +
  labs(
    title = "Bat Call Activity by Species Across Sites",
    x = "Site",
    y = "Number of Calls"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )


ggplot(bat_plot, aes(x = site_code, fill = sp)) +
  geom_bar(position = "dodge") +
  facet_wrap(~ treatment_period) +
  labs(
    title = "Bat Calls by Species Before and After Treatment",
    x = "Site",
    y = "Number of Calls",
    fill = "Species"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )
  

ggplot(bat_sum, aes(x = site_code, y = sp, fill = n_calls)) +
  geom_tile() +
  facet_wrap(~ treatment_period) +
  scale_fill_viridis_c(trans = "log1p") +
  labs(
    title = "Bat Activity Across Sites Before and After Treatment",
    x = "Site",
    y = "Species",
    fill = "Calls (log scale)"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )


# side by side sp 

ggplot(bat_sum, aes(x = site_code, y = n_calls, fill = treatment_period)) +
  geom_col(position = "dodge") +
  facet_wrap(~ sp, scales = "free_y") +
  labs(
    title = "Bat Call Activity Before and After Treatment",
    x = "Site",
    y = "Number of Calls",
    fill = "Period"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )


# improved side by side
ggplot(bat_sum, aes(x = site_code, y = n_calls, fill = treatment_period)) +
  geom_col(position = "dodge") +
  facet_wrap(~ sp, scales = "free_y", ncol = 4) +
  labs(
    title = "Bat Call Activity Before and After Treatment",
    x = "Site",
    y = "Number of Calls",
    fill = "Period"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 10),
    axis.title = element_text(size = 12),
    strip.text = element_text(size = 14, face = "bold"),   # species labels
    plot.title = element_text(size = 16, face = "bold"),
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 11)
  )

bat_plot <- bat_db %>%
  filter(treatment_period %in% c("before", "after")) %>%
  mutate(
    treatment_period = factor(treatment_period, levels = c("before", "after"))
  )

bat_sum <- bat_plot %>%
  count(treatment_period, site_code, sp, name = "n_calls")

ggplot(bat_sum, aes(x = site_code, y = n_calls)) +
  geom_col() +
  facet_grid(treatment_period ~ sp, scales = "free_y") +
  labs(
    title = "Bat Call Activity by Species Across Sites",
    x = "Site",
    y = "Number of Calls"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

bat_sum %>%
  filter(sp == "Cora", site_code == "SN")

bat_sum %>%
  filter(sp == "Luso", site_code == "SN")
unique(bat_sum$treatment_period)




# insect data  ------------------------------------------------------------


bugs<- read_csv("data/grsm2025_insectID.csv") %>%
  clean_names()

glimpse(bugs)
unique(bugs$minibat_name)


# 1. clean bugs table
bugs_clean <- bugs %>%
  filter(!is.na(minibat_name)) %>%
  filter(!str_to_lower(minibat_name) %in% c("n/a", "na", "")) %>%
  rename(site_code = minibat_name) %>%
  mutate(
    date_deployed  = dmy(str_replace_all(date_deployed, "\\.", "")),
    date_collected = dmy(str_replace_all(date_collected, "\\.", ""))
  )

# check that site codes look right
unique(bugs_clean$site_code)


dates_clean2 <- dates_clean %>%
  distinct(site_code, day_light_change, light_treatment)

# join the treatment-change date with bug data 

bugs_clean <- bugs_clean %>%
  left_join(
    dates_clean2 %>% select(site_code, day_light_change),
    by = "site_code"
  ) %>%
  mutate(
    treatment_period = case_when(
      date_deployed < day_light_change  ~ "before",
      date_deployed >= day_light_change ~ "after",
      TRUE ~ NA_character_
    )
  )


bugs_long <- bugs_clean %>%
  pivot_longer(
    cols = hemiptera:unknown,
    names_to = "taxon",
    values_to = "n"
  )


bugs_sum <- bugs_long %>%
  group_by(site_code, treatment_period, taxon) %>%
  summarise(
    n = sum(n, na.rm = TRUE),
    .groups = "drop"
  )

# remove blattodea isopoda and mecoptera
bugs_sum <- bugs_sum %>%
  filter(!taxon %in% c("blattodea", "isopoda", "mecoptera"))

ggplot(bugs_sum, aes(x = site_code, y = n, fill = treatment_period)) +
  geom_col(position = "dodge") +
  facet_wrap(~ taxon, scales = "free_y") +
  labs(
    title = "Insect Abundance Before and After Treatment",
    x = "Site",
    y = "Number of Individuals",
    fill = "Period"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text = element_text(size = 13, face = "bold")
  )
