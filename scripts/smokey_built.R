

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
