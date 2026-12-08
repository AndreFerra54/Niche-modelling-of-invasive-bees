
### ---- Always run section-0 ---- ###

### ---- For statistical analysis run sections -3, -4, -5 ---- ###

### ---- Sections -1 and -2 cover data preparation ---- ###




# 0 - ENVIRONMENT PREPARATION ----

.start_time <- Sys.time() #Set the clock!

#IF BiocManager and remotes are not present then run all this:
#install.packages("BiocManager", repos = "http://cran.us.r-project.org")
#install.packages("remotes", repos = "http://cran.us.r-project.org")


packages <- c(
  # Operate with data
  "openxlsx", "readxl", "writexl", "dplyr", "tidyr", "tidyverse", "purrr", "tibble",
  "scales", "broom.mixed", "stats", "magrittr", "stringr", "lubridate", "pbapply", "tidytext",
  
  # Occurrence data
  "rgbif", "askpass", "BiocManager", "remotes", "BeeBDC", "galah", 
  
  # Maps and climatic variables
  "terra", "sf", "geodata", "rnaturalearth", "countrycode", "lwgeom",
   "rnaturalearthdata", "geosphere", "rangeBuilder", "rnaturalearthhires",
 
  # Niche modelling
  "ade4", "ecospat",
  
  # Phylogenetic models 
  "phytools", "ape", "phylolm", "MuMIn",
  
  # Plots
  "ggplot2", "viridis", "ggrepel", "patchwork",
  
  # Wake up!
  "beepr", "here" 
)


# Install and load missing packages
install.packages(setdiff(packages, rownames(installed.packages())))
invisible(lapply(packages, library, character.only = T))


# Is the directory correct?
here()


# Create folders
directory <- c("figures", "results", "rawdata")
for(name in directory) {
  if (!dir.exists(name)){
    dir.create(name)
  }else{
    print("dir already exists")
  }
}


### YOU SHOULD NOW BE ABLE TO RUN THE SCRIPT
rm(list = ls())
beep()
cat("Required packages installed, now the script should run.\n\n\n")





#---------------------------------------------------------------------------#





#1 - DOWNLOAD RECORDS ----

##1.1 - GBIF  ----

# Load metadata
metadata <- read.xlsx("Alien-bees.xlsx", sheet = "Metadata")

# Key to search GBIF database

species_list <- metadata$Species #Our species
backbone_results <- name_backbone_checklist(species_list) #GBIF backbone

valid_keys <- backbone_results %>%
  filter(matchType %in% c("EXACT")) %>% #Accept only valid species
  pull(usageKey) %>%
  unique() %>%
  as.integer()

cat(sprintf("Valid species: %d / %d\n", length(valid_keys), length(species_list)))


# User info
usethis::edit_r_environ()
pwd <- askpass("Insert GBIF password")
user <- Sys.getenv("GBIF_USER")
email <- Sys.getenv("GBIF_EMAIL")

download_job <- occ_download(pred_in("taxonKey", valid_keys),
                             format = "SIMPLE_CSV",
                             user = user,
                             pwd = pwd,
                             email = email)

occ_download_wait(download_job)
beep()
rm(pwd)

# Download the ZIP file and import the data
raw_gbif <- occ_download_get(download_job) %>%
  occ_download_import()

cat("Species missing from GBIF:")
setdiff(raw_gbif$species, species_list)



##1.2 - ALA  ----

ala_data <- map_dfr(
  species_list,
  function(sp) {
    cat(sprintf("Downloading: %s\n", sp))
    tryCatch({
      atlasDownloader(
        path      = "rawdata",
        userEmail = "a.ferrari.research@gmail.com",
        atlas     = "ALA",
        ALA_taxon = sp,
        DL_reason = 4
      )
      df <- read.csv("rawdata/ALA_galah_path/galah_download_folder/data.csv")
      df$species_queried <- sp
      df <- mutate(df, across(everything(), as.character))
      return(df)
    },
    error = function(e) {
      warning(sprintf("FAILED: %s — %s", sp, e$message))
      return(NULL)
    })
  }
)

beep()

raw_ala <- ala_data %>%
  mutate(across(c(decimalLatitude, decimalLongitude, year), as.numeric))

rm(ala_data)



##1.3 - Clean and export the data ----

#GBIF
clean_gbif <- raw_gbif %>%
  filter(!is.na(decimalLatitude) & !is.na(decimalLongitude)) %>% # Remove empty coordinates
  filter(!is.na(year)) %>%                                       # Remove empty years
  filter(taxonRank == "SPECIES") %>%                             # Remove un-ID species
  filter(decimalLatitude != 0 | decimalLongitude != 0) %>%       # Remove 0,0 (Null Island)
  select(
    family, genus, species, #Keep the taxonomy
    decimalLatitude, decimalLongitude, countryCode, #Keep the coordinates
  ) %>%
  distinct(species,
           decimalLatitude, decimalLongitude,
           .keep_all = T)   #Remove duplicates: same species, same location, same year

perc <- 100* nrow(clean_gbif) / nrow(raw_gbif)
cat("GBIF records kept: ", nrow(clean_gbif), "Out of:", nrow(raw_gbif), "(", perc, "%)")


#ALA
clean_ala <- raw_ala %>%
  filter(!is.na(decimalLatitude) & !is.na(decimalLongitude)) %>% # Remove empty coordinates
  filter(!is.na(year)) %>%                                       # Remove empty years
  filter(taxonRank == "species") %>%                             # Remove un-ID species
  filter(decimalLatitude != 0 | decimalLongitude != 0) %>%       # Remove 0,0 (Null Island)
  select(
    family, genus, species, #Keep the taxonomy
    decimalLatitude, decimalLongitude, countryCode, #Keep the coordinates
  ) %>%
  distinct(species,
           decimalLatitude, decimalLongitude,
           .keep_all = T)   #Remove duplicates: same species, same location, same year

perc <- 100* nrow(clean_ala) / nrow(raw_ala)
cat("ALA records kept: ", nrow(clean_ala), "Out of:", nrow(raw_ala), "(", perc, "%)")


# Merged database
merged_db <- bind_rows(clean_gbif, clean_ala) %>%
  mutate(
  ) %>%
  mutate(
    lat_round = round(decimalLatitude, 2),
    lon_round = round(decimalLongitude, 2)
  ) %>%
  distinct(species, lat_round, lon_round, .keep_all = T) %>%
  filter(species %in% species_list) %>%
  group_by(species) %>%
  filter(n() >= 30) %>% #Remove species with <30 records
  ungroup()


saveRDS(raw_ala, "rawdata/raw_ala.rds")
saveRDS(raw_gbif, "rawdata/raw_gbif.rds")
saveRDS(clean_ala, "rawdata/clean_ala.rds")
saveRDS(clean_gbif, "rawdata/clean_gbif.rds")
saveRDS(merged_db, "rawdata/merged_db.rds")



#Finish
rm(list = ls())
gc()
beep()
cat("Data dowloaded and exported.\n\n\n")




#---------------------------------------------------------------------------#





# 2 - ASSIGN NATIVE-INVASIVE DISTRIBUTION ----

## 2.1 - Data preparation ----

# Load dataset and world
metadata <- read.xlsx("Alien-bees.xlsx", sheet = "Metadata")
db <- readRDS("rawdata/merged_db.rds")

world <- ne_countries(scale = "medium", returnclass = "sf") %>%
  select(sovereignt, subregion, continent)

world_states <- ne_states(returnclass = "sf") %>%
  select(name, adm0_a3, admin, geonunit, region_sub, region)


# Prepare data for spatial joining
sf::sf_use_s2(F)

db_sf <- db %>%
  filter(!is.na(decimalLongitude), !is.na(decimalLatitude)) %>%
  st_as_sf(coords = c("decimalLongitude", "decimalLatitude"), crs = 4326)

nearest_country <- st_nearest_feature(db_sf, world) #Spatial join
db_sf <- bind_cols(
  db_sf,
  st_drop_geometry(world)[nearest_country, ])

nearest_state <- st_nearest_feature(db_sf, world_states)
db_sf <- bind_cols(
  db_sf,
  st_drop_geometry(world_states)[nearest_state, ] %>%
    rename(state_name = name))



## 2.2 - Assign species area ----
db_sf <- db_sf %>%
  left_join(metadata %>% select(Species, Origin, Invasive),
            by = c("species" = "Species"))


# Dictionary for matching locality with native / invasive
hawaii_territories <- c("Hawaii", "Guam", "Tinian", "Johnston Atoll", 
                        "Midway Islands", "Saint Thomas", "Saint Croix",
                        "Puerto Rico")

continental_usa <- c("Alabama", "Alaska", "Arizona", "Arkansas", "California",
                     "Colorado", "Connecticut", "Delaware", "District of Columbia",
                     "Florida", "Georgia", "Idaho", "Illinois", "Indiana", "Iowa",
                     "Kansas", "Kentucky", "Louisiana", "Maine", "Maryland",
                     "Massachusetts", "Michigan", "Minnesota", "Mississippi",
                     "Missouri", "Montana", "Nebraska", "Nevada", "New Hampshire",
                     "New Jersey", "New Mexico", "New York", "North Carolina",
                     "North Dakota", "Ohio", "Oklahoma", "Oregon", "Pennsylvania",
                     "Rhode Island", "South Carolina", "South Dakota", "Tennessee",
                     "Texas", "Utah", "Vermont", "Virginia", "Washington",
                     "West Virginia", "Wisconsin", "Wyoming")

continental_europe_sovereignt <- unique(world$sovereignt[
  world$continent == "Europe" &
    !world$sovereignt %in% c("United Kingdom", "Ireland", "Iceland")
])

arabic_peninsula <- c("Saudi Arabia", "United Arab Emirates", "Yemen", "Oman",
                      "Kuwait", "Qatar", "Bahrain", "Jordan")

west_usa <- c("California", "Oregon", "Washington", "Nevada", "Idaho",
              "Montana", "Wyoming", "Colorado", "Utah", "Arizona", "New Mexico")

east_usa <- c("Maine", "New Hampshire", "Vermont", "Massachusetts", "Rhode Island",
              "Connecticut", "New York", "New Jersey", "Pennsylvania", "Delaware",
              "Maryland", "Virginia", "North Carolina", "South Carolina",
              "Georgia", "Florida")


geo_lookup <- list(
  
  # Continents
  "Europe"         = list(continent = "Europe"),
  "Asia"           = list(continent = "Asia"),
  "Africa"         = list(continent = "Africa"),
  "North America"  = list(continent = "North America"),
  "South America"  = list(continent = "South America"),
  "Oceania"        = list(continent = "Oceania"),
  "Americas"       = list(continent = c("North America", "South America")),
  
  # Continental Europe (excluding UK, Ireland, Iceland) 
  "Continental Europe" = list(sovereignt = continental_europe_sovereignt),
  
  # Suregions 
  "Central America"    = list(subregion = "Central America"),
  "Central Asia"       = list(subregion = "Central Asia"),
  "South-Eastern Asia" = list(subregion = "South-Eastern Asia"),
  "Northern Africa"    = list(subregion = "Northern Africa"),
  "Antilles"           = list(subregion = "Caribbean"),
  "Cook Islands"       = list(subregion = "Polynesia"),
  "Arabic Peninsula"   = list(sovereignt = arabic_peninsula),
  
  # Countries
  "Japan"             = list(sovereignt = "Japan"),
  "China"             = list(sovereignt = "China"),
  "India"             = list(sovereignt = "India"),
  "Pakistan"          = list(sovereignt = "Pakistan"),
  "Nepal"             = list(sovereignt = "Nepal"),
  "Sri Lanka"         = list(sovereignt = "Sri Lanka"),
  "Bangladesh"        = list(sovereignt = "Bangladesh"),
  "Laos"              = list(sovereignt = "Laos"),
  "Russia"            = list(sovereignt = "Russia"),
  "Iran"              = list(sovereignt = "Iran"),
  "Thailand"          = list(sovereignt = "Thailand"),
  "Taiwan"            = list(sovereignt = "Taiwan"),
  "Taipei"            = list(sovereignt = "Taiwan"),      
  "Thailan"           = list(sovereignt = "Thailand"),     
  "South Korea"       = list(sovereignt = "South Korea"),
  "Australia"         = list(sovereignt = "Australia"),
  "Philippines"       = list(sovereignt = "Philippines"),
  "Samoa"             = list(sovereignt = "Samoa"),
  "Fiji"              = list(sovereignt = "Fiji"),
  "Vanuatu"           = list(sovereignt = "Vanuatu"),
  "Vanatu"            = list(sovereignt = "Vanuatu"),      
  "Mauritius"         = list(sovereignt = "Mauritius"),
  "New Zealand"       = list(sovereignt = "New Zealand"),
  "New Zeland"        = list(sovereignt = "New Zealand"),  
  "Mexico"            = list(sovereignt = "Mexico"),
  "Argentina"         = list(sovereignt = "Argentina"),
  "Uruguay"           = list(sovereignt = "Uruguay"),
  "Brasil"            = list(sovereignt = "Brazil"),
  "Paraguay"          = list(sovereignt = "Paraguay"),
  "Bolivia"           = list(sovereignt = "Bolivia"),
  "Chile"             = list(sovereignt = "Chile"),
  "Iceland"           = list(sovereignt = "Iceland"),
  "United Kingdom"    = list(sovereignt = "United Kingdom"),
  "Iraq"              = list(sovereignt = "Iraq"),
  "Sudan"             = list(sovereignt = "Sudan"),
  "Cuba"              = list(sovereignt = "Cuba"),
  "Canada"            = list(sovereignt = "Canada"),
  "Papua New Guinea"  = list(sovereignt = "Papua New Guinea"),
  "Dominican Republic"= list(sovereignt = "Dominican Republic"),
  "Haiti"             = list(sovereignt = "Haiti"),
  "The Bahamas"       = list(sovereignt = "The Bahamas"),
  "Canary Islands"    = list(sovereignt = "Spain"),
  "Galapagos"         = list(sovereignt = "Ecuador"),
  
  # USA 
  "USA"              = list(sovereignt = "United States of America"),
  "Continental USA"  = list(state_name = continental_usa),
  "West USA"         = list(state_name = west_usa),
  "Western USA"      = list(state_name = west_usa),
  "East USA"         = list(state_name = east_usa),
  "Texas"            = list(state_name = "Texas"),
  "Florida"          = list(state_name = "Florida"),
  "Hawaii"           = list(state_name = "Hawaii"),
  "Guam"             = list(state_name = "Guam"),
  "Northern Marianas Islands" = list(state_name = "Tinian"),
  
  # Mixed continents
  "Europe, Asia"           = list(continent = c("Europe", "Asia")),
  "Europe, Africa"         = list(continent = c("Europe", "Africa")),
  "Europe, Asia, Africa"   = list(continent = c("Europe", "Asia", "Africa")),
  "Africa, Europe, Asia"   = list(continent = c("Africa", "Europe", "Asia")),
  "Europe, Central Asia"   = list(continent = "Europe", subregion = "Central Asia"),
  "Americas, Oceania"      = list(continent = c("North America", "South America", "Oceania")),
  "Europe, North America"  = list(continent = c("Europe", "North America")),
  "North America, Oceania" = list(continent = c("North America", "Oceania")),
  "Africa, Oceania"        = list(continent = c("Africa", "Oceania")),
  "Central, South America" = list(continent = "South America", subregion = "Central America"),
  "Americas, Oceania, Asia, Africa" = list(continent = c("North America", "South America", "Oceania", "Asia", "Africa")),
  
  # Others 
  "Continental Europe, Asia" = list(
    sovereignt = continental_europe_sovereignt,
    continent  = "Asia"),
  "Continental Europe, Asia, Africa" = list(
    sovereignt = continental_europe_sovereignt,
    continent  = c("Asia", "Africa")),
  "Africa, Continental Europe, Asia" = list(
    sovereignt = continental_europe_sovereignt,
    continent  = c("Asia", "Africa")),
  
  # Combo con India e altri paesi dell'Asia meridionale 
  "Europe, Africa, India" = list(
    continent  = c("Europe", "Africa"),
    sovereignt = "India"),
  "South-Eastern Asia, India, Pakistan, Nepal, Sri Lanka, China, Taiwan, Bangladesh" = list(
    subregion  = "South-Eastern Asia",
    sovereignt = c("India", "Pakistan", "Nepal", "Sri Lanka",
                   "China", "Taiwan", "Bangladesh")),
  
  # Combo paesi 
  "Japan, Russia"              = list(sovereignt = c("Japan", "Russia")),
  "Japan, Russia, China"       = list(sovereignt = c("Japan", "Russia", "China")),
  "China, Japan, South Korea"  = list(sovereignt = c("China", "Japan", "South Korea")),
  "China, India, Laos, Thailan, Taipei" = list(
    sovereignt = c("China", "India", "Laos", "Thailand", "Taiwan")),
  "Iraq, Sudan"                = list(sovereignt = c("Iraq", "Sudan")),
  "Galapagos, Fiji"            = list(sovereignt = c("Ecuador", "Fiji")),
  "Vanuatu, Samoa"             = list(sovereignt = c("Vanuatu", "Samoa")),
  "Hawaii, Vanuatu"            = list(sovereignt = "Vanuatu", state_name = "Hawaii"),
  "Hawaii, Australia"          = list(sovereignt = "Australia", state_name = "Hawaii"),
  "The Bahamas, Cuba"          = list(sovereignt = c("The Bahamas", "Cuba")),
  "Australia, New Zeland"      = list(sovereignt = c("Australia", "New Zealand")),
  "Argentina, Uruguay, Brasil, Paraguay" = list(
    sovereignt = c("Argentina", "Uruguay", "Brazil", "Paraguay")),
  "Argentina, Uruguay, Brasil, Paraguay, Bolivia" = list(
    sovereignt = c("Argentina", "Uruguay", "Brazil", "Paraguay", "Bolivia")),
  "Chile, Bolivia"             = list(sovereignt = c("Chile", "Bolivia")),
  
  # Combo USA + altri
  "USA, Canada"             = list(sovereignt = c("United States of America", "Canada")),
  "Continental USA, Mexico" = list(sovereignt = "Mexico", state_name = continental_usa),
  "West USA, Canada"        = list(sovereignt = "Canada", state_name = west_usa),
  "East USA, Mexico"        = list(sovereignt = "Mexico", state_name = east_usa),
  "Central America, Texas"  = list(subregion = "Central America", state_name = "Texas"),
  "Central America, Dominican Republic, Haiti" = list(
    subregion  = "Central America",
    sovereignt = c("Dominican Republic", "Haiti")),
  "Central America, USA, Canada" = list(
    sovereignt = c("United States of America", "Canada"),
    subregion  = "Central America"),
  "Central, South America, USA" = list(
    continent  = "South America",
    subregion  = "Central America",
    sovereignt = "United States of America"),
  
  # Stringhe Invasive complesse
  "Arabic Peninsula, Africa" = list(
    continent  = "Africa",
    sovereignt = arabic_peninsula),
  "Australia, Russia, Iran, Papua New Guinea, Samoa, Fiji, Vanatu" = list(
    sovereignt = c("Australia", "Russia", "Iran", "Papua New Guinea",
                   "Samoa", "Fiji", "Vanuatu")),
  "South America, Oceania, Canary Islands" = list(
    continent  = c("South America", "Oceania"),
    sovereignt = "Spain"),
  "Iceland, North America"  = list(
    continent  = "North America",
    sovereignt = "Iceland"),
  "Fiji, Samoa, Hawaii"     = list(
    sovereignt = c("Fiji", "Samoa"),
    state_name = "Hawaii"),
  "Fiji, Samoa, Hawaii, Cook Islands" = list(
    sovereignt = c("Fiji", "Samoa"),
    subregion  = "Polynesia",
    state_name = "Hawaii"),
  "Vanuatu, Fiji, Samoa, Cook Islands" = list(
    sovereignt = c("Vanuatu", "Fiji", "Samoa"),
    subregion  = "Polynesia"),
  "Vanuatu, Fiji, Samoa, Cook Islands, Hawaii, Japan, Mauritius" = list(
    sovereignt = c("Vanuatu", "Fiji", "Samoa", "Japan", "Mauritius"),
    subregion  = "Polynesia",
    state_name = "Hawaii"),
  "Samoa, Hawaii, Guam, Northern Marianas Islands, Japan" = list(
    sovereignt = c("Samoa", "Japan"),
    state_name = c("Hawaii", "Guam", "Tinian")),
  "Continental USA, Samoa, Hawaii, Guam, Northern Marianas Islands, Japan" = list(
    state_name = c(continental_usa, "Hawaii", "Guam", "Tinian"),
    sovereignt = c("Japan", "Samoa"))
)



# Matching
point_in_geo <- function(pt_continent, pt_subregion, pt_sovereignt, pt_state, geo) {
  if (is.null(geo)) return(FALSE)
  any(c(
    if (!is.null(geo$continent))  pt_continent  %in% geo$continent  else FALSE,
    if (!is.null(geo$subregion))  pt_subregion  %in% geo$subregion  else FALSE,
    if (!is.null(geo$sovereignt)) pt_sovereignt %in% geo$sovereignt else FALSE,
    if (!is.null(geo$state_name)) pt_state      %in% geo$state_name else FALSE
  ), na.rm = T)
}


# Parsing
parse_geo <- function(s) {
  if (is.na(s) || s == "") return(list())
  if (!is.null(geo_lookup[[trimws(s)]])) return(list(geo_lookup[[trimws(s)]]))
  tokens <- trimws(unlist(strsplit(s, ",")))
  Filter(Negate(is.null), lapply(tokens, function(t) geo_lookup[[t]]))
}


# Classification
classify <- function(pt_continent, pt_subregion, pt_sovereignt,
                     pt_state, origin_str) {
  origin_geos <- parse_geo(origin_str)
  is_native <- any(sapply(origin_geos, function(g)
    point_in_geo(pt_continent, pt_subregion, pt_sovereignt, pt_state, g)))
  if (is_native) return("Native")
  return("Invasive")
}


# Apply the functions
db_sf <- db_sf %>%
  rowwise() %>%
  mutate(`Species-Area` = classify(continent, subregion, sovereignt,
                                   state_name, Origin)) %>%
  ungroup()


# Look at the table
db_sf %>%
  st_drop_geometry() %>%
  count(species, `Species-Area`) %>%
  pivot_wider(names_from = `Species-Area`, values_from = n, values_fill = 0) %>%
  mutate(ratio = round(Invasive / Native, 5)) %>%
  arrange(species) %>%
  print(n = Inf)


# Filter out species with <15 records per area
species_surviving <- db_sf %>%
  st_drop_geometry() %>%
  count(species, `Species-Area`) %>%
  pivot_wider(names_from = `Species-Area`, values_from = n, values_fill = 0) %>%
  filter(Native >= 15, Invasive >= 15)

db_filtered <- db_sf %>%
  filter(species %in% species_surviving$species)

# Manual removal of some spurious records
db_filtered <- db_filtered %>%
  filter(!(species == "Apis cerana"    & continent %in% c("Europe", "North America"))) %>%
  filter(!(species == "Bombus impatiens" & continent %in% c("Europe", "Asia")))

write.xlsx(species_surviving, "rawdata/species_surviving.xlsx")
saveRDS(db_filtered, "rawdata/db_filtered.rds")



## 2.3 - BioClim Variables ----

# Get the variables
bioclim <- worldclim_global(var = "bio", res = 0.5, path = "rawdata/")
elevation <- elevation_global(res = 0.5, path = "rawdata/")

# Extract the values
coords <- st_coordinates(db_filtered)
bio_vals  <- extract(bioclim, coords)
elev_vals <- extract(elevation, coords)

# Create and save tha variables
db_final <- db_filtered %>%
  st_drop_geometry() %>%
  bind_cols(bio_vals) %>%
  bind_cols(elev_vals)

db_final <- db_final %>%
  st_drop_geometry() %>%
  rename_with(~ str_replace(., "wc2.1_30s_bio_", "bio"), starts_with("wc2.1_30s_bio_")) %>%
  rename(elev = wc2.1_30s_elev)

saveRDS(db_final, "db_final.rds")


#Finish
rm(list = ls())
gc()
beep()
cat("Native/Invasive areas and BioClim variables assigned.\n\n\n")





#---------------------------------------------------------------------------#





#3 - MAPPING ----
db <- readRDS("db_final.rds")
world      <- ne_countries(scale = "small", returnclass = "sf")
ocean      <- ne_download(scale = "small", type = "ocean",
                          category = "physical", returnclass = "sf")
graticules <- ne_download(scale = "small", type = "graticules_15",
                          category = "physical", returnclass = "sf")

walk(unique(db$species), function(sp) {
  
  sp_data <- filter(db, species == sp)
  
  p <- ggplot() +
    geom_sf(data = ocean, fill = "lightblue", color = NA) + 
    geom_sf(data = world, fill = "white", color = "grey40", linewidth = 0.2) +
    geom_sf(data = graticules, color = "grey80", linewidth = 0.1, linetype = "dashed") +
    geom_point(data = sp_data,
               aes(x = lon_round, y = lat_round, col = `Species-Area`),
               size = 0.8, alpha = 0.7) +
    scale_color_manual(values = c("Native" = "green4", "Invasive" = "purple4"),
                       name   = "") +
    coord_sf(expand = FALSE) +
    theme_bw() +
    labs(title = sp, x = "", y = "") +
    theme(plot.title   = element_text(face = "italic", size = 20),
          axis.text    = element_text(size = 15, colour = "black"),
          legend.position = "none")
  
  ggsave(filename = paste0("figures/MAP-", gsub(" ", "_", sp), ".pdf"),
         plot = p,
         width = 12, height = 7)
  
  cat(sprintf("Saved: %s\n", sp))
})


# Global heatmap

map_data <- db %>%
  group_by(lat_round, lon_round, `Species-Area`) %>%
  summarise(n = n(), .groups = "drop")

make_heatmap <- function(data, area, title, col_low, col_high) {
  ggplot() +
    geom_sf(data = world, fill = "white", color = "grey40", linewidth = 0.1) +
    stat_bin_2d(
      data = data %>% filter(`Species-Area` == area),
      aes(x = lon_round, y = lat_round, weight = n),
      binwidth = c(2, 2)) +
    scale_fill_gradient(low = col_low, high = col_high,
                        trans = "log10", name = "Records\n(log10)") +
    coord_sf(expand = F) +
    labs(title = title, x = "", y = "") +
    theme_bw() +
    theme(
      plot.title    = element_text(size = 20),
      axis.text     = element_text(size = 15, colour = "black"),
      panel.background = element_rect(fill = "lightblue"),
      plot.margin   = margin(0, 0, 0, 0)
    )
}

make_heatmap(map_data, "Native",   "Native records",   "#d4f0d4", "green4")
ggsave("figures/MAP-AllNative.pdf", width = 12, height = 7)

make_heatmap(map_data, "Invasive", "Invasive records", "#d4e8f7", "purple4")
ggsave("figures/MAP-AllInvasive.pdf", width = 12, height = 7)


#Finish
rm(list = ls())
dev.off()
gc()
beep()
cat("Mapping completed.\n\n\n")





#---------------------------------------------------------------------------#





# 4 - NICHE MODELLING ----

## 4.1 - Niche metrics ----
db <- readRDS("db_final.rds")
metadata <- read.xlsx("Alien-bees.xlsx", sheet = "Metadata")

# Select bioclimatic variables
vars <- c("bio1","bio2","bio3","bio4","bio5","bio6","bio7",
          "bio8","bio9","bio10","bio11","bio12","bio13",
          "bio14","bio15","bio16","bio17","bio18","bio19","elev")

# PCA
bio_raster <- rast("rawdata/climate/wc2.1_30s/wc2.1_30s_bio_1.tif")
env <- db %>% select(all_of(vars)) %>% na.omit()
pca_bg <- prcomp(env, center = TRUE, scale. = TRUE)
scores_global <- as.data.frame(predict(pca_bg, env)[, 1:2])
project_pca <- function(data) {
  as.data.frame(predict(pca_bg, newdata = data)[, 1:2])
}


# Niche metrics for each species
results <- list()

for(sp in unique(db$species)) {
  
  cat("Processing:", sp, "\n")
  
  sp_data <- db %>% filter(species == sp)
  
  native <- sp_data %>%
    filter(`Species-Area` == "Native") %>%
    select(all_of(vars)) %>%
    na.omit()
  
  invasive <- sp_data %>%
    filter(`Species-Area` == "Invasive") %>%
    select(all_of(vars)) %>%
    na.omit()
  
  cat("  Native:", nrow(native), "| Invasive:", nrow(invasive), "\n")
  
  if(nrow(native) < 15 | nrow(invasive) < 15) {
    cat("  SKIPPED\n")
    next
  }
  
  # Background
  native_continents   <- sp_data %>% filter(`Species-Area` == "Native")   %>% pull(subregion) %>% unique()
  invasive_continents <- sp_data %>% filter(`Species-Area` == "Invasive") %>% pull(subregion) %>% unique()
  
  bg_native <- db %>%
    filter(subregion %in% native_continents) %>%
    select(all_of(vars)) %>%
    na.omit() %>%
    slice_sample(n = min(nrow(.), 10000))
  
  bg_invasive <- db %>%
    filter(subregion %in% invasive_continents) %>%
    select(all_of(vars)) %>%
    na.omit() %>%
    slice_sample(n = min(nrow(.), 10000))
  
  # PCA projection
  scores_native      <- project_pca(native)
  scores_invasive    <- project_pca(invasive)
  scores_bg_native   <- project_pca(bg_native)
  scores_bg_invasive <- project_pca(bg_invasive)
  
  # Niche grids
  z_native <- ecospat.grid.clim.dyn(glob = scores_global, glob1 = scores_bg_native,
                                    sp = scores_native,   R = 500)
  z_invasive <- ecospat.grid.clim.dyn(glob = scores_global, glob1 = scores_bg_invasive,
                                      sp = scores_invasive, R = 500)
  
  # Overlap + dynamics
  overlap <- ecospat.niche.overlap(z_native, z_invasive, cor = TRUE)
  dyn     <- ecospat.niche.dyn.index(z_native, z_invasive, intersection = 0)
  
  # Equivalency and similarity test
  eq_test  <- ecospat.niche.equivalency.test(z_native, z_invasive, rep = 99, ncores = 1, rand.type = 2)
  sim_test <- ecospat.niche.similarity.test(z_native, z_invasive, rep = 99, ncores = 1, rand.type = 2)
  
  # Centroid shift in PCA space
  centroid_native   <- colMeans(scores_native)
  centroid_invasive <- colMeans(scores_invasive)
  centroid_shift    <- sqrt(sum((centroid_native - centroid_invasive)^2))
  
  
  # Save metrics
  results[[sp]] <- data.frame(
    species = sp,
    Centroid_shift = centroid_shift,
    Schoeners_D = overlap$D,
    Expansion = dyn$dynamic.index.w["expansion"],
    Unfilling  = dyn$dynamic.index.w["unfilling"],
    Stability = dyn$dynamic.index.w["stability"],
    Records = nrow(native) + nrow(invasive),
    Equivalency_p  = eq_test$p.D,
    Similarity_p   = sim_test$p.D
  )
  
  # Plot
  pdf(paste0("figures/NICHE-", gsub(" ", "_", sp), ".pdf"), width = 7, height = 7)

  ecospat.plot.niche.dyn(z_native, z_invasive,
                         quant      = 0.05,
                         interest   = 2,
                         title      = "",
                         name.axis1 = "PC1",
                         name.axis2 = "PC2",
                         col.unf    = "green4",
                         col.exp    = "purple4",
                         col.stab   = "grey60",
                         transparency = 70)
  dev.off()
  
}


# Save results
final_results <- bind_rows(results)
rownames(final_results) <- NULL

saveRDS(final_results, "rawdata/niche_results.rds")
write.xlsx(final_results, "rawdata/Niches.xlsx")



## 4.2 - Calculate spatial metrics ----

# Assign continent
world_cont <- ne_countries(scale = "medium", returnclass = "sf") %>%
  select(sovereignt, continent)


land <- ne_countries(scale = "medium", returnclass = "sf") %>%
  st_make_valid() %>%
  st_union()

db_sf2 <- db %>%
  st_as_sf(coords = c("lon_round", "lat_round"), crs = 4326)

nearest <- st_nearest_feature(db_sf2, world_cont)

db <- db %>%
  mutate(continent = st_drop_geometry(world_cont)[nearest, "continent", drop = T])

range_metrics <- list()

for(sp in unique(db$species)) {
  
  sp_data <- db %>% filter(species == sp)
  native   <- sp_data %>% filter(`Species-Area` == "Native")
  invasive <- sp_data %>% filter(`Species-Area` == "Invasive")
  
  if(nrow(native) < 15 | nrow(invasive) < 15) next
  
  # Area 
  get_area <- function(df) {
    sf_use_s2(T)
    
    area_total <- df %>%
      group_by(continent) %>%
      group_split() %>%
      lapply(function(cont_df) {
        tryCatch({
          pts <- cont_df %>%
            st_as_sf(coords = c("lon_round", "lat_round"), crs = 4326)
          hull <- pts %>%
            st_union() %>%
            st_convex_hull()
          hull_land <- st_intersection(hull, land)
          st_area(hull_land) %>%
            as.numeric() / 1e6
        }, error = function(e) 0)
      }) %>%
      unlist() %>%
      sum()
    
    sf_use_s2(FALSE)
    return(round(area_total, 0))
  }
  
  native_area_km2   <- get_area(native)
  invasive_area_km2 <- get_area(invasive)
  
  # Elevation
  native_elev_range   <- max(native$elev,   na.rm = T) - min(native$elev,   na.rm = T)
  invasive_elev_range <- max(invasive$elev, na.rm = T) - min(invasive$elev, na.rm = T)
  
  # Distance
  nat_centroid <- c(mean(native$lon_round),   mean(native$lat_round))
  inv_centroid <- c(mean(invasive$lon_round), mean(invasive$lat_round))
  centroid_dist_km <- distHaversine(nat_centroid, inv_centroid) / 1000
  
  range_metrics[[sp]] <- data.frame(
    species               = sp,
    native_area_km2       = round(native_area_km2,   0),
    invasive_area_km2     = round(invasive_area_km2, 0),
    native_elev_min       = min(native$elev,   na.rm = T),
    native_elev_max       = max(native$elev,   na.rm = T),
    native_elev_range     = round(native_elev_range,   0),
    invasive_elev_min     = min(invasive$elev, na.rm = T),
    invasive_elev_max     = max(invasive$elev, na.rm = T),
    invasive_elev_range   = round(invasive_elev_range, 0),
    centroid_dist_km      = round(centroid_dist_km,  0)
  )
}

range_results <- bind_rows(range_metrics)
rownames(range_results) <- NULL
print(range_results)
saveRDS(range_results, "rawdata/range_results.rds")
write.xlsx(range_results, "rawdata/range_results.xlsx")



#Finish
rm(list = ls())
gc()
beep()
cat("Niche modelling completed.\n\n\n")





#---------------------------------------------------------------------------#





# 5 - MODELS ----

mod_df <- read.xlsx("Alien-bees.xlsx", sheet = "Data")
vars <- c("Centroid_shift", "Overlap_D", "Unfilling", "Expansion",	"Stability")
predictors <- c("Year_passed", "Sociality", "Nest", "Lecticity", "Size",
                "Nat_Ar_Km2", "Nat_Elevation_range", "Centroid_Dist_Km", "Records")

continuous_vars <- c("Year_passed", "Nat_Ar_Km2", "Nat_Elevation_range", "Centroid_Dist_Km", "Records")

mod_df_scaled <- mod_df %>%
  mutate(across(all_of(continuous_vars), ~ scale(.)[,1])) %>%
  select(Species, animal, all_of(c(vars, predictors)))



## 5.1 - Average model ----
extract_coef_table <- function(model_summary) {
  coef_df <- as.data.frame(model_summary$coefficients)
  coef_df$term <- rownames(coef_df)
  rownames(coef_df) <- NULL
  colnames(coef_df) <- c("Estimate", "SE", "t", "p", "term")
  coef_df <- coef_df %>%
    mutate(
      `Estimate ± SE`  = paste0(round(Estimate, 3), " ± ", round(SE, 3)),
      `Test statistic` = round(t, 3),
      P                = ifelse(p < 0.001, "<0.001", as.character(round(p, 3)))
    ) %>%
    select(term, `Estimate ± SE`, `Test statistic`, P)
  return(coef_df)
}

reg_results <- list()

for(var in vars) {
  cat("Processing:", var, "\n")
  
  # Full model
  formula_full <- as.formula(paste(var, "~", paste(predictors, collapse = " + ")))
  lm_full <- lm(formula_full, data = mod_df_scaled, na.action = na.fail)
  
  # Averaging
  all_models <- dredge(lm_full, rank = "AICc")
  top_models <- get.models(all_models, subset = delta <= 2)
  avg_model  <- model.avg(top_models, full = TRUE)  # full averaging
  
  # Summary
  sum_full <- summary(lm_full)
  sum_avg  <- summary(avg_model)

  reg_results[[var]] <- list(
    full      = lm_full,
    dredge    = all_models,
    avg       = avg_model,
    sum_full  = sum_full,
    sum_avg   = sum_avg
  )
  
  cat("  Full R²:", round(sum_full$r.squared, 3), "\n")
  cat("  Models in top set (ΔAICc ≤ 2):", length(top_models), "\n")
}


# Save results
extract_avg_table <- function(avg_summary) {
  coef_df <- as.data.frame(avg_summary$coefmat.full)
  coef_df$term <- rownames(coef_df)
  rownames(coef_df) <- NULL
  colnames(coef_df) <- c("Estimate", "SE", "Adj_SE", "z", "p", "term")
  coef_df %>%
    mutate(
      `Estimate ± SE`  = paste0(round(Estimate, 3), " ± ", round(SE, 3)),
      `Test statistic` = round(z, 3),
      P                = ifelse(p < 0.001, "<0.001", as.character(round(p, 3)))
    ) %>%
    select(term, `Estimate ± SE`, `Test statistic`, P)
}

all_tables <- list()

for(var in vars) {
  tab_full <- extract_coef_table(reg_results[[var]]$sum_full) %>%
    mutate(Response = var, Model = "Full") %>%
    select(Response, Model, everything())
  
  tab_avg <- extract_avg_table(reg_results[[var]]$sum_avg) %>%
    mutate(Response = var, Model = "Model averaging (ΔAICc ≤ 2)") %>%
    select(Response, Model, everything())
  
  all_tables[[paste0(var, "_full")]] <- tab_full
  all_tables[[paste0(var, "_avg")]]  <- tab_avg
}

final_table <- bind_rows(all_tables)
write.xlsx(final_table, "results/Average-LM.xlsx", rowNames = F)



## 5.2 - Phylogenetic LM ----

mod_df_scaled_phy <- mod_df_scaled %>% 
  column_to_rownames("Species")

# Load tree
full_tree <- read.tree("Bee_Tree.nwk")
mt <- full_tree[[1]]

# Pruning the tree with our species
tree_pruned <- drop.tip(mt, setdiff(mt$tip.label, mod_df_scaled$animal))

# Checks
is.ultrametric(tree_pruned) #Check 1 --> FALSE
tree_pruned <- chronos(tree_pruned) #If FALSE, then do this
is.ultrametric(tree_pruned) #Check 1 --> TRUE
is.rooted(tree_pruned) #Check 2 --> TRUE
mt$edge.length <= 0 #Check 3 --> ALL FALSE
setdiff(tree_pruned$tip.label, mod_df_scaled$animal) # --> 0
all(mod_df_scaled$animal %in% tree_pruned$tip.label) # --> TRUE

# Remove big tree
rm(mt, full_tree)

# Tree for plotting
df1 <- mod_df_scaled[match(tree_pruned$tip.label, mod_df_scaled$animal), ] #Reorder species as in the tree
tree_plot <- tree_pruned
correct_lables <- df1$Species
correct_lables <- as.character(correct_lables)
tree_plot$tip.label <- correct_lables #Correct tip labels

#Plot the tree
pdf("figures/Basic-tree.pdf", width = 10, height = 14)
plot(tree_plot,
     cex = 1,
     font = 3,
     edge.width = 1,
     show.tip.label = T,
     edge.color = "darkblue",
     tip.color = "grey15",
     label.offset = 0.02)
dev.off()

#Clean the environment
rm(df1, correct_lables)

set.seed(123)

# Centroid
model_C <- phylolm(Centroid_shift ~ Centroid_Dist_Km + Nat_Ar_Km2 + Nat_Elevation_range +
                      Year_passed + Sociality, 
                    data = mod_df_scaled_phy,
                    phy = tree_plot,
                    model = "lambda",
                    REML = T,
                    boot = 999)

# Overlap (D)
model_O <- phylolm(Overlap_D ~ Centroid_Dist_Km + Nat_Ar_Km2 + Nat_Elevation_range +
                     Year_passed + Sociality + Size + Records, 
                 data = mod_df_scaled_phy,
                 phy = tree_plot,
                 model = "lambda",
                 REML = T,
                 boot = 999)

# Unfilling
model_U <- phylolm(Unfilling ~ Nat_Elevation_range + Year_passed + Sociality +
                     Size + Lecticity + Records,
                   data = mod_df_scaled_phy,
                   phy = tree_plot,
                   model = "lambda",
                   REML = T,
                   boot = 999)
# Expansion
model_E <- phylolm(Expansion ~ Centroid_Dist_Km + Nat_Ar_Km2 + Sociality + Size + Records, 
                    data = mod_df_scaled_phy,
                    phy = tree_plot,
                    model = "lambda",
                    REML = T,
                    boot = 999)

# Stability
model_S <- phylolm(Stability ~ Centroid_Dist_Km + Nat_Ar_Km2 + Sociality + Size + Records, 
                   data = mod_df_scaled_phy,
                   phy = tree_plot,
                   model = "lambda",
                   REML = T,
                   boot = 999)



#Save results
extract_phylolm <- function(model, response) {
  
  sum_m <- summary(model)
  coef_df <- as.data.frame(sum_m$coefficients)
  
  data.frame(
    Response       = response,
    term           = rownames(coef_df),
    `Estimate ± SE` = paste0(round(coef_df$Estimate, 3), " ± ", round(coef_df$StdErr, 3)),
    `t value`      = round(coef_df$t.value, 3),
    p              = ifelse(coef_df$p.value < 0.001, "<0.001", 
                            as.character(round(coef_df$p.value, 3))),
    Lambda         = round(model$optpar, 2),
    R2             = round(sum_m$r.squared, 3),
    Adj_R2         = round(sum_m$adj.r.squared, 3),
    check.names    = F
  )
}

phylo_results <- bind_rows(
  extract_phylolm(model_C, "Centroid shift"),
  extract_phylolm(model_O, "Overlap"),
  extract_phylolm(model_U, "Unfilling"),
  extract_phylolm(model_E, "Expansion"),
  extract_phylolm(model_S, "Stabiity")
)

rownames(phylo_results) <- NULL
write.xlsx(phylo_results, "results/PhyloLM.xlsx", rowNames = F)
print(phylo_results)



## 5.3 - Summary statistics ----
summary_table <- function(group_var) {
  mod_df %>%
    select(all_of(group_var), Centroid_shift, Overlap_D, Unfilling, Expansion, Stability) %>%
    pivot_longer(-all_of(group_var), names_to = "Metric", values_to = "Value") %>%
    group_by(across(all_of(group_var)), Metric) %>%
    summarise(
      Mean = mean(Value, na.rm = T),
      SE   = sd(Value, na.rm = T) / sqrt(n()),
      n    = n(),
      .groups = "drop"
    ) %>%
    mutate(`Mean ± SE` = paste0(round(Mean, 3), " ± ", round(SE, 3))) %>%
    select(all_of(group_var), Metric, `Mean ± SE`, n) %>%
    pivot_wider(names_from = Metric, values_from = `Mean ± SE`)
}

wb <- createWorkbook()

for(var in c("Family", "Sociality", "Nest", "Lecticity", "Size")) {
  tab <- summary_table(var)
  addWorksheet(wb, var)
  writeData(wb, var, tab)
}

saveWorkbook(wb, "results/summary_by_group.xlsx", overwrite = T)



#Finish
rm(list = ls())
gc()
beep()
cat("Models completed.\n\n\n")





#---------------------------------------------------------------------------#





# 6 - PLOTS ----
mod_df <- read.xlsx("Alien-bees.xlsx", sheet = "Data")


## 6.1 - N Records ---- 

mod_df %>%
  select(Species, Native_records, Invasive_records, Records) %>%
  arrange(Native_records) %>%
  mutate(Species = factor(Species, levels = Species)) %>%
  pivot_longer(cols = c(Native_records, Invasive_records),
               names_to = "Area", values_to = "n") %>%
  mutate(Area = recode(Area, 
                       "Native_records"   = "Native",
                       "Invasive_records" = "Invasive")) %>%
  ggplot(aes(x = n, y = Species)) +
  geom_line(aes(group = Species), colour = "grey70", linewidth = 0.5) +
  geom_point(aes(fill = Area), size = 3, shape = 21, alpha = 0.7) +
  scale_fill_manual(values = c("Native" = "green4", "Invasive" = "purple4")) +
  scale_x_log10(labels = scales::label_comma()) +
  labs(x = "Number of records", y = "") +
  theme_classic() +
  theme(
    axis.text.y = element_text(face = "italic", size = 12, colour = "black"),
    axis.text.x = element_text(size = 10, colour = "black"),
    legend.position = "none"
  )

ggsave("figures/N-records.pdf", width = 17, height = 25, unit = "cm")



## 6.2 - Scatterplots ---- 
mod_df <- mod_df %>%
  mutate(label = paste0(
    str_to_title(substr(Genus, 1, 3)), ".",
    substr(str_extract(Species, "\\S+$"), 1, 3)
  ))

p1 <- ggplot(mod_df, aes(x = Centroid_shift, y = Overlap_D)) +
  geom_point(fill = "steelblue", size = 1, shape = 21) +
  geom_text_repel(aes(label = label), size = 2.8, fontface = "italic",
                  max.overlaps = 20, segment.colour = "grey70") +
  theme_classic() +
  labs(x = "Climatic centroid shift", y = "Schoener's D")

p2 <- ggplot(mod_df, aes(x = Centroid_shift, y = Unfilling)) +
  geom_point(fill = "steelblue", size = 1, shape = 21) +
  geom_text_repel(aes(label = label), size = 2.8, fontface = "italic",
                  max.overlaps = 20, segment.colour = "grey70") +
  theme_classic() +
  labs(x = "Climatic centroid shift", y = "Unfilling")

p3 <- ggplot(mod_df, aes(x = Centroid_shift, y = Expansion)) +
  geom_point(fill = "steelblue", size = 1, shape = 21) +
  geom_text_repel(aes(label = label), size = 2.8, fontface = "italic",
                  max.overlaps = 20, segment.colour = "grey70") +
  theme_classic() +
  labs(x = "Climatic centroid shift", y = "Expansion")

p4 <- ggplot(mod_df, aes(x = Overlap_D, y = Unfilling)) +
  geom_point(fill = "steelblue", size = 1, shape = 21) +
  geom_text_repel(aes(label = label), size = 2.8, fontface = "italic",
                  max.overlaps = 20, segment.colour = "grey70") +
  theme_classic() +
  labs(x = "Schoener's D", y = "Unfilling")

p5 <- ggplot(mod_df, aes(x = Overlap_D, y = Expansion)) +
  geom_point(fill = "steelblue", size = 1, shape = 21) +
  geom_text_repel(aes(label = label), size = 2.8, fontface = "italic",
                  max.overlaps = 20, segment.colour = "grey70") +
  theme_classic() +
  labs(x = "Schoener's D", y = "Expansion")

p6 <- ggplot(mod_df, aes(x = Unfilling, y = Expansion)) +
  geom_point(fill = "steelblue", size = 1, shape = 21) +
  geom_text_repel(aes(label = label), size = 2.8, fontface = "italic",
                  max.overlaps = 20, segment.colour = "grey70") +
  theme_classic() +
  labs(x = "Unfilling", y = "Expansion")


wrap_plots(
  p1, p2, p3,
  p4, p5, p6,
  ncol = 2
)

ggsave("figures/Niche_metrics.pdf", width = 25, height = 35, units = "cm")



## 6.3 - Models ---- 
color_dict <- c(
  "Megachilidae" = "#F0E442",
  "Apidae"       = "#90EE90",
  "Halictidae"   = "#006400",
  "Colletidae"   = "#0072B2",
  "Andrenidae"   = "#9370DB"
)

mod_df %>%
  select(Family, Centroid_shift, Overlap_D, Unfilling, Expansion) %>%
  rename(`Schoener's D` = Overlap_D, `Climatic centroid shift` = Centroid_shift) %>%
  pivot_longer(-Family, names_to = "Metric", values_to = "Value") %>%
  mutate(Family_ord = reorder_within(Family, Value, Metric, fun = median)) %>%
  ggplot(aes(x = Family_ord, y = Value)) +
  geom_boxplot(color = "black", outliers = FALSE, width = 0.3) +
  geom_point(aes (fill = Family), size = 2, alpha = 0.7, shape = 21, position = position_jitter(width = 0.2)) +
  scale_fill_manual(values = color_dict) +
  scale_x_reordered() +
  facet_wrap(~Metric, scales = "free") +
  coord_flip() +
  labs(x = NULL, y = NULL) +
  theme_classic() +
  theme(
    strip.text = element_text(face = "bold", size = 11),
    axis.text  = element_text(size = 7),
    panel.grid.major.y = element_blank(),
    legend.position = "none"
  )

ggsave("figures/Niche-family.pdf", width = 15, height = 15, units = "cm")


# Centroid - Distance
ggplot(mod_df, aes(x = log(Centroid_Dist_Km), y = Centroid_shift)) +
  geom_point(size = 3, shape = 21, alpha = 0.7, fill = "grey") +
  geom_smooth(method = "lm", se = T, size = 1.5, color = "darkblue", alpha = 0.2) +
  labs(x = "Native-Invasive area distance (Log10 Km)",
       y = "Climatic centroid shift") +
  theme_classic() +
  theme(text = element_text(size = 17),
        axis.text = element_text(size = 15, color="black"),
        legend.position = "none")

ggsave("figures/Centroid-Distance.pdf", width = 20, height = 20, units = "cm")


# Centroid - Elevation
ggplot(mod_df, aes(x = log(Nat_Elevation_range), y = Centroid_shift)) +
  geom_point(size = 3, shape = 21, alpha = 0.7, fill = "grey") +
  geom_smooth(method = "lm", se = T, size = 1.5, color = "darkblue", alpha = 0.2) +
  labs(x = "Native elevation range (Log10 m)",
       y = "Climatic centroid shift") +
  theme_classic() +
  theme(text = element_text(size = 17),
        axis.text = element_text(size = 15, color="black"),
        legend.position = "none")

ggsave("figures/Centroid-Elev.pdf", width = 20, height = 20, units = "cm")


# Centroid - Sociality
ggplot(mod_df, aes(x = Sociality, y = Centroid_shift)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.3) +
  geom_jitter(aes(fill = Sociality), width = 0.2, alpha = 0.7, shape = 21, color = "black", size = 4) +
  labs(x = "",
       y = "Climatic centroid shift") +
  theme_classic() +
  theme(text = element_text(size = 17),
        axis.text = element_text(size = 15, color="black"),
        legend.position = "none") +
  scale_fill_viridis(discrete = T)

ggsave("figures/Centroid-Sociality.pdf", width = 10, height = 20, units = "cm")


# Unfilling - Year
ggplot(mod_df, aes(x = log(Year_passed), y = Unfilling)) +
  geom_point(size = 3, shape = 21, alpha = 0.7, fill = "grey") +
  geom_smooth(method = "lm", se = T, size = 1.5, color = "darkblue", alpha = 0.2) +
  labs(x = "Years since invasion (Log10)",
       y = "Unfilling") +
  theme_classic() +
  theme(text = element_text(size = 17),
        axis.text = element_text(size = 15, color="black"),
        legend.position = "none")

ggsave("figures/Unfilling-Year.pdf", width = 20, height = 20, units = "cm")


# Unfilling - Lecticity
ggplot(mod_df, aes(x = Lecticity, y = Unfilling)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.3) +
  geom_jitter(aes(fill = Lecticity), width = 0.2, alpha = 0.7, shape = 21, color = "black", size = 4) +
  labs(x = "",
       y = "Unfilling") +
  theme_classic() +
  theme(text = element_text(size = 17),
        axis.text = element_text(size = 15, color="black"),
        legend.position = "none") +
  scale_fill_viridis(discrete = T)

ggsave("figures/Unfilling-Lecticity.pdf", width = 10, height = 20, units = "cm")


# Expansion - Size
ggplot(mod_df, aes(x = Size, y = Unfilling)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.3) +
  geom_jitter(aes(fill = Size), width = 0.2, alpha = 0.7, shape = 21, color = "black", size = 4) +
  labs(x = "",
       y = "Expansion") +
  theme_classic() +
  theme(text = element_text(size = 17),
        axis.text = element_text(size = 15, color="black"),
        legend.position = "none") +
  scale_fill_viridis(discrete = T)

ggsave("figures/Expansion-Size.pdf", width = 10, height = 20, units = "cm")





#---------------------------------------------------------------------------#





#FINISH
gc()
dev.off()
beep(3)
.end_time <- Sys.time()
elapsed <- difftime(.end_time, .start_time, units = "mins")
cat("Script run in", round(elapsed, 3), "minutes \n\n\n")
rm(list = ls())