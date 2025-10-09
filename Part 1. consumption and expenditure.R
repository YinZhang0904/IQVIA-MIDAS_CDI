### Title: Consumption and expenditure on fidaxomicin and oral vancomycin for Clostridioides difficile infection: a 12-year longitudinal study of 43 countries and regions
### Author: Yin Zhang
### Last revision: 2025/10/9

#0. Download---
my_custom_name_repair <- function(x) tolower(gsub("\\.{1,}",'\\.',gsub("\n|  ", "", make.names(x))))
merge_files <- function(files){
  list_df <- lapply(files,readxl::read_xlsx,.name_repair=my_custom_name_repair) #.name_repair: name column
  df <- list_df %>% bind_rows(.)
  return(df)
}

install.packages("readxl")
library(readxl)
library(writexl)
library(tidyverse)
library(stringr)

fida<-read_excel("/Users/yinz/Library/CloudStorage/OneDrive-TheUniversityofHongKong/IBD/C. difficile infection/MIDAS/MIDAS- Quarterly Sales_Fidaxomicin.xlsx")
vanc<-read_excel("/Users/yinz/Library/CloudStorage/OneDrive-TheUniversityofHongKong/IBD/C. difficile infection/MIDAS/MIDAS- Quarterly Sales_Vancomycin.xlsx")

#1. Fidaxomicin----
#1.1.1 Fidaxomicin quarterly consumptions_by country----
colnames(fida) <- tolower(make.names(colnames(fida)))

fida_ddd <- fida %>% 
  group_by(country..) %>% 
  dplyr::select(country.., starts_with("int.ddd.units")) %>% 
  summarize(across(starts_with("int.ddd.units"), ~ sum(.x, na.rm = TRUE)))

fida_ddd$country.. <- str_to_title(fida_ddd$country..)

pop<-read.csv("/Users/yinz/Library/CloudStorage/OneDrive-TheUniversityofHongKong/IBD/C. difficile infection/MIDAS/population.csv") %>% 
  rename(country.. = `Country.Name`)
fida_ddd_p<-fida_ddd %>% 
  mutate(`country..` = case_when(
    `country..` == "Czech Republic" ~ "Czechia",
    `country..` == "Slovakia" ~ "Slovak Republic",
    `country..` == "Us" ~ "United States",
    `country..` == "Uk" ~ "United Kingdom",
    `country..` == "Turkey" ~ "Turkiye",
    TRUE ~ `country..`  
  )) %>% left_join(pop,by="country..")%>%
  filter(`country..` != "Grand Total")

int_ddd_units_cols <- grep("^int\\.ddd\\.units.*", names(fida_ddd_p), value = TRUE)
x_cols <- grep("^X.*", names(fida_ddd_p), value = TRUE)

get_suffix <- function(col_name) {
  substr(col_name, nchar(col_name)-3, nchar(col_name))
}

col_pairs <- map(int_ddd_units_cols, function(in_col) {
  in_suffix <- get_suffix(in_col)
  x_col <- x_cols[which(map_chr(x_cols, get_suffix) == in_suffix)]
  if (length(x_col) == 1) {
    return(c(in_col, x_col))
  } else {
    return(NULL)
  }
}) %>% compact() 

#DDD/100K
for (pair in col_pairs) {
  in_col_name <- pair[1]
  x_col_name <- pair[2]
  fida_ddd_p[[in_col_name]] <- fida_ddd_p[[in_col_name]] / fida_ddd_p[[x_col_name]]*100000
}
fida_ddd_p <- fida_ddd_p %>%
  rename_with(~ sub("^int\\.ddd\\.units\\.", "fida", .x), starts_with("int.ddd.units.."))

#1.1.2 Fidaxomicin yearly consumptions_by country----
fida_long <- fida_ddd_p %>%
  pivot_longer(
    cols = starts_with("fida.q"),
    names_to = c("quarter", "year"),
    names_pattern = "^fida\\.(q\\d)\\.(\\d{4})$",
    values_to = "drug_usage"
  ) %>% select(country..,quarter,year,drug_usage)

fida_yearly <- fida_long %>%
  group_by(country.., year) %>%
  summarise(yearly_drug_usage = sum(drug_usage, na.rm = TRUE), .groups = "drop")

#1.1.3 Fidaxomicin yearly consumptions CAGR (95%CI)_by country-----
fida_yearly$year <- as.numeric(fida_yearly$year)

bootstrap_cagr <- function(df, n_boot = 1000, seed = 123) {
  set.seed(seed)
  
  df <- df %>%
    arrange(year) %>%
    filter(yearly_drug_usage > 0)
  
  if (nrow(df) < 2) {
    return(tibble(
      CAGR_point = NA_real_,
      CAGR_mean  = NA_real_,
      CI_lower   = NA_real_,
      CI_upper   = NA_real_
    ))
  }
  
  start_year <- min(df$year)
  end_year <- max(df$year)
  n <- end_year - start_year + 1
  
  # CAGR
  BV <- df %>% filter(year == start_year) %>% pull(yearly_drug_usage)
  EV <- df %>% filter(year == end_year)   %>% pull(yearly_drug_usage)
  
  cagr_point <- (EV / BV)^(1 / (n - 1)) - 1
  
  # Bootstrap 
  cagr_samples <- replicate(n_boot, {
    noise <- rnorm(nrow(df), mean = 0, sd = sd(df$yearly_drug_usage) * 0.05)
    boot_usage <- df$yearly_drug_usage + noise
    boot_usage <- pmax(boot_usage, 0.01)  
    
    BV_boot <- boot_usage[df$year == start_year]
    EV_boot <- boot_usage[df$year == end_year]
    
    (EV_boot / BV_boot)^(1 / (n - 1)) - 1
  })
  
  tibble(
    CAGR_point = cagr_point * 100,
    CAGR_mean  = mean(cagr_samples) * 100,
    CI_lower   = quantile(cagr_samples, 0.025) * 100,
    CI_upper   = quantile(cagr_samples, 0.975) * 100
  )
}

cagr_by_country <- fida_yearly %>%
  group_by(country..) %>%
  group_modify(~ bootstrap_cagr(.x, n_boot = 1000)) %>%
  ungroup()

View(cagr_by_country)

fida_wide <- fida_yearly %>%
  pivot_wider(
    names_from = year,        
    values_from = yearly_drug_usage       
  ) %>%
  rename_with(~ paste0("usage_", .), starts_with("20")) %>% 
  left_join(cagr_by_country,by="country..") %>% 
  rename(Country = country..) %>%
  select(-CAGR_mean) %>% 
  rename(CAGR=CAGR_point)

#1.2.1 Fidaxomicin quarterly consumption_all-----
fida_ddd <- fida %>% 
  group_by(country..) %>% 
  select(country.., starts_with("int.ddd.units")) %>% 
  summarize(across(starts_with("int.ddd.units"), ~ sum(.x, na.rm = TRUE)))

fida_ddd$country.. <- str_to_title(fida_ddd$country..)

fida_ddd_p<-fida_ddd %>% 
  mutate(`country..` = case_when(
    `country..` == "Czech Republic" ~ "Czechia",
    `country..` == "Slovakia" ~ "Slovak Republic",
    `country..` == "Us" ~ "United States",
    `country..` == "Uk" ~ "United Kingdom",
    `country..` == "Turkey" ~ "Turkiye",
    TRUE ~ `country..` 
  )) %>% left_join(pop,by="country..")%>%
  filter(`country..` != "Grand Total")
fida_ddd_p_a <-   fida_ddd_p  %>%   
  select(starts_with("int.ddd.units"),starts_with("X20")) %>%
  summarize(
    across(starts_with("int.ddd.units."), ~sum(.x, na.rm = TRUE)),
    across(starts_with("X20"), ~sum(.x, na.rm = TRUE))
  )
int_ddd_units_cols <- grep("^int\\.ddd\\.units.*", names(fida_ddd_p_a), value = TRUE)
x_cols <- grep("^X.*", names(fida_ddd_p_a), value = TRUE)

get_suffix <- function(col_name) {
  substr(col_name, nchar(col_name)-3, nchar(col_name))
}

col_pairs <- map(int_ddd_units_cols, function(in_col) {
  in_suffix <- get_suffix(in_col)
  x_col <- x_cols[which(map_chr(x_cols, get_suffix) == in_suffix)]
  if (length(x_col) == 1) {
    return(c(in_col, x_col))
  } else {
    return(NULL)
  }
}) %>% compact() 
# DDD/100K
for (pair in col_pairs) {
  in_col_name <- pair[1]
  x_col_name <- pair[2]
  fida_ddd_p_a[[in_col_name]] <- fida_ddd_p_a[[in_col_name]] / fida_ddd_p_a[[x_col_name]]*100000
}
fida_ddd_p_a <- fida_ddd_p_a %>%
  rename_with(~ sub("^int\\.ddd\\.units\\.", "fida", .x), starts_with("int.ddd.units.."))

#1.2.2 Fidaxomicin yearly consumptions_all----
fida_long <- fida_ddd_p_a %>%
  pivot_longer(
    cols = starts_with("fida.q"),
    names_to = c("quarter", "year"),
    names_pattern = "^fida\\.(q\\d)\\.(\\d{4})$",
    values_to = "drug_usage"
  ) %>% select(quarter,year,drug_usage)

fida_yearly <- fida_long %>%
  group_by( year) %>%
  summarise(yearly_drug_usage = sum(drug_usage, na.rm = TRUE), .groups = "drop")
View(fida_yearly)

#1.2.3 Fidaxomicin yearly consumptions CAGR_all#####
fida_yearly$year <- as.numeric(fida_yearly$year)

cagr_all <- fida_yearly %>%
  group_modify(~ bootstrap_cagr(.x, n_boot = 1000)) %>%
  ungroup()

View(cagr_all)


#1.3.1 Fidaxomicin quarterly expenditure_by country----
fida_exp <- fida %>% 
  group_by(country..) %>% 
  select(country.., starts_with("usd.mnf")) %>% 
  summarize(across(starts_with("usd.mnf"), ~ sum(.x, na.rm = TRUE)))

fida_exp$country.. <- str_to_title(fida_exp$country..)
fida_exp_p<-fida_exp %>% 
  mutate(`country..` = case_when(
    `country..` == "Czech Republic" ~ "Czechia",
    `country..` == "Slovakia" ~ "Slovak Republic",
    `country..` == "Us" ~ "United States",
    `country..` == "Uk" ~ "United Kingdom",
    `country..` == "Turkey" ~ "Turkiye",
    TRUE ~ `country..`  
  )) %>% left_join(pop,by="country..")%>%
  filter(`country..` != "Grand Total")

usd_mnf_cols <- grep("^usd\\.mnf.*", names(fida_exp_p), value = TRUE)
x_cols <- grep("^X.*", names(fida_exp_p), value = TRUE)

get_suffix <- function(col_name) {
  substr(col_name, nchar(col_name)-3, nchar(col_name))
}
col_pairs <- map(usd_mnf_cols, function(in_col) {
  in_suffix <- get_suffix(in_col)
  x_col <- x_cols[which(map_chr(x_cols, get_suffix) == in_suffix)]
  if (length(x_col) == 1) {
    return(c(in_col, x_col))
  } else {
    return(NULL)
  }
}) %>% compact() 

for (pair in col_pairs) {
  in_col_name <- pair[1]
  x_col_name <- pair[2]
  fida_exp_p[[in_col_name]] <- fida_exp_p[[in_col_name]] / fida_exp_p[[x_col_name]]
}
fida_exp_p <- fida_exp_p %>%
  rename_with(~ sub("^usd\\.mnf\\.", "fida", .x), starts_with("usd."))

#1.3.2 Fidaxomicin yearly expenditure_by country----
fida_long_e <- fida_exp_p %>%
  pivot_longer(
    cols = starts_with("fida.q"),
    names_to = c("quarter", "year"),
    names_pattern = "^fida\\.(q\\d)\\.(\\d{4})$",
    values_to = "usd"
  ) %>% select(country..,quarter,year,usd)

fida_yearly_e <- fida_long_e %>%
  group_by(country.., year) %>%
  summarise(yearly_usd = sum(usd, na.rm = TRUE), .groups = "drop")

#inflation_rates
inflation_rates <- c(2.07, 1.46, 1.62, 0.12, 1.26, 2.13, 2.44, 1.81, 1.23, 4.70, 8.00) / 100
inflation_factors <- 1 + inflation_rates
cumulative_inflation_factors <- rev(cumprod(rev(inflation_factors)))
cumulative_inflation_factors <- c(cumulative_inflation_factors, 1)
years <- 2012:2023
inflation_adjustment <- data.frame(year = years, adjustment_factor = cumulative_inflation_factors)
fida_yearly_e$year <- as.integer(fida_yearly_e$year)

fida_yearly_e_adjusted <- fida_yearly_e %>%
  left_join(inflation_adjustment, by = "year") %>%
  mutate(yearly_usd_adjusted = yearly_usd * adjustment_factor) %>%
  select(-adjustment_factor,-yearly_usd) 

#1.3.3 Fidaxomicin yearly expenditure CAGR_by country-------
bootstrap_cagr_e <- function(df, n_boot = 1000, seed = 123) {
  set.seed(seed)
  
  df <- df %>%
    arrange(year) %>%
    filter(yearly_usd_adjusted > 0)
  
  if (nrow(df) < 2) {
    return(tibble(
      CAGR_point = NA_real_,
      CAGR_mean  = NA_real_,
      CI_lower   = NA_real_,
      CI_upper   = NA_real_
    ))
  }
  
  start_year <- min(df$year)
  end_year <- max(df$year)
  n <- end_year - start_year + 1
  
  # CAGR
  BV <- df %>% filter(year == start_year) %>% pull(yearly_usd_adjusted)
  EV <- df %>% filter(year == end_year)   %>% pull(yearly_usd_adjusted)
  
  cagr_point <- (EV / BV)^(1 / (n - 1)) - 1
  
  # Bootstrap 
  cagr_samples <- replicate(n_boot, {
    noise <- rnorm(nrow(df), mean = 0, sd = sd(df$yearly_usd_adjusted) * 0.05)
    boot_usd <- df$yearly_usd_adjusted + noise
    boot_usd <- pmax(boot_usd, 0.00001)  
    
    BV_boot <- boot_usd[df$year == start_year]
    EV_boot <- boot_usd[df$year == end_year]
    
    (EV_boot / BV_boot)^(1 / (n - 1)) - 1
  })
  
  tibble(
    CAGR_point = cagr_point * 100,
    CAGR_mean  = mean(cagr_samples) * 100,
    CI_lower   = quantile(cagr_samples, 0.025) * 100,
    CI_upper   = quantile(cagr_samples, 0.975) * 100
  )
}

cagr_by_country_e <- fida_yearly_e_adjusted %>%
  group_by(country..) %>%
  group_modify(~ bootstrap_cagr_e(.x, n_boot = 1000)) %>%
  ungroup()

View(cagr_by_country_e)

fida_wide_e <- fida_yearly_e_adjusted %>%
  pivot_wider(
    names_from = year,        
    values_from = yearly_usd_adjusted       
  ) %>%
  rename_with(~ paste0("usd_", .), starts_with("20")) %>% 
  left_join(cagr_by_country_e,by="country..") %>% 
  rename(Country = country..) %>%
  select(-CAGR_mean) %>% 
  rename(CAGR_e = CAGR_point)

class<-read_xlsx("/Users/yinz/Library/CloudStorage/OneDrive-TheUniversityofHongKong/IBD/C. difficile infection/MIDAS/CLASS.xlsx") %>% 
  rename(Country=country)
fida_ce<-fida_wide %>% left_join(fida_wide_e,by="Country") %>% 
  left_join(class, by="Country")
 
ppp<-read_xls("/Users/yinz/Library/CloudStorage/OneDrive-TheUniversityofHongKong/IBD/C. difficile infection/MIDAS/ppp.xls")

fida_ce <-fida_ce %>% left_join(ppp,by="Country")
fida_ce$Regions <- NA  

# contents
fida_ce$Regions[fida_ce$Country %in% c("Australia")] <- "Oceania"
fida_ce$Regions[fida_ce$Country %in% c("Austria", "Belgium", "Croatia", "Czechia", "Finland", "France", "Germany", "Greece", "Hungary", "Ireland", "Italy", "Latvia", "Lithuania", "Netherlands", "Norway", "Poland", "Portugal", "Romania", "Slovak Republic", "Slovenia", "Spain", "Sweden", "Switzerland", "United Kingdom")] <- "Europe"
fida_ce$Regions[fida_ce$Country %in% c("Canada", "Puerto Rico", "United States")] <- "North America"
fida_ce$Regions[fida_ce$Country %in% c("Japan", "Lebanon", "Saudi Arabia", "Taiwan", "Turkiye")] <- "Asia"
fida_ce$Regions[fida_ce$Country %in% c("South Africa")] <- "Africa"
write_xlsx(fida_ce, "/Users/yinz/Library/CloudStorage/OneDrive-TheUniversityofHongKong/IBD/C. difficile infection/MIDAS/Fidaxomicin_by country.xlsx")

#1.4.1 Fidaxomicin quarterly expenditure_all----
fida_exp <- fida %>% 
  group_by(country..) %>% 
  select(country.., starts_with("usd.mnf")) %>% 
  summarize(across(starts_with("usd.mnf"), ~ sum(.x, na.rm = TRUE)))

fida_exp$country.. <- str_to_title(fida_exp$country..)
fida_exp_p<-fida_exp %>% 
  mutate(`country..` = case_when(
    `country..` == "Czech Republic" ~ "Czechia",
    `country..` == "Slovakia" ~ "Slovak Republic",
    `country..` == "Us" ~ "United States",
    `country..` == "Uk" ~ "United Kingdom",
    `country..` == "Turkey" ~ "Turkiye",
    TRUE ~ `country..` 
  )) %>% left_join(pop,by="country..")%>%
  filter(`country..` != "Grand Total")

fida_exp_p_a <-   fida_exp_p  %>%   
  select(starts_with("usd.mnf."),starts_with("X20")) %>%
  summarize(
    across(starts_with("usd.mnf."), ~sum(.x, na.rm = TRUE)),
    across(starts_with("X20"), ~sum(.x, na.rm = TRUE))
  )

usd_mnf_cols <- grep("^usd\\.mnf.*", names(fida_exp_p_a), value = TRUE)
x_cols <- grep("^X.*", names(fida_exp_p_a), value = TRUE)
get_suffix <- function(col_name) {
  substr(col_name, nchar(col_name)-3, nchar(col_name))
}

col_pairs <- map(usd_mnf_cols, function(in_col) {
  in_suffix <- get_suffix(in_col)
  x_col <- x_cols[which(map_chr(x_cols, get_suffix) == in_suffix)]
  if (length(x_col) == 1) {
    return(c(in_col, x_col))
  } else {
    return(NULL)
  }
}) %>% compact() 

for (pair in col_pairs) {
  in_col_name <- pair[1]
  x_col_name <- pair[2]
  fida_exp_p_a[[in_col_name]] <- fida_exp_p_a[[in_col_name]] / fida_exp_p_a[[x_col_name]]
}
fida_exp_p_a <- fida_exp_p_a %>%
  rename_with(~ sub("^usd\\.mnf\\.", "fida", .x), starts_with("usd."))

#1.4.2 Fidaxomicin yearly expenditure_all-----
fida_long_e <- fida_exp_p_a %>%
  pivot_longer(
    cols = starts_with("fida.q"),
    names_to = c("quarter", "year"),
    names_pattern = "^fida\\.(q\\d)\\.(\\d{4})$",
    values_to = "usd"
  ) %>% select(quarter,year,usd)

fida_yearly_e <- fida_long_e %>%
  group_by(year) %>%
  summarise(yearly_usd = sum(usd, na.rm = TRUE), .groups = "drop")
#inflation_rates
inflation_rates <- c(2.07, 1.46, 1.62, 0.12, 1.26, 2.13, 2.44, 1.81, 1.23, 4.70, 8.00) / 100
inflation_factors <- 1 + inflation_rates
cumulative_inflation_factors <- rev(cumprod(rev(inflation_factors)))
cumulative_inflation_factors <- c(cumulative_inflation_factors, 1)
years <- 2012:2023
inflation_adjustment <- data.frame(year = years, adjustment_factor = cumulative_inflation_factors)
fida_yearly_e$year <- as.integer(fida_yearly_e$year)

fida_yearly_e_adjusted <- fida_yearly_e %>%
  left_join(inflation_adjustment, by = "year") %>%
  mutate(yearly_usd_adjusted = yearly_usd * adjustment_factor) %>%
  select(-adjustment_factor,-yearly_usd) 
round(fida_yearly_e_adjusted$yearly_usd_adjusted,3)

#1.4.3 Fidaxomicin yearly expenditure CAGR_all------
cagr_by_country_e <- fida_yearly_e_adjusted %>%
  group_modify(~ bootstrap_cagr_e(.x, n_boot = 1000)) %>%
  ungroup()
View(cagr_by_country_e)

#1.5.1 Fidaxomicin yearly expenditure_by content----
#fida q_expenditure#
fida_exp <- fida %>% 
  group_by(country..) %>% 
  select(country.., starts_with("usd.mnf")) %>% 
  summarize(across(starts_with("usd.mnf"), ~ sum(.x, na.rm = TRUE)))
pop<-read.csv("/Users/yinz/Library/CloudStorage/OneDrive-TheUniversityofHongKong/IBD/C. difficile infection/MIDAS/population.csv") %>% 
  rename(country.. = `Country.Name`)
fida_exp$country.. <- str_to_title(fida_exp$country..)
fida_exp_p<-fida_exp %>% 
  mutate(`country..` = case_when(
    `country..` == "Czech Republic" ~ "Czechia",
    `country..` == "Slovakia" ~ "Slovak Republic",
    `country..` == "Us" ~ "United States",
    `country..` == "Uk" ~ "United Kingdom",
    `country..` == "Turkey" ~ "Turkiye",
    TRUE ~ `country..`  
  )) %>% left_join(pop,by="country..")%>%
  filter(`country..` != "Grand Total")
# Add continent
country_continent <- data.frame(
  country = c("Ireland", "Switzerland", "Norway", "Singapore", "United States",
              "Australia", "Netherlands", "Austria", "Sweden", "Finland",
              "Belgium", "Canada", "Germany", "United Kingdom", "France",
              "Italy", "Puerto Rico", "Japan", "Korea, Rep.", "Spain",
              "Saudi Arabia", "Slovenia", "Taiwan", "Estonia", "Czechia",
              "Lithuania", "Portugal", "Latvia", "Slovak Republic", "Greece",
              "Poland", "Hungary", "Croatia", "Romania", "Turkiye",
              "Argentina", "Bosnia and Herzegovina", "Thailand", "Colombia", "South Africa",
              "Lebanon", "Bangladesh", "India"),
  continent = c("Europe", "Europe", "Europe", "Asia", "Northern America",
                "Oceania", "Europe", "Europe", "Europe", "Europe",
                "Europe", "Northern America", "Europe", "Europe", "Europe",
                "Europe", "Latin America and the Caribbean", "Asia", "Asia", "Europe",
                "Asia", "Europe", "Asia", "Europe", "Europe",
                "Europe", "Europe", "Europe", "Europe", "Europe",
                "Europe", "Europe", "Europe", "Europe", "Asia",
                "Latin America and the Caribbean", "Europe", "Asia", "Latin America and the Caribbean", "Africa",
                "Asia", "Asia", "Asia")
)
fida_exp_p <-   fida_exp_p  %>%rename(country = `country..`)%>% 
  left_join(country_continent, by = "country")  
fida_exp_p_c <-   fida_exp_p  %>%   group_by(continent) %>% 
  select(continent, starts_with("usd.mnf."),starts_with("X20")) %>%
  summarize(
    across(starts_with("usd.mnf."), ~sum(.x, na.rm = TRUE)),
    across(starts_with("X20"), ~sum(.x, na.rm = TRUE))
  )

usd_mnf_cols <- grep("^usd\\.mnf.*", names(fida_exp_p_c), value = TRUE)
x_cols <- grep("^X.*", names(fida_exp_p_c), value = TRUE)

get_suffix <- function(col_name) {
  substr(col_name, nchar(col_name)-3, nchar(col_name))
}
col_pairs <- map(usd_mnf_cols, function(in_col) {
  in_suffix <- get_suffix(in_col)
  x_col <- x_cols[which(map_chr(x_cols, get_suffix) == in_suffix)]
  if (length(x_col) == 1) {
    return(c(in_col, x_col))
  } else {
    return(NULL)
  }
}) %>% compact() 

#USD/capita
for (pair in col_pairs) {
  in_col_name <- pair[1]
  x_col_name <- pair[2]
  fida_exp_p_c[[in_col_name]] <- fida_exp_p_c[[in_col_name]] / fida_exp_p_c[[x_col_name]]
}
fida_exp_p_c <- fida_exp_p_c %>%
  rename_with(~ sub("^usd\\.mnf\\.", "fida", .x), starts_with("usd."))

#fida yearly_expenditure
fida_long_e <- fida_exp_p_c %>%
  pivot_longer(
    cols = starts_with("fida.q"),
    names_to = c("quarter", "year"),
    names_pattern = "^fida\\.(q\\d)\\.(\\d{4})$",
    values_to = "usd"
  ) %>% select(continent,quarter,year,usd)

fida_yearly_e <- fida_long_e %>%
  group_by(continent, year) %>%
  summarise(yearly_usd = sum(usd, na.rm = TRUE), .groups = "drop")
#inflation_rates
inflation_rates <- c(2.07, 1.46, 1.62, 0.12, 1.26, 2.13, 2.44, 1.81, 1.23, 4.70, 8.00) / 100
inflation_factors <- 1 + inflation_rates
cumulative_inflation_factors <- rev(cumprod(rev(inflation_factors)))
cumulative_inflation_factors <- c(cumulative_inflation_factors, 1)
years <- 2012:2023
inflation_adjustment <- data.frame(year = years, adjustment_factor = cumulative_inflation_factors)
fida_yearly_e$year <- as.integer(fida_yearly_e$year)

fida_yearly_e_adjusted <- fida_yearly_e %>%
  left_join(inflation_adjustment, by = "year") %>%
  mutate(yearly_usd_adjusted = yearly_usd * adjustment_factor) %>%
  select(-adjustment_factor,-yearly_usd) 
View(fida_yearly_e_adjusted)
round(fida_yearly_e_adjusted$yearly_usd_adjusted,3)

#1.5.2 Fidaxomicin yearly expenditure CAGR_by continent -----
cagr_by_country_e <- fida_yearly_e_adjusted %>%
  group_by(continent) %>%
  group_modify(~ bootstrap_cagr_e(.x, n_boot = 1000)) %>%
  ungroup()

View(cagr_by_country_e)

#1.6.1 Fidaxomicin expenditure_by income-----
fida_exp <- fida %>% 
  group_by(country..) %>% 
  select(country.., starts_with("usd.mnf")) %>% 
  summarize(across(starts_with("usd.mnf"), ~ sum(.x, na.rm = TRUE)))
pop<-read.csv("/Users/yinz/Library/CloudStorage/OneDrive-TheUniversityofHongKong/IBD/C. difficile infection/MIDAS/population.csv") %>% 
  rename(country.. = `Country.Name`)
fida_exp$country.. <- str_to_title(fida_exp$country..)
fida_exp_p<-fida_exp %>% 
  mutate(`country..` = case_when(
    `country..` == "Czech Republic" ~ "Czechia",
    `country..` == "Slovakia" ~ "Slovak Republic",
    `country..` == "Us" ~ "United States",
    `country..` == "Uk" ~ "United Kingdom",
    `country..` == "Turkey" ~ "Turkiye",
    TRUE ~ `country..`  
  )) %>% left_join(pop,by="country..")%>%
  filter(`country..` != "Grand Total")

class<-read_xlsx("/Users/yinz/Library/CloudStorage/OneDrive-TheUniversityofHongKong/IBD/C. difficile infection/MIDAS/CLASS.xlsx")
fida_exp_p <-   fida_exp_p  %>%rename(country = `country..`)%>% 
  left_join(class, by = "country") 
fida_exp_p_inc <-   fida_exp_p  %>%   group_by(`Income group`) %>% 
  select(`Income group`, starts_with("usd.mnf."),starts_with("X20")) %>%
  summarize(
    across(starts_with("usd.mnf."), ~sum(.x, na.rm = TRUE)),
    across(starts_with("X20"), ~sum(.x, na.rm = TRUE))
  )

usd_mnf_cols <- grep("^usd\\.mnf.*", names(fida_exp_p_inc), value = TRUE)
x_cols <- grep("^X.*", names(fida_exp_p_inc), value = TRUE)

get_suffix <- function(col_name) {
  substr(col_name, nchar(col_name)-3, nchar(col_name))
}

col_pairs <- map(usd_mnf_cols, function(in_col) {
  in_suffix <- get_suffix(in_col)
  x_col <- x_cols[which(map_chr(x_cols, get_suffix) == in_suffix)]
  if (length(x_col) == 1) {
    return(c(in_col, x_col))
  } else {
    return(NULL)
  }
}) %>% compact() 
# USD/capita
for (pair in col_pairs) {
  in_col_name <- pair[1]
  x_col_name <- pair[2]
  fida_exp_p_inc[[in_col_name]] <- fida_exp_p_inc[[in_col_name]] / fida_exp_p_inc[[x_col_name]]
}
fida_exp_p_inc <- fida_exp_p_inc %>%
  rename_with(~ sub("^usd\\.mnf\\.", "fida", .x), starts_with("usd."))

#fida yearly_expenditure
fida_long_e <- fida_exp_p_inc %>%
  pivot_longer(
    cols = starts_with("fida.q"),
    names_to = c("quarter", "year"),
    names_pattern = "^fida\\.(q\\d)\\.(\\d{4})$",
    values_to = "usd"
  ) %>% select(`Income group`,quarter,year,usd)

fida_yearly_e <- fida_long_e %>%
  group_by(`Income group`, year) %>%
  summarise(yearly_usd = sum(usd, na.rm = TRUE), .groups = "drop")
#inflation_rates
inflation_rates <- c(2.07, 1.46, 1.62, 0.12, 1.26, 2.13, 2.44, 1.81, 1.23, 4.70, 8.00) / 100
inflation_factors <- 1 + inflation_rates
cumulative_inflation_factors <- rev(cumprod(rev(inflation_factors)))
cumulative_inflation_factors <- c(cumulative_inflation_factors, 1)
years <- 2012:2023
inflation_adjustment <- data.frame(year = years, adjustment_factor = cumulative_inflation_factors)
fida_yearly_e$year <- as.integer(fida_yearly_e$year)

fida_yearly_e_adjusted <- fida_yearly_e %>%
  left_join(inflation_adjustment, by = "year") %>%
  mutate(yearly_usd_adjusted = yearly_usd * adjustment_factor) %>%
  select(-adjustment_factor,-yearly_usd) 
View(fida_yearly_e_adjusted)
round(fida_yearly_e_adjusted$yearly_usd_adjusted,3)

#1.6.2 Fidaxomicin yearly expenditure CAGR_by income-----
bootstrap_cagr_e_fida_income <- function(df, n_boot = 1000, seed = 123) {
  set.seed(seed)
  
  df <- df %>%
    arrange(year) %>%
    filter(yearly_usd_adjusted > 0)
  
  if (nrow(df) < 2) {
    return(tibble(
      CAGR_point = NA_real_,
      CAGR_mean  = NA_real_,
      CI_lower   = NA_real_,
      CI_upper   = NA_real_
    ))
  }
  
  start_year <- min(df$year)
  end_year <- max(df$year)
  n <- end_year - start_year + 1
  
  # CAGR
  BV <- df %>% filter(year == start_year) %>% pull(yearly_usd_adjusted)
  EV <- df %>% filter(year == end_year)   %>% pull(yearly_usd_adjusted)
  
  cagr_point <- (EV / BV)^(1 / (n - 1)) - 1
  
  # Bootstrap 
  cagr_samples <- replicate(n_boot, {
    noise <- rnorm(nrow(df), mean = 0, sd = sd(df$yearly_usd_adjusted) * 0.05)
    boot_usd <- df$yearly_usd_adjusted + noise
    boot_usd <- pmax(boot_usd, 0.000005)  
    
    BV_boot <- boot_usd[df$year == start_year]
    EV_boot <- boot_usd[df$year == end_year]
    
    (EV_boot / BV_boot)^(1 / (n - 1)) - 1
  })
  
  tibble(
    CAGR_point = cagr_point * 100,
    CAGR_mean  = mean(cagr_samples) * 100,
    CI_lower   = quantile(cagr_samples, 0.025) * 100,
    CI_upper   = quantile(cagr_samples, 0.975) * 100
  )
}

cagr_by_country_e <- fida_yearly_e_adjusted %>%
  group_by(`Income group`) %>%
  group_modify(~ bootstrap_cagr_e_fida_income(.x, n_boot = 1000)) %>%
  ungroup()

View(cagr_by_country_e)

#1.7.1 Fidaxomicin comsunption_by continent----   
fida_ddd <- fida %>% 
  group_by(country..) %>% 
  select(country.., starts_with("int.ddd.units")) %>% 
  summarize(across(starts_with("int.ddd.units"), ~ sum(.x, na.rm = TRUE)))
fida_ddd$country.. <- str_to_title(fida_ddd$country..)
pop<-read.csv("/Users/yinz/Library/CloudStorage/OneDrive-TheUniversityofHongKong/IBD/C. difficile infection/MIDAS/population.csv") %>% 
  rename(country.. = `Country.Name`)
fida_ddd_p<-fida_ddd %>% 
  mutate(`country..` = case_when(
    `country..` == "Czech Republic" ~ "Czechia",
    `country..` == "Slovakia" ~ "Slovak Republic",
    `country..` == "Us" ~ "United States",
    `country..` == "Uk" ~ "United Kingdom",
    `country..` == "Turkey" ~ "Turkiye",
    TRUE ~ `country..`  
  )) %>% left_join(pop,by="country..")%>%
  filter(`country..` != "Grand Total")
fida_ddd_p <-   fida_ddd_p  %>%rename(country = `country..`)%>% 
  left_join(country_continent, by = "country")  
fida_ddd_p_c <-   fida_ddd_p  %>%   group_by(continent) %>% 
  select(continent, starts_with("int.ddd.units"),starts_with("X20")) %>%
  summarize(
    across(starts_with("int.ddd.units."), ~sum(.x, na.rm = TRUE)),
    across(starts_with("X20"), ~sum(.x, na.rm = TRUE))
  )

int_ddd_units_cols <- grep("^int\\.ddd\\.units.*", names(fida_ddd_p_c), value = TRUE)
x_cols <- grep("^X.*", names(fida_ddd_p_c), value = TRUE)

get_suffix <- function(col_name) {
  substr(col_name, nchar(col_name)-3, nchar(col_name))
}

col_pairs <- map(int_ddd_units_cols, function(in_col) {
  in_suffix <- get_suffix(in_col)
  x_col <- x_cols[which(map_chr(x_cols, get_suffix) == in_suffix)]
  if (length(x_col) == 1) {
    return(c(in_col, x_col))
  } else {
    return(NULL)
  }
}) %>% compact() 
# DDD/100K
for (pair in col_pairs) {
  in_col_name <- pair[1]
  x_col_name <- pair[2]
  fida_ddd_p_c[[in_col_name]] <- fida_ddd_p_c[[in_col_name]] / fida_ddd_p_c[[x_col_name]]*100000
}
fida_ddd_p_c <- fida_ddd_p_c %>%
  rename_with(~ sub("^int\\.ddd\\.units\\.", "fidaxomicin", .x), starts_with("int.ddd.units.."))

#fida_continent_by continent yearly
fida_long_c <- fida_ddd_p_c %>%
  pivot_longer(
    cols = starts_with("fidaxomicin.q"),
    names_to = c("quarter", "year"),
    names_pattern = "^fidaxomicin\\.(q\\d)\\.(\\d{4})$",
    values_to = "drug_usage"
  ) %>% select(continent,quarter,year,drug_usage)
write_xlsx(fida_long_c,"/Users/yinz/Library/CloudStorage/OneDrive-TheUniversityofHongKong/IBD/C. difficile infection/MIDAS/fida_long_c.xlsx")

fida_c_yearly <- fida_long_c %>%
  group_by(continent, year) %>%
  summarise(yearly_drug_usage = sum(drug_usage, na.rm = TRUE), .groups = "drop")

#1.7.2 Fidaxomicin comsunption CAGR_by continent----
fida_c_yearly$year <- as.numeric(fida_c_yearly$year)

cagr_by_continent <- fida_c_yearly %>%
  group_by(continent) %>%
  group_modify(~ bootstrap_cagr(.x, n_boot = 1000)) %>%
  ungroup()

View(cagr_by_continent)

#1.8.1 Fidaxomicin consumption_by income----
fida_ddd <- fida %>% 
  group_by(country..) %>% 
  select(country.., starts_with("int.ddd.units")) %>% 
  summarize(across(starts_with("int.ddd.units"), ~ sum(.x, na.rm = TRUE)))
library(stringr)
fida_ddd$country.. <- str_to_title(fida_ddd$country..)
fida_ddd_p<-fida_ddd %>% 
  mutate(`country..` = case_when(
    `country..` == "Czech Republic" ~ "Czechia",
    `country..` == "Slovakia" ~ "Slovak Republic",
    `country..` == "Us" ~ "United States",
    `country..` == "Uk" ~ "United Kingdom",
    `country..` == "Turkey" ~ "Turkiye",
    TRUE ~ `country..`  
  )) %>% left_join(pop,by="country..")%>%
  filter(`country..` != "Grand Total")
class<-read_xlsx("/Users/yinz/Library/CloudStorage/OneDrive-TheUniversityofHongKong/IBD/C. difficile infection/MIDAS/CLASS.xlsx")
fida_ddd_p <-   fida_ddd_p  %>%rename(country = `country..`)%>% 
  left_join(class, by = "country")  
fida_ddd_p_inc <-   fida_ddd_p  %>%   group_by(`Income group`) %>% 
  select(`Income group`, starts_with("int.ddd.units"),starts_with("X20")) %>%
  summarize(
    across(starts_with("int.ddd.units."), ~sum(.x, na.rm = TRUE)),
    across(starts_with("X20"), ~sum(.x, na.rm = TRUE))
  )

int_ddd_units_cols <- grep("^int\\.ddd\\.units.*", names(fida_ddd_p_inc), value = TRUE)
x_cols <- grep("^X.*", names(fida_ddd_p_inc), value = TRUE)
get_suffix <- function(col_name) {
  substr(col_name, nchar(col_name)-3, nchar(col_name))
}
col_pairs <- map(int_ddd_units_cols, function(in_col) {
  in_suffix <- get_suffix(in_col)
  x_col <- x_cols[which(map_chr(x_cols, get_suffix) == in_suffix)]
  if (length(x_col) == 1) {
    return(c(in_col, x_col))
  } else {
    return(NULL)
  }
}) %>% compact() 
# DDD/100K
for (pair in col_pairs) {
  in_col_name <- pair[1]
  x_col_name <- pair[2]
  fida_ddd_p_inc[[in_col_name]] <- fida_ddd_p_inc[[in_col_name]] / fida_ddd_p_inc[[x_col_name]]*100000
}
fida_ddd_p_inc <- fida_ddd_p_inc %>%
  rename_with(~ sub("^int\\.ddd\\.units\\.", "fidaxomicin", .x), starts_with("int.ddd.units.."))
# fida_consumption_ income yearly
fida_long_inc <- fida_ddd_p_inc %>%
  pivot_longer(
    cols = starts_with("fidaxomicin.q"),
    names_to = c("quarter", "year"),
    names_pattern = "^fidaxomicin\\.(q\\d)\\.(\\d{4})$",
    values_to = "drug_usage"
  ) %>% select(`Income group`,quarter,year,drug_usage)
#write_xlsx(fida_long_inc,"/Users/yinz/Library/CloudStorage/OneDrive-TheUniversityofHongKong/IBD/C. difficile infection/MIDAS/fida_long_inc.xlsx")

fida_inc_yearly <- fida_long_inc %>%
  group_by(`Income group`, year) %>%
  summarise(yearly_drug_usage = sum(drug_usage, na.rm = TRUE), .groups = "drop")
round(fida_inc_yearly$yearly_drug_usage,2)

#1.8.2 Fidaxomicin consumption CAGR_by income----
fida_inc_yearly$year <- as.numeric(fida_inc_yearly$year)

bootstrap_cagr_inc <- function(df, n_boot = 1000, seed = 123) {
  set.seed(seed)
  
  df <- df %>%
    arrange(year) %>%
    filter(yearly_drug_usage > 0)
  
  if (nrow(df) < 2) {
    return(tibble(
      CAGR_point = NA_real_,
      CAGR_mean  = NA_real_,
      CI_lower   = NA_real_,
      CI_upper   = NA_real_
    ))
  }
  
  start_year <- min(df$year)
  end_year <- max(df$year)
  n <- end_year - start_year + 1
  
  # CAGR
  BV <- df %>% filter(year == start_year) %>% pull(yearly_drug_usage)
  EV <- df %>% filter(year == end_year)   %>% pull(yearly_drug_usage)
  
  cagr_point <- (EV / BV)^(1 / (n - 1)) - 1
  
  # Bootstrap 
  cagr_samples <- replicate(n_boot, {
    noise <- rnorm(nrow(df), mean = 0, sd = sd(df$yearly_drug_usage) * 0.05)
    boot_usage <- df$yearly_drug_usage + noise
    boot_usage <- pmax(boot_usage, 0.005)  
    
    BV_boot <- boot_usage[df$year == start_year]
    EV_boot <- boot_usage[df$year == end_year]
    
    (EV_boot / BV_boot)^(1 / (n - 1)) - 1
  })
  
  tibble(
    CAGR_point = cagr_point * 100,
    CAGR_mean  = mean(cagr_samples) * 100,
    CI_lower   = quantile(cagr_samples, 0.025) * 100,
    CI_upper   = quantile(cagr_samples, 0.975) * 100
  )
}

cagr_by_inc <- fida_inc_yearly %>%
  group_by(`Income group`) %>%
  group_modify(~ bootstrap_cagr_inc(.x, n_boot = 1000)) %>%
  ungroup()

View(cagr_by_inc)

#2. Oral vancomycin------
#2.1.1 Oral vancomycin quarterly consumption_by country-----
colnames(vanc) <- tolower(make.names(colnames(vanc)))
names(vanc)
vanc_o<-vanc %>% 
  filter(grepl("^[ABDE]", `nfc123`))

unique(vanc_o$pack.strength)
#[1] "0250MG" "0125MG" "0000"   "0500MG" "0050MG" "0025MG"
unique(vanc_o$nfc123)
#[1] "ACA CAPSULES"       "ACD ENTERIC CT CAP" "DEK SOLUBLE POWDER" "DEP ORAL U-D PWDR"  "DGJ DRY SYRUP/DROP" "DGA ORAL LIQUID"    "DGK SUSPENSION"     "AAA TABLETS"     

vanc_ddd <- vanc_o %>% 
  group_by(country) %>% 
  dplyr::select(country, starts_with("int.ddd.units")) %>% 
  summarize(across(starts_with("int.ddd.units"), ~ sum(.x, na.rm = TRUE)))
vanc_ddd$country <- str_to_title(vanc_ddd$country)
pop<-read.csv("/Users/yinz/Library/CloudStorage/OneDrive-TheUniversityofHongKong/IBD/C. difficile infection/MIDAS/population.csv") %>% 
    rename(country = `Country.Name`)
vanc_ddd_p<-vanc_ddd %>% 
  mutate(`country` = case_when(
    `country` == "Czech Republic" ~ "Czechia",
    `country` == "Slovakia" ~ "Slovak Republic",
    `country` == "Us" ~ "United States",
    `country` == "Uk" ~ "United Kingdom",
    `country` == "Turkey" ~ "Turkiye",
    `country` == "Bosnia" ~ "Bosnia and Herzegovina",
    `country` == "Korea" ~ "Korea, Rep.",
    TRUE ~ `country`  
  )) %>% left_join(pop,by="country")%>%
  filter(`country` != "Grand Total")%>% 
  filter(`country` != "West Africa") %>% 
  filter(`country` != "Central America")

int_ddd_units_cols <- grep("^int\\.ddd\\.units.*", names(vanc_ddd_p), value = TRUE)
x_cols <- grep("^X.*", names(vanc_ddd_p), value = TRUE)

get_suffix <- function(col_name) {
  substr(col_name, nchar(col_name)-3, nchar(col_name))
}
col_pairs <- map(int_ddd_units_cols, function(in_col) {
  in_suffix <- get_suffix(in_col)
  x_col <- x_cols[which(map_chr(x_cols, get_suffix) == in_suffix)]
  if (length(x_col) == 1) {
    return(c(in_col, x_col))
  } else {
    return(NULL)
  }
}) %>% compact() 
#DDD/100K
for (pair in col_pairs) {
  in_col_name <- pair[1]
  x_col_name <- pair[2]
  vanc_ddd_p[[in_col_name]] <- vanc_ddd_p[[in_col_name]] / vanc_ddd_p[[x_col_name]]*100000
}
vanc_ddd_p <- vanc_ddd_p %>%
  rename_with(~ sub("^int\\.ddd\\.units\\.", "vanc.", .x), starts_with("int.ddd.units.")) 

#2.1.2 vanc yearly consumption_by country------
vanc_long <- vanc_ddd_p %>%
  pivot_longer(
    cols = starts_with("vanc.q"),
    names_to = c("quarter", "year"),
    names_pattern = "^vanc\\.(q\\d)\\.(\\d{4})$",
    values_to = "drug_usage"
  ) %>% select(country,quarter,year,drug_usage)

vanc_yearly <- vanc_long %>%
  group_by(country, year) %>%
  summarise(yearly_drug_usage = sum(drug_usage, na.rm = TRUE), .groups = "drop")

#2.1.3 vanc consumption CAGR_by country------
vanc_yearly$year <- as.numeric(vanc_yearly$year)

bootstrap_cagr_c_v <- function(df, n_boot = 1000, seed = 123) {
  set.seed(seed)
  
  df <- df %>%
    arrange(year) %>%
    filter(yearly_drug_usage > 0)
  
  if (nrow(df) < 2) {
    return(tibble(
      CAGR_point = NA_real_,
      CAGR_mean  = NA_real_,
      CI_lower   = NA_real_,
      CI_upper   = NA_real_
    ))
  }
  
  start_year <- min(df$year)
  end_year <- max(df$year)
  n <- end_year - start_year + 1
  
  # CAGR
  BV <- df %>% filter(year == start_year) %>% pull(yearly_drug_usage)
  EV <- df %>% filter(year == end_year)   %>% pull(yearly_drug_usage)
  
  cagr_point <- (EV / BV)^(1 / (n - 1)) - 1
  
  # Bootstrap 
  cagr_samples <- replicate(n_boot, {
    noise <- rnorm(nrow(df), mean = 0, sd = sd(df$yearly_drug_usage) * 0.05)
    boot_usage <- df$yearly_drug_usage + noise
    boot_usage <- pmax(boot_usage, 0.005)  
    
    BV_boot <- boot_usage[df$year == start_year]
    EV_boot <- boot_usage[df$year == end_year]
    
    (EV_boot / BV_boot)^(1 / (n - 1)) - 1
  })
  
  tibble(
    CAGR_point = cagr_point * 100,
    CAGR_mean  = mean(cagr_samples) * 100,
    CI_lower   = quantile(cagr_samples, 0.025) * 100,
    CI_upper   = quantile(cagr_samples, 0.975) * 100
  )
}



cagr_by_country <- vanc_yearly %>%
  group_by(country) %>%
  group_modify(~ bootstrap_cagr_c_v (.x, n_boot = 1000)) %>%
  ungroup()

View(cagr_by_country)

vanc_wide <- vanc_yearly %>%
  pivot_wider(
    names_from = year,       
    values_from = yearly_drug_usage      
  ) %>%
  rename_with(~ paste0("usage_", .), starts_with("20")) %>% 
  left_join(cagr_by_country,by="country") %>% 
  rename(Country = country) %>%
  select(-CAGR_mean) %>% 
  rename(CAGR=CAGR_point)

#2.2.1 vanc consumption_all---
vanc_ddd <- vanc_o %>% 
  group_by(country) %>% 
  select(country, starts_with("int.ddd.units")) %>% 
  summarize(across(starts_with("int.ddd.units"), ~ sum(.x, na.rm = TRUE)))
vanc_ddd$country <- str_to_title(vanc_ddd$country)

vanc_ddd_p<-vanc_ddd %>% 
  mutate(`country` = case_when(
    `country` == "Czech Republic" ~ "Czechia",
    `country` == "Slovakia" ~ "Slovak Republic",
    `country` == "Us" ~ "United States",
    `country` == "Uk" ~ "United Kingdom",
    `country` == "Turkey" ~ "Turkiye",
    `country` == "Bosnia" ~ "Bosnia and Herzegovina",
    `country` == "Korea" ~ "Korea, Rep.",
    TRUE ~ `country`  # 其他值保持不变
  )) %>% left_join(pop,by="country")%>%
  filter(`country` != "Grand Total")%>% 
  filter(`country` != "West Africa") %>% 
  filter(`country` != "Central America")
vanc_ddd_p_a <-   vanc_ddd_p  %>%   
  select(starts_with("int.ddd.units"),starts_with("X20")) %>%
  summarize(
    across(starts_with("int.ddd.units."), ~sum(.x, na.rm = TRUE)),
    across(starts_with("X20"), ~sum(.x, na.rm = TRUE))
  )

int_ddd_units_cols <- grep("^int\\.ddd\\.units.*", names(vanc_ddd_p_a), value = TRUE)
x_cols <- grep("^X.*", names(vanc_ddd_p_a), value = TRUE)

get_suffix <- function(col_name) {
  substr(col_name, nchar(col_name)-3, nchar(col_name))
}

col_pairs <- map(int_ddd_units_cols, function(in_col) {
  in_suffix <- get_suffix(in_col)
  x_col <- x_cols[which(map_chr(x_cols, get_suffix) == in_suffix)]
  if (length(x_col) == 1) {
    return(c(in_col, x_col))
  } else {
    return(NULL)
  }
}) %>% compact() 
# DDD/100K
for (pair in col_pairs) {
  in_col_name <- pair[1]
  x_col_name <- pair[2]
  vanc_ddd_p_a[[in_col_name]] <- vanc_ddd_p_a[[in_col_name]] / vanc_ddd_p_a[[x_col_name]]*100000
}
vanc_ddd_p_a <- vanc_ddd_p_a %>%
  rename_with(~ sub("^int\\.ddd\\.units\\.", "vanc.", .x), starts_with("int.ddd.units.")) 

#2.2.2 vanc yearly consumption_all----
vanc_long <- vanc_ddd_p_a %>%
  pivot_longer(
    cols = starts_with("vanc.q"),
    names_to = c("quarter", "year"),
    names_pattern = "^vanc\\.(q\\d)\\.(\\d{4})$",
    values_to = "drug_usage"
  ) %>% select(quarter,year,drug_usage)

vanc_yearly <- vanc_long %>%
  group_by(year) %>%
  summarise(yearly_drug_usage = sum(drug_usage, na.rm = TRUE), .groups = "drop")
round(vanc_yearly$yearly_drug_usage,2)

#2.2.3 vanc consumption CAGR_all-----
vanc_yearly$year <- as.numeric(vanc_yearly$year)

cagr_all <- vanc_yearly %>%
  group_modify(~ bootstrap_cagr(.x, n_boot = 1000)) %>%
  ungroup()

View(cagr_all)

#2.3.1 vanc quartly expenditure-----
vanc_exp <- vanc_o %>% 
  group_by(country) %>% 
  select(country, starts_with("usd.mnf")) %>% 
  summarize(across(starts_with("usd.mnf"), ~ sum(.x, na.rm = TRUE)))

vanc_exp$country <- str_to_title(vanc_exp$country)

vanc_exp_p<-vanc_exp %>% 
  mutate(`country` = case_when(
    `country` == "Czech Republic" ~ "Czechia",
    `country` == "Slovakia" ~ "Slovak Republic",
    `country` == "Us" ~ "United States",
    `country` == "Uk" ~ "United Kingdom",
    `country` == "Turkey" ~ "Turkiye",
    `country` == "Bosnia" ~ "Bosnia and Herzegovina",
    `country` == "Korea" ~ "Korea, Rep.",
    TRUE ~ `country`  
  )) %>% left_join(pop,by="country")%>%
  filter(`country` != "Grand Total")%>% 
  filter(`country` != "West Africa") %>% 
  filter(`country` != "Central America")

usd_mnf_cols <- grep("^usd\\.mnf.*", names(vanc_exp_p), value = TRUE)
x_cols <- grep("^X.*", names(vanc_exp_p), value = TRUE)

get_suffix <- function(col_name) {
  substr(col_name, nchar(col_name)-3, nchar(col_name))
}

col_pairs <- map(usd_mnf_cols, function(in_col) {
  in_suffix <- get_suffix(in_col)
  x_col <- x_cols[which(map_chr(x_cols, get_suffix) == in_suffix)]
  if (length(x_col) == 1) {
    return(c(in_col, x_col))
  } else {
    return(NULL)
  }
}) %>% compact() 
# USD/capita
for (pair in col_pairs) {
  in_col_name <- pair[1]
  x_col_name <- pair[2]
  vanc_exp_p[[in_col_name]] <- vanc_exp_p[[in_col_name]] / vanc_exp_p[[x_col_name]]
}
vanc_exp_p <- vanc_exp_p %>%
  rename_with(~ sub("^usd\\.mnf\\.", "vanc.", .x), starts_with("usd."))

#2.3.2 vanc yearly expenditure----
vanc_long_e <- vanc_exp_p %>%
  pivot_longer(
    cols = starts_with("vanc.q"),
    names_to = c("quarter", "year"),
    names_pattern = "^vanc\\.(q\\d)\\.(\\d{4})$",
    values_to = "usd"
  ) %>% select(country,quarter,year,usd)

vanc_yearly_e <- vanc_long_e %>%
  group_by(country, year) %>%
  summarise(yearly_usd = sum(usd, na.rm = TRUE), .groups = "drop")
vanc_yearly_e$year <- as.integer(vanc_yearly_e$year)

vanc_yearly_e_adjusted <- vanc_yearly_e %>%
  left_join(inflation_adjustment, by = "year") %>%
  mutate(yearly_usd_adjusted = yearly_usd * adjustment_factor) %>%
  select(-adjustment_factor,-yearly_usd) 

#2.3.3 vanc expenditure CAGR_by country----
bootstrap_cagr_e <- function(df, n_boot = 1000, seed = 123) {
  set.seed(seed)
  
  df <- df %>%
    arrange(year) %>%
    filter(yearly_usd_adjusted > 0)
  
  if (nrow(df) < 2) {
    return(tibble(
      CAGR_point = NA_real_,
      CAGR_mean  = NA_real_,
      CI_lower   = NA_real_,
      CI_upper   = NA_real_
    ))
  }
  
  start_year <- min(df$year)
  end_year <- max(df$year)
  n <- end_year - start_year + 1
  
  # CAGR
  BV <- df %>% filter(year == start_year) %>% pull(yearly_usd_adjusted)
  EV <- df %>% filter(year == end_year)   %>% pull(yearly_usd_adjusted)
  
  cagr_point <- (EV / BV)^(1 / (n - 1)) - 1
  
  # Bootstrap 
  cagr_samples <- replicate(n_boot, {
    noise <- rnorm(nrow(df), mean = 0, sd = sd(df$yearly_usd_adjusted) * 0.05)
    boot_usd <- df$yearly_usd_adjusted + noise
    boot_usd <- pmax(boot_usd, 0.000001)  
    
    BV_boot <- boot_usd[df$year == start_year]
    EV_boot <- boot_usd[df$year == end_year]
    
    (EV_boot / BV_boot)^(1 / (n - 1)) - 1
  })
  
  tibble(
    CAGR_point = cagr_point * 100,
    CAGR_mean  = mean(cagr_samples) * 100,
    CI_lower   = quantile(cagr_samples, 0.025) * 100,
    CI_upper   = quantile(cagr_samples, 0.975) * 100
  )
}

cagr_by_country_e <- vanc_yearly_e_adjusted %>%
  group_by(country) %>%
  group_modify(~ bootstrap_cagr_e(.x, n_boot = 1000)) %>%
  ungroup()

View(cagr_by_country_e)

vanc_wide_e <- vanc_yearly_e_adjusted %>%
  pivot_wider(
    names_from = year,        
    values_from = yearly_usd_adjusted       
  ) %>%
  rename_with(~ paste0("usd_", .), starts_with("20")) %>% 
  left_join(cagr_by_country_e,by="country") %>% 
  rename(Country = country) %>%
  select(-CAGR_mean) %>% 
  rename(CAGR_e = CAGR_point)

class<-read_xlsx("/Users/yinz/Library/CloudStorage/OneDrive-TheUniversityofHongKong/IBD/C. difficile infection/MIDAS/CLASS.xlsx") %>% 
  rename(Country=country)

vanc_ce<-vanc_wide %>% left_join(vanc_wide_e,by="Country") %>% 
  left_join(class, by="Country")
vanc_ce <-vanc_ce %>% left_join(ppp,by="Country")
vanc_ce$Regions <- NA  

# continent
vanc_ce$Regions[vanc_ce$Country %in% c("Australia")] <- "Oceania"
vanc_ce$Regions[vanc_ce$Country %in% c("Austria", "Belgium", "Bosnia and Herzegovina", "Croatia", "Estonia", "Finland", "Germany", "Ireland", "Italy", "Netherlands", "Norway", "Romania", "Sweden", "Switzerland", "United Kingdom")] <- "Europe"
vanc_ce$Regions[vanc_ce$Country %in% c("Canada", "Puerto Rico", "United States")] <- "North America"
vanc_ce$Regions[vanc_ce$Country %in% c("Argentina", "Colombia")] <- "South America"
vanc_ce$Regions[vanc_ce$Country %in% c("Bangladesh", "India", "Japan", "Korea, Rep.", "Singapore", "Taiwan", "Thailand")] <- "Asia"
vanc_ce$Regions[vanc_ce$Country %in% c("South Africa")] <- "Africa"
vanc_ce$Regions[vanc_ce$Country %in% c("Central America")] <- "Central America"
write_xlsx(vanc_ce, "/Users/yinz/Library/CloudStorage/OneDrive-TheUniversityofHongKong/IBD/C. difficile infection/MIDAS/Oral vancomycin_by country.xlsx")

#2.4.1 vanc expenditure_all------
vanc_exp <- vanc_o %>% 
  group_by(country) %>% 
  select(country, starts_with("usd.mnf")) %>% 
  summarize(across(starts_with("usd.mnf"), ~ sum(.x, na.rm = TRUE)))

vanc_exp$country <- str_to_title(vanc_exp$country)

vanc_exp_p<-vanc_exp %>% 
  mutate(`country` = case_when(
    `country` == "Czech Republic" ~ "Czechia",
    `country` == "Slovakia" ~ "Slovak Republic",
    `country` == "Us" ~ "United States",
    `country` == "Uk" ~ "United Kingdom",
    `country` == "Turkey" ~ "Turkiye",
    `country` == "Bosnia" ~ "Bosnia and Herzegovina",
    `country` == "Korea" ~ "Korea, Rep.",
    TRUE ~ `country`  
  )) %>% left_join(pop,by="country")%>%
  filter(`country` != "Grand Total")%>% 
  filter(`country` != "West Africa") %>% 
  filter(`country` != "Central Africa")

vanc_exp_p_a <-   vanc_exp_p  %>%   
  select(starts_with("usd.mnf."),starts_with("X20")) %>%
  summarize(
    across(starts_with("usd.mnf."), ~sum(.x, na.rm = TRUE)),
    across(starts_with("X20"), ~sum(.x, na.rm = TRUE))
  )

usd_mnf_cols <- grep("^usd\\.mnf.*", names(vanc_exp_p_a), value = TRUE)
x_cols <- grep("^X.*", names(vanc_exp_p_a), value = TRUE)

get_suffix <- function(col_name) {
  substr(col_name, nchar(col_name)-3, nchar(col_name))
}

col_pairs <- map(usd_mnf_cols, function(in_col) {
  in_suffix <- get_suffix(in_col)
  x_col <- x_cols[which(map_chr(x_cols, get_suffix) == in_suffix)]
  if (length(x_col) == 1) {
    return(c(in_col, x_col))
  } else {
    return(NULL)
  }
}) %>% compact() 
# USD/capita
for (pair in col_pairs) {
  in_col_name <- pair[1]
  x_col_name <- pair[2]
  vanc_exp_p_a[[in_col_name]] <- vanc_exp_p_a[[in_col_name]] / vanc_exp_p_a[[x_col_name]]
}
vanc_exp_p_a <- vanc_exp_p_a %>%
  rename_with(~ sub("^usd\\.mnf\\.", "vanc.", .x), starts_with("usd."))

#vanc y_expenditure#
vanc_long_e <- vanc_exp_p_a %>%
  pivot_longer(
    cols = starts_with("vanc.q"),
    names_to = c("quarter", "year"),
    names_pattern = "^vanc\\.(q\\d)\\.(\\d{4})$",
    values_to = "usd"
  ) %>% select(quarter,year,usd)

vanc_yearly_e <- vanc_long_e %>%
  group_by(year) %>%
  summarise(yearly_usd = sum(usd, na.rm = TRUE), .groups = "drop")
vanc_yearly_e$year <- as.integer(vanc_yearly_e$year)

vanc_yearly_e_adjusted <- vanc_yearly_e %>%
  left_join(inflation_adjustment, by = "year") %>%
  mutate(yearly_usd_adjusted = yearly_usd * adjustment_factor) %>%
  select(-adjustment_factor,-yearly_usd) 
round(vanc_yearly_e_adjusted$yearly_usd_adjusted,2)

#2.4.2 vanc expenditure CAGR_all-----
cagr_by_country_e <- vanc_yearly_e_adjusted %>%
  group_modify(~ bootstrap_cagr_e(.x, n_boot = 1000)) %>%
  ungroup()
View(cagr_by_country_e)

#2.5.1 vanc expenditure_by continent------
vanc_exp <- vanc_o %>% 
  group_by(country) %>% 
  select(country, starts_with("usd.mnf")) %>% 
  summarize(across(starts_with("usd.mnf"), ~ sum(.x, na.rm = TRUE)))

vanc_exp$country <- str_to_title(vanc_exp$country)
vanc_exp_p<-vanc_exp %>% 
  mutate(`country` = case_when(
    `country` == "Czech Republic" ~ "Czechia",
    `country` == "Slovakia" ~ "Slovak Republic",
    `country` == "Us" ~ "United States",
    `country` == "Uk" ~ "United Kingdom",
    `country` == "Turkey" ~ "Turkiye",
    `country` == "Bosnia" ~ "Bosnia and Herzegovina",
    `country` == "Korea" ~ "Korea, Rep.",
    TRUE ~ `country`  
  )) %>% left_join(pop,by="country")%>%
  filter(`country` != "Grand Total")%>% 
  filter(`country` != "West Africa") %>% 
  filter(`country` != "Central America")

vanc_exp_p <-   vanc_exp_p  %>%
  left_join(country_continent, by = "country")  
vanc_exp_p_c <-   vanc_exp_p  %>%   group_by(continent) %>% 
  select(continent, starts_with("usd.mnf."),starts_with("X20")) %>%
  summarize(
    across(starts_with("usd.mnf."), ~sum(.x, na.rm = TRUE)),
    across(starts_with("X20"), ~sum(.x, na.rm = TRUE))
  )


usd_mnf_cols <- grep("^usd\\.mnf.*", names(vanc_exp_p_c), value = TRUE)
x_cols <- grep("^X.*", names(vanc_exp_p_c), value = TRUE)

get_suffix <- function(col_name) {
  substr(col_name, nchar(col_name)-3, nchar(col_name))
}

col_pairs <- map(usd_mnf_cols, function(in_col) {
  in_suffix <- get_suffix(in_col)
  x_col <- x_cols[which(map_chr(x_cols, get_suffix) == in_suffix)]
  if (length(x_col) == 1) {
    return(c(in_col, x_col))
  } else {
    return(NULL)
  }
}) %>% compact() 
# USD/capita
for (pair in col_pairs) {
  in_col_name <- pair[1]
  x_col_name <- pair[2]
  vanc_exp_p_c[[in_col_name]] <- vanc_exp_p_c[[in_col_name]] / vanc_exp_p_c[[x_col_name]]
}
vanc_exp_p_c <- vanc_exp_p_c %>%
  rename_with(~ sub("^usd\\.mnf\\.", "vanc.", .x), starts_with("usd."))

#vanc y_expenditure
vanc_long_e <- vanc_exp_p_c %>%
  pivot_longer(
    cols = starts_with("vanc.q"),
    names_to = c("quarter", "year"),
    names_pattern = "^vanc\\.(q\\d)\\.(\\d{4})$",
    values_to = "usd"
  ) %>% select(continent,quarter,year,usd)

vanc_yearly_e <- vanc_long_e %>%
  group_by(continent, year) %>%
  summarise(yearly_usd = sum(usd, na.rm = TRUE), .groups = "drop")
vanc_yearly_e$year <- as.integer(vanc_yearly_e$year)

vanc_yearly_e_adjusted <- vanc_yearly_e %>%
  left_join(inflation_adjustment, by = "year") %>%
  mutate(yearly_usd_adjusted = yearly_usd * adjustment_factor) %>%
  select(-adjustment_factor,-yearly_usd) 
View(vanc_yearly_e_adjusted )

#2.5.2 vanc expenditure CAGR_by continent-----
cagr_by_country_e <- vanc_yearly_e_adjusted %>%
  group_by(continent) %>%
  group_modify(~ bootstrap_cagr_e(.x, n_boot = 1000)) %>%
  ungroup()
View(cagr_by_country_e)

#2.6.1 vanc expenditure_by income------
vanc_exp <- vanc_o %>% 
  group_by(country) %>% 
  select(country, starts_with("usd.mnf")) %>% 
  summarize(across(starts_with("usd.mnf"), ~ sum(.x, na.rm = TRUE)))

vanc_exp$country <- str_to_title(vanc_exp$country)
vanc_exp_p<-vanc_exp %>% 
  mutate(`country` = case_when(
    `country` == "Czech Republic" ~ "Czechia",
    `country` == "Slovakia" ~ "Slovak Republic",
    `country` == "Us" ~ "United States",
    `country` == "Uk" ~ "United Kingdom",
    `country` == "Turkey" ~ "Turkiye",
    `country` == "Bosnia" ~ "Bosnia and Herzegovina",
    `country` == "Korea" ~ "Korea, Rep.",
    TRUE ~ `country`  
  )) %>% left_join(pop,by="country")%>%
  filter(`country` != "Grand Total")%>% 
  filter(`country` != "West Africa") %>% 
  filter(`country` != "Central America")

class<-read_xlsx("/Users/yinz/Library/CloudStorage/OneDrive-TheUniversityofHongKong/IBD/C. difficile infection/MIDAS/CLASS.xlsx")
vanc_exp_p <-   vanc_exp_p  %>%rename(country = `country`)%>% 
  left_join(class, by = "country") %>% filter(!country=="Central America" )
vanc_exp_p_inc <-   vanc_exp_p  %>%   group_by(`Income group`) %>% 
  select(`Income group`, starts_with("usd.mnf."),starts_with("X20")) %>%
  summarize(
    across(starts_with("usd.mnf."), ~sum(.x, na.rm = TRUE)),
    across(starts_with("X20"), ~sum(.x, na.rm = TRUE))
  )

usd_mnf_cols <- grep("^usd\\.mnf.*", names(vanc_exp_p_inc), value = TRUE)
x_cols <- grep("^X.*", names(vanc_exp_p_inc), value = TRUE)
get_suffix <- function(col_name) {
  substr(col_name, nchar(col_name)-3, nchar(col_name))
}
col_pairs <- map(usd_mnf_cols, function(in_col) {
  in_suffix <- get_suffix(in_col)
  x_col <- x_cols[which(map_chr(x_cols, get_suffix) == in_suffix)]
  if (length(x_col) == 1) {
    return(c(in_col, x_col))
  } else {
    return(NULL)
  }
}) %>% compact() 
# USD/capita
for (pair in col_pairs) {
  in_col_name <- pair[1]
  x_col_name <- pair[2]
  vanc_exp_p_inc[[in_col_name]] <- vanc_exp_p_inc[[in_col_name]] / vanc_exp_p_inc[[x_col_name]]
}
vanc_exp_p_inc <- vanc_exp_p_inc %>%
  rename_with(~ sub("^usd\\.mnf\\.", "vanc.", .x), starts_with("usd."))

#vanc y_expenditure
vanc_long_e <- vanc_exp_p_inc %>%
  pivot_longer(
    cols = starts_with("vanc.q"),
    names_to = c("quarter", "year"),
    names_pattern = "^vanc\\.(q\\d)\\.(\\d{4})$",
    values_to = "usd"
  ) %>% select(`Income group`,quarter,year,usd)

vanc_yearly_e <- vanc_long_e %>%
  group_by(`Income group`, year) %>%
  summarise(yearly_usd = sum(usd, na.rm = TRUE), .groups = "drop")
vanc_yearly_e$year <- as.integer(vanc_yearly_e$year)

vanc_yearly_e_adjusted <- vanc_yearly_e %>%
  left_join(inflation_adjustment, by = "year") %>%
  mutate(yearly_usd_adjusted = yearly_usd * adjustment_factor) %>%
  select(-adjustment_factor,-yearly_usd) 
View(vanc_yearly_e_adjusted )

#2.6.2 vanc expenditure CAGR_by income-----
cagr_by_country_e <- vanc_yearly_e_adjusted %>%
  group_by(`Income group`) %>%
  group_modify(~ bootstrap_cagr_e(.x, n_boot = 1000)) %>%
  ungroup()

View(cagr_by_country_e)

#2.7.1 vanc consumption_by continent----
vanc_ddd <- vanc_o %>% 
  group_by(country) %>% 
  select(country, starts_with("int.ddd.units")) %>% 
  summarize(across(starts_with("int.ddd.units"), ~ sum(.x, na.rm = TRUE)))
vanc_ddd$country <- str_to_title(vanc_ddd$country)
vanc_ddd_p<-vanc_ddd %>% 
  mutate(`country` = case_when(
    `country` == "Czech Republic" ~ "Czechia",
    `country` == "Slovakia" ~ "Slovak Republic",
    `country` == "Us" ~ "United States",
    `country` == "Uk" ~ "United Kingdom",
    `country` == "Turkey" ~ "Turkiye",
    `country` == "Bosnia" ~ "Bosnia and Herzegovina",
    `country` == "Korea" ~ "Korea, Rep.",
    TRUE ~ `country`  
  )) %>% left_join(pop,by="country")%>%
  filter(`country` != "Grand Total") %>% 
  filter(`country` != "West Africa") %>% 
  filter(`country` != "Central America")

vanc_ddd_p <-   vanc_ddd_p  %>%rename(country = `country`)%>% 
  left_join(country_continent, by = "country")
vanc_ddd_p_c <-   vanc_ddd_p  %>%   group_by(continent) %>% 
  select(continent, starts_with("int.ddd.units"),starts_with("X20")) %>%
  summarize(
    across(starts_with("int.ddd.units."), ~sum(.x, na.rm = TRUE)),
    across(starts_with("X20"), ~sum(.x, na.rm = TRUE))
  )

int_ddd_units_cols <- grep("^int\\.ddd\\.units.*", names(vanc_ddd_p_c), value = TRUE)
x_cols <- grep("^X.*", names(vanc_ddd_p_c), value = TRUE)

get_suffix <- function(col_name) {
  substr(col_name, nchar(col_name)-3, nchar(col_name))
}

col_pairs <- map(int_ddd_units_cols, function(in_col) {
  in_suffix <- get_suffix(in_col)
  x_col <- x_cols[which(map_chr(x_cols, get_suffix) == in_suffix)]
  if (length(x_col) == 1) {
    return(c(in_col, x_col))
  } else {
    return(NULL)
  }
}) %>% compact() 
# DDD/100K
for (pair in col_pairs) {
  in_col_name <- pair[1]
  x_col_name <- pair[2]
  vanc_ddd_p_c[[in_col_name]] <- vanc_ddd_p_c[[in_col_name]] / vanc_ddd_p_c[[x_col_name]]*100000
}
vanc_ddd_p_c <- vanc_ddd_p_c %>%
  rename_with(~ sub("^int\\.ddd\\.units\\.", "vancomycin.", .x), starts_with("int.ddd.units."))  

# vanc_yearly consumption by continent
vanc_long_c <- vanc_ddd_p_c %>%
  pivot_longer(
    cols = starts_with("vancomycin.q"),
    names_to = c("quarter", "year"),
    names_pattern = "^vancomycin\\.(q\\d)\\.(\\d{4})$",
    values_to = "drug_usage"
  ) %>% select(continent,quarter,year,drug_usage)
#write_xlsx(vanc_long_c,"/Users/yinz/Library/CloudStorage/OneDrive-TheUniversityofHongKong/IBD/C. difficile infection/MIDAS/vanc_long_c.xlsx")

vanc_c_yearly <- vanc_long_c %>%
  group_by(continent, year) %>%
  summarise(yearly_drug_usage = sum(drug_usage, na.rm = TRUE), .groups = "drop")

#2.7.2 vanc consumption CAGR_by continent-----
vanc_c_yearly$year <- as.numeric(vanc_c_yearly$year)
cagr_by_continent <- vanc_c_yearly %>%
  group_by(continent) %>%
  mutate(first_year = min(year[yearly_drug_usage > 0]),
         last_year = max(year[yearly_drug_usage > 0])) %>%
  # 排除掉药物消耗量为0的年份
  filter(!yearly_drug_usage == 0) %>%
  # 确保每个国家的数据是按年份排序的
  arrange(year) %>%
  # 计算BV, EV, n和CAGR
  summarize(
    BV = first(yearly_drug_usage),
    EV = last(yearly_drug_usage),
    n = last_year - first_year + 1
  ) %>% 
  distinct() %>% 
  mutate(CAGR = if_else(BV > 0&& n > 1, ((EV/BV)^(1/(n-1)) - 1)*100, NA_real_))  # 
View(cagr_by_continent)
round(cagr_by_continent [,2:5],2)


cagr_by_continent <- vanc_c_yearly %>%
  group_by(continent) %>%
  group_modify(~ bootstrap_cagr(.x, n_boot = 1000)) %>%
  ungroup()

View(cagr_by_continent)

#2.8.1 vanc consumption_by income-----
vanc_ddd <- vanc_o %>% 
  group_by(country) %>% 
  select(country, starts_with("int.ddd.units")) %>% 
  summarize(across(starts_with("int.ddd.units"), ~ sum(.x, na.rm = TRUE)))
vanc_ddd$country <- str_to_title(vanc_ddd$country)
vanc_ddd_p<-vanc_ddd %>% 
  mutate(`country` = case_when(
    `country` == "Czech Republic" ~ "Czechia",
    `country` == "Slovakia" ~ "Slovak Republic",
    `country` == "Us" ~ "United States",
    `country` == "Uk" ~ "United Kingdom",
    `country` == "Turkey" ~ "Turkiye",
    `country` == "Bosnia" ~ "Bosnia and Herzegovina",
    `country` == "Korea" ~ "Korea, Rep.",
    TRUE ~ `country`  # 其他值保持不变
  )) %>% left_join(pop,by="country")%>%
  filter(`country` != "Grand Total") %>% 
  filter(`country` != "West Africa")
class<-read_xlsx("/Users/yinz/Library/CloudStorage/OneDrive-TheUniversityofHongKong/IBD/C. difficile infection/MIDAS/CLASS.xlsx")

vanc_ddd_p <-   vanc_ddd_p  %>%rename(country = `country`)%>% 
  left_join(class, by = "country") %>% filter(!country=="Central America" )
vanc_ddd_p_inc <-   vanc_ddd_p  %>%   group_by(`Income group`) %>% 
  select(`Income group`, starts_with("int.ddd.units"),starts_with("X20")) %>%
  summarize(
    across(starts_with("int.ddd.units."), ~sum(.x, na.rm = TRUE)),
    across(starts_with("X20"), ~sum(.x, na.rm = TRUE))
  )

int_ddd_units_cols <- grep("^int\\.ddd\\.units.*", names(vanc_ddd_p_inc), value = TRUE)
x_cols <- grep("^X.*", names(vanc_ddd_p_inc), value = TRUE)
get_suffix <- function(col_name) {
  substr(col_name, nchar(col_name)-3, nchar(col_name))
}
col_pairs <- map(int_ddd_units_cols, function(in_col) {
  in_suffix <- get_suffix(in_col)
   x_col <- x_cols[which(map_chr(x_cols, get_suffix) == in_suffix)]
  if (length(x_col) == 1) {
    return(c(in_col, x_col))
  } else {
    return(NULL)
  }
}) %>% compact() 
# DDD/100K
for (pair in col_pairs) {
  in_col_name <- pair[1]
  x_col_name <- pair[2]
  vanc_ddd_p_inc[[in_col_name]] <- vanc_ddd_p_inc[[in_col_name]] / vanc_ddd_p_inc[[x_col_name]]*100000
}
vanc_ddd_p_inc <- vanc_ddd_p_inc %>%
  rename_with(~ sub("^int\\.ddd\\.units\\.", "vancomycin.", .x), starts_with("int.ddd.units."))  

# vanc_yearly consumption by income groups#
vanc_long_inc <- vanc_ddd_p_inc %>%
  pivot_longer(
    cols = starts_with("vancomycin.q"),
    names_to = c("quarter", "year"),
    names_pattern = "^vancomycin\\.(q\\d)\\.(\\d{4})$",
    values_to = "drug_usage"
  ) %>% select(`Income group`,quarter,year,drug_usage)

#write_xlsx(vanc_long_inc,"/Users/yinz/Library/CloudStorage/OneDrive-TheUniversityofHongKong/IBD/C. difficile infection/MIDAS/vanc_long_inc.xlsx")

vanc_inc_yearly <- vanc_long_inc %>%
  group_by(`Income group`, year) %>%
  summarise(yearly_drug_usage = sum(drug_usage, na.rm = TRUE), .groups = "drop")
View(vanc_inc_yearly)

#2.8.2 vanc consumption CAGR_by income------
vanc_inc_yearly$year <- as.numeric(vanc_inc_yearly$year)

cagr_by_inc <- vanc_inc_yearly %>%
  group_by(`Income group`) %>%
  group_modify(~ bootstrap_cagr_inc(.x, n_boot = 1000)) %>%
  ungroup()

View(cagr_by_inc)


#3. plot aggregate data-----
library(ggplot2)
library(dplyr)
library(tidyr)
library(lubridate)

#3.1.1 quartly Fidaxomicin------
fida_ddd <- fida %>% 
  group_by(country..) %>% 
  select(country.., starts_with("int.ddd.units")) %>% 
  summarize(across(starts_with("int.ddd.units"), ~ sum(.x, na.rm = TRUE)))

fida_ddd$country.. <- str_to_title(fida_ddd$country..)
pop<-read.csv("/Users/yinz/Library/CloudStorage/OneDrive-TheUniversityofHongKong/IBD/C. difficile infection/MIDAS/population.csv") %>% 
  rename(country.. = `Country.Name`)
fida_ddd_p<-fida_ddd %>% 
  mutate(`country..` = case_when(
    `country..` == "Czech Republic" ~ "Czechia",
    `country..` == "Slovakia" ~ "Slovak Republic",
    `country..` == "Us" ~ "United States",
    `country..` == "Uk" ~ "United Kingdom",
    `country..` == "Turkey" ~ "Turkiye",
    TRUE ~ `country..`  
  )) %>% left_join(pop,by="country..")%>%
  filter(`country..` != "Grand Total")

int_ddd_units_cols <- grep("^int\\.ddd\\.units.*", names(fida_ddd_p), value = TRUE)
x_cols <- grep("^X.*", names(fida_ddd_p), value = TRUE)

get_suffix <- function(col_name) {
  substr(col_name, nchar(col_name)-3, nchar(col_name))
}

col_pairs <- map(int_ddd_units_cols, function(in_col) {
  in_suffix <- get_suffix(in_col)
  x_col <- x_cols[which(map_chr(x_cols, get_suffix) == in_suffix)]
  if (length(x_col) == 1) {
    return(c(in_col, x_col))
  } else {
    return(NULL)
  }
}) %>% compact() 
# DDD/100K
for (pair in col_pairs) {
  in_col_name <- pair[1]
  x_col_name <- pair[2]
  fida_ddd_p[[in_col_name]] <- fida_ddd_p[[in_col_name]] / fida_ddd_p[[x_col_name]]*100000
}
fida_ddd_p <- fida_ddd_p %>%
  rename_with(~ sub("^int\\.ddd\\.units\\.", "fida", .x), starts_with("int.ddd.units.."))
fida_ddd_p<-fida_ddd_p %>% rename(country=country..)

#3.1.2 quarterly oral vancomycin-----
vanc_ddd <- vanc_o %>% 
  group_by(country) %>% 
  select(country, starts_with("int.ddd.units")) %>% 
  summarize(across(starts_with("int.ddd.units"), ~ sum(.x, na.rm = TRUE)))
vanc_ddd$country <- str_to_title(vanc_ddd$country)
pop<-read.csv("/Users/yinz/Library/CloudStorage/OneDrive-TheUniversityofHongKong/IBD/C. difficile infection/MIDAS/population.csv") %>% 
  rename(country = `Country.Name`)
vanc_ddd_p<-vanc_ddd %>% 
  mutate(`country` = case_when(
    `country` == "Czech Republic" ~ "Czechia",
    `country` == "Slovakia" ~ "Slovak Republic",
    `country` == "Us" ~ "United States",
    `country` == "Uk" ~ "United Kingdom",
    `country` == "Turkey" ~ "Turkiye",
    `country` == "Bosnia" ~ "Bosnia and Herzegovina",
    `country` == "Korea" ~ "Korea, Rep.",
    TRUE ~ `country`  
  )) %>% left_join(pop,by="country")%>%
  filter(`country` != "Grand Total")%>% 
  filter(`country` != "West Africa") %>% 
  filter(`country` != "Central America")

int_ddd_units_cols <- grep("^int\\.ddd\\.units.*", names(vanc_ddd_p), value = TRUE)
x_cols <- grep("^X.*", names(vanc_ddd_p), value = TRUE)
get_suffix <- function(col_name) {
  substr(col_name, nchar(col_name)-3, nchar(col_name))
}

col_pairs <- map(int_ddd_units_cols, function(in_col) {
  in_suffix <- get_suffix(in_col)
  x_col <- x_cols[which(map_chr(x_cols, get_suffix) == in_suffix)]
  if (length(x_col) == 1) {
    return(c(in_col, x_col))
  } else {
    return(NULL)
  }
}) %>% compact() 
# DDD/100L
for (pair in col_pairs) {
  in_col_name <- pair[1]
  x_col_name <- pair[2]
  vanc_ddd_p[[in_col_name]] <- vanc_ddd_p[[in_col_name]] / vanc_ddd_p[[x_col_name]]*100000
}
vanc_ddd_p <- vanc_ddd_p %>%
  rename_with(~ sub("^int\\.ddd\\.units\\.", "vanc.", .x), starts_with("int.ddd.units.")) 

#3.1.3 annual two drugs for CDI-----
cdi<-fida_ddd_p %>% full_join(vanc_ddd_p, by = "country")
convert_quarter_to_date <- function(quarter, year) {
  month <- match(quarter, c("q1", "q2", "q3", "q4")) * 3 - 2
  as.Date(paste(year, month, "01", sep = "-"))
}
#yearly
  cdi_long <- cdi %>%
   pivot_longer(
    cols = starts_with("fida") | starts_with("vanc") | starts_with("metr"),
    names_to = c("drug", "quarter", "year"),
    names_sep = "\\.",
    values_to = "quantity"
  ) %>%
    mutate(
      year = as.integer(year), 
      quarter = match(str_extract(quarter, "[1-4]"), 1:4) # 转换季度为数值
    ) %>%
    select(-quarter) %>%  
    select(country,drug,year,quantity) 

  cdi_annual <- cdi_long %>%
    group_by(country, drug, year) %>%
    summarise(
      annual_quantity = sum(quantity, na.rm = TRUE),
      .groups = "drop"
    )%>%
    mutate(drug = recode(drug,
                         "fida" = "Fidaxomicin",
                         "vanc" = "Vancomycin"))

#3.2 Supplementary fig1 by country-----
max_values_by_country <- cdi_annual %>%
  group_by(country, year) %>%
  summarise(total_annual_quantity = sum(annual_quantity, na.rm = TRUE)) %>%
  ungroup() %>%
  group_by(country) %>%
  summarise(max_annual_quantity = max(total_annual_quantity, na.rm = TRUE)) %>%
  arrange(desc(max_annual_quantity)) 

  sorted_countries <- max_values_by_country$country
  
  cdi_annual$country <- factor(cdi_annual$country, levels = sorted_countries)
  
  p <- ggplot(cdi_annual, aes(x = year, y = annual_quantity, fill = drug)) +
    geom_bar(stat = "identity", position = "stack") +
    scale_x_continuous(breaks = 2012:2023) + 
    theme_minimal() +
    labs(x = "Year", y = "Defined daily dose per 100,000 inhabitants (DDD/100K)", fill = "Medications") +
    facet_wrap(~ country, scales = "free_y", ncol = 7) + 
    theme(
      axis.text.x = element_text(angle = 90, vjust = 1, size = 5.8), 
      axis.text.y = element_text(size = 5.8), 
      legend.key.size = unit(1.1, 'cm'), 
      legend.text = element_text(size = 6.5), 
      legend.title = element_text(size = 7.5), 
      strip.text.x = element_text(size = 7), 
      panel.spacing = unit(1, 'mm'), 
      panel.spacing.x = unit(0.5, 'mm'), 
      panel.spacing.y = unit(0.5, 'mm'), 
      axis.title.x = element_text(size = 9),  
      axis.title.y = element_text(size = 9)  
    )+
    guides(fill = guide_legend(keywidth = 0.5, keyheight = 0.5)) 
  
#quartz(width = 10.63, height = 6.69)
  print(p)
 # ggsave("/Users/yinz/Library/CloudStorage/OneDrive-TheUniversityofHongKong/IBD/C. difficile infection/MIDAS/supfig.png", plot = p, width = 27, height = 17, units = "cm")
  
#3.3 Fig1 Income group/GDP2023------
#cdi_annual<- read_xlsx("/Users/zhangyin/OneDrive - connect.hku.hk/IBD/C. difficile infection/MIDAS/cdi_annual.xlsx") 
#class<-  read_xlsx("/Users/zhangyin/OneDrive - connect.hku.hk/IBD/C. difficile infection/MIDAS/CLASS.xlsx")
class<-read_xlsx("/Users/yinz/Library/CloudStorage/OneDrive-TheUniversityofHongKong/IBD/C. difficile infection/MIDAS/CLASS.xlsx")
GDP<-read_xls("/Users/yinz/Library/CloudStorage/OneDrive-TheUniversityofHongKong/IBD/C. difficile infection/MIDAS/GDP.xls")
cdi_annual<- cdi_annual %>% left_join(class, by="country")   %>% left_join(GDP, by="country")
  cdi_annual$`Income group` <- factor(cdi_annual$`Income group`)
  cdi_annual$GDP <- as.numeric(cdi_annual$GDP)
  
  cdi_annual$`Income group` <- fct_relevel(cdi_annual$`Income group`, 
                                           "High income", "Upper middle income", "Lower middle income")

  cdi_annual <- cdi_annual %>%
    arrange(`Income group`, desc(GDP)) 
  cdi_annual_h<- cdi_annual %>% filter(`Income group`=="High income")
  cdi_annual_u<- cdi_annual %>% filter(`Income group`=="Upper middle income")
  cdi_annual_l<- cdi_annual %>% filter(`Income group`=="Lower middle income")

  p1 <- ggplot( cdi_annual_h, aes(x = reorder(country, GDP), y = annual_quantity, fill = drug)) +
    geom_bar(stat = "identity", position = "stack") + 
    coord_flip() + 
    facet_grid(`Income group` ~ year, scales = "free_y", space = "free_y") + 
    scale_y_continuous(limits = c(0, 1000), breaks = seq(0, 1000, by = 300)) +
    theme_minimal() +
    labs(y = "Defined daily dose per 100,000 inhabitants (DDD/100K)", fill = "Medications") +
    theme(
      axis.ticks.y = element_blank(),  
      axis.text.y = element_text(size = 8.5),  
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 8),  
      strip.text.x = element_text(angle = 0, size = 10),  
      strip.text.y = element_text(angle = 0, size = 10),  
      legend.title = element_text(size = 10),
  #    axis.title.x = element_text(size = 8.5), 
  #    axis.title.y = element_text(size = 8.5), 
      panel.spacing.y = unit(0.5, "lines"),  
      strip.background = element_blank(),  
      strip.placement = "outside",  
      legend.position = "top",  
      legend.box = "horizontal", 
      legend.key.size = unit(0.4, "cm") ,
      legend.text = element_text(size = 10) # Increase the text size in the legend
    )
  p2 <- ggplot( cdi_annual_u, aes(x = reorder(country, GDP), y = annual_quantity, fill = drug)) +
    geom_bar(stat = "identity", position = "stack") + 
    coord_flip() + 
    facet_grid(`Income group` ~ year, scales = "free_y", space = "free_y") + 
    scale_y_continuous(limits = c(0, 20), breaks = seq(0, 20, by = 6)) +
    theme_minimal() +
   labs(y = "Defined daily dose per 100,000 inhabitants (DDD/100K)", x = "Country",fill = "Medications") +
    theme(
      axis.ticks.y = element_blank(),  
      axis.text.y = element_text(size = 8.5), 
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 8), 
      strip.text.x = element_blank(),  
      strip.text.y = element_text(angle = 0, size = 10), 
      legend.title = element_text(size = 8),
      axis.title.x = element_text(size = 8.5), 
      axis.title.y = element_text(size = 8.5), 
      panel.spacing.y = unit(0.5, "lines"),  
      strip.background = element_blank(), 
      strip.placement = "outside",  
      legend.position = "top",  
      legend.box = "horizontal", 
      legend.key.size = unit(0.4, "cm") ,
      legend.text = element_text(size = 8.5) # Increase the text size in the legend
    )
  p3 <- ggplot( cdi_annual_l, aes(x = reorder(country, GDP), y = annual_quantity, fill = drug)) +
    geom_bar(stat = "identity", position = "stack") + 
    coord_flip() + 
    facet_grid(`Income group` ~ year, scales = "free_y", space = "free_y") + 
    scale_y_continuous(limits = c(0, 10), breaks = seq(0, 10, by = 3)) +
    theme_minimal() +
    labs(y = "Defined daily dose per 100,000 inhabitants (DDD/100K)", x = "Country",fill = "Medications") +
    theme(
      axis.ticks.y = element_blank(),  
      axis.text.y = element_text(size = 8.5),  
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 8),  
      strip.text.x = element_blank(),  
      strip.text.y = element_text(angle = 0, size = 10),  
      legend.title = element_text(size = 8),
      axis.title.x = element_text(size = 11), 
 #     axis.title.y = element_text(size = 8.5), 
      panel.spacing.y = unit(0.5, "lines"),  
      strip.background = element_blank(),  
      strip.placement = "outside",  
      legend.position = "top", 
      legend.box = "horizontal", 
    #  legend.key.size = unit(0.3, "cm") ,
     # legend.text = element_text(size = 8.5) # Increase the text size in the legend
    )

  p1_modified = p1 + theme(
    axis.title.x = element_blank(),  
    axis.title.y = element_blank()  
  )
  p2_modified = p2 + theme(
    axis.title.x = element_blank(),  
    axis.title.y = element_blank(), 
    axis.ticks = element_blank(),    
    legend.position = "none"         
  )
  p3_modified = p3 + theme(
   # axis.title.x = element_blank(),  
    axis.title.y = element_blank(),  
    axis.ticks = element_blank(),    
    legend.position = "none"         
  )
  combined_plot_vertical_custom =  p1_modified / p2_modified / p3_modified + plot_layout(nrow = 3, heights = c(35, 6, 3))
  print(combined_plot_vertical_custom)
  
#3.4 Fig2 maps------
  library(ggplot2)
  install.packages("rnaturalearth")
  install.packages("rnaturalearthdata")
  install.packages("countrycode")
  library(countrycode)
  library(rnaturalearth)
  library(rnaturalearthdata)
  library(dplyr)

#3.4.1 Fidaxomicin maps-----
  drug_usage_fidaxomicin_2012 <- cdi_annual %>%
    filter(year == 2012, drug == "Fidaxomicin", annual_quantity > 0) %>%
    group_by(country) %>%
    summarize(total_usage = sum(annual_quantity), .groups = "drop")
  
  drug_usage_fidaxomicin_2023 <- cdi_annual %>%
    filter(year == 2023, drug == "Fidaxomicin", annual_quantity > 0) %>%
    group_by(country) %>%
    summarize(total_usage = sum(annual_quantity), .groups = "drop")
  
  drug_usage_fidaxomicin_2012$country_code <- countrycode(drug_usage_fidaxomicin_2012$country, "country.name", "iso2c")
  drug_usage_fidaxomicin_2023$country_code <- countrycode(drug_usage_fidaxomicin_2023$country, "country.name", "iso2c")
  
  world <- ne_countries(scale = "medium", returnclass = "sf") %>%
    filter(continent != "Antarctica")  
  
  world_drug_usage_fidaxomicin_2012 <- world %>%
    left_join(drug_usage_fidaxomicin_2012, by = c("iso_a2_eh" = "country_code"))
  world_drug_usage_fidaxomicin_2023 <- world %>%
    left_join(drug_usage_fidaxomicin_2023, by = c("iso_a2_eh" = "country_code"))
  
# Calculate the global minimum and maximum consumption, which will be used for the range of the color scale
#  global_min <- min(
    min(world_drug_usage_fidaxomicin_2012$total_usage, na.rm = TRUE),
    min(world_drug_usage_fidaxomicin_2023$total_usage, na.rm = TRUE)
  )#0.04398802
#  global_max <- max(
    max(world_drug_usage_fidaxomicin_2012$total_usage, na.rm = TRUE),
    max(world_drug_usage_fidaxomicin_2023$total_usage, na.rm = TRUE)
  )#273.6478
  
  # Plot Fidaxomicin in 2012
  map_fidaxomicin_2012 <- ggplot(data = world_drug_usage_fidaxomicin_2012) +
    geom_sf(aes(fill = total_usage), color = "black") +
    scale_fill_viridis_c(
      name = "Fidaxomicin consumption",
      na.value = "white",
      limits = c(global_min, global_max),
      option = "plasma" ,
      breaks = seq(0, 700, by = 150) 
    ) +
    labs(title = "Fidaxomicin Consumption by Country in 2012") +
    theme_minimal() +
    theme(legend.position = "none", 
          axis.text.x = element_blank(), 
          axis.text.y = element_blank(),
          axis.ticks = element_blank(), 
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(), 
          aspect.ratio = 1/2, 
          plot.title = element_text(size = 12)) 
  
  # Plot Fidaxomicin in 2023
  map_fidaxomicin_2023 <- ggplot(data = world_drug_usage_fidaxomicin_2023) +
    geom_sf(aes(fill = total_usage), color = "black") +
    scale_fill_viridis_c(
      name = "Fidaxomicin consumption",
      na.value = "white",
      limits = c(global_min, global_max),
      option = "plasma" ,
      breaks = seq(0, 700, by = 150) 
    ) +
    labs(title = "Fidaxomicin Consumption by Country in 2023") +
    theme_minimal() +
    theme(legend.position = "none", 
          axis.text.x = element_blank(), 
          axis.text.y = element_blank(), 
          axis.ticks = element_blank(), 
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(), 
          aspect.ratio = 1/2, 
          plot.title = element_text(size = 12))
  
  #combined_maps_fidaxomicin <- (map_fidaxomicin_2012 / map_fidaxomicin_2023) +
  #  plot_layout(guides = 'collect') &
  #  theme(legend.position = "bottom", 
  #        axis.text.x = element_blank(), 
  #       axis.text.y = element_blank(), 
  #        axis.ticks = element_blank(),
  #        panel.grid.major = element_blank(), 
  #        panel.grid.minor = element_blank()) 
  
  #print(combined_maps_fidaxomicin)

#3.4.2 Oral Vancomycin maps-----
  drug_usage_Vancomycin_2012 <- cdi_annual %>%
    filter(year == 2012, drug == "Vancomycin", annual_quantity > 0) %>%
    group_by(country) %>%
    summarize(total_usage = sum(annual_quantity), .groups = "drop")
  
  drug_usage_Vancomycin_2023 <- cdi_annual %>%
    filter(year == 2023, drug == "Vancomycin", annual_quantity > 0) %>%
    group_by(country) %>%
    summarize(total_usage = sum(annual_quantity), .groups = "drop")
  
  drug_usage_Vancomycin_2012$country_code <- countrycode(drug_usage_Vancomycin_2012$country, "country.name", "iso2c")
  drug_usage_Vancomycin_2023$country_code <- countrycode(drug_usage_Vancomycin_2023$country, "country.name", "iso2c")

  world <- ne_countries(scale = "medium", returnclass = "sf") %>%
    filter(continent != "Antarctica")  
  
  world_drug_usage_Vancomycin_2012 <- world %>%
    left_join(drug_usage_Vancomycin_2012, by = c("iso_a2_eh" = "country_code"))
  
  world_drug_usage_Vancomycin_2023 <- world %>%
    left_join(drug_usage_Vancomycin_2023, by = c("iso_a2_eh" = "country_code"))
  
  global_min <- min(
    min(world_drug_usage_Vancomycin_2012$total_usage, na.rm = TRUE),
    min(world_drug_usage_Vancomycin_2023$total_usage, na.rm = TRUE)
  )#
  global_max <- max(
    max(world_drug_usage_Vancomycin_2012$total_usage, na.rm = TRUE),
    max(world_drug_usage_Vancomycin_2023$total_usage, na.rm = TRUE)
  )#687
  
  # Plot oral vancomycin in 2012
  map_Vancomycin_2012 <- ggplot(data = world_drug_usage_Vancomycin_2012) +
    geom_sf(aes(fill = total_usage), color = "black") +
    scale_fill_viridis_c(
      name = "Vancomycin consumption",
      na.value = "white",
      limits = c(global_min, global_max),
      option = "plasma" ,
      breaks = seq(0, 700, by = 150) 
    ) +
    labs(title = "Vancomycin Consumption by Country in 2012") +
    theme_minimal() +
    theme(legend.position = "none", 
          axis.text.x = element_blank(), 
          axis.text.y = element_blank(), 
          axis.ticks = element_blank(), 
          panel.grid.major = element_blank(), 
          panel.grid.minor = element_blank(), 
          aspect.ratio = 1/2, 
          plot.title = element_text(size = 12))
  
  # Plot Oral Vancomycin in 2023
  map_Vancomycin_2023 <- ggplot(data = world_drug_usage_Vancomycin_2023) +
    geom_sf(aes(fill = total_usage), color = "black") +
    scale_fill_viridis_c(
      name = "Consumption (DDD/100K)",
      na.value = "white",
      limits = c(global_min, global_max),
      option = "plasma" ,
      breaks = seq(0, 700, by = 150) 
    ) +
    labs(title = "Vancomycin Consumption by Country in 2023") +
    theme_minimal() +
    theme(legend.position = "none", 
          axis.text.x = element_blank(), 
          axis.text.y = element_blank(),
          axis.ticks = element_blank(), 
          panel.grid.major = element_blank(), 
          panel.grid.minor = element_blank(), 
          aspect.ratio = 1/2, 
          plot.title = element_text(size = 12),
          legend.key.width = unit(0.7, 'cm'),
          legend.key.height = unit(0.4, 'cm')) 
  
 
  #combined_maps_Vancomycin <- (map_Vancomycin_2012 / map_Vancomycin_2023) +
  #  plot_layout(guides = 'collect') &
  #  theme(legend.position = "bottom", 
  #        axis.text.x = element_blank(), 
  #        axis.text.y = element_blank(), 
  #        axis.ticks = element_blank(), 
  #        panel.grid.major = element_blank(),
  #        panel.grid.minor = element_blank()) 
  
  #print(combined_maps_Vancomycin)
  
#3.4.3 map together------
  library(patchwork) 
  # Combine the plots into a 2x2 layout
  combined_plot <- (map_fidaxomicin_2012 + theme(legend.position = "none")) | 
    (map_Vancomycin_2012 + theme(legend.position = "none")) | 
    (map_fidaxomicin_2023 + theme(legend.position = "none")) | 
    (map_Vancomycin_2023 + theme(legend.position = "bottom")) 
  
  # Use the `plot_layout()` function to specify the layout if needed
  combined_plot <- combined_plot + plot_layout(ncol = 2, nrow = 2)
  
  # Print the combined plot
  combined_plot   

#3.5 Supplementary Fig 3 CAGR growths-------

  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  p1 <- ggplot(fida_ce, aes(x = CAGR, y = CAGR_e, color = `Income group`)) +
    geom_point(size = 1) + 
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "black") +
    geom_text_repel(
      aes(label = Country),
      size = 2.2,
      nudge_x = 0.5,
      nudge_y = 0.5,
      max.overlaps = Inf,
      point.padding = unit(0.5, "lines")
    ) +
    scale_x_continuous(limits = c(-10, 170), breaks = seq(-10, 170, by = 20)) +
    scale_y_continuous(limits = c(-10, 170), breaks = seq(-10, 170, by = 20)) +
    labs(x = "CAGR of sales volume",
         y = "CAGR of expenditure",
         title = "Fidaxomicin") +
    theme_minimal() +
    coord_fixed(ratio = 1) +
    scale_color_manual(values = c("High income" = "blue",
                                  "Lower middle income" = "red",
                                  "Upper middle income" = "#006400")) +
    theme(panel.border = element_rect(colour = "black", fill=NA, size=1),
          legend.text = element_text(size = 8))
  
  p2 <- ggplot(vanc_ce, aes(x = CAGR, y = CAGR_e, color = `Income group`)) +
    geom_point(size = 1) + 
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "black") +
    geom_text_repel(
      aes(label = Country),
      size = 2.2,
      nudge_x = 0.5,
      nudge_y = 0.5,
      max.overlaps = Inf,
      point.padding = unit(0.5, "lines")
    ) +
    scale_x_continuous(limits = c(-50, 350), breaks = seq(-50, 350, by = 40)) +
    scale_y_continuous(limits = c(-50, 350), breaks = seq(-50, 350, by = 40)) +
    labs(x = "CAGR of sales volume",
         y = "CAGR of expenditure",
         title = "Oral Vancomycin") +
    theme_minimal() +
    coord_fixed(ratio = 1) +
    scale_color_manual(values = c("High income" = "blue",
                                  "Lower middle income" = "red",
                                  "Upper middle income" = "#006400"),
                       guide = guide_none()) +
    theme(panel.border = element_rect(colour = "black", fill=NA, size=1),
          legend.text = element_text(size = 8))
  
  combined_plots <- p1 + p2 + plot_layout(guides = 'collect')
  
  combined_plots
  