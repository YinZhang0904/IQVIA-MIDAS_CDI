### Title: Consumption and expenditure on fidaxomicin and oral vancomycin for Clostridioides difficile infection: a 12-year longitudinal study of 43 countries and regions
### Author: Yin Zhang
### Last revision: 2025/10/9

#CDI_MIDAS ITS----
#0. Download----
install.packages("readxl")
library(readxl)
library(writexl)
library(tidyverse)
library(stringr)
library(zoo)
install.packages("sandwich")
library(sandwich)
install.packages("lmtest")
library(lmtest)
install.packages("broom")
library(broom)

#function------
newey_adjust <- function(x=model1){
  bw <- bwNeweyWest(x) 
  
  est <- c(coef(x)["time"], coef(x)["intervention1"], coef(x)["post_intervention1_time"],coef(x)["intervention2"], coef(x)["post_intervention2_time"])
  se <- c(sqrt(diag(NeweyWest(x, prewhite = F, lag = ifelse(floor(bw)>3,3,floor(bw)))))["time"],
          sqrt(diag(NeweyWest(x, prewhite = F, lag = ifelse(floor(bw)>3,3,floor(bw)))))["intervention1"],
          sqrt(diag(NeweyWest(x, prewhite = F, lag = ifelse(floor(bw)>3,3,floor(bw)))))["post_intervention1_time"],
          sqrt(diag(NeweyWest(x, prewhite = F, lag = ifelse(floor(bw)>3,3,floor(bw)))))["intervention2"],
          sqrt(diag(NeweyWest(x, prewhite = F, lag = ifelse(floor(bw)>3,3,floor(bw)))))["post_intervention2_time"])
  
  lb <- est -1.96 * se
  ub <- est +1.96 * se
  
  table <- cbind(round(est, digits = 6), round(lb, digits = 6), round(ub, digits = 6), round(se, digits = 6))
  p_val <- coeftest(x, vcov. = NeweyWest(x, prewhite = F, lag = ifelse(floor(bw)>3,3,floor(bw)))) # Test SE get P-value  
#  list( BW = bw, Table = table, Summary = p_val)
  return(p_val)
}

#two policies
predict_drug_usage_trends <- function(data, model, policy1_time, policy2_time, start_yearqtr, end_yearqtr, color) {
  # Predict overall drug usage
  data$predicted_drug_usage <- predict(model, newdata = data)
  
  # Data after the second policy implementation
  data_post_policy2 <- data[data$time >= policy2_time - 1, ]
  data_post_policy2$intervention2 <- 0
  data_post_policy2$post_intervention2_time <- 0
  data_post_policy2$predicted_drug_usage_pre_policy2 <- predict(model, newdata = data_post_policy2)
  
  # Data from after the first policy to before the second policy
  data_pre_policy2_for_trend1 <- data[data$time >= policy1_time - 1 & data$time < policy2_time, ]
  data_pre_policy2_for_trend1$intervention1 <- 0
  data_pre_policy2_for_trend1$post_intervention1_time <- 0
  data_pre_policy2_for_trend1$predicted_drug_usage_pre_policy <- predict(model, newdata = data_pre_policy2_for_trend1)
  
  # Filter data to exclude drug_usage == 0 for actual usage points
  data_nonzero_usage <- data[data$drug_usage > 0, ]
  
  # Create the plot
  p <- ggplot(data, aes(x = yearqtr)) +
    geom_point(data = data_nonzero_usage, aes(y = drug_usage, color = "Actual"), size = 0.5) +
    geom_line(aes(y = predicted_drug_usage, color = "Predicted"), size = 0.5) +
    geom_line(data = data_pre_policy2_for_trend1, aes(y = predicted_drug_usage_pre_policy, color = "Pre- 2018 IDSA/SHEA Trend"), linetype = "dashed", size = 0.5) +
    geom_line(data = data_post_policy2, aes(y = predicted_drug_usage_pre_policy2, color = "Pre- 2021 IDSA/SHEA Trend"), linetype = "dashed", size = 0.5) +
    geom_vline(xintercept = as.numeric(as.yearqtr(start_yearqtr)), linetype = "solid", color = "#7CAE00", size = 0.3) +
    geom_vline(xintercept = as.numeric(as.yearqtr(end_yearqtr)), linetype = "solid", color = "#C77CFF", size = 0.3) +
    scale_x_continuous(
      breaks = seq(min(floor(data$yearqtr_num)), max(floor(data$yearqtr_num)), by = 1),
      labels = function(x) {
        year_part = floor(x)
        paste(year_part, "Q1", sep = "")
      }
    ) +
    scale_color_manual(values = c(
      "Actual" = "gray40",
      "Predicted" = color,
      "Pre- 2018 IDSA/SHEA Trend" = "#7CAE00",
      "Pre- 2021 IDSA/SHEA Trend" = "#C77CFF"
    )) +
    labs(x = "Time (Year Quarter)", y = "DDD/100K", color = "Legend") +
    theme_minimal() +
    theme(
      legend.position = "bottom",
      legend.title = element_text(size = 8),
      legend.text = element_text(size = 7),
      legend.key.size = unit(0.5, "cm"),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 7),
      axis.text.y = element_text(size = 7),
      axis.ticks.x = element_line(color = "black"),
      axis.ticks.y = element_line(color = "black"),
      axis.line.x = element_line(color = "black"),  # Only show x axis line
      axis.line.y = element_line(color = "black"),  # Only show y axis line
      panel.border = element_blank(),  # Remove top and right borders
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank()
    )
  return(p)
}

#only policy 2
predict_drug_usage_trends_2 <- function(data, model, policy2_time,  end_yearqtr, color) {
  # Predict overall drug usage
  data$predicted_drug_usage <- predict(model, newdata = data)
  
  # Data after the second policy implementation
  data_post_policy2 <- data[data$time >= policy2_time - 1, ]
  data_post_policy2$intervention2 <- 0
  data_post_policy2$post_intervention2_time <- 0
  data_post_policy2$predicted_drug_usage_pre_policy2 <- predict(model, newdata = data_post_policy2)

  # Filter data to exclude drug_usage == 0 for actual usage points
  data_nonzero_usage <- data[data$drug_usage > 0, ]
  
  # Create the plot
  p <- ggplot(data, aes(x = yearqtr)) +
    geom_point(data = data_nonzero_usage, aes(y = drug_usage, color = "Actual"), size = 0.5) +
    geom_line(aes(y = predicted_drug_usage, color = "Predicted"), size = 0.5) +
    geom_line(data = data_post_policy2, aes(y = predicted_drug_usage_pre_policy2, color = "Pre- 2021 IDSA/SHEA Trend"), linetype = "dashed", size = 0.5) +
    geom_vline(xintercept = as.numeric(as.yearqtr(end_yearqtr)), linetype = "solid", color = "#C77CFF", size = 0.3) +
    scale_x_continuous(
      breaks = seq(min(floor(data$yearqtr_num)), max(floor(data$yearqtr_num)), by = 1),
      labels = function(x) {
        year_part = floor(x)
        paste(year_part, "Q1", sep = "")
      }
    ) +
    scale_color_manual(values = c(
      "Actual" = "gray40",
      "Predicted" = color,
      "Pre- 2021 IDSA/SHEA Trend" = "#C77CFF"
    )) +
    labs(x = "Time (Year Quarter)", y = "DDD/100K", color = "Legend") +
    theme_minimal() +
    theme(
      legend.position = "bottom",
      legend.title = element_text(size = 8),
      legend.text = element_text(size = 7),
      legend.key.size = unit(0.5, "cm"),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 7),
      axis.text.y = element_text(size = 7),
      axis.ticks.x = element_line(color = "black"),
      axis.ticks.y = element_line(color = "black"),
      axis.line.x = element_line(color = "black"),  # Only show x axis line
      axis.line.y = element_line(color = "black"),  # Only show y axis line
      panel.border = element_blank(),  # Remove top and right borders
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank()    
    )
  return(p)
}

#no policy 
predict_drug_usage_trends_3 <- function(data, model, color) {
  # Predict overall drug usage
  data$predicted_drug_usage <- predict(model, newdata = data)
  
  # Filter data to exclude drug_usage == 0 for actual usage points
  data_nonzero_usage <- data[data$drug_usage > 0, ]
  
  # Create the plot
  p <- ggplot(data, aes(x = yearqtr)) +
    geom_point(data = data_nonzero_usage, aes(y = drug_usage, color = "Actual"), size = 0.5) +
    geom_line(aes(y = predicted_drug_usage, color = "Predicted"), size = 0.5) +
    scale_x_continuous(
      breaks = seq(min(floor(data$yearqtr_num)), max(floor(data$yearqtr_num)), by = 1),
      labels = function(x) {
        year_part = floor(x)
        paste(year_part, "Q1", sep = "")
      }
    ) +
    scale_color_manual(values = c(
      "Actual" = "gray40",
      "Predicted" = color
    )) +
    labs(x = "Time (Year Quarter)", y = "DDD/100K", color = "Legend") +
    theme_minimal() +
    theme(
      legend.position = "bottom",
      legend.title = element_text(size = 8),
      legend.text = element_text(size = 7),
      legend.key.size = unit(0.5, "cm"),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 7),
      axis.text.y = element_text(size = 7),
      axis.ticks.x = element_line(color = "black"),
      axis.ticks.y = element_line(color = "black"),
      axis.line.x = element_line(color = "black"),  # Only show x axis line
      axis.line.y = element_line(color = "black"),  # Only show y axis line
      panel.border = element_blank(),  # Remove top and right borders
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank()
    )
  return(p)
}

#1.1 fidaxomicin comsunption_by continent from Part1 1.7.1-----
fida_long_c<-read_xlsx("/Users/yinz/Library/CloudStorage/OneDrive-TheUniversityofHongKong/IBD/C. difficile infection/MIDAS/fida_long_c.xlsx")
names(fida_ddd_p_c )
names(fida_long_c)
unique(fida_long_c$quarter)
unique(fida_long_c$continent)
#[1] "Africa"                          "Asia"                            "Europe"                         
#[4] "Latin America and the Caribbean" "Northern America"                "Oceania" 

#Processing
library(dplyr)
fida_long_c$year <- as.numeric(as.character(fida_long_c$year))

fida_long_c$yearqtr <- as.yearqtr(paste(fida_long_c$year, fida_long_c$quarter), format = "%Y q%q")
fida_long_c$yearqtr_num <- as.numeric(fida_long_c$yearqtr)
fida_long_c$time <- with(fida_long_c, (year - 2012) * 4 + match(quarter, c("q1", "q2", "q3", "q4")))

fida_long_c$intervention1 <- as.numeric(fida_long_c$time >= ((2018 - 2012) * 4 + 1)) # 2018 q1
fida_long_c$intervention2 <- as.numeric(fida_long_c$time >= ((2021 - 2012) * 4 + 2)) # 2021 q2

fida_long_c$post_intervention1_time <- pmax(0, fida_long_c$time - ((2018 - 2012) * 4 + 1))
fida_long_c$post_intervention2_time <- pmax(0, fida_long_c$time - ((2021 - 2012) * 4 + 2))

view(fida_long_c)

#2. fidaxomicin model----
#2.1 model Northern America----
data <- fida_long_c[fida_long_c$continent == "Northern America", ]
model <- glm(drug_usage ~ time + intervention1 + post_intervention1_time + intervention2 + post_intervention2_time + factor(quarter), family = gaussian, data)

summary(model)
bwNeweyWest(model)
newey_adjust(model)
fida_na<-tidy(newey_adjust(model),conf.int = T,conf.level = 0.95)
fida_na
plot_fida_na <- predict_drug_usage_trends(data, model, 25, 38, "2018 Q1", "2021 Q2","#F8766D")
print(plot_fida_na)

#2.2 model Europe---
data <- fida_long_c[fida_long_c$continent == "Europe", ]

start_index <- which(data$drug_usage > 0)[1]

data$time_new<- NA 
data$time_new[start_index:nrow(data)] <- 1:(nrow(data) - start_index + 1)
model <- glm(drug_usage ~ time_new  + intervention1 + post_intervention1_time + intervention2 + post_intervention2_time +factor(quarter), family = gaussian, data[(start_index):nrow(data), ])
summary(model)

bwNeweyWest(model)
newey_adjust(model)
fida_eu<-tidy(newey_adjust(model),conf.int = T,conf.level = 0.95)
fida_eu
plot_fida_eu <- predict_drug_usage_trends(data, model, 25, 38, "2018 Q1", "2021 Q2","#F8766D")
print(plot_fida_eu)
#model check
plot(residuals(model) ~ fitted(model))
abline(h = 0, col = "red")
acf(residuals(model))
pacf(residuals(model))

#2.3 model Latin America and the Caribbean-----
data <- fida_long_c[fida_long_c$continent == "Latin America and the Caribbean", ]

start_index <- which(data$drug_usage > 0)[1]

data$time_new<- NA 
data$time_new[start_index:nrow(data)] <- 1:(nrow(data) - start_index + 1)
model <- glm(drug_usage ~ time_new  + intervention1 + post_intervention1_time + intervention2 + post_intervention2_time +factor(quarter), family = gaussian, data[(start_index):nrow(data), ])
summary(model)

bwNeweyWest(model)
newey_adjust(model)
fida_la<-tidy(newey_adjust(model),conf.int = T,conf.level = 0.95)
fida_la
plot_fida_la <- predict_drug_usage_trends(data, model, 25, 38, "2018 Q1", "2021 Q2","#F8766D")
print(plot_fida_la)

#model check
plot(residuals(model) ~ fitted(model))
abline(h = 0, col = "red")
acf(residuals(model))
pacf(residuals(model))


#2.4 model Oceania----
data <- fida_long_c[fida_long_c$continent == "Oceania", ]

start_index <- which(data$drug_usage > 0)[1]

data$time_new<- NA 
data$time_new[start_index:nrow(data)] <- 1:(nrow(data) - start_index + 1)
model <- glm(drug_usage ~ time_new  + intervention1 + post_intervention1_time + intervention2 + post_intervention2_time +factor(quarter), family = gaussian, data[(start_index):nrow(data), ])
summary(model)

bwNeweyWest(model)
newey_adjust(model)
fida_oc<-tidy(newey_adjust(model),conf.int = T,conf.level = 0.95)
fida_oc
plot_fida_oc <- predict_drug_usage_trends(data, model, 25, 38, "2018 Q1", "2021 Q2","#F8766D")
print(plot_fida_oc)

#model check
plot(residuals(model) ~ fitted(model))
abline(h = 0, col = "red")
acf(residuals(model))
pacf(residuals(model))

#2.5 model Asia-----
data <- fida_long_c[fida_long_c$continent == "Asia", ]

start_index <- which(data$drug_usage > 0)[1]

#Scenario 1 Exclude the first six data points (extremely low sales volume)-----
data$time_new<- NA 
data$time_new[(start_index+6):nrow(data)] <- 1:(nrow(data) - (start_index+6) + 1)
model <- glm(drug_usage ~ time_new  + intervention2 + post_intervention2_time +factor(quarter), family = gaussian, data[(start_index+5):nrow(data), ])
summary(model)

#adj autoc
bwNeweyWest(model)
newey_adjust(model)
fida_as<-tidy(newey_adjust(model),conf.int = T,conf.level = 0.95)
fida_as

plot_fida_as <- predict_drug_usage_trends_2(data, model,  38,  "2021 Q2","#F8766D")
print(plot_fida_as)

#Scenario 2 Retain all points, quasi-Poisson model-----
data$time_new<- NA 
data$time_new[start_index:nrow(data)] <- 1:(nrow(data) - start_index + 1)
model_qp <- glm(drug_usage ~ time_new + intervention1 + post_intervention1_time+ intervention2 + post_intervention2_time + factor(quarter),
                family = quasipoisson(link = "log"), data = data)

#adj autoc
bwNeweyWest(model_qp)
newey_adjust(model_qp)
fida_as<-tidy(newey_adjust(model_qp),conf.int = T,conf.level = 0.95)
fida_as

data$predicted_log <- predict(model_qp, newdata = data)
data$predicted_drug_usage <- exp(data$predicted_log)

#quasi-Poisson plot----
predict_drug_usage_trends_qp <- function(data, model, policy1_time, policy2_time, start_yearqtr, end_yearqtr, color) {

  is_log_link <- family(model)$link == "log"

  get_prediction <- function(m, newdata) {
    preds <- predict(m, newdata = newdata)
    if (is_log_link) {
      return(exp(preds))
    } else {
      return(preds)
    }
  }

  data$predicted_drug_usage <- get_prediction(model, data)
  
  # Data after the second policy implementation
  data_post_policy2 <- data[data$time >= policy2_time - 1, ]
  data_post_policy2$intervention2 <- 0
  data_post_policy2$post_intervention2_time <- 0
  data_post_policy2$predicted_drug_usage_pre_policy2 <- get_prediction(model, data_post_policy2)
  
  # Data from after the first policy to before the second policy
  data_pre_policy2_for_trend1 <- data[data$time >= policy1_time - 1 & data$time < policy2_time, ]
  data_pre_policy2_for_trend1$intervention1 <- 0
  data_pre_policy2_for_trend1$post_intervention1_time <- 0
  data_pre_policy2_for_trend1$predicted_drug_usage_pre_policy <- get_prediction(model, data_pre_policy2_for_trend1)
  
  # Filter data to exclude drug_usage == 0 for actual usage points
  data_nonzero_usage <- data[data$drug_usage > 0, ]
  
  # Create the plot
  p <- ggplot(data, aes(x = yearqtr)) +
    geom_point(data = data_nonzero_usage, aes(y = drug_usage, color = "Actual"), size = 0.5) +
    geom_line(aes(y = predicted_drug_usage, color = "Predicted"), size = 0.5) +
    geom_line(data = data_pre_policy2_for_trend1, aes(y = predicted_drug_usage_pre_policy, color = "Pre- 2018 IDSA/SHEA Trend"), linetype = "dashed", size = 0.5) +
    geom_line(data = data_post_policy2, aes(y = predicted_drug_usage_pre_policy2, color = "Pre- 2021 IDSA/SHEA Trend"), linetype = "dashed", size = 0.5) +
    geom_vline(xintercept = as.numeric(as.yearqtr(start_yearqtr)), linetype = "solid", color = "#7CAE00", size = 0.3) +
    geom_vline(xintercept = as.numeric(as.yearqtr(end_yearqtr)), linetype = "solid", color = "#C77CFF", size = 0.3) +
    scale_x_continuous(
      breaks = seq(min(floor(data$yearqtr_num)), max(floor(data$yearqtr_num)), by = 1),
      labels = function(x) {
        year_part <- floor(x)
        paste(year_part, "Q1", sep = "")
      }
    ) +
    scale_color_manual(values = c(
      "Actual" = "gray40",
      "Predicted" = color,
      "Pre- 2018 IDSA/SHEA Trend" = "#7CAE00",
      "Pre- 2021 IDSA/SHEA Trend" = "#C77CFF"
    )) +
    labs(x = "Time (Year Quarter)", y = "DDD/100K", color = "Legend") +
    theme_minimal() +
    theme(
      legend.position = "bottom",
      legend.title = element_text(size = 8),
      legend.text = element_text(size = 7),
      legend.key.size = unit(0.5, "cm"),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 7),
      axis.text.y = element_text(size = 7),
      axis.ticks.x = element_line(color = "black"),
      axis.ticks.y = element_line(color = "black"),
      axis.line.x = element_line(color = "black"),
      axis.line.y = element_line(color = "black"),
      panel.border = element_blank(),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank()
    )
  
  return(p)
}

plot_fida_as <- predict_drug_usage_trends_qp(data, model_qp, 25, 38, "2018 Q1", "2021 Q2","#F8766D")
print(plot_fida_as)

#2.6 model Africa-----
data <- fida_long_c[fida_long_c$continent == "Africa", ]
start_index <- which(data$drug_usage > 0)[1]

#Scenario 1  Exclude the first three data points (extremely low sales volume)----
data$time_new<- NA 
data$time_new[(start_index+3):nrow(data)] <- 1:(nrow(data) - (start_index+3) + 1)
model <- glm(drug_usage ~ time_new  + intervention2 + post_intervention2_time +factor(quarter), 
             family = gaussian, data[(start_index+3):nrow(data), ])

summary(model)
bwNeweyWest(model)
newey_adjust(model)
fida_af<-tidy(newey_adjust(model),conf.int = T,conf.level = 0.95)
fida_af
plot_fida_af <- predict_drug_usage_trends_2(data, model,  38,  "2021 Q2","#F8766D")
print(plot_fida_af)

#Scenario 2 Retain all points, quasi-Poisson model------
data$time_new<- NA 
data$time_new[start_index:nrow(data)] <- 1:(nrow(data) - start_index + 1)

data$drug_usage_adj <- data$drug_usage
data$drug_usage_adj[data$drug_usage == 0] <- 0.001
model_qp <- glm(drug_usage ~ time_new  +intervention2 + post_intervention2_time +factor(quarter), 
                family = quasipoisson(link = "log"), data[(start_index):nrow(data), ])

summary(model_qp)

bwNeweyWest(model_qp)
newey_adjust(model_qp)
fida_af<-tidy(newey_adjust(model_qp),conf.int = T,conf.level = 0.95)
fida_af
data$predicted_log <- predict(model_qp, newdata = data)
data$predicted_drug_usage <- exp(data$predicted_log)

#quasi-Poisson model
predict_drug_usage_trends_2_qp <- function(data, model, policy2_time, end_yearqtr, color) {

  is_log_link <- inherits(model, "glm") && family(model)$link == "log"

  if (is_log_link) {
    data$predicted_drug_usage <- exp(predict(model, newdata = data))
  } else {
    data$predicted_drug_usage <- predict(model, newdata = data)
  }
  
  data_post_policy2 <- data[data$time >= policy2_time - 1, ]
  data_post_policy2$intervention2 <- 0
  data_post_policy2$post_intervention2_time <- 0
  if (is_log_link) {
    data_post_policy2$predicted_drug_usage_pre_policy2 <- exp(predict(model, newdata = data_post_policy2))
  } else {
    data_post_policy2$predicted_drug_usage_pre_policy2 <- predict(model, newdata = data_post_policy2)
  }
  
  data_nonzero_usage <- data[data$drug_usage > 0, ]

  p <- ggplot(data, aes(x = yearqtr)) +
    geom_point(data = data_nonzero_usage, aes(y = drug_usage, color = "Actual"), size = 0.5) +
    geom_line(aes(y = predicted_drug_usage, color = "Predicted"), size = 0.5) +
    geom_line(data = data_post_policy2, aes(y = predicted_drug_usage_pre_policy2, color = "Pre- 2021 IDSA/SHEA Trend"),
              linetype = "dashed", size = 0.5) +
    geom_vline(xintercept = as.numeric(as.yearqtr(end_yearqtr)), linetype = "solid", color = "#C77CFF", size = 0.3) +
    scale_x_continuous(
      breaks = seq(min(floor(data$yearqtr_num)), max(floor(data$yearqtr_num)), by = 1),
      labels = function(x) {
        year_part <- floor(x)
        paste(year_part, "Q1", sep = "")
      }
    ) +
    scale_color_manual(values = c(
      "Actual" = "gray40",
      "Predicted" = color,
      "Pre- 2021 IDSA/SHEA Trend" = "#C77CFF"
    )) +
    labs(x = "Time (Year Quarter)", y = "DDD/100K", color = "Legend") +
    theme_minimal() +
    theme(
      legend.position = "bottom",
      legend.title = element_text(size = 8),
      legend.text = element_text(size = 7),
      legend.key.size = unit(0.5, "cm"),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 7),
      axis.text.y = element_text(size = 7),
      axis.ticks.x = element_line(color = "black"),
      axis.ticks.y = element_line(color = "black"),
      axis.line.x = element_line(color = "black"),
      axis.line.y = element_line(color = "black"),
      panel.border = element_blank(),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank()
    )
  
  return(p)
}

plot_fida_af <- predict_drug_usage_trends_2_qp(data, model_qp,  38,  "2021 Q2","#F8766D")

print(plot_fida_af)


#model check
plot(residuals(model_qp) ~ fitted(model_qp))
abline(h = 0, col = "red")
acf(residuals(model_qp))
pacf(residuals(model_qp))

#3. fidaxomicin by income from 1.8.1--------
fida_long_inc<-read_xlsx("/Users/yinz/Library/CloudStorage/OneDrive-TheUniversityofHongKong/IBD/C. difficile infection/MIDAS/fida_long_inc.xlsx")

names(fida_ddd_p_inc)
names(fida_long_inc )
unique(fida_long_inc$`Income group`)
[1] "High income"         "Lower middle income" "Upper middle income"
fida_long_inc$year <- as.numeric(as.character(fida_long_inc$year))
fida_long_inc$yearqtr <- as.yearqtr(paste(fida_long_inc$year, fida_long_inc$quarter), format = "%Y q%q")
fida_long_inc$yearqtr_num <- as.numeric(fida_long_inc$yearqtr)

#income level
fida_long_inc$time <- with(fida_long_inc, (year - 2012) * 4 + match(quarter, c("q1", "q2", "q3", "q4")))
fida_long_inc$intervention1 <- as.numeric(fida_long_inc$time >= ((2018 - 2012) * 4 + 1)) # 2018 q1
fida_long_inc$intervention2 <- as.numeric(fida_long_inc$time >= ((2021 - 2012) * 4 + 2)) # 2021 q2
fida_long_inc$post_intervention1_time <- pmax(0, fida_long_inc$time - ((2018 - 2012) * 4 + 1))
fida_long_inc$post_intervention2_time <- pmax(0, fida_long_inc$time - ((2021 - 2012) * 4 + 2))

#3.1 model High income-----
data <- fida_long_inc[fida_long_inc$`Income group` == "High income", ]
model <- glm(drug_usage ~ time + intervention1 + post_intervention1_time + intervention2 + post_intervention2_time + factor(quarter), family = gaussian, data)

summary(model)
bwNeweyWest(model)
newey_adjust(model)
fida_hi<-tidy(newey_adjust(model),conf.int = T,conf.level = 0.95)
fida_hi
plot_fida_hi <- predict_drug_usage_trends(data, model, 25, 38, "2018 Q1", "2021 Q2","#F8766D")
print(plot_fida_hi)

#model check
plot(residuals(model) ~ fitted(model))
abline(h = 0, col = "red")
acf(residuals(model))
pacf(residuals(model))

#3.2 model Upper middle income-----
data <- fida_long_inc[fida_long_inc$`Income group` == "Upper middle income", ]

start_index <- which(data$drug_usage > 0)[1]

data$time_new<- NA 
data$time_new[(start_index+3):nrow(data)] <- 1:(nrow(data) - (start_index+3) + 1)
model <- glm(drug_usage ~ time_new  + intervention2 + post_intervention2_time +factor(quarter), family = gaussian, data[(start_index+3):nrow(data), ])
summary(model)

bwNeweyWest(model)
newey_adjust(model)
fida_ui<-tidy(newey_adjust(model),conf.int = T,conf.level = 0.95)
fida_ui
plot_fida_ui <- predict_drug_usage_trends_2(data, model,  38,  "2021 Q2","#F8766D")
print(plot_fida_ui)

#model check
plot(residuals(model) ~ fitted(model))
abline(h = 0, col = "red")
acf(residuals(model))
pacf(residuals(model))

#3.3 model Lower middle income------
data <- fida_long_inc[fida_long_inc$`Income group` == "Lower middle income", ]

start_index <- which(data$drug_usage > 0)[1]
last_index <- tail(which(data$drug_usage > 0), 1)

data$time_new<- NA 
data$time_new[start_index:last_index] <- 1:(last_index  - start_index + 1)
model <- glm(drug_usage ~ time_new  +factor(quarter), family = gaussian, data[(start_index):last_index , ])
summary(model)


bwNeweyWest(model)
newey_adjust(model)
fida_li<-tidy(newey_adjust(model),conf.int = T,conf.level = 0.95)
fida_li
plot_fida_li <- predict_drug_usage_trends_3(data, model,"#F8766D")

print(plot_fida_li)
#model check
plot(residuals(model) ~ fitted(model))
abline(h = 0, col = "red")
acf(residuals(model))
pacf(residuals(model))

#4. oral vancomycin by continent------
vanc_long_c<-read_xlsx("/Users/yinz/Library/CloudStorage/OneDrive-TheUniversityofHongKong/IBD/C. difficile infection/MIDAS/vanc_long_c.xlsx")
vanc_long_c$yearqtr <- as.yearqtr(paste(vanc_long_c$year, vanc_long_c$quarter), format = "%Y q%q")
vanc_long_c$year <- as.numeric(as.character(vanc_long_c$year))

vanc_long_c$yearqtr_num <- as.numeric(fida_long_c$yearqtr)
vanc_long_c$time <- with(vanc_long_c, (year - 2012) * 4 + match(quarter, c("q1", "q2", "q3", "q4")))

vanc_long_c$intervention1 <- as.numeric(vanc_long_c$time >= ((2018 - 2012) * 4 + 1)) # 2018 q1
vanc_long_c$intervention2 <- as.numeric(vanc_long_c$time >= ((2021 - 2012) * 4 + 2)) # 2021 q2

vanc_long_c$post_intervention1_time <- pmax(0, vanc_long_c$time - ((2018 - 2012) * 4 + 1))
vanc_long_c$post_intervention2_time <- pmax(0, vanc_long_c$time - ((2021 - 2012) * 4 + 2))

#4.1 model Northern America------
data <- vanc_long_c[vanc_long_c$continent == "Northern America", ]
model <- glm(drug_usage ~ time + intervention1 + post_intervention1_time + intervention2 + post_intervention2_time + factor(quarter), family = gaussian, data)

summary(model)
bwNeweyWest(model)
newey_adjust(model)
vanc_na<-tidy(newey_adjust(model),conf.int = T,conf.level = 0.95)
vanc_na
plot_vanc_na <- predict_drug_usage_trends(data, model, 25, 38, "2018 Q1", "2021 Q2","#00BFC4")
print(plot_vanc_na)

#model check
plot(residuals(model) ~ fitted(model))
abline(h = 0, col = "red")
acf(residuals(model))
pacf(residuals(model))

#4.2 model Europe------
data <- vanc_long_c[vanc_long_c$continent == "Europe", ]
model <- glm(drug_usage ~ time  + intervention1 + post_intervention1_time + intervention2 + post_intervention2_time +factor(quarter), family = gaussian, data)
summary(model)
#adj autocorrelation
bwNeweyWest(model)
newey_adjust(model)
vanc_eu<-tidy(newey_adjust(model),conf.int = T,conf.level = 0.95)

vanc_eu
plot_vanc_eu <- predict_drug_usage_trends(data, model, 25, 38, "2018 Q1", "2021 Q2","#00BFC4")

print(plot_vanc_eu)
#model check
plot(residuals(model) ~ fitted(model))
abline(h = 0, col = "red")
acf(residuals(model))
pacf(residuals(model))

#4.3 model Latin America and the Caribbean------
data <- vanc_long_c[vanc_long_c$continent == "Latin America and the Caribbean", ]
model <- glm(drug_usage ~ time  + intervention1 + post_intervention1_time + intervention2 + post_intervention2_time +factor(quarter), family = gaussian, data)
summary(model)
bwNeweyWest(model)
newey_adjust(model)
vanc_la<-tidy(newey_adjust(model),conf.int = T,conf.level = 0.95)
vanc_la
plot_vanc_la <- predict_drug_usage_trends(data, model, 25, 38, "2018 Q1", "2021 Q2","#00BFC4")
print(plot_vanc_la)
#model check
plot(residuals(model) ~ fitted(model))
abline(h = 0, col = "red")
acf(residuals(model))
pacf(residuals(model))

#4.4 model Oceania-----
data <- vanc_long_c[vanc_long_c$continent == "Oceania", ]
model <- glm(drug_usage ~ time  + intervention1 + post_intervention1_time + intervention2 + post_intervention2_time +factor(quarter), family = gaussian, data)
summary(model)
bwNeweyWest(model)
newey_adjust(model)
vanc_oc<-tidy(newey_adjust(model),conf.int = T,conf.level = 0.95)
vanc_oc
plot_vanc_oc <- predict_drug_usage_trends(data, model, 25, 38, "2018 Q1", "2021 Q2","#00BFC4")
print(plot_vanc_oc)
#model check
plot(residuals(model) ~ fitted(model))
abline(h = 0, col = "red")
acf(residuals(model))
pacf(residuals(model))

#4.5 model Asia----
data <- vanc_long_c[vanc_long_c$continent == "Asia", ]
model <- glm(drug_usage ~ time  + intervention1 + post_intervention1_time + intervention2 + post_intervention2_time +factor(quarter), family = gaussian, data)
summary(model)
bwNeweyWest(model)
newey_adjust(model)
vanc_as<-tidy(newey_adjust(model),conf.int = T,conf.level = 0.95)
vanc_as
plot_vanc_as <- predict_drug_usage_trends(data, model, 25, 38, "2018 Q1", "2021 Q2","#00BFC4")
print(plot_vanc_as)
#model check
plot(residuals(model) ~ fitted(model))
abline(h = 0, col = "red")
acf(residuals(model))
pacf(residuals(model))

#4.6 model Africa------
data <- vanc_long_c[vanc_long_c$continent == "Africa", ]
start_index <- which(data$drug_usage > 0)[1]

data$time_new<- NA 
data$time_new[start_index:nrow(data)] <- 1:(nrow(data) - start_index + 1)
model <- glm(drug_usage ~ time_new  +factor(quarter), family = gaussian, data[(start_index):nrow(data), ])
summary(model)
bwNeweyWest(model)
newey_adjust(model)
vanc_af<-tidy(newey_adjust(model),conf.int = T,conf.level = 0.95)
vanc_af
plot_vanc_af <- predict_drug_usage_trends_3(data, model, "#00BFC4")

print(plot_vanc_af)
#model check
plot(residuals(model) ~ fitted(model))
abline(h = 0, col = "red")
acf(residuals(model))
pacf(residuals(model))
     
#5. oral vancomycin by income------
vanc_long_inc<-read_xlsx("/Users/yinz/Library/CloudStorage/OneDrive-TheUniversityofHongKong/IBD/C. difficile infection/MIDAS/vanc_long_inc.xlsx")

vanc_long_inc$yearqtr <- as.yearqtr(paste(vanc_long_inc$year, vanc_long_inc$quarter), format = "%Y q%q")
vanc_long_inc$year <- as.numeric(as.character(vanc_long_inc$year))
vanc_long_inc$yearqtr_num <- as.numeric(fida_long_inc$yearqtr)
vanc_long_inc$time <- with(vanc_long_inc, (year - 2012) * 4 + match(quarter, c("q1", "q2", "q3", "q4")))

vanc_long_inc$intervention1 <- as.numeric(vanc_long_inc$time >= ((2018 - 2012) * 4 + 1)) # 2018 q1
vanc_long_inc$intervention2 <- as.numeric(vanc_long_inc$time >= ((2021 - 2012) * 4 + 2)) # 2021 q2

vanc_long_inc$post_intervention1_time <- pmax(0, vanc_long_inc$time - ((2018 - 2012) * 4 + 1))
vanc_long_inc$post_intervention2_time <- pmax(0, vanc_long_inc$time - ((2021 - 2012) * 4 + 2))

#5.1 High income------
data <- vanc_long_inc[vanc_long_inc$`Income group` == "High income", ]
model <- glm(drug_usage ~ time + intervention1 + post_intervention1_time + intervention2 + post_intervention2_time + factor(quarter), family = gaussian, data)

summary(model)
bwNeweyWest(model)
newey_adjust(model)
vanc_hi<-tidy(newey_adjust(model),conf.int = T,conf.level = 0.95)
vanc_hi
plot_vanc_hi <- predict_drug_usage_trends(data, model, 25, 38, "2018 Q1", "2021 Q2","#00BFC4")
print(plot_vanc_hi)
#model check
plot(residuals(model) ~ fitted(model))
abline(h = 0, col = "red")
acf(residuals(model))
pacf(residuals(model))

#5.2 Upper middle income---------
data <- vanc_long_inc[vanc_long_inc$`Income group` == "Upper middle income", ]
model <- glm(drug_usage ~ time + intervention1 + post_intervention1_time + intervention2 + post_intervention2_time + factor(quarter), family = gaussian, data)

summary(model)

bwNeweyWest(model)
newey_adjust(model)
vanc_ui<-tidy(newey_adjust(model),conf.int = T,conf.level = 0.95)
vanc_ui
plot_vanc_ui <- predict_drug_usage_trends(data, model, 25, 38, "2018 Q1", "2021 Q2","#00BFC4")
print(plot_vanc_ui)
#model check
plot(residuals(model) ~ fitted(model))
abline(h = 0, col = "red")
acf(residuals(model))
pacf(residuals(model))

#5.3 Lower middle income------
data <- vanc_long_inc[vanc_long_inc$`Income group` == "Lower middle income", ]
model <- glm(drug_usage ~ time + intervention1 + post_intervention1_time + intervention2 + post_intervention2_time + factor(quarter), family = gaussian, data)

summary(model)

bwNeweyWest(model)
newey_adjust(model)
vanc_li<-tidy(newey_adjust(model),conf.int = T,conf.level = 0.95)
vanc_li
plot_vanc_li <- predict_drug_usage_trends(data, model, 25, 38, "2018 Q1", "2021 Q2","#00BFC4")
print(plot_vanc_li)
#model check
plot(residuals(model) ~ fitted(model))
abline(h = 0, col = "red")
acf(residuals(model))
pacf(residuals(model))

#6.1 plot together-----
library(gridExtra)
#revise the plots
plot_fida_na <- plot_fida_na +
  ggtitle("Fidaxomicin, Northern America") +         
  theme(legend.position = "none",  
        axis.title.x = element_blank(),  
        plot.title = element_text(size = 10),  
        axis.text.x = element_text(size = 6),  
        axis.text.y = element_text(size = 6)
        ) + 
  xlab(NULL) +                  
  ylab(NULL) 

plot_fida_eu <- plot_fida_eu +
  ggtitle("Fidaxomicin, Europe") +          
  theme(legend.position = "none",  
        axis.title.x = element_blank(),  
        axis.title.y = element_blank(),
        plot.title = element_text(size = 10),  
        axis.text.x = element_text(size = 6),  
        axis.text.y = element_text(size = 6)
  ) +  
  xlab(NULL) +                  
  ylab(NULL) 

plot_fida_la <- plot_fida_la +
  ggtitle("Fidaxomicin, Latin America and the Caribbean") +          
  theme(legend.position = "none",  
        axis.title.x = element_blank(),  
        axis.title.y = element_blank(),
        plot.title = element_text(size = 10),  
        axis.text.x = element_text(size = 6),  
        axis.text.y = element_text(size = 6)
  ) +  
  xlab(NULL) +                  
  ylab(NULL) 

plot_fida_oc <- plot_fida_oc +
  ggtitle("Fidaxomicin, Oceania") +         
  theme(legend.position = "none", 
        axis.title.x = element_blank(),  
        axis.title.y = element_blank(),
        plot.title = element_text(size = 10),  
        axis.text.x = element_text(size = 6),  
        axis.text.y = element_text(size = 6)
  ) +  
  xlab(NULL) +                 
  ylab(NULL) 

plot_fida_as <- plot_fida_as +
  ggtitle("Fidaxomicin, Asia") +          
  theme(legend.position = "none",  
        axis.title.x = element_blank(), 
        axis.title.y = element_blank(),
        plot.title = element_text(size = 10),  
        axis.text.x = element_text(size = 6),  
        axis.text.y = element_text(size = 6)
  ) +  
  xlab(NULL) +                  
  ylab(NULL) 
plot_fida_af <- plot_fida_af +
  ggtitle("Fidaxomicin, Africa") +         
  theme(legend.position = "none",  
        axis.title.x = element_blank(),  
        axis.title.y = element_blank(),
        plot.title = element_text(size = 10),  
        axis.text.x = element_text(size = 6),  
        axis.text.y = element_text(size = 6)
  ) +  
  xlab(NULL) +                 
  ylab(NULL) 
#vanc
plot_vanc_na <- plot_vanc_na +
  ggtitle("Oral vancomycin, Northern America") +         
  theme(legend.position = "none",  
        axis.title.x = element_blank() , 
        plot.title = element_text(size = 10),  
        axis.text.x = element_text(size = 6),  
        axis.text.y = element_text(size = 6)
  ) + 
  xlab(NULL) +                  
  ylab(NULL) 

plot_vanc_eu <- plot_vanc_eu +
  ggtitle("Oral vancomycin, Europe") +          
  theme(legend.position = "none",  
        axis.title.x = element_blank(),  
        axis.title.y = element_blank(),
        plot.title = element_text(size = 10),  
        axis.text.x = element_text(size = 6),  
        axis.text.y = element_text(size = 6)
  ) +  
  xlab(NULL) +                  
  ylab(NULL) 

plot_vanc_la <- plot_vanc_la +
  ggtitle("Oral vancomycin, Latin America and the Caribbean") +          
  theme(legend.position = "none",  
        axis.title.x = element_blank(),  
        axis.title.y = element_blank(),
        plot.title = element_text(size = 10),  
        axis.text.x = element_text(size = 6),  
        axis.text.y = element_text(size = 6)
  ) +  
  xlab(NULL) +                 
  ylab(NULL)

plot_vanc_oc <- plot_vanc_oc +
  ggtitle("Oral vancomycin, Oceania") +         
  theme(legend.position = "none",  
        axis.title.x = element_blank(),  
        axis.title.y = element_blank(),
        plot.title = element_text(size = 10),  
        axis.text.x = element_text(size = 6),  
        axis.text.y = element_text(size = 6)
  ) +  
  xlab(NULL) +                 
  ylab(NULL) 

plot_vanc_as <- plot_vanc_as +
  ggtitle("Oral vancomycin, Asia") +          
  theme(legend.position = "none",  
        axis.title.x = element_blank(),  
        axis.title.y = element_blank(),
        plot.title = element_text(size = 10),  
        axis.text.x = element_text(size = 6),  
        axis.text.y = element_text(size = 6)
  ) +  
  xlab(NULL) +                  
  ylab(NULL) 
plot_vanc_af <- plot_vanc_af +
  ggtitle("Oral vancomycin, Africa") +          
  theme(legend.position = "none",  
        axis.title.x = element_blank(),  
        axis.title.y = element_blank(),
        plot.title = element_text(size = 10), 
        axis.text.x = element_text(size = 6),  
        axis.text.y = element_text(size = 6)
  ) +  
  xlab(NULL) +               
  ylab(NULL)


data <- data.frame(
  x = rep(1, 6),
  y = 1:6,
  group = factor(1:6, labels = c("Fidaxomicin", "Oral vancomycin", "2018 IDSA/SHEA", "2021 IDSA/SHEA",
                                 "Counterfactual for 2018 IDSA/SHEA", "Counterfactual for 2021 IDSA/SHEA")),
  linetype = c("solid", "solid", "solid", "solid", "dashed", "dashed"),  
  color = c("#F8766D", "#00BFC4", "#7CAE00", "#C77CFF", "#7CAE00", "#C77CFF")
)

legend_plot <- ggplot(data, aes(x = x, y = y, color = group, linetype = group)) +
  geom_line() +
  scale_color_manual(
    values = c("#F8766D", "#00BFC4", "#7CAE00", "#C77CFF", "#7CAE00", "#C77CFF"),
    labels = c("Fidaxomicin", "Oral vancomycin", "2018 IDSA/SHEA", "2021 IDSA/SHEA",
               "Counterfactual for 2018 IDSA/SHEA", "Counterfactual for 2021 IDSA/SHEA")
  ) +
  scale_linetype_manual(
    values = c("solid", "solid", "solid", "solid", "dashed", "dashed"),
    labels = c("Fidaxomicin", "Oral vancomycin", "2018 IDSA/SHEA", "2021 IDSA/SHEA",
               "Counterfactual for 2018 IDSA/SHEA", "Counterfactual for 2021 IDSA/SHEA")
  ) +
  theme_void() +  
  theme(legend.position = "bottom", legend.title = element_blank()) 


grid.arrange(
  legend_plot, 
  nrow = 1  
)

grid.arrange(
  plot_fida_na, plot_fida_eu, plot_fida_la, plot_fida_oc, plot_fida_as, plot_fida_af,
  plot_vanc_na, plot_vanc_eu, plot_vanc_la, plot_vanc_oc, plot_vanc_as, plot_vanc_af,
  nrow = 4, ncol =3
)


final_layout <- grid.arrange(
  plot_fida_na, plot_fida_eu, plot_fida_la, plot_fida_oc, plot_fida_as, plot_fida_af,
  plot_vanc_na, plot_vanc_eu, plot_vanc_la, plot_vanc_oc, plot_vanc_as, plot_vanc_af,
  legend_plot,
  nrow = 5, 
  ncol = 3,
  layout_matrix = rbind(
    c(1, 2, 3),
    c(4, 5, 6),
    c(7, 8, 9),
    c(10, 11, 12),
    c(NA, 13, NA)  
  ),
  heights = unit(c(4, 4, 4, 4, 0.85), "null")  
)

result_regions<- list("fida_na"=fida_na,"fida_eu"=fida_eu,"fida_la"=fida_la,"fida_oc"=fida_oc,
"fida_as"=fida_as,"fida_af"=fida_af,"vanc_na"=vanc_na,"vanc_eu"=vanc_eu,"vanc_la"=vanc_la,"vanc_oc"=vanc_oc,
"vanc_as"=vanc_as,"vanc_af"=vanc_af
)
write_xlsx(result_regions,"/Users/yinz/Library/CloudStorage/OneDrive-TheUniversityofHongKong/IBD/C. difficile infection/MIDAS/Revisions/result_regions.xlsx")

#6.2 plot by income ----
plot_fida_hi <- plot_fida_hi +
  ggtitle("Fidaxomicin, High-income economies") +          
  theme(legend.position = "none",  
        axis.title.x = element_blank(),  
        plot.title = element_text(size = 10),  
        axis.text.x = element_text(size = 6),  
        axis.text.y = element_text(size = 6)
  ) + 
  xlab(NULL) +                  
  ylab(NULL) 

plot_fida_ui <- plot_fida_ui +
  ggtitle("Fidaxomicin, Upper middle-income economies") +          
  theme(legend.position = "none",  
        axis.title.x = element_blank(), 
        axis.title.y = element_blank(),
        plot.title = element_text(size = 10),  
        axis.text.x = element_text(size = 6),  
        axis.text.y = element_text(size = 6)
  ) +  
  xlab(NULL) +                 
  ylab(NULL) 

plot_fida_li<- plot_fida_li +
  ggtitle("Fidaxomicin, Lower middle-income economies") +          
  theme(legend.position = "none",  
        axis.title.x = element_blank(), 
        axis.title.y = element_blank(),
        plot.title = element_text(size = 10),  
        axis.text.x = element_text(size = 6),  
        axis.text.y = element_text(size = 6)
  ) +  
  xlab(NULL) +                 
  ylab(NULL) 

plot_vanc_hi <- plot_vanc_hi +
  ggtitle("Oral vancomycin, High-income economies ") +         
  theme(legend.position = "none",  
        axis.title.x = element_blank() , 
        axis.title.y = element_blank(),
        plot.title = element_text(size = 10), 
        axis.text.x = element_text(size = 6), 
        axis.text.y = element_text(size = 6)
  ) + 
  xlab(NULL) +                 
  ylab(NULL) 

plot_vanc_ui <- plot_vanc_ui +
  ggtitle("Oral vancomycin, Upper middle-income economies ") +        
  theme(legend.position = "none",  
        axis.title.x = element_blank(),  
        axis.title.y = element_blank(),
        plot.title = element_text(size = 10), 
        axis.text.x = element_text(size = 6),  
        axis.text.y = element_text(size = 6)
  ) + 
  xlab(NULL) +                 
  ylab(NULL) 

plot_vanc_li <- plot_vanc_li +
  ggtitle("Oral vancomycin, Lower middle-income economies ") +        
  theme(legend.position = "none", 
        axis.title.x = element_blank(),  
        axis.title.y = element_blank(),
        plot.title = element_text(size = 10),  
        axis.text.x = element_text(size = 6),  
        axis.text.y = element_text(size = 6)
  ) +  
  xlab(NULL) +                
  ylab(NULL)


final_layout <- grid.arrange(
  plot_fida_hi, plot_fida_ui, plot_fida_li,
  plot_vanc_hi, plot_vanc_ui, plot_vanc_li, 
  legend_plot,
  nrow = 3,  
  ncol = 3,
  layout_matrix = rbind(
    c(1, 2, 3),
    c(4, 5, 6),
    c(NA, 7, NA)  
  ),
  heights = unit(c(4, 4,0.65), "null")  
)

result_income<- list("fida_hi"=fida_hi,"fida_ui"=fida_ui,"fida_li"=fida_li,
                      "vanc_hi"=vanc_hi,"vanc_ui"=vanc_ui,"vanc_li"=vanc_li
)
write_xlsx(result_income,"/Users/yinz/Library/CloudStorage/OneDrive-TheUniversityofHongKong/IBD/C. difficile infection/MIDAS/Revisions/result_income.xlsx")

