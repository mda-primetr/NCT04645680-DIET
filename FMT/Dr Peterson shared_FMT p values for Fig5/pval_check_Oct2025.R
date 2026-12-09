library(ggplot2)
library(ggeffects)
library(readxl)
library(reshape)
library(nlme)
library(dplyr)

# Set working directory
setwd("/Users/cbpeterson/OneDrive - Inside MD Anderson/Microbiome/McQuade/DIET_data_validation/Oct2025/")

# After meeting with Simon on 2/14/2025 (for previous round of analysis), 
# we decided that since some of the growth patterns
# were nonlinear, the best approach would be a mixed model fit to all post-treatment observations
# (where treatment is either Day 8 or 10) with fixed effects for group and
# time point as a factor (basically a two-way repeated measures ANOVA) and random effects for 
# mouse - this avoids assuming a linear trend over time, which is not appropriate for some
# groups that have curves or plateaus

# Read in summary sheet
summary_data <- as.data.frame(read_excel("FMT_resubmission_for Dr Peterson.xlsx", sheet = 1))

# Pt8_FMT17 ---------------------------------------------------------------------
# Read in the data
exp_num <- 1
new_data <- as.data.frame(read_excel("FMT_resubmission_for Dr Peterson.xlsx", sheet = exp_num + 1))
n_reps <- (ncol(new_data) - 1)/2
names(new_data) <- c("Day", paste("Pre", 1:n_reps, sep = ""), paste("Post", 1:n_reps, sep = ""))
long_data <- melt(new_data, id.vars = "Day")
names(long_data)[2] <- "id"
long_data$group <- "Post"
long_data$group[which(long_data$id %in% paste("Pre", 1:n_reps, sep = ""))] <- "Pre"
long_data$group <- factor(long_data$group, levels = c("Pre", "Post"))

# Sanity check
summary_data$`Exp ID`[exp_num]
summary_data$n1[exp_num] == n_reps

plot1 <- ggplot(long_data, aes(x = Day, color = group, y = value)) + 
  geom_line(aes(group = id)) + theme_minimal() + scale_color_manual(values = c("darkgray", "green4"))
plot1
ggplot(long_data, aes(x = Day, color = group, y = value)) + geom_point(alpha = 0.2) +
  stat_summary(fun = mean, geom = "point", size = 3) + # Plot mean as points
  stat_summary(fun = mean, geom = "line", aes(group = group)) + # Plot mean as a line
  theme_minimal() + scale_color_manual(values = c("darkgray", "green4"))

# Filter to post-treatment time points
tx_time <- summary_data$`Day of ICB initiation`[exp_num]
long_data <- filter(long_data, Day > tx_time)

# Fit the model
long_data$Day <- factor(long_data$Day)
FMT_fit <- lme(value ~ Day + group,  random = ~1|id, data = long_data)
summary(FMT_fit)

remove(new_data, long_data, FMT_fit)

# Pt40_FMT18 ---------------------------------------------------------------------
# Read in the data
exp_num <- 2
new_data <- as.data.frame(read_excel("FMT_resubmission_for Dr Peterson.xlsx", sheet = exp_num + 1))
n_reps <- (ncol(new_data) - 1)/2
names(new_data) <- c("Day", paste("Pre", 1:n_reps, sep = ""), paste("Post", 1:n_reps, sep = ""))
long_data <- melt(new_data, id.vars = "Day")
names(long_data)[2] <- "id"
long_data$group <- "Post"
long_data$group[which(long_data$id %in% paste("Pre", 1:n_reps, sep = ""))] <- "Pre"
long_data$group <- factor(long_data$group, levels = c("Pre", "Post"))

# Sanity check
summary_data$`Exp ID`[exp_num]
summary_data$n1[exp_num] == n_reps

plot1 <- ggplot(long_data, aes(x = Day, color = group, y = value)) + 
  geom_line(aes(group = id)) + theme_minimal() + scale_color_manual(values = c("darkgray", "green4"))
plot1
ggplot(long_data, aes(x = Day, color = group, y = value)) + geom_point(alpha = 0.2) +
  stat_summary(fun = mean, geom = "point", size = 3) + # Plot mean as points
  stat_summary(fun = mean, geom = "line", aes(group = group)) + # Plot mean as a line
  theme_minimal() + scale_color_manual(values = c("darkgray", "green4"))

# Filter to post-treatment time points
tx_time <- summary_data$`Day of ICB initiation`[exp_num]
long_data <- filter(long_data, Day > tx_time)

# Fit the model
long_data$Day <- factor(long_data$Day)
FMT_fit <- lme(value ~ Day + group,  random = ~1|id, data = long_data)
summary(FMT_fit)

remove(new_data, long_data, FMT_fit)

# Pt38_FMT21_W2 ---------------------------------------------------------------------
# Read in the data
exp_num <- 3
new_data <- as.data.frame(read_excel("FMT_resubmission_for Dr Peterson.xlsx", sheet = exp_num + 1))
n_reps <- (ncol(new_data) - 1)/2

names(new_data) <- c("Day", paste("Pre", 1:n_reps, sep = ""), paste("Post", 1:n_reps, sep = ""))
long_data <- melt(new_data, id.vars = "Day")
names(long_data)[2] <- "id"
long_data$group <- "Post"
long_data$group[which(long_data$id %in% paste("Pre", 1:n_reps, sep = ""))] <- "Pre"
long_data$group <- factor(long_data$group, levels = c("Pre", "Post"))

# Sanity check
summary_data$`Exp ID`[exp_num]
summary_data$n1[exp_num] == n_reps
# Note that one sample is missing for this experiment

# Filter to remove missing sample
long_data <- filter(long_data, !is.na(value))

plot1 <- ggplot(long_data, aes(x = Day, color = group, y = value)) + 
  geom_line(aes(group = id)) + theme_minimal() + scale_color_manual(values = c("darkgray", "green4"))
plot1
ggplot(long_data, aes(x = Day, color = group, y = value)) + geom_point(alpha = 0.2) +
  stat_summary(fun = mean, geom = "point", size = 3) + # Plot mean as points
  stat_summary(fun = mean, geom = "line", aes(group = group)) + # Plot mean as a line
  theme_minimal() + scale_color_manual(values = c("darkgray", "green4"))

# Filter to post-treatment time points
tx_time <- summary_data$`Day of ICB initiation`[exp_num]
long_data <- filter(long_data, Day > tx_time)

# Fit the model
long_data$Day <- factor(long_data$Day)
FMT_fit <- lme(value ~ Day + group,  random = ~1|id, data = long_data)
summary(FMT_fit)

remove(new_data, long_data, FMT_fit)

# Pt38_FMT21_W4 ---------------------------------------------------------------------
# Read in the data
exp_num <- 4
new_data <- as.data.frame(read_excel("FMT_resubmission_for Dr Peterson.xlsx", sheet = exp_num + 1))
n_reps <- (ncol(new_data) - 1)/2

names(new_data) <- c("Day", paste("Pre", 1:n_reps, sep = ""), paste("Post", 1:n_reps, sep = ""))
long_data <- melt(new_data, id.vars = "Day")
names(long_data)[2] <- "id"
long_data$group <- "Post"
long_data$group[which(long_data$id %in% paste("Pre", 1:n_reps, sep = ""))] <- "Pre"
long_data$group <- factor(long_data$group, levels = c("Pre", "Post"))

# Sanity check
summary_data$`Exp ID`[exp_num]
summary_data$n1[exp_num] == n_reps
# Note that one sample is missing for this experiment

# Filter to remove missing sample
long_data <- filter(long_data, !is.na(value))

plot1 <- ggplot(long_data, aes(x = Day, color = group, y = value)) + 
  geom_line(aes(group = id)) + theme_minimal() + scale_color_manual(values = c("darkgray", "green4"))
plot1
ggplot(long_data, aes(x = Day, color = group, y = value)) + geom_point(alpha = 0.2) +
  stat_summary(fun = mean, geom = "point", size = 3) + # Plot mean as points
  stat_summary(fun = mean, geom = "line", aes(group = group)) + # Plot mean as a line
  theme_minimal() + scale_color_manual(values = c("darkgray", "green4"))

# Filter to post-treatment time points
tx_time <- summary_data$`Day of ICB initiation`[exp_num]
long_data <- filter(long_data, Day > tx_time)

# Fit the model
long_data$Day <- factor(long_data$Day)
FMT_fit <- lme(value ~ Day + group,  random = ~1|id, data = long_data)
summary(FMT_fit)

remove(new_data, long_data, FMT_fit)

# Pt38_FMT21_W6 ---------------------------------------------------------------------
# Read in the data
exp_num <- 5
new_data <- as.data.frame(read_excel("FMT_resubmission_for Dr Peterson.xlsx", sheet = exp_num + 1))
n_reps <- (ncol(new_data) - 1)/2

names(new_data) <- c("Day", paste("Pre", 1:n_reps, sep = ""), paste("Post", 1:n_reps, sep = ""))
long_data <- melt(new_data, id.vars = "Day")
names(long_data)[2] <- "id"
long_data$group <- "Post"
long_data$group[which(long_data$id %in% paste("Pre", 1:n_reps, sep = ""))] <- "Pre"
long_data$group <- factor(long_data$group, levels = c("Pre", "Post"))

# Sanity check
summary_data$`Exp ID`[exp_num]
summary_data$n1[exp_num] == n_reps

plot1 <- ggplot(long_data, aes(x = Day, color = group, y = value)) + 
  geom_line(aes(group = id)) + theme_minimal() + scale_color_manual(values = c("darkgray", "green4"))
plot1
ggplot(long_data, aes(x = Day, color = group, y = value)) + geom_point(alpha = 0.2) +
  stat_summary(fun = mean, geom = "point", size = 3) + # Plot mean as points
  stat_summary(fun = mean, geom = "line", aes(group = group)) + # Plot mean as a line
  theme_minimal() + scale_color_manual(values = c("darkgray", "green4"))

# Filter to post-treatment time points
tx_time <- summary_data$`Day of ICB initiation`[exp_num]
long_data <- filter(long_data, Day > tx_time)

# Fit the model
long_data$Day <- factor(long_data$Day)
FMT_fit <- lme(value ~ Day + group,  random = ~1|id, data = long_data)
summary(FMT_fit)

remove(new_data, long_data, FMT_fit)

# Pt45_FMT15 ---------------------------------------------------------------------
# Read in the data
exp_num <- 6
new_data <- as.data.frame(read_excel("FMT_resubmission_for Dr Peterson.xlsx", sheet = exp_num + 1))
n_reps <- (ncol(new_data) - 1)/2

names(new_data) <- c("Day", paste("Pre", 1:n_reps, sep = ""), paste("Post", 1:n_reps, sep = ""))
long_data <- melt(new_data, id.vars = "Day")
names(long_data)[2] <- "id"
long_data$group <- "Post"
long_data$group[which(long_data$id %in% paste("Pre", 1:n_reps, sep = ""))] <- "Pre"
long_data$group <- factor(long_data$group, levels = c("Pre", "Post"))

# Sanity check
summary_data$`Exp ID`[exp_num]
summary_data$n1[exp_num] == n_reps

plot1 <- ggplot(long_data, aes(x = Day, color = group, y = value)) + 
  geom_line(aes(group = id)) + theme_minimal() + scale_color_manual(values = c("darkgray", "green4"))
plot1
ggplot(long_data, aes(x = Day, color = group, y = value)) + geom_point(alpha = 0.2) +
  stat_summary(fun = mean, geom = "point", size = 3) + # Plot mean as points
  stat_summary(fun = mean, geom = "line", aes(group = group)) + # Plot mean as a line
  theme_minimal() + scale_color_manual(values = c("darkgray", "green4"))
# Warning is because Day 4 data is missing

# Filter to post-treatment time points
tx_time <- summary_data$`Day of ICB initiation`[exp_num]
long_data <- filter(long_data, Day > tx_time)

# Fit the model
long_data$Day <- factor(long_data$Day)
FMT_fit <- lme(value ~ Day + group,  random = ~1|id, data = long_data)
summary(FMT_fit)

remove(new_data, long_data, FMT_fit)

# Pt12_FMT19 ---------------------------------------------------------------------
# Read in the data
exp_num <- 7
new_data <- as.data.frame(read_excel("FMT_resubmission_for Dr Peterson.xlsx", sheet = exp_num + 1))
n_reps <- (ncol(new_data) - 1)/2

names(new_data) <- c("Day", paste("Pre", 1:n_reps, sep = ""), paste("Post", 1:n_reps, sep = ""))
long_data <- melt(new_data, id.vars = "Day")
names(long_data)[2] <- "id"
long_data$group <- "Post"
long_data$group[which(long_data$id %in% paste("Pre", 1:n_reps, sep = ""))] <- "Pre"
long_data$group <- factor(long_data$group, levels = c("Pre", "Post"))

# Sanity check
summary_data$`Exp ID`[exp_num]
summary_data$n1[exp_num] == n_reps

plot1 <- ggplot(long_data, aes(x = Day, color = group, y = value)) + 
  geom_line(aes(group = id)) + theme_minimal() + scale_color_manual(values = c("darkgray", "green4"))
plot1
ggplot(long_data, aes(x = Day, color = group, y = value)) + geom_point(alpha = 0.2) +
  stat_summary(fun = mean, geom = "point", size = 3) + # Plot mean as points
  stat_summary(fun = mean, geom = "line", aes(group = group)) + # Plot mean as a line
  theme_minimal() + scale_color_manual(values = c("darkgray", "green4"))

# Filter to post-treatment time points
tx_time <- summary_data$`Day of ICB initiation`[exp_num]
long_data <- filter(long_data, Day > tx_time)

# Fit the model
long_data$Day <- factor(long_data$Day)
FMT_fit <- lme(value ~ Day + group,  random = ~1|id, data = long_data)
summary(FMT_fit)

remove(new_data, long_data, FMT_fit)

# Pt36_FMT20 ---------------------------------------------------------------------
# Read in the data
exp_num <- 8
new_data <- as.data.frame(read_excel("FMT_resubmission_for Dr Peterson.xlsx", sheet = exp_num + 1))
n_reps_pre <- 7
n_reps_post <- 6

names(new_data) <- c("Day", paste("Pre", 1:n_reps_pre, sep = ""), paste("Post", 1:n_reps_post, sep = ""))
long_data <- melt(new_data, id.vars = "Day")
names(long_data)[2] <- "id"
long_data$group <- "Post"
long_data$group[which(long_data$id %in% paste("Pre", 1:n_reps_pre, sep = ""))] <- "Pre"
long_data$group <- factor(long_data$group, levels = c("Pre", "Post"))

# Sanity check
summary_data$`Exp ID`[exp_num]
summary_data$n1[exp_num] == n_reps_pre

plot1 <- ggplot(long_data, aes(x = Day, color = group, y = value)) + 
  geom_line(aes(group = id)) + theme_minimal() + scale_color_manual(values = c("darkgray", "green4"))
plot1
ggplot(long_data, aes(x = Day, color = group, y = value)) + geom_point(alpha = 0.2) +
  stat_summary(fun = mean, geom = "point", size = 3) + # Plot mean as points
  stat_summary(fun = mean, geom = "line", aes(group = group)) + # Plot mean as a line
  theme_minimal() + scale_color_manual(values = c("darkgray", "green4"))

# Filter to post-treatment time points
tx_time <- summary_data$`Day of ICB initiation`[exp_num]
long_data <- filter(long_data, Day > tx_time)

# Fit the model
long_data$Day <- factor(long_data$Day)
FMT_fit <- lme(value ~ Day + group,  random = ~1|id, data = long_data)
summary(FMT_fit)

remove(new_data, long_data, FMT_fit)

# Pt39_FMT8.2 ---------------------------------------------------------------------
# Read in the data
exp_num <- 9
new_data <- as.data.frame(read_excel("FMT_resubmission_for Dr Peterson.xlsx", sheet = exp_num + 1))
n_reps <- (ncol(new_data) - 1)/2

names(new_data) <- c("Day", paste("Pre", 1:n_reps, sep = ""), paste("Post", 1:n_reps, sep = ""))
long_data <- melt(new_data, id.vars = "Day")
names(long_data)[2] <- "id"
long_data$group <- "Post"
long_data$group[which(long_data$id %in% paste("Pre", 1:n_reps, sep = ""))] <- "Pre"
long_data$group <- factor(long_data$group, levels = c("Pre", "Post"))

# Sanity check
summary_data$`Exp ID`[exp_num]
summary_data$n1[exp_num] == n_reps

plot1 <- ggplot(long_data, aes(x = Day, color = group, y = value)) + 
  geom_line(aes(group = id)) + theme_minimal() + scale_color_manual(values = c("darkgray", "green4"))
plot1
ggplot(long_data, aes(x = Day, color = group, y = value)) + geom_point(alpha = 0.2) +
  stat_summary(fun = mean, geom = "point", size = 3) + # Plot mean as points
  stat_summary(fun = mean, geom = "line", aes(group = group)) + # Plot mean as a line
  theme_minimal() + scale_color_manual(values = c("darkgray", "green4"))

# Filter to post-treatment time points
tx_time <- summary_data$`Day of ICB initiation`[exp_num]
long_data <- filter(long_data, Day > tx_time)

# Fit the model
long_data$Day <- factor(long_data$Day)
FMT_fit <- lme(value ~ Day + group,  random = ~1|id, data = long_data)
summary(FMT_fit)

remove(new_data, long_data, FMT_fit)

# Pt39_combined ---------------------------------------------------------------------
# Read in the data
exp_num <- 10
new_data <- as.data.frame(read_excel("FMT_resubmission_for Dr Peterson.xlsx", sheet = exp_num + 1))
n_reps <- (ncol(new_data) - 1)/2

names(new_data) <- c("Day", paste("Pre", 1:n_reps, sep = ""), paste("Post", 1:n_reps, sep = ""))
long_data <- melt(new_data, id.vars = "Day")
names(long_data)[2] <- "id"
long_data$group <- "Post"
long_data$group[which(long_data$id %in% paste("Pre", 1:n_reps, sep = ""))] <- "Pre"
long_data$group <- factor(long_data$group, levels = c("Pre", "Post"))

# Sanity check
summary_data$`Exp ID`[exp_num]
summary_data$n1[exp_num] == n_reps

plot1 <- ggplot(long_data, aes(x = Day, color = group, y = value)) + 
  geom_line(aes(group = id)) + theme_minimal() + scale_color_manual(values = c("darkgray", "green4"))
plot1
ggplot(long_data, aes(x = Day, color = group, y = value)) + geom_point(alpha = 0.2) +
  stat_summary(fun = mean, geom = "point", size = 3) + # Plot mean as points
  stat_summary(fun = mean, geom = "line", aes(group = group)) + # Plot mean as a line
  theme_minimal() + scale_color_manual(values = c("darkgray", "green4"))

# Filter to post-treatment time points
tx_time <- summary_data$`Day of ICB initiation`[exp_num]
long_data <- filter(long_data, Day > tx_time)

# Fit the model
long_data$Day <- factor(long_data$Day)
FMT_fit <- lme(value ~ Day + group,  random = ~1|id, data = long_data)
summary(FMT_fit)

remove(new_data, long_data, FMT_fit)

# Pt28 ---------------------------------------------------------------------
# Read in the data
exp_num <- 11
new_data <- as.data.frame(read_excel("FMT_resubmission_for Dr Peterson.xlsx", sheet = exp_num + 1))
n_reps <- (ncol(new_data) - 1)/2

names(new_data) <- c("Day", paste("Pre", 1:n_reps, sep = ""), paste("Post", 1:n_reps, sep = ""))
long_data <- melt(new_data, id.vars = "Day")
names(long_data)[2] <- "id"
long_data$group <- "Post"
long_data$group[which(long_data$id %in% paste("Pre", 1:n_reps, sep = ""))] <- "Pre"
long_data$group <- factor(long_data$group, levels = c("Pre", "Post"))

# Sanity check
summary_data$`Exp ID`[exp_num]
summary_data$n1[exp_num] == n_reps

plot1 <- ggplot(long_data, aes(x = Day, color = group, y = value)) + 
  geom_line(aes(group = id)) + theme_minimal() + scale_color_manual(values = c("darkgray", "green4"))
plot1
ggplot(long_data, aes(x = Day, color = group, y = value)) + geom_point(alpha = 0.2) +
  stat_summary(fun = mean, geom = "point", size = 3) + # Plot mean as points
  stat_summary(fun = mean, geom = "line", aes(group = group)) + # Plot mean as a line
  theme_minimal() + scale_color_manual(values = c("darkgray", "green4"))

# Filter to post-treatment time points
tx_time <- summary_data$`Day of ICB initiation`[exp_num]
long_data <- filter(long_data, Day > tx_time)

# Fit the model
long_data$Day <- factor(long_data$Day)
FMT_fit <- lme(value ~ Day + group,  random = ~1|id, data = long_data)
summary(FMT_fit)

remove(new_data, long_data, FMT_fit)

# Pt33 ---------------------------------------------------------------------
# Read in the data
exp_num <- 12
new_data <- as.data.frame(read_excel("FMT_resubmission_for Dr Peterson.xlsx", sheet = exp_num + 1))
n_reps <- (ncol(new_data) - 1)/2

names(new_data) <- c("Day", paste("Pre", 1:n_reps, sep = ""), paste("Post", 1:n_reps, sep = ""))
long_data <- melt(new_data, id.vars = "Day")
names(long_data)[2] <- "id"
long_data$group <- "Post"
long_data$group[which(long_data$id %in% paste("Pre", 1:n_reps, sep = ""))] <- "Pre"
long_data$group <- factor(long_data$group, levels = c("Pre", "Post"))

# Sanity check
summary_data$`Exp ID`[exp_num]
summary_data$n1[exp_num] == n_reps

plot1 <- ggplot(long_data, aes(x = Day, color = group, y = value)) + 
  geom_line(aes(group = id)) + theme_minimal() + scale_color_manual(values = c("darkgray", "green4"))
plot1
ggplot(long_data, aes(x = Day, color = group, y = value)) + geom_point(alpha = 0.2) +
  stat_summary(fun = mean, geom = "point", size = 3) + # Plot mean as points
  stat_summary(fun = mean, geom = "line", aes(group = group)) + # Plot mean as a line
  theme_minimal() + scale_color_manual(values = c("darkgray", "green4"))

# Filter to post-treatment time points
tx_time <- summary_data$`Day of ICB initiation`[exp_num]
long_data <- filter(long_data, Day > tx_time)

# Fit the model
long_data$Day <- factor(long_data$Day)
FMT_fit <- lme(value ~ Day + group,  random = ~1|id, data = long_data)
summary(FMT_fit)

remove(new_data, long_data, FMT_fit)

# Benchmark ---------------------------------------------------------------------
# Read in the data
exp_num <- 13
new_data <- as.data.frame(read_excel("FMT_resubmission_for Dr Peterson.xlsx", sheet = exp_num + 1, n_max = 7)) # Avoid some trailing text
n_reps <- (ncol(new_data) - 1)/2

names(new_data) <- c("Day", paste("Pre", 1:n_reps, sep = ""), paste("Post", 1:n_reps, sep = ""))
long_data <- melt(new_data, id.vars = "Day")
names(long_data)[2] <- "id"
long_data$group <- "Post"
long_data$group[which(long_data$id %in% paste("Pre", 1:n_reps, sep = ""))] <- "Pre"
long_data$group <- factor(long_data$group, levels = c("Pre", "Post"))

# Sanity check
summary_data$`Exp ID`[exp_num]
summary_data$n1[exp_num] == n_reps
# Missing samples

long_data <- filter(long_data, !is.na(value))

plot1 <- ggplot(long_data, aes(x = Day, color = group, y = value)) + 
  geom_line(aes(group = id)) + theme_minimal() + scale_color_manual(values = c("darkgray", "green4"))
plot1
ggplot(long_data, aes(x = Day, color = group, y = value)) + geom_point(alpha = 0.2) +
  stat_summary(fun = mean, geom = "point", size = 3) + # Plot mean as points
  stat_summary(fun = mean, geom = "line", aes(group = group)) + # Plot mean as a line
  theme_minimal() + scale_color_manual(values = c("darkgray", "green4"))

# Filter to post-treatment time points
tx_time <- summary_data$`Day of ICB initiation`[exp_num]
long_data <- filter(long_data, Day > tx_time)

# Fit the model
long_data$Day <- factor(long_data$Day)
FMT_fit <- lme(value ~ Day + group,  random = ~1|id, data = long_data)
summary(FMT_fit)

remove(new_data, long_data, FMT_fit)
