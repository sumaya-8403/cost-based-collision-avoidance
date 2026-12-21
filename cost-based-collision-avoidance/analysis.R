# Cost-based alarm thresholds for satellite collision avoidance
# Analysis code for: Shahul Hameed, S. H. "Choosing When to Manoeuvre: Cost-Based Alarm
# Thresholds for Satellite Collision Avoidance on ESA Conjunction Data."
#
# Inputs (in the working directory):
#   train_data.csv  ESA Collision Avoidance Challenge training file (Uriot et al., 2021, CC BY 4.0)
#                   https://doi.org/10.5281/zenodo.4463683  (also provided as a release asset of this repository)
#   SW-All.txt      CelesTrak daily space-weather record (included; downloaded if missing)
#
# The code below is the code that produced every number in the paper, extracted
# chunk by chunk from the knitted record in results/knitted_output.html.

# Unzip the dataset if only the archive is present
if (!file.exists("train_data.csv") && file.exists("train_data.zip")) unzip("train_data.zip")
if (!file.exists("train_data.csv")) stop("train_data.csv not found: see README.md, section 'Data'.")

# Formatting helpers used only to write numbers into text
f2 <- function(x) formatC(x, format = "f", digits = 2)
f3 <- function(x) formatC(x, format = "f", digits = 3)

library(tidyverse)
library(rpart)
library(GGally)


# ======================================================================
# 1. Read the data
# ======================================================================

cdm <- read_csv("train_data.csv", show_col_types = FALSE)

# Dimensions of the data
dim(cdm)

# First few rows of a selected set of columns
cdm %>%
  select(event_id, time_to_tca, risk, miss_distance, c_object_type) %>%
  head()

cdm %>%
  summarise(messages = n(),
            events = n_distinct(event_id),
            missions = n_distinct(mission_id))

# How many messages are received per event? summary() gives all six statistics in one call
messages_per_event <- cdm %>% count(event_id, name = "n_messages")
summary(messages_per_event$n_messages)

# Choose an event where the risk actually moves, rather than a fixed index
example_id <- cdm %>%
  # time_to_tca is "days until closest approach", so a big number means early
  arrange(event_id, desc(time_to_tca)) %>%
  group_by(event_id) %>%
  summarise(n_messages = n(),
            # risk_range: the highest risk minus the lowest; a big number means the risk moved a lot
            risk_range = max(risk) - min(risk),
            # risk_final: the risk in the last message
            risk_final = last(risk),
            .groups = "drop") %>%
  filter(n_messages >= 15, risk_final > -6) %>%
  arrange(desc(risk_range)) %>%
  slice(1) %>%
  pull(event_id)

example_event <- cdm %>%
  filter(event_id == example_id) %>%
  arrange(desc(time_to_tca))

example_event %>%
  ggplot(aes(x = -time_to_tca, y = risk)) +
  geom_line(colour = "steelblue") +
  geom_point(colour = "steelblue") +
  geom_vline(xintercept = -2, linetype = "dashed") +
  labs(title = paste("Risk evolution for close approach", example_id),
       subtitle = "Dashed line = 2 days before closest approach, when the decision must be made",
       x = "Days relative to closest approach",
       y = "Collision risk (log10)")


# ======================================================================
# 2. Missing and invalid values
# ======================================================================

# Percentage of missing values in each column
missing_summary <- cdm %>%
  summarise(across(everything(), ~ mean(is.na(.)) * 100)) %>%
  gather(key = "variable", value = "pct_missing") %>%
  arrange(desc(pct_missing))

missing_summary %>%
  filter(pct_missing > 0) %>%
  slice(1:20) %>%
  ggplot(aes(x = fct_reorder(variable, pct_missing), y = pct_missing)) +
  geom_bar(stat = "identity", fill = "steelblue", alpha = 0.7) +
  coord_flip() +
  labs(title = "The 20 variables with the most missing values",
       x = NULL, y = "Percentage of messages missing") +
  theme(axis.text.y = element_text(size = 9))

used <- c("risk", "miss_distance", "relative_speed", "mahalanobis_distance",
          "c_sigma_r", "c_sigma_t", "c_sigma_n", "t_sigma_r", "t_sigma_t", "t_sigma_n",
          "time_to_tca", "F10", "F3M", "SSN", "AP")

cdm %>%
  select(all_of(used)) %>%
  gather(key = "variable", value = "value") %>%
  group_by(variable) %>%
  summarise(missing  = sum(is.na(value)),
            zero     = sum(value == 0, na.rm = TRUE),
            negative = sum(value < 0, na.rm = TRUE),
            min      = min(value, na.rm = TRUE),
            max      = max(value, na.rm = TRUE),
            .groups  = "drop")

ceiling_m  <- 63781370   # ten Earth radii, in metres
at_ceiling <- function(x) !is.na(x) & abs(x - ceiling_m) < 1000

cdm <- cdm %>%
  mutate(other_placeholder = at_ceiling(c_sigma_r) & at_ceiling(c_sigma_t) & at_ceiling(c_sigma_n),
         own_placeholder   = at_ceiling(t_sigma_r) & at_ceiling(t_sigma_t) & at_ceiling(t_sigma_n),
         placeholder       = other_placeholder | own_placeholder)

cdm %>%
  group_by(placeholder) %>%
  summarise(messages           = n(),
            other_object       = sum(other_placeholder),
            own_satellite      = sum(own_placeholder),
            median_risk        = median(risk),
            high_risk_messages = sum(risk > -6),
            .groups = "drop")


# ======================================================================
# 3. What is the satellite avoiding?
# ======================================================================

final <- cdm %>%
  arrange(time_to_tca) %>%
  group_by(event_id) %>%
  slice(1) %>%
  ungroup()

# The object-type labels exactly as recorded
final %>% count(c_object_type, name = "events")

cdm   <- cdm   %>% mutate(c_object_type = ifelse(c_object_type == "TBA", "UNKNOWN", c_object_type))
final <- final %>% mutate(c_object_type = ifelse(c_object_type == "TBA", "UNKNOWN", c_object_type))

final %>%
  group_by(c_object_type) %>%
  summarise(events = n(), .groups = "drop") %>%
  mutate(pct = round(100 * events / sum(events), 1)) %>%
  arrange(desc(events))

unknown_summary <- final %>%
  summarise(unknown_type_pct = round(100 * mean(c_object_type == "UNKNOWN"), 1),
            no_size_pct      = round(100 * mean(is.na(c_rcs_estimate)), 1),
            both_pct         = round(100 * mean(c_object_type == "UNKNOWN" &
                                                is.na(c_rcs_estimate)), 1))
unknown_summary


# ======================================================================
# 4. Distribution of risk
# ======================================================================

final_valid <- final %>% filter(!placeholder)

final_valid %>%
  summarise(events       = n(),
            at_floor     = sum(risk <= -30),
            at_floor_pct = round(100 * mean(risk <= -30), 1))

# How much of the spike near -14 in the raw data comes from placeholder messages?
in_spike          <- final$risk > -14.5 & final$risk < -13.5
spike_all         <- sum(in_spike)
spike_placeholder <- sum(in_spike & final$placeholder)

final_valid %>%
  filter(risk > -30) %>%
  ggplot(aes(x = risk)) +
  geom_histogram(bins = 50, fill = "steelblue", alpha = 0.8) +
  geom_vline(xintercept = -6, linetype = "dashed", colour = "darkred") +
  labs(title = "Final collision risk, excluding the floor and placeholder outcomes",
       subtitle = "Dashed line = -6, the threshold used to define a high-risk event",
       x = "Collision risk (log10)", y = "Number of events")

# How rare is a high-risk event?
tibble(threshold = c(-6, -5, -4)) %>%
  rowwise() %>%
  mutate(events = sum(final_valid$risk > threshold),
         pct    = round(100 * mean(final_valid$risk > threshold), 3),
         one_in = round(nrow(final_valid) / events)) %>%
  ungroup()


# ======================================================================
# 5. A second source of data: Space weather and uncertainty
# ======================================================================

cdm %>%
  filter(!placeholder, !is.na(F10), !is.na(c_sigma_t), time_to_tca > 2) %>%
  mutate(f10_group = cut(F10, breaks = quantile(F10, probs = seq(0, 1, 0.25)),
                         include.lowest = TRUE)) %>%
  group_by(f10_group) %>%
  summarise(median_uncertainty_m = round(median(c_sigma_t), 1),
            messages = n(), .groups = "drop")

# Uncertainty falls as the encounter approaches
cdm %>%
  filter(!placeholder, time_to_tca > 0) %>%
  mutate(days_group = cut(time_to_tca, breaks = c(0, 1, 2, 3, 4, 5, 7))) %>%
  group_by(days_group) %>%
  summarise(own_satellite_m   = round(median(t_sigma_r, na.rm = TRUE), 1),
            other_object_m    = round(median(c_sigma_r, na.rm = TRUE), 1),
            .groups = "drop")

# External source: CelesTrak's daily space-weather record (Kelso, n.d.)
sw_file <- "SW-All.txt"
if (!file.exists(sw_file)) {
  download.file("https://celestrak.org/SpaceData/SW-All.txt", sw_file)
}

sw_lines <- read_lines(sw_file)
observed <- sw_lines[str_detect(sw_lines, "^20(1[3-9]|2[01]) ")]   # observed days, 2013-2021
sw_cols  <- c("year", "month", "day", "bsrn", "nd", paste0("kp", 1:8), "kp_sum",
              paste0("ap", 1:8), "ap_avg", "cp", "c9", "isn", "f107_adj", "q",
              "ctr81_adj", "lst81_adj", "f107_obs", "ctr81_obs", "lst81_obs")

space_weather <- read_table(I(observed), col_names = sw_cols, show_col_types = FALSE) %>%
  transmute(date    = make_date(year, month, day),
            F10_pub = floor(f107_obs + 0.5),     # observed solar flux, rounded as in the CDMs
            F3M_pub = floor(lst81_obs + 0.5),    # its 81-day average
            SSN_pub = isn,                       # sunspot number
            AP_pub  = ap_avg)                    # daily geomagnetic index

nrow(space_weather)

range(space_weather$date)

# 1. Match each message to the published days whose four readings agree with it
matches <- cdm %>%
  filter(!is.na(F10)) %>%
  select(event_id, time_to_tca, F10, F3M, SSN, AP) %>%
  mutate(message = row_number()) %>%
  inner_join(space_weather, by = c("F10" = "F10_pub"), relationship = "many-to-many") %>%
  filter(abs(F3M - F3M_pub) <= 1, abs(SSN - SSN_pub) <= 3, abs(AP - AP_pub) <= 2) %>%
  mutate(closest_approach = date + floor(time_to_tca + 0.5))   # the date this match implies

# 2. Count how many of an event's messages support each date, allowing one day either side
votes <- bind_rows(lapply(-1:1, function(k) {
    matches %>% transmute(event_id, message, day = closest_approach + k)
  })) %>%
  distinct() %>%
  count(event_id, day, name = "agreeing")

# 3. Each event takes the date supported by the most messages
event_dates <- votes %>%
  group_by(event_id) %>%
  slice_max(agreeing, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  left_join(cdm %>% filter(!is.na(F10)) %>% count(event_id, name = "messages"),
            by = "event_id")

nrow(event_dates)

# Check 1: how many recovered dates fall inside the documented period?
event_dates %>%
  summarise(events_dated         = n(),
            inside_2015_2019_pct = round(100 * mean(between(year(day), 2015, 2019)), 1))

# Check 2: share of messages that agree at the recovered date, and at a shifted one
agreement <- function(shift) {
  event_dates %>%
    mutate(shifted = day + shift) %>%
    left_join(votes, by = c("event_id", "shifted" = "day"), suffix = c("", "_shifted")) %>%
    summarise(pct = round(100 * sum(replace_na(agreeing_shifted, 0)) / sum(messages), 1)) %>%
    pull(pct)
}

agreement_check <- tibble(timeline = c("Recovered date", "Moved 30 days later",
                                       "Moved one year later", "Moved one year earlier"),
                          messages_agreeing_pct = c(agreement(0), agreement(30),
                                                    agreement(365), agreement(-365)))
agreement_check

event_dates %>%
  ggplot(aes(x = day)) +
  annotate("rect", xmin = as.Date("2015-01-01"), xmax = as.Date("2020-01-01"),
           ymin = -Inf, ymax = Inf, fill = "grey60", alpha = 0.25) +
  geom_histogram(binwidth = 91, fill = "steelblue", alpha = 0.8) +
  geom_vline(xintercept = as.Date("2018-01-01"), linetype = "dashed", colour = "darkred") +
  labs(title = "When the events happened, recovered from the CelesTrak record",
       subtitle = "Shaded: 2015-2019, the period ESA documents. Dashed: the split in Section 12",
       x = "Recovered date of closest approach", y = "Events per quarter")


# ======================================================================
# 6. Correlation analysis
# ======================================================================

# Correlation between the final risk and candidate predictors (real outcomes only)
predictors <- final_valid %>%
  select(risk, miss_distance, relative_speed, mahalanobis_distance,
         c_sigma_t, t_sigma_r, F10) %>%
  drop_na()

cor_table <- tibble(variable = names(predictors)[-1],
                    pearson  = round(cor(predictors)[-1, "risk"], 3),
                    spearman = round(cor(predictors, method = "spearman")[-1, "risk"], 3))
cor_table

# Is the type of the approaching object associated with a high-risk outcome?
final_valid <- final_valid %>%
  mutate(high_risk = ifelse(risk > -6, "yes", "no"))

contingency_table <- table(final_valid$c_object_type, final_valid$high_risk)
contingency_table

# Expected counts if object type and outcome were unrelated
chi_test <- chisq.test(contingency_table)
round(chi_test$expected, 1)

set.seed(5145)
chisq.test(contingency_table, simulate.p.value = TRUE, B = 10000)

set.seed(5145)
final_valid %>%
  filter(risk > -30) %>%
  transmute(risk,
            log_miss_distance = log10(miss_distance),
            log_mahalanobis   = log10(mahalanobis_distance),
            log_c_sigma_t     = log10(c_sigma_t)) %>%
  drop_na() %>%
  sample_n(2000) %>%
  ggpairs(upper = list(continuous = wrap("cor", method = "spearman")),
          title = "Risk against candidate predictors (real outcomes above the floor, log scales)")

# The same correlations above the floor, with and without the placeholder outcomes
above_floor <- final %>% filter(risk > -30)

spearman_pairs <- function(data) {
  data %>%
    summarise(risk_vs_mahalanobis = cor(risk, mahalanobis_distance, method = "spearman"),
              risk_vs_c_sigma_t   = cor(risk, c_sigma_t, method = "spearman",
                                        use = "complete.obs"))
}

cleaning_effect <- bind_rows("Placeholders included" = spearman_pairs(above_floor),
                             "Placeholders removed"  = spearman_pairs(above_floor %>%
                                                                        filter(!placeholder)),
                             .id = "data")
cleaning_effect %>% mutate(across(where(is.numeric), ~ round(., 3)))

# What separates events at the floor from the rest?
floor_comparison <- final_valid %>%
  mutate(at_floor = risk <= -30) %>%
  group_by(at_floor) %>%
  summarise(events             = n(),
            median_miss_m      = median(miss_distance, na.rm = TRUE),
            median_c_sigma_t_m = median(c_sigma_t, na.rm = TRUE),
            median_mahalanobis = median(mahalanobis_distance, na.rm = TRUE),
            .groups = "drop")
floor_comparison

factors <- final_valid %>%
  transmute(high_risk               = as.integer(risk > -6),
            log10_miss_distance     = log10(miss_distance),
            log10_other_uncertainty = log10(c_sigma_t),
            log10_own_uncertainty   = log10(t_sigma_r),
            speed_km_s              = relative_speed / 1000,
            F10_per_10              = F10 / 10,
            AP_per_10               = AP / 10,
            object_type             = relevel(factor(c_object_type), ref = "DEBRIS")) %>%
  drop_na()

# All factors together
model_together <- glm(high_risk ~ ., data = factors, family = binomial)

# Each factor on its own, for comparison
alone <- bind_rows(lapply(setdiff(names(factors), "high_risk"), function(p) {
  fit <- glm(reformulate(p, "high_risk"), data = factors, family = binomial)
  tibble(term = names(coef(fit))[-1], alone = unname(exp(coef(fit))[-1]))
}))

interval <- confint.default(model_together)   # 95% intervals
p_values <- coef(summary(model_together))[-1, 4]
effects <- tibble(term     = names(coef(model_together))[-1],
                  together = unname(exp(coef(model_together))[-1]),
                  lower    = unname(exp(interval[-1, 1])),
                  upper    = unname(exp(interval[-1, 2])),
                  p_value  = unname(p_values)) %>%
  left_join(alone, by = "term") %>%
  mutate(factor = recode(term,
                         log10_miss_distance      = "Miss distance (x10)",
                         log10_other_uncertainty  = "Approaching object's uncertainty (x10)",
                         log10_own_uncertainty    = "Own satellite's uncertainty (x10)",
                         speed_km_s               = "Relative speed (+1 km/s)",
                         F10_per_10               = "Solar flux F10 (+10)",
                         AP_per_10                = "Geomagnetic index AP (+10)",
                         object_typePAYLOAD       = "Payload rather than debris",
                         `object_typeROCKET BODY` = "Rocket body rather than debris",
                         object_typeUNKNOWN       = "Unknown type rather than debris"))

effects %>%
  transmute(factor, alone = round(alone, 2), together = round(together, 2),
            lower = round(lower, 2), upper = round(upper, 2), p_value = signif(p_value, 2))

effect_of <- function(t, col = "together") f2(effects[[col]][effects$term == t])

effects %>%
  ggplot(aes(y = fct_rev(fct_inorder(factor)))) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  geom_errorbar(aes(xmin = lower, xmax = upper), width = 0.25,
                colour = "steelblue", orientation = "y") +
  geom_point(aes(x = alone, colour = "Alone"), shape = 1, size = 2.5) +
  geom_point(aes(x = together, colour = "Together"), shape = 16, size = 2.5) +
  scale_colour_manual(values = c(Alone = "grey30", Together = "steelblue")) +
  guides(colour = guide_legend(override.aes = list(shape = c(1, 16)))) +
  scale_x_log10() +
  labs(title = "Which factors still matter once the others are held fixed?",
       subtitle = "Bars: 95% interval with all factors together",
       x = "Odds ratio (log scale; 1 = no effect)", y = NULL, colour = NULL) +
  theme(legend.position = "bottom")


# ======================================================================
# 7. Preparing the data for modelling
# ======================================================================

timing <- cdm %>%
  group_by(event_id) %>%
  summarise(first_message = max(time_to_tca),
            last_message  = min(time_to_tca), .groups = "drop") %>%
  left_join(final %>% select(event_id, invalid_outcome = placeholder), by = "event_id")

eligibility_counts <- timing %>%
  summarise(all_events               = n(),
            nothing_before_deadline  = sum(first_message < 2),
            nothing_after_deadline   = sum(first_message >= 2 & last_message >= 2),
            last_message_1_to_2_days = sum(first_message >= 2 & last_message >= 1 &
                                             last_message < 2),
            placeholder_outcome      = sum(first_message >= 2 & last_message < 1 &
                                             invalid_outcome),
            eligible                 = sum(first_message >= 2 & last_message < 1 &
                                             !invalid_outcome))

eligibility_counts %>% gather(key = "group", value = "events")

eligible_ids <- timing %>%
  filter(first_message >= 2, last_message < 1, !invalid_outcome) %>%
  pull(event_id)

build_features <- function(ids) {
  cdm %>%
    filter(event_id %in% ids, time_to_tca >= 2) %>%    # only what is known at the deadline
    arrange(event_id, desc(time_to_tca)) %>%
    group_by(event_id) %>%
    summarise(n_messages    = n(),
              risk_last     = last(risk),               # the simple benchmark forecast
              risk_max      = max(risk),
              risk_mean     = mean(risk),
              risk_sd       = ifelse(n() > 1, sd(risk), 0),
              miss_distance = last(miss_distance),
              rel_speed     = last(relative_speed),
              mahalanobis   = last(mahalanobis_distance),
              c_sigma_t     = last(c_sigma_t),
              t_sigma_r     = last(t_sigma_r),
              obj_type      = last(c_object_type),
              F10           = last(F10),
              AP            = last(AP),
              .groups = "drop") %>%
    left_join(final %>% select(event_id, risk_final = risk), by = "event_id") %>%
    mutate(high_risk = factor(ifelse(risk_final > -6, "yes", "no"),
                              levels = c("no", "yes")),
           obj_type  = as.factor(obj_type))
}

events <- build_features(eligible_ids)
nrow(events)

table(events$high_risk)

all_usable <- build_features(timing %>%
                               filter(first_message >= 2, !invalid_outcome) %>%
                               pull(event_id))

benchmark_recall <- function(data) {
  data %>%
    filter(high_risk == "yes") %>%
    summarise(recall = mean(risk_last > -6)) %>%
    pull(recall)
}

recall_raw      <- benchmark_recall(all_usable)
recall_eligible <- benchmark_recall(events)

tibble(population       = c("All usable", "Eligible"),
       n_events         = c(nrow(all_usable), nrow(events)),
       high_risk_events = c(sum(all_usable$high_risk == "yes"), sum(events$high_risk == "yes")),
       benchmark_recall = round(c(recall_raw, recall_eligible), 3))

cdm %>%
  group_by(event_id) %>%
  summarise(F10 = median(F10, na.rm = TRUE), .groups = "drop") %>%
  summarise(spearman_event_id_vs_F10 = round(cor(event_id, F10, method = "spearman",
                                                 use = "complete.obs"), 3))

split_events <- function(data, prop = 0.7) {
  yes_ids <- data$event_id[data$high_risk == "yes"]
  no_ids  <- data$event_id[data$high_risk == "no"]
  train_ids <- c(sample(yes_ids, round(length(yes_ids) * prop)),
                 sample(no_ids,  round(length(no_ids)  * prop)))
  list(train = data %>% filter(event_id %in% train_ids),
       test  = data %>% filter(!event_id %in% train_ids))
}

set.seed(5145)
split_1   <- split_events(events)
train_set <- split_1$train
test_set  <- split_1$test

table(train_set$high_risk)

table(test_set$high_risk)

model_formula <- high_risk ~ n_messages + risk_last + risk_max + risk_mean + risk_sd +
                 miss_distance + rel_speed + mahalanobis + c_sigma_t + t_sigma_r +
                 obj_type + F10 + AP


# ======================================================================
# 8. A classification tree
# ======================================================================

fit_gini <- rpart(model_formula, data = train_set, method = "class",
                  parms = list(split = "gini"))

pred_gini <- predict(fit_gini, test_set, type = "class")
table(Actual = test_set$high_risk, Predicted = pred_gini)


# ======================================================================
# 9. Making the tree cost-sensitive
# ======================================================================

# Rows = actual, columns = predicted. Calling a "yes" a "no" costs R; a false alarm costs 1.
loss_matrix <- function(R) matrix(c(0, 1, R, 0), nrow = 2, byrow = TRUE)
loss_matrix(100)

expected_cost <- function(actual, predicted, R) {
  tb <- table(factor(actual, levels = c("no", "yes")),
              factor(predicted, levels = c("no", "yes")))
  (tb["no", "yes"] + R * tb["yes", "no"]) / length(actual)
}

high_risk_p <- 10^(events$risk_final[events$high_risk == "yes"])

implied_R <- tibble(operator  = c("SpaceX", "ESA (cautious)", "ESA / industry"),
                    threshold = c(3e-7, 1e-5, 1e-4)) %>%
  mutate(burns_per_collision = format(round(1 / threshold), big.mark = ",",
                                      scientific = FALSE, trim = TRUE),
         R_median = round(median(high_risk_p) / threshold, 1),
         R_mean   = round(mean(high_risk_p) / threshold, 1))
implied_R

fit_cost_tree <- function(train, R, cps = c(0.01, 0.005, 0.002, 0.001)) {
  inner <- split_events(train)
  validation_cost <- sapply(cps, function(cp) {
    tree <- rpart(model_formula, data = inner$train, method = "class",
                  parms = list(split = "gini", loss = loss_matrix(R)),
                  control = rpart.control(cp = cp))
    expected_cost(inner$test$high_risk, predict(tree, inner$test, type = "class"), R)
  })
  rpart(model_formula, data = train, method = "class",
        parms = list(split = "gini", loss = loss_matrix(R)),
        control = rpart.control(cp = cps[which.min(validation_cost)]))
}

cost_ratios <- c(10, 100, 1000)

set.seed(5145)
cost_trees <- tibble(R = cost_ratios) %>%
  rowwise() %>%
  mutate(tree         = list(fit_cost_tree(train_set, R)),
         chosen_cp    = tree$control$cp,
         predictions  = list(predict(tree, test_set, type = "class")),
         false_alarms = sum(predictions == "yes" & test_set$high_risk == "no"),
         missed       = sum(predictions == "no"  & test_set$high_risk == "yes")) %>%
  ungroup()

cost_trees %>% select(R, chosen_cp, false_alarms, missed)

# The plain tree from Section 8, for comparison
tibble(false_alarms = sum(pred_gini == "yes" & test_set$high_risk == "no"),
       missed       = sum(pred_gini == "no"  & test_set$high_risk == "yes"))

tree_100 <- cost_trees$tree[[which(cost_trees$R == 100)]]

tibble(variable   = names(tree_100$variable.importance),
       importance = tree_100$variable.importance) %>%
  slice(1:8) %>%
  ggplot(aes(x = fct_reorder(variable, importance), y = importance)) +
  geom_bar(stat = "identity", fill = "steelblue", alpha = 0.7) +
  coord_flip() +
  labs(title = "What the cost-sensitive tree relies on (R = 100)",
       x = NULL, y = "Variable importance (rpart)")


# ======================================================================
# 10. Tuning the decision threshold
# ======================================================================

thresholds <- seq(-30, -2, by = 0.1)

threshold_costs <- function(data, R) {
  tibble(threshold = thresholds) %>%
    rowwise() %>%
    mutate(cost = expected_cost(data$high_risk,
                                ifelse(data$risk_last > threshold, "yes", "no"), R)) %>%
    ungroup()
}

tune_threshold <- function(data, R) {
  costs <- threshold_costs(data, R)
  costs$threshold[which.min(costs$cost)]
}

threshold_sweep <- bind_rows(lapply(cost_ratios, function(R) {
  threshold_costs(train_set, R) %>% mutate(R = R)
}))

best_thresholds <- threshold_sweep %>%
  group_by(R) %>%
  slice_min(cost, n = 1, with_ties = FALSE) %>%
  ungroup()
best_thresholds

best_at <- function(r) best_thresholds$threshold[best_thresholds$R == r]

threshold_sweep %>%
  filter(threshold >= -20) %>%
  ggplot(aes(x = threshold, y = cost)) +
  geom_line(colour = "steelblue") +
  geom_vline(xintercept = -6, linetype = "dashed", colour = "darkred") +
  geom_point(data = best_thresholds, colour = "black", size = 2) +
  facet_wrap(~ R, scales = "free_y", labeller = label_both) +
  labs(title = "Expected cost of acting at each threshold (training events)",
       subtitle = "Dashed line = the conventional -6; dot = the cheapest threshold",
       x = "Act when the last risk before the deadline exceeds (log10)",
       y = "Expected cost per event")

comparison <- cost_trees %>%
  rowwise() %>%
  mutate(threshold      = tune_threshold(train_set, R),
         cost_tree      = expected_cost(test_set$high_risk, predictions, R),
         cost_plain     = expected_cost(test_set$high_risk, pred_gini, R),
         cost_benchmark = expected_cost(test_set$high_risk,
                                        ifelse(test_set$risk_last > -6, "yes", "no"), R),
         cost_tuned     = expected_cost(test_set$high_risk,
                                        ifelse(test_set$risk_last > threshold, "yes", "no"), R)) %>%
  ungroup() %>%
  select(R, threshold, cost_tree, cost_plain, cost_benchmark, cost_tuned)

comparison %>% mutate(across(starts_with("cost"), ~ round(., 3)))

cost_at <- function(rule, r) f3(comparison[[rule]][comparison$R == r])

comparison %>%
  select(R, cost_tree, cost_plain, cost_benchmark, cost_tuned) %>%
  gather(key = "rule", value = "cost", -R) %>%
  mutate(rule = recode(rule,
                       cost_tree      = "Cost-sensitive tree",
                       cost_plain     = "Plain tree",
                       cost_benchmark = "Benchmark at -6",
                       cost_tuned     = "Tuned threshold")) %>%
  ggplot(aes(x = rule, y = cost, fill = rule)) +
  geom_bar(stat = "identity", alpha = 0.8) +
  facet_wrap(~ R, scales = "free_y", labeller = label_both) +
  labs(title = "Expected cost per event on the test set",
       subtitle = "Lower is better; each panel has its own scale",
       x = NULL, y = "Expected cost per event", fill = NULL) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        legend.position = "bottom")

classification_metrics <- function(actual, predicted) {
  tb <- table(factor(actual, levels = c("no", "yes")),
              factor(predicted, levels = c("no", "yes")))
  tp <- tb["yes", "yes"]; fp <- tb["no", "yes"]; fn <- tb["yes", "no"]
  precision <- if (tp + fp == 0) NA else tp / (tp + fp)
  recall    <- tp / (tp + fn)
  f2        <- if (tp == 0) 0 else 5 * precision * recall / (4 * precision + recall)
  tibble(false_alarms = fp, missed = fn, precision = round(precision, 3),
         recall = round(recall, 3), F2 = round(f2, 3))
}

threshold_100 <- comparison$threshold[comparison$R == 100]
rules_100 <- list(
  "Cost-sensitive tree" = predict(tree_100, test_set, type = "class"),
  "Plain tree"          = pred_gini,
  "Benchmark at -6"     = ifelse(test_set$risk_last > -6, "yes", "no"),
  "Tuned threshold"     = ifelse(test_set$risk_last > threshold_100, "yes", "no"))

metrics_100 <- bind_rows(lapply(names(rules_100), function(rule) {
  classification_metrics(test_set$high_risk, rules_100[[rule]]) %>%
    mutate(rule = rule,
           expected_cost = round(expected_cost(test_set$high_risk, rules_100[[rule]], 100), 3))
})) %>%
  select(rule, everything())
metrics_100

metric_of <- function(rule, col) metrics_100[[col]][metrics_100$rule == rule]


# ======================================================================
# 11. How certain are these results?
# ======================================================================

set.seed(123)
n_samples <- 20
R_fixed   <- 100

resample_results <- tibble(sample = integer(), rule = character(), cost = numeric())

for (i in 1:n_samples) {
  s  <- split_events(events)
  tr <- s$train
  te <- s$test

  cost_tree <- fit_cost_tree(tr, R_fixed)
  plain     <- rpart(model_formula, data = tr, method = "class")
  t_star    <- tune_threshold(tr, R_fixed)

  resample_results <- bind_rows(resample_results, tibble(
    sample = i,
    rule   = c("Cost-sensitive tree", "Plain tree", "Benchmark at -6", "Tuned threshold"),
    cost   = c(expected_cost(te$high_risk, predict(cost_tree, te, type = "class"), R_fixed),
               expected_cost(te$high_risk, predict(plain, te, type = "class"), R_fixed),
               expected_cost(te$high_risk, ifelse(te$risk_last > -6, "yes", "no"), R_fixed),
               expected_cost(te$high_risk, ifelse(te$risk_last > t_star, "yes", "no"), R_fixed))))
}

# One column per rule, so a single summary() call describes all four
resample_wide <- resample_results %>%
  spread(key = rule, value = cost) %>%
  select(-sample)

summary(resample_wide)

mean_cost_of <- function(rule_name) mean(resample_wide[[rule_name]])
sd_cost_of   <- function(rule_name) sd(resample_wide[[rule_name]])

resample_results %>%
  ggplot(aes(x = fct_reorder(rule, cost), y = cost)) +
  geom_boxplot(fill = "steelblue", alpha = 0.6) +
  labs(title = paste0("Expected cost over ", n_samples, " resamples (R = 100)"),
       subtitle = "Lower is better",
       x = NULL, y = "Expected cost per event")

wins <- resample_wide %>%
  summarise(tuned_beats_benchmark = sum(`Tuned threshold` < `Benchmark at -6`),
            tree_beats_benchmark  = sum(`Cost-sensitive tree` < `Benchmark at -6`),
            tuned_beats_tree      = sum(`Tuned threshold` < `Cost-sensitive tree`),
            of_samples            = n())
wins


# ======================================================================
# 12. Does the rule hold in later years?
# ======================================================================

split_date <- as.Date("2018-01-01")

event_period <- votes %>%
  group_by(event_id) %>%
  summarise(before = max(c(0, agreeing[day <  split_date])),
            after  = max(c(0, agreeing[day >= split_date])), .groups = "drop") %>%
  mutate(period = case_when(before > after ~ "2015-2017",
                            after > before ~ "2018-2019",
                            TRUE           ~ "unclear"))

events_dated <- events %>%
  left_join(event_period %>% select(event_id, period), by = "event_id") %>%
  mutate(period = replace_na(period, "undated"))

events_dated %>%
  count(period, high_risk) %>%
  spread(key = high_risk, value = n, fill = 0)

earlier <- events_dated %>% filter(period == "2015-2017")
later   <- events_dated %>% filter(period == "2018-2019")

set.seed(5145)
temporal <- bind_rows(lapply(cost_ratios, function(R) {
  t_star <- tune_threshold(earlier, R)     # chosen on 2015-2017 only
  tree   <- fit_cost_tree(earlier, R)
  tibble(R,
         threshold_from_2015_2017 = t_star,
         best_threshold_2018_2019 = tune_threshold(later, R),   # for reference only
         cost_benchmark = expected_cost(later$high_risk,
                                        ifelse(later$risk_last > -6, "yes", "no"), R),
         cost_tuned     = expected_cost(later$high_risk,
                                        ifelse(later$risk_last > t_star, "yes", "no"), R),
         cost_tree      = expected_cost(later$high_risk,
                                        predict(tree, later, type = "class"), R))
}))

temporal %>% mutate(across(starts_with("cost"), ~ round(., 3)))

temporal %>%
  select(R, cost_tree, cost_benchmark, cost_tuned) %>%
  gather(key = "rule", value = "cost", -R) %>%
  mutate(rule = recode(rule,
                       cost_tree      = "Cost-sensitive tree",
                       cost_benchmark = "Benchmark at -6",
                       cost_tuned     = "Tuned threshold")) %>%
  ggplot(aes(x = rule, y = cost, fill = rule)) +
  geom_bar(stat = "identity", alpha = 0.8) +
  facet_wrap(~ R, scales = "free_y", labeller = label_both) +
  labs(title = "Expected cost per event in 2018-2019, for rules chosen on 2015-2017",
       subtitle = "Lower is better; each panel has its own scale",
       x = NULL, y = "Expected cost per event", fill = NULL) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        legend.position = "bottom")

t_100 <- temporal$threshold_from_2015_2017[temporal$R == 100]

set.seed(5145)
boot_diff <- replicate(2000, {
  b <- later[sample(nrow(later), replace = TRUE), ]
  expected_cost(b$high_risk, ifelse(b$risk_last > t_100, "yes", "no"), 100) -
    expected_cost(b$high_risk, ifelse(b$risk_last > -6, "yes", "no"), 100)
})

round(quantile(boot_diff, c(0.025, 0.5, 0.975)), 3)   # tuned minus benchmark

mean(boot_diff < 0)                                    # share where the tuned rule is cheaper

# Cost of each rule in 2018-2019, formatted for the text below
cost_in_later <- function(rule, r) f3(temporal[[rule]][temporal$R == r])


# ======================================================================
# 13. Findings
# ======================================================================


# ======================================================================
# References
# ======================================================================
