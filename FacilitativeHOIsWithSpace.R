###########################
# Run many simulations
###########################

source("Functions.R")

# choosing parameters to iterate over

S <- 3
max_dist <- 50

lambda <- 5
alpha <- c(0.5, 1.5)
diag_alpha <- 1
beta <- seq(0, -1, length.out = 5)

int_dist <- "Laplace"
K_int <- c(0.5, 1, 5)

dis_dist <- "Laplace"
K_dis <- 0.5

hoi_sp_struct <- c("Competitor")

params <- crossing(S = S, lambda = lambda,
                   alpha = alpha,
                   diag_alpha = diag_alpha,
                   beta = beta,
                   int_dist = int_dist, K_int = K_int,
                   dis_dist = dis_dist, K_dis = K_dis,
                   max_dist = max_dist, hoi_sp_struct = hoi_sp_struct)

params$K_dis <- params$K_int

# choosing the number of replicates to run for a given set of interaction statistics
num_replicates <- 5
iterated_params <- bind_rows(replicate(num_replicates, params, simplify = FALSE))
iterated_params$ParsID <- 1:nrow(iterated_params)

# setting initial state and run time 

ini_pop_size <- 50

ini_state <- data.frame(x = runif(ini_pop_size, min = 0, max = max_dist),
                        SpID = sample(1:S,
                                      size = ini_pop_size,
                                      replace = TRUE))

num_steps <- 150
collect_steps <- c(1, num_steps)

# iterating over parameters

abd_data <- data.frame()
corr_data <- data.frame()
hoi_corr_data <- data.frame()

start_time <- Sys.time()

for(i in 1:nrow(iterated_params)) {
  cur_params <- iterated_params[i,]
  pars <- BuildPars(cur_params)
  
  out_data <- RunSimulation(ini_state = ini_state,
                            num_steps = num_steps,
                            collect_steps = collect_steps,
                            print_time = FALSE,
                            pars = pars)
  
  end_data <- out_data %>%
    filter(Step == max(Step)) %>%
    mutate(SpID = as.numeric(SpID))
  
  cur_abd_data <- GetAbdStats(spatial_data = end_data)
  
  cur_abd_data <- cbind(cur_params, cur_abd_data)
  
  cur_corr_data <- GetSpatialClustering(state = end_data,
                                        pars = pars)
  
  cur_corr_data <- cbind(cur_params, cur_corr_data)
  
  cur_hoi_corr_data <- GetHOIClustering(state = end_data,
                                        pars = pars)
  
  cur_hoi_corr_data <- cbind(cur_params, cur_hoi_corr_data)
  
  abd_data <- rbind(abd_data, cur_abd_data)
  corr_data <- rbind(corr_data, cur_corr_data)
  hoi_corr_data <- rbind(hoi_corr_data, cur_hoi_corr_data)
  
}

print(Sys.time() - start_time)

# save data

#write.csv(abd_data, "betasim_abd_data.csv")
#write.csv(corr_data, "betasim_corr_data.csv")

#abd_data <- read.csv("betasim_abd_data.csv")
#corr_data <- read.csv("betasim_corr_data.csv")


plot_corr_data <- corr_data %>%
  mutate(CorrID = paste("Sp1 =", Sp1, "Sp2 =", Sp2)) %>%
  group_by(K_int, alpha, beta, CorrID, Sp1, Sp2) %>%
  summarise(MeanWeight = mean(AvgWeight),
            SdWeight = sd(AvgWeight)) %>%
  mutate(K_int = as.factor(K_int),
         CorrID = as.factor(CorrID),
         Sp1 = paste("Sp1 =", Sp1),
         Sp2 = paste("Sp2 =", Sp2))

ggplot(plot_corr_data, aes(x = beta, y = MeanWeight, color = as.factor(K_int))) +
  geom_point(size = 3) + theme_classic() +
  geom_errorbar(aes(ymin = MeanWeight - SdWeight,
                    ymax = MeanWeight + SdWeight),
                width = 0.01, size = 1) +
  facet_wrap(Sp1~Sp2, scale = "free") +
  theme(
    axis.text.x = element_text(angle = 45, vjust = 0.5),
    legend.position = "top",
    text = element_text(size=20),
    legend.text=element_text(size = 15),
    plot.title.position = "plot",
    panel.border = element_rect(colour = "black", fill=NA, linewidth=1))

plot_agg_corr_data <- corr_data %>%
  mutate(Intra = ifelse(Sp1 == Sp2, "Intraspecific", "Interspecific")) %>%
  mutate(Intra = factor(Intra, levels = c("Intraspecific", "Interspecific"))) %>%
  group_by(K_int, alpha, beta, Intra) %>%
  summarise(MeanWeight = mean(AvgWeight),
            SdWeight = sd(AvgWeight)) %>%
  mutate(K_int = as.factor(K_int))

plot_hoi_corr_data <- hoi_corr_data %>%
  group_by(K_int, alpha, beta) %>%
  summarise(MeanWeight = mean(AvgWeight),
            SdWeight = sd(AvgWeight),
            FracExclusions = mean(is.na(AvgWeight))) %>%
  mutate(K_int = as.factor(K_int))

pw_corrs <- plot_agg_corr_data$MeanWeight[plot_agg_corr_data$Intra == "Interspecific"]

plot_hoi_corr_data$Pred <- pw_corrs^2

ggplot(plot_agg_corr_data, aes(x = beta, y = MeanWeight, color = as.factor(K_int))) +
  geom_point(size = 3) + theme_classic() +
  geom_errorbar(aes(ymin = MeanWeight - SdWeight,
                    ymax = MeanWeight + SdWeight),
                width = 0.01, size = 1) +
  facet_wrap(alpha~Intra, scale = "free") +
  theme(
    axis.text.x = element_text(angle = 45, vjust = 0.5),
    legend.position = "top",
    text = element_text(size=20),
    legend.text=element_text(size = 15),
    plot.title.position = "plot",
    panel.border = element_rect(colour = "black", fill=NA, linewidth=1))

ggplot(plot_hoi_corr_data, aes(x = beta, y = MeanWeight, color = as.factor(K_int))) +
  geom_point(size = 3) + theme_classic() +
  facet_grid(~alpha) +
  geom_errorbar(aes(ymin = MeanWeight - SdWeight,
                    ymax = MeanWeight + SdWeight),
                width = 0.01, size = 1) +
  geom_line(aes(x = beta, y = Pred, color = as.factor(K_int))) +
  theme(
    axis.text.x = element_text(angle = 45, vjust = 0.5),
    legend.position = "top",
    text = element_text(size=20),
    legend.text=element_text(size = 15),
    plot.title.position = "plot",
    panel.border = element_rect(colour = "black", fill=NA, linewidth=1))


ggplot(plot_hoi_corr_data, aes(x = beta, y = 1 - FracExclusions, color = as.factor(K_int))) +
  geom_point(size = 3) + theme_classic() +
  facet_grid(~alpha) +
  theme(
    axis.text.x = element_text(angle = 45, vjust = 0.5),
    legend.position = "top",
    text = element_text(size=20),
    legend.text=element_text(size = 15),
    plot.title.position = "plot",
    panel.border = element_rect(colour = "black", fill=NA, linewidth=1))

plot_abd_data <- abd_data %>%
  group_by(K_int, alpha, beta) %>%
  summarise(AvgAbd = mean(MeanAbd),
            SdAbd = sd(MeanAbd)) %>%
  mutate(K_int = as.factor(K_int))

ggplot(plot_abd_data, aes(x = beta, y = AvgAbd, color = as.factor(K_int))) +
  geom_point(size = 3) + theme_classic() +
  facet_grid(~alpha) +
  geom_errorbar(aes(ymin = AvgAbd - SdAbd,
                    ymax = AvgAbd + SdAbd),
                width = 0.01, size = 1) +
  theme(
    axis.text.x = element_text(angle = 45, vjust = 0.5),
    legend.position = "top",
    text = element_text(size=20),
    legend.text=element_text(size = 15),
    plot.title.position = "plot",
    panel.border = element_rect(colour = "black", fill=NA, linewidth=1))


