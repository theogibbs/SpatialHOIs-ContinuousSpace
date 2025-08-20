###########################
# Run a single simulation
###########################

source("Functions.R")


S <- 3
max_dist <- 50

lambda <- 5
alpha <- 0.75
diag_alpha <- 1
beta <- 0

int_dist <- "Laplace"
K_int <- 0.5

dis_dist <- "Laplace"
K_dis <- 0.5

hoi_sp_struct <- "Competitor"

params <- crossing(S = S, lambda = lambda,
                   alpha = alpha, diag_alpha = diag_alpha,
                   int_dist = int_dist, K_int = K_int,
                   dis_dist = dis_dist, K_dis = K_dis,
                   max_dist = max_dist, hoi_sp_struct = hoi_sp_struct)

pars <- BuildPars(params)
#pars$alpha[1, 3] <- pars$alpha[2, 1] <- pars$alpha[3, 2] <- 0

ini_pop_size <- 50

ini_state <- data.frame(x = runif(ini_pop_size, min = 0, max = max_dist),
                        SpID = sample(1:S,
                                      size = ini_pop_size,
                                      replace = TRUE))

num_steps <- 400
collect_steps <- seq(1, num_steps, by = 1)

out_data <- RunSimulation(ini_state = ini_state,
                          num_steps = num_steps,
                          collect_steps = collect_steps,
                          print_time = TRUE,
                          pars = pars)

ggplot(out_data, aes(x = Step, y = x, width = 1, color = SpID)) +
  geom_tile(alpha =0.5) + theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, vjust = 0.5),
    legend.position = "top",
    text = element_text(size=20),
    legend.text=element_text(size = 15),
    plot.title.position = "plot",
    panel.border = element_rect(colour = "black", fill=NA, linewidth=1))

summ_data <- out_data %>%
  group_by(Step) %>%
  count(SpID)

ggplot(summ_data, aes(x = Step, y = n, color = SpID)) +
  geom_line(size = 1, alpha = 0.75) + theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, vjust = 0.5),
    legend.position = "top",
    text = element_text(size=20),
    legend.text=element_text(size = 15),
    plot.title.position = "plot",
    panel.border = element_rect(colour = "black", fill=NA, linewidth=1))


end_data <- out_data %>%
  filter(Step == max(Step)) %>%
  mutate(SpID = as.numeric(SpID))

spatial_clusters <- GetSpatialClustering(end_data, pars)
spatial_clusters

hoi_clusters <- GetHOIClustering(end_data, pars)
hoi_clusters
