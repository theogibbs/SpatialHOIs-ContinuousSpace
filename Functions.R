# loading packages
library(VGAM)
library(tidyverse)
library(reshape2)

GetSpatialWeights <- function(distances, in_dist, K) {
  if(int_dist == "Laplace") {
    return(dlaplace(distances, location = 0, scale = K))
  } else if(int_dist == "Normal") {
    return(dnorm(distances, mean = 0, sd = K))
  } else if(int_dist == "Uniform") {
    return(dunif(distances, min = -K, max = K))
  } else {
    return("error")
  }
}

GetDispersalDistances <- function(nsamples, in_dist, K) {
  if(int_dist == "Laplace") {
    return(rlaplace(nsamples, location = 0, scale = K))
  } else if(int_dist == "Normal") {
    return(rnorm(nsamples, mean = 0, sd = K))
  } else if(int_dist == "Uniform") {
    return(runif(nsamples, min = -K, max = K))
  } else {
    return("error")
  }
}

# function that calculates fecundity
GetFecundityNoHOIs <- function(state, pars) {
  fecs <- with(pars, {
    ints <- alpha[,state$SpID]
    spatial_ints <- ints[state$SpID,]
    dist_mat <- as.matrix(dist(state$x, method = "euclidean"))
    spatial_weights <- GetSpatialWeights(distances = dist_mat, in_dist = int_dist, K = K_int)
    spatial_effects <- spatial_weights * spatial_ints
    fecundity <- lambda[state$SpID] / (1 + rowSums(spatial_effects))
    return(fecundity)
  })
  return(fecs)
}

# function that calculates fecundity
GetFecundity <- function(state, pars) {
  fecs <- with(pars, {
    
    pw_ints <- alpha[,state$SpID]

    if(is.vector(pw_ints)) {
      spatial_pw_ints <- pw_ints[state$SpID]
    } else {
      spatial_pw_ints <- pw_ints[state$SpID,]
    }
    
    cur_abd <- length(state$SpID)
    
    double_inds <- matrix(c(rep(state$SpID, each = cur_abd),
                            rep(state$SpID, times = cur_abd)),
                            byrow = TRUE, nrow = 2, ncol = cur_abd^2)
    
    long_inds <- apply(X = double_inds, MARGIN = 2, FUN = DoubleIndexToLong, num_spec = S)
    hoi_ints <- beta[,long_inds]
    
    if(is.vector(hoi_ints)) {
      spatial_hoi_ints <- hoi_ints[state$SpID]
    } else {
      spatial_hoi_ints <- hoi_ints[state$SpID,]
    }
    
    dist_mat <- as.matrix(dist(state$x, method = "euclidean"))
    spatial_weights <- GetSpatialWeights(distances = dist_mat, in_dist = int_dist, K = K_int)
    
    pw_spatial_effects <- spatial_weights * spatial_pw_ints
    
    if(hoi_sp_struct == "Focal") {
      outer_spatial_weights <- apply(spatial_weights, MARGIN = 2, FUN = OuterHelper)
      outer_spatial_weights <- t(outer_spatial_weights)
      } else if(hoi_sp_struct == "Competitor") {
        outer_spatial_weights <- apply(spatial_weights, MARGIN = 1, rep, each = cur_abd)
        outer_spatial_weights <- t(outer_spatial_weights)
        
        mult_weights <- as.vector(spatial_weights)
        mult_weights <- matrix(mult_weights, nrow = cur_abd, ncol = cur_abd^2, byrow = TRUE)
        
        outer_spatial_weights <- mult_weights * outer_spatial_weights
      }
    
    hoi_spatial_effects <-  outer_spatial_weights * spatial_hoi_ints
    
    self_ints_indicator <- diag(1, nrow = S, ncol = S)
    self_ints_log <- self_ints_indicator[,state$SpID]
    
    if(is.vector(self_ints_log)) {
      self_ints_log <- self_ints_log[state$SpID]
    } else {
      self_ints_log <- self_ints_log[state$SpID,]
    }
    
    self_ints <- pw_spatial_effects * self_ints_log
    
    inter_pw_spatial_effects <- (!self_ints_log) * pw_spatial_effects
    
    tot_ints <- rowSums(inter_pw_spatial_effects) + rowSums(hoi_spatial_effects)
    tot_ints <- pmax(tot_ints, 0)
    tot_ints <- rowSums(self_ints) + tot_ints
    fecundity <- lambda[state$SpID] / (1 + tot_ints)
    
    return(fecundity)
  })
  return(fecs)
}

OuterHelper <- function(vec) {
  return(outer(vec, vec))
}

# function that calculates new seeds
GetNewSeeds <- function(state, fecs) {
  new_seeds <- rpois(n = nrow(state), lambda = fecs)
  return(new_seeds)
}

DisperseSeeds <- function(state, new_seeds, pars) {
  
  new_state <- data.frame(x = rep(state$x, times = new_seeds),
                          SpID = rep(state$SpID, times = new_seeds))
  new_state$x <- new_state$x + GetDispersalDistances(nrow(new_state), pars$dis_dist, pars$K_dis)
  new_state$x <- new_state$x %% pars$max_dist
  
  return(new_state)
}

RunSimulation <- function(ini_state,
                          num_steps,
                          print_time = FALSE,
                          collect_steps,
                          pars) {
  
  state <- ini_state
  out_data <- state
  out_data$Step <- 1
  start_time <- Sys.time()
  
  for(cur_step in 2:num_steps) {
    
    fecs <- GetFecundity(state, pars)
    new_seeds <- GetNewSeeds(state, fecs)
    if(sum(new_seeds) == 0) {
      out_data <- rbind(out_data, cur_state)
      break
    }
    state <- DisperseSeeds(state, new_seeds, pars)
    
    
    if(cur_step %in% collect_steps) {
      
      cur_state <- state
      cur_state$Step <- cur_step
      out_data <- rbind(out_data, cur_state)
    }
  }
  
  if(print_time) print(Sys.time() - start_time)
  
  out_data$SpID <- as.factor(out_data$SpID)
  return(out_data)
}

GetAbdStats <- function(spatial_data) {
  stat_data <- spatial_data %>%
    group_by(Step, SpID) %>%
    count() %>% 
    group_by(SpID) %>%
    summarise(SpeciesMeanAbd = mean(n), SpeciesSdAbd = sd(n)) %>%
    ungroup() %>%
    summarise(MeanAbd = mean(SpeciesMeanAbd), SdAbd = mean(SpeciesSdAbd))
  return(stat_data)
}

ComputeSpatialCorr <- function(spatial_size,
                               spatial_data) {
  
  end_data <- spatial_data %>%
    mutate(bin = cut(x, breaks = seq(0, max_dist, by = spatial_size))) %>%
    group_by(Step, bin, .drop = FALSE) %>%
    count(SpID)
  
  wide_end_data <- end_data %>%
    mutate(SpID = paste0("Sp", SpID)) %>%
    pivot_wider(names_from = SpID, values_from = n)
  
  cor_mat <- cor(wide_end_data[,-c(1,2)])
  cor_mat[upper.tri(cor_mat)] <- NA
  melt_cor <- melt(cor_mat) %>%
    filter(Var1 != Var2) %>%
    filter(!is.na(value)) %>%
    mutate(SpCorr = paste(Var2, Var1)) %>%
    select(SpCorr, value)
  
  return(melt_cor)
}

# function that measures clustering
GetSpatialClustering <- function(state, pars) {
  clusters <- with(pars, {
    in_S <- length(pars$lambda)
    combo_id_mat <- matrix(NA, nrow = in_S, ncol = in_S)
    combo_id_mat[upper.tri(combo_id_mat, diag = T)] <- 1:(in_S * (in_S-1))
    
    combo_ids <- combo_id_mat[,state$SpID]
    spatial_ids <- combo_ids[state$SpID,]
    dist_mat <- as.matrix(dist(state$x, method = "euclidean"))
    spatial_weights <- GetSpatialWeights(distances = dist_mat, in_dist = int_dist, K = K_int)
    
    out_clusters <- data.frame()
    
    for(i in 1:(in_S * (in_S-1))) {
      
      binary_spatial <- ifelse(spatial_ids == i, 1, NA)
      
      cur_distance <- dist_mat * binary_spatial
      cur_distance <- cur_distance[rowSums(is.na(cur_distance)) != ncol(cur_distance), ]
      
      if(!is.matrix(cur_distance)) {
        cur_distance <- matrix(cur_distance, nrow = 1)
      }
      
      avg_dist <- rowSums(cur_distance, na.rm = T) / rowSums(!is.na(cur_distance))
      avg_dist <- mean(avg_dist)
      
      cur_weights <- spatial_weights * binary_spatial
      cur_weights <- cur_weights[rowSums(is.na(cur_weights)) != ncol(cur_weights), ]
      
      if(!is.matrix(cur_weights)) {
        cur_weights <- matrix(cur_weights, nrow = 1)
      }
      
      avg_weight <- rowSums(cur_weights, na.rm = T) / rowSums(!is.na(cur_weights))
      avg_weight <- mean(avg_weight)
      
      sp_ids <- which(combo_id_mat == i, arr.ind = T)
      
      cur_clusters <- data.frame(Sp1 = sp_ids[1], Sp2 = sp_ids[2],
                                  AvgDist = avg_dist, AvgWeight = avg_weight)
      out_clusters <- rbind(out_clusters, cur_clusters)
    }
    
    return(out_clusters)
  })
  return(clusters)
}


# function that measures clustering
GetHOIClustering <- function(state, pars) {
  clusters <- with(pars, {
    in_S <- length(pars$lambda)
    combo_id_mat <- BuildBeta(data.frame(S = in_S, beta = 1))
    tot_num_hois <- sum(combo_id_mat)
    combo_id_mat <- ifelse(combo_id_mat > 0, 1, NA)
    combo_id_mat[!is.na(combo_id_mat)] <- 1:tot_num_hois

    cur_abd <- length(state$SpID)
    
    double_inds <- matrix(c(rep(state$SpID, times = cur_abd),
                            rep(state$SpID, each = cur_abd)),
                          byrow = TRUE, nrow = 2, ncol = cur_abd^2)
    
    long_inds <- apply(X = double_inds, MARGIN = 2, FUN = DoubleIndexToLong, num_spec = in_S)
    combo_ids <- combo_id_mat[,long_inds]
    
    spatial_ids <- combo_ids[state$SpID,]
    
    dist_mat <- as.matrix(dist(state$x, method = "euclidean"))
    spatial_weights <- GetSpatialWeights(distances = dist_mat, in_dist = int_dist, K = K_int)
    
    if(pars$hoi_sp_struct == "Focal") {
      outer_spatial_weights <- apply(spatial_weights, MARGIN = 2, FUN = OuterHelper)
      outer_spatial_weights <- t(outer_spatial_weights)
      } else if(pars$hoi_sp_struct == "Competitor") {
        outer_spatial_weights <- apply(spatial_weights, MARGIN = 1, rep, each = cur_abd)
        outer_spatial_weights <- t(outer_spatial_weights)
        
        mult_weights <- as.vector(spatial_weights)
        mult_weights <- matrix(mult_weights, nrow = cur_abd, ncol = cur_abd^2, byrow = TRUE)
        
        outer_spatial_weights <- mult_weights * outer_spatial_weights
      }

    out_clusters <- data.frame()
    
    for(i in 1:tot_num_hois) {
      
      binary_spatial <- ifelse(spatial_ids == i, 1, NA)
      
      cur_weights <- outer_spatial_weights * binary_spatial
      cur_weights <- cur_weights[rowSums(is.na(cur_weights)) != ncol(cur_weights), ]
      
      if(!is.matrix(cur_weights)) {
        cur_weights <- matrix(cur_weights, nrow = 1)
      }
      
      avg_weight <- rowSums(cur_weights, na.rm = T) / rowSums(!is.na(cur_weights))
      avg_weight <- mean(avg_weight)
      
      sp_ids <- which(combo_id_mat == i, arr.ind = T)
      
      cur_clusters <- data.frame(FocalID = sp_ids[1],
                                 LongInd = sp_ids[2],
                                 AvgWeight = avg_weight)
      out_clusters <- rbind(out_clusters, cur_clusters)
    }
    
    return(out_clusters)
  })
  return(clusters)
}

# returns a higher-order interaction matrix that enforces feasibility when the target abundances are equal
BuildBeta <- function(params) {
  beta_mat <- with(params, {

    num_uniq <- choose(S - 1, 2)
    beta_mat <- array(0, c(S, S, S))
    for(i in 1:S) {
      
      # preventing the HOI terms with repeated indices
      # from being included
      inds <- crossing(j = 1:S, k = 1:S) %>%
        filter(j != k) %>%
        filter(j != i) %>%
        filter(k != i) %>%
        filter(j < k)
      
      # filling in the tensor
      for(cur_row in 1:nrow(inds)) {
        cur_inds <- inds[cur_row,]
        beta_mat[i, cur_inds$j, cur_inds$k] <- beta
      }
      
    }
    
    beta_mat <- matrix(as.vector(beta_mat), nrow = S, ncol = S^2)
    return(beta_mat)
  })
  return(beta_mat)
}

DoubleIndexToLong <- function(vec, num_spec) {
  ret <- num_spec * (vec[1]-1) + vec[2]
  return(ret)
}

BuildPars <- function(params) {
  pars <- with(params, {
    
    lambda_vec <- rep(lambda, times = S)
    alpha_mat <- matrix(alpha, nrow = S, ncol = S)
    diag(alpha_mat) <- diag_alpha
    
    beta_mat <- BuildBeta(params)
    
    pars <- list(lambda = lambda_vec,
                 alpha = alpha_mat,
                 beta = beta_mat,
                 int_dist = int_dist, K_int = K_int,
                 dis_dist = dis_dist, K_dis = K_dis,
                 max_dist = max_dist, hoi_sp_struct = hoi_sp_struct)
    return(pars)
  })
  return(pars)
}

