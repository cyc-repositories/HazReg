################################################################################
################################################################################
################################################################################
# Time-varying covariates
################################################################################
################################################################################
################################################################################
#we are going to use fixed Gauss-Legendre quadrature to perform the integration 
#since the functions we are going to consider should be quite nice, we will 
#create our own version of the weights within CH_TVC.
################################################################################
#Our own Gauss-Legendre function. Takes in a value K representing the number of
#nodes the integration will be performed on (per Rubio, 2026). 
gauss_legendre <- function(K) {
  k <- seq_len(K - 1); b <- k / sqrt(4 * k^2 - 1)
  J <- matrix(0, K, K); J[cbind(k, k + 1)] <- b; J[cbind(k + 1, k)] <- b
  e <- eigen(J, symmetric = TRUE)
  list(x = rev(e$values), w = rev(2 * e$vectors[1, ]^2))
}
#----------------------------------------------------------------------------------------
#' Compute the Cumulative Hazard for a Proportional Hazards or Accelerated Failure Model
#' (2- and 3-parameter baseline)
#'
#' Computes the cumulative hazard \eqn{H(t \mid x(t))} at multiple time points
#' for each individual under a proportional hazards (PH) model or
#' Accelerated Failure Time (AFT) model with a
#' two-parameter or three-parameter parametric baseline hazard.
#'
#' The PH model assumes
#' \deqn{H(t \mid x(t)) = H_0(t; a_0, b_0, c_0)\exp(x(t)^\top \beta).}
#'
#' In the AFT model, event time is rescaled as
#' \deqn{H(t \mid x(t)) = H_0(t \exp(x(t)^\top\beta); a_0, b_0, c_0).}
#'
#' @param df A data frame in longitudinal format containing:
#'   \itemize{
#'     \item `ID`: an identifier for each patient, potentially across multiple time points. 
#'     \item `time`: numeric vector of time points, strictly monotonically increasing within each ID. 
#'     There MUST be at least one observation per id with time 0. 
#'   }
#' @param beta Numeric vector of regression coefficients.
#' @param theta Numeric baseline parameters of the cumulative hazard.
#' @param hfun A function computing the baseline hazard:
#'   `hfun(time, theta[1], theta[2])` or `hfun(time, theta[1], theta[2], theta[3])`.
#' @param hstr Hazard structure ("PH" or "AFT")
#' @param `ID_nm` - The name of the `ID` variable in `df`. Default "ID".
#' @param `time_nm` - The name of the `time` variable in `df`. Default "time". This variable should be an interval ENDPOINT. 
#' @param `weight` - A FUNCTIONAL representing either time-varying or static weights for a single observation. 
#' This weight must be a function of time AND id. 
#' @return A numeric vector with the cumulative hazard evaluated at each time
#'   point in `df`.
#'
#' @export
.CH_TVC_cache <- new.env()
CH_TVC <- function(df, beta,
                   theta,
                   hfun, hstr, ID_nm = "ID", time_nm = "time", weights = 1, 
                   n_nodes = 32, gl_n = NA,  gl_w = NA){
  if (NA %in% c(gl_n, gl_w)){
    gl = gauss_legendre(n_nodes)
    gl_n = gl$x
    gl_w = gl$w
  }
  if (!is.function(weights)){
    weights_no = weights
    weights = function(t, id) weights_no * (t >= 0)
  }
  npar = length(theta)
  ##Convert name into des* structure.
  colnames(df)[!(colnames(df) %in% c(ID_nm, time_nm))] <- paste0("des", seq_len(ncol(df) - 2))
  
  #order
  # df = cbind(df,original_order_index = seq_len(nrow(df)))
  # ## Ensure sorted data 
  # df <- df[order(df[,"original_order_index"], df[, time_nm]), ]
  df_order <- order(df[, ID_nm], df[, time_nm])                     # sort by ID, then time
  id  <- df[df_order, ID_nm]
  t_end  <- df[df_order, time_nm]                                      # interval end   t_j
  t_start  <- c(0, head(t_end, -1)); t_start[!duplicated(id)] <- 0          # interval start _{j-1}t
  xb <- exp(drop(data.matrix(df[df_order, grep("^des", colnames(df)), drop = FALSE]) %*% beta) )
  
  
  ## further cacheing
  key <- list(id, t_end, weights, gl_n)
  if (identical(.CH_TVC_cache$key, key)) {
    nodes <- .CH_TVC_cache$nodes; ccw_weights <- .CH_TVC_cache$ccw_weights; rows <- .CH_TVC_cache$rows
  } else {
    K   <- length(gl_n)
    rows <- rep(seq_along(t_end), each = K)                         # row of each node
    nodes   <- (t_end[rows] - t_start[rows]) / 2 * (gl_n + 1) + t_start[rows]      
    ccw_weights   <- rep_len(weights(nodes, id[rows]), length(nodes))            
    fin_weights  <- (t_end[rows] - t_start[rows]) / 2 * gl_w * ccw_weights                   
    .CH_TVC_cache$key <- key; .CH_TVC_cache$nodes <- nodes
    .CH_TVC_cache$fin_weights <- ccw_weights;   .CH_TVC_cache$fin_weights <- row
  }
  
  ## hazard evals
  accel <- if (hstr == "AFT") xb[rows] else 1
  haz  <- do.call(hfun, c(list(accel * nodes), as.list(unname(theta)))) * xb[rows]
  dH <- rowsum(fin_weights * haz, rows, reorder = TRUE)[, 1]               # increment per row
  cum_H  <- ave(dH, id, FUN = cumsum)                              # cumulative hazard at t_j
  
  H_orig <- numeric(length(cum_H)); H_orig[df_order] <- cum_H               # back to input order
  cbind(df, cum_hazard = H_orig)
  ## Extract design matrix and associated linear predictor for every row.
  # Xmat <- data.matrix(df[, grep("^des", colnames(df))])
  # exp_xb <- as.vector(exp(Xmat %*% beta))

  #OLD CODE
  ## Baseline cumulative hazard
  #accepts a vector of times, tt, determining the necessary UB of 
  #integration, the linear predictor, xb, also a vector, and 2 singletons; 
  #The id, id, the hazard structure, hstr
  #In memory, there should be id, hstr. These should all be single
  #values. 
  # H0 <- function(tt, id, hstr, xb) {
  #   #define hazard function only in terms of time, since all other factors are 
  #   #fixed
  #   if (npar == 2){
  #     out <- function(t) {weights(t, id) * hfun(xb^(hstr == "AFT") * t, theta[1], theta[2]) * xb}
  #     
  #   }
  #   if (npar == 3){
  #     out <- function(t) {weights(t, id) * hfun(xb ^ (hstr == "AFT") * t, theta[1], theta[2], theta[3]) * xb}
  #   }
  #   #numerical integration here
  #   #... using the Gauss-Legendre scheme
  #   out_integrate = function(tt){
  #     return(ifelse(tt == 0, 
  #                   0,
  #                   tt/2 * sum(gl_w * out( tt/2*(gl_n + 1) ) )
  #                   #integrate(f = out, lower = 0, upper = tt)$value)
  #                   )
  #            )
  #   }
  #   return(vapply(FUN = out_integrate, X = tt, FUN.VALUE = numeric(1)))
  # }
  # 
  # # if (!is.function(weights)){
  # #   weights_no = weights
  # #   weights = function(t, id) weights_no * (t >= 0)
  # # }
  # id_col = df[, ID_nm]
  # time_col = df[, time_nm]
  # ## Split by individual
  # split_df <- split(seq_len(nrow(df)), df[, ID_nm])
  # ## Storage
  # H_out <- numeric(nrow(df))
  # #for every single unique ID:
  # 
  # for (i in seq_len(length(split_df))) {
  #   index = split_df[[i]]
  #   l_index = length(index)
  #   #print(index)
  #   id = id_col[index][1]
  #   #get times
  #   t <- time_col[index]
  #   #get associated factors
  #   xb <- exp_xb[index]
  #   
  #   #if the index is associated only with a single observation:
  #   if (l_index == 1){
  #     H_i = H0(tt = t, id, hstr, xb) 
  #   }
  #   else{
  #     #get delta t's by taking the difference between t and t shifted down by 1 index.
  #     #To do so, we mapply. 
  #     dt = c(0, head(t, -1))
  #     H0_t <- mapply(H0, tt = t, xb = xb, MoreArgs = list(id = id, 
  #                                    hstr = hstr),
  #                    SIMPLIFY = T)
  # 
  #     dH0 <- mapply(H0, tt = dt, xb = xb, MoreArgs = list(id = id, 
  #                                   hstr = hstr),
  #                   SIMPLIFY = T)
  #     H_i  <- cumsum(H0_t - dH0)
  #   }
  #   H_out[index] <- H_i
  # }
  # df = cbind(df, cum_hazard = H_out)
  # ## 4. Restore original order and remove the temporary index
  # df <- df[order(df[, "original_order_index"]), ]
  # df = df[, !(colnames(df) %in% "original_order_index")]

  # return(df)
}


#----------------------------------------------------------------------------------------
#' Compute the Survival Function for a Proportional Hazards or Accelerated Failure Model
#' (2- and 3-parameter baseline)
#'
#' Computes the survival function \eqn{exp(-H(t \mid x(t)))} at the last time point
#' for each individual under a proportional hazards (PH) model or
#' Accelerated Failure Time (AFT) model with a
#' two-parameter or three-parameter parametric baseline hazard.
#'
#' The PH model assumes
#' \deqn{H(t \mid x(t)) = H_0(t; a_0, b_0, c_0)\exp(x(t)^\top \beta).}
#'
#' In the AFT model, event time is rescaled as
#' \deqn{H(t \mid x(t)) = H_0(t \exp(x(t)^\top\beta); a_0, b_0, c_0).}
#'
#' @param df A data frame in longitudinal format containing:
#'   \itemize{
#'     \item `ID`: an identifier for each patient, potentially across multiple time points. 
#'     \item `time`: numeric vector of time points, strictly monotonically increasing within each ID. 
#'   }
#' @param beta Numeric vector of regression coefficients.
#' @param theta Numeric baseline parameters of the cumulative hazard.
#' @param hfun A function computing the baseline hazard:
#'   `hfun(time, theta[1], theta[2])` or `hfun(time, theta[1], theta[2], theta[3])`.
#' @param hstr Hazard structure ("PH" or "AFT")
#' @param `ID_nm` - The name of the `ID` variable in `df`. Default "ID".
#' @param `time_nm` - The name of the `time` variable in `df`. Default "time". 
#' @param `weight` - A FUNCTIONAL representing either time-varying or static weights for a single observation. 
#' This weight must be a function of time AND id. 
#' @return A numeric vector with the survival function evaluated at the last time
#'   point in `df`.
#'
#' @export
SPred_TVC <-
  function(df, beta, theta, hfun, hstr, ID_nm = "ID", time_nm = "time", 
           weights = 1, n_nodes = 32, gl_n = NA, gl_w = NA) {
    # Sample size
    if (NA %in% c(gl_n, gl_w)){
      gl = gauss_legendre(n_nodes)
      gl_n = gl$x
      gl_w = gl$w
    }
    n <- max(df[, ID_nm])
    # Calculating the cumulative hazard function at all time points
    CH <- CH_TVC(
      df    = df,
      beta  = beta,
      theta = theta,
      hfun = hfun,
      hstr = hstr, 
      ID_nm = ID_nm, 
      time_nm = time_nm,
      weights = weights, gl_n = gl_n, gl_w = gl_w
    )
    #Find an individual's cumulative hazard as the last CH.
    H_last = aggregate(CH, by = formula(CH$cum_hazard ~ CH[, ID_nm]), FUN = tail, n = 1)[, 2]

    ## Survival at last time
    S_last <- exp(-H_last)

    return(S_last)
  }


#----------------------------------------------------------------------------------------
#' Compute the Individual Survival Function at an Arbitrary Time Point
#' for a Proportional Hazards or Accelerated Failure Model
#' (2- and 3-parameter baseline)
#'
#' Computes the individual-specific survival function
#' \eqn{S_i(t) = \exp\{-H_i(t \mid x_i(t))\}}
#' at a user-specified time point \eqn{t} for a given individual \eqn{i},
#' under a proportional hazards (PH) model or an accelerated failure time (AFT) model
#' with time-varying covariates.
#'
#' The cumulative hazard for individual \eqn{i} is defined as:
#'
#' \deqn{
#' H_i(t \mid x_i(t)) = \int_0^t h_0(u; a_0, b_0, c_0)
#' \exp\{x_i(u)^\top \beta\} \, du
#' }
#'
#' for the PH model, and
#'
#' \deqn{
#' H_i(t \mid x_i(t)) = H_0\!\left(t \exp\{x_i(t)^\top \beta\};
#' a_0, b_0, c_0 \right)
#' }
#'
#' for the AFT model.
#'
#' Time-varying covariates are assumed to be piecewise constant between
#' the observation times provided in `df`. If the evaluation time `t`
#' does not coincide with an observed time point for individual `i`,
#' the covariate values are taken to be those at the most recent time
#' strictly less than `t`.
#'
#'
#' @param df A data frame in longitudinal format containing:
#'   \itemize{
#'     \item `ID`: an identifier for each patient, potentially across multiple time points. 
#'     \item `time`: numeric vector of time points, strictly monotonically increasing within each ID. 
#'   }
#' @param beta Numeric vector of regression coefficients.
#' @param theta Numeric baseline parameters of the cumulative hazard.
#' @param hfun A function computing the baseline hazard:
#'   `hfun(time, theta[1], theta[2])` or `hfun(time, theta[1], theta[2], theta[3])`.
#' @param hstr Hazard structure ("PH" for Proportional Hazards or "AFT" for Accelerated Failure Time)
#' @param `ID_nm` - The name of the `ID` variable in `df`. Default "ID".
#' @param `time_nm` - The name of the `time` variable in `df`. Default "time". 
#' @param `weight` - A FUNCTIONAL representing either time-varying or static weights for a single observation. 
#' This weight must be a function of time AND id. 
#' @param i Integer specifying the ID of the individual for whom the survival
#'   function is to be evaluated.
#' @param t Numeric value giving the time point at which the survival
#'   function is evaluated. Must lie within the observation window of
#'   individual `i`.
#'
#' @return A numeric scalar giving the survival probability
#'   \eqn{S_i(t)} for individual `i` at time `t`.
#'
#' @details
#' This function relies on `CH_TVC()` to compute the cumulative hazard
#' over the observed time grid augmented with the evaluation time `t`.
#' The cumulative hazard is then extracted at time `t`, and the survival
#' function is obtained as \eqn{\exp\{-H_i(t)\}}.
#'
#' The resulting survival function is continuous in time but may exhibit
#' changes in slope at covariate change points, reflecting the
#' piecewise-constant nature of the time-varying covariates.
#'
#' @seealso \code{\link{CH_TVC}}, \code{\link{SPred_TVC}}
#'
#' @export
SPred_TVC_i <- function(
    df, i, t,
    beta,
    theta,
    hfun,
    hstr, 
    ID_nm = "ID", 
    time_nm = "time", 
    weights = 1, 
    n_nodes = 32,
    gl_n = NA, 
    gl_w = NA
) {
  if (NA %in% c(gl_n, gl_w)){
    gl = gauss_legendre(n_nodes)
    gl_n = gl$x
    gl_w = gl$w
  }
  #If you get a time of infinity at that point just return 0. 
  if (t == Inf){
    return(as.numeric(0))
  }
  ## 1. Subset individual data
  dfi <- df[df[, ID_nm] == i, ]
  dfi <- dfi[order(dfi[, time_nm]), ]
  
  ## 2. Add time t if needed (piecewise-constant covariates, even from time 0)
  #if the time lies before the first observation, we copy all the covariates 
  #from the first time point backwards, and use those to construct a new dataframe
  #for time t < min(dfi[, time]). Note under the case with t < min(dfi[, time_nm])
  #there will be a warning, but this is a superfluous warning and can be ignored. 
  
  #If t exceeds the last observation time, then this function will extrapolate
  #(with questionable certainty), via the piecewise-constant assumption. To do 
  #so, we just set the time at the last row to be t. 
  
  if (t >= max(dfi[, time_nm])){
    pre.obs = 0
    index = nrow(dfi) - 1
    dfi[nrow(dfi), time_nm] = t
  }
  
  else if (t <= min(dfi[, time_nm])) {
    pre.obs = 1
    dfi = dfi[1, ]
    dfi[, time_nm] = t
  }
  
  else{
    pre.obs = 0
    index <- max(which(dfi[, time_nm] < t))
    newrow <- dfi[index+1, ]
    newrow[, time_nm] <- t
    dfi <- rbind(dfi, newrow)
    dfi <- dfi[order(dfi[, time_nm]), ]
  }

  ## 3. Compute cumulative hazard 
  CH <- CH_TVC(
    df    = dfi,
    beta  = beta,
    theta = theta,
    hfun = hfun,
    hstr  = hstr, 
    ID_nm = ID_nm,
    time_nm = time_nm, 
    weights = weights, gl_n = gl_n, gl_w = gl_w
  )
  
  ## 4.  Extract cumulative hazard at time t, as the cumulative hazard 
  #associated with that time point. 
  assign(x = "H_i_t", value = ifelse(pre.obs, yes = CH$cum_hazard, 
                                     no = CH$cum_hazard[index+1]))

  ## 5. Survival
  S_i_t <- exp(-H_i_t)

  return(S_i_t)
}


#----------------------------------------------------------------------------------------
#' Simulate Event Times from a Time-Varying Covariates Survival Model
#'
#' Simulates event times from a survival model with time-varying covariates
#' using the probability integral transform. The function supports
#' proportional hazards (PH) and accelerated failure time (AFT) models
#' with parametric baseline hazards.
#'
#' For each individual \eqn{i}, a uniform random variable \eqn{U_i \sim \mathrm{Unif}(0,1)}
#' is generated. If the survival probability at the last observed time
#' \eqn{t_{\max,i}} satisfies
#' \deqn{S_i(t_{\max,i}) > U_i,}
#' the individual is right-censored at \eqn{t_{\max,i}}. Otherwise, the event
#' time \eqn{T_i} is obtained by solving
#' \deqn{S_i(t) = U_i}
#' for \eqn{t \in (0, t_{\max,i}]}, where \eqn{S_i(t)} is the individual-specific
#' survival function accounting for time-varying covariates.
#'
#' The survival function is evaluated via \code{\link{SPred_TVC}} and
#' \code{\link{SPred_TVC_i}}, ensuring consistency with the underlying
#' cumulative hazard specification.
#' @param n The number of observations to simulate, such that n is at most the number of unique IDs. 
#' @param seed Integer random seed for reproducibility.
#' @param df A data frame containing the longitudinal covariate information with:
#'   \itemize{
#'     \item `ID`: an identifier for each patient, potentially across multiple time points. 
#'     \item `time`: numeric vector of time points, strictly monotonically increasing within each ID.
#'   }
#'   Covariates are assumed to be piecewise constant between observation times.
#' @param chfun A function computing the baseline cumulative hazard,
#'   e.g. \code{chfun(time, ...)}.
#' @param hstr Character string specifying the hazard structure.
#'   Either \code{"PH"} for proportional hazards or \code{"AFT"} for
#'   accelerated failure time models.
#' @param theta Numeric vector of baseline hazard parameters. The length of
#'   \code{theta} determines whether a two- or three-parameter baseline is used.
#' @param beta Numeric vector of regression coefficients corresponding to the
#'   time-varying covariates.
#' @param `t_upper` & @param `t_lower`: two vectors of length equal to the 
#' number of observations in the data frame. 
#' @return A list with components:
#'   \itemize{
#'     \item \code{time}: numeric vector of simulated event or censoring times.
#'     \item \code{status}: event indicator (1 = event, 0 = right-censored).
#'   }
#'
#' @details
#' The simulation assumes that covariates are left-continuous and piecewise
#' constant over time. Event times are generated conditional on the observed
#' covariate history up to the last follow-up time for each individual.
#'
#' This function is suitable for simulation studies involving time-varying
#' covariates under parametric PH or AFT models.
#'
#' @seealso \code{\link{CH_TVC}}, \code{\link{SPred_TVC}}, \code{\link{SPred_TVC_i}}
#'
#' @export
sim_TVC <- function(n = NULL, seed, df, hfun, hstr, theta, beta, ID_nm = "ID", 
                    time_nm = "time", t_upper = Inf, t_lower = 0, n_nodes = 32,
                    gl_n = NA, gl_w = NA){
  
  set.seed(seed)
  if (NA %in% c(gl_n, gl_w)){
    gl = gauss_legendre(n_nodes)
    gl_n = gl$x
    gl_w = gl$w
  }
  if (is.null(n)) n <- length(unique(df[, ID_nm]))
  sim    <- rep(NA, n)
  if (length(t_upper) != n){ 
    t_upper = rep(t_upper, n)
  }
  if (length(t_lower) != n){
    t_lower = rep(t_lower, n)
  }
  ## Maximum follow-up times - construct initial upper bound. 
  times <- unlist(lapply(X = split(df, ~ df[,ID_nm]), FUN = function(x) max(x[, time_nm])),
                  use.names = F)
  id_list = sort(unique(df[, ID_nm]))
  ## Uniform draws
  #Construct bounds
  q_min = mapply(FUN = function(ind, x) SPred_TVC_i(df= df, i = ind, t = x, beta = beta, theta = theta, 
                      hfun = hfun, hstr = hstr, ID_nm = ID_nm, 
                      time_nm = time_nm, weights = 1), id_list, t_upper)
  q_max = mapply(FUN = function(ind, x) SPred_TVC_i(df= df, i = ind, t = x, beta = beta, theta = theta, 
                      hfun = hfun, hstr = hstr, ID_nm = ID_nm, 
                      time_nm = time_nm, weights = 1), id_list, t_lower)
  u <- runif(n, min = q_min, max = q_max)
  ## Event times
  for (i in seq_len(n)) {
    ##evaluate the analytical expression for t using uniroot
    rootfun <- function(t) {
      SPred_TVC_i(
        df    = df,
        i     = id_list[i],
        t     = t,
        beta  = beta,
        theta = theta,
        hfun = hfun,
        hstr  = hstr,
        ID_nm = ID_nm,
        time_nm = time_nm, 
        weights = 1, 
        gl_n = gl_n, 
        gl_w = gl_w
      ) - u[i]
    }
    #find t which solves S(t) = u
    sim[i] <- uniroot(rootfun, interval = c(0, times[i]), extendInt = "downX", tol = 1e-8)$root
    }
    
  return(sim)
}
#----------------------------------------------------------------------------------------
#' Maximum Likelihood Estimation for Parametric Hazard Models with Time-Varying Covariates
#'
#' @description
#' `HMLE_TVC()` fits parametric survival models in the presence of
#' **time-varying covariates**, using maximum likelihood estimation.
#'
#' The function supports:
#'
#' * **Proportional Hazards (PH)** models with time-varying covariates
#' * Fully parametric baseline hazards (2-parameter or 3-parameter)
#'
#' * **Accelerated Failure Time (AFT)** models with time-varying covariates
#' * Fully parametric baseline hazards (2-parameter or 3-parameter)
#'
#' The likelihood is constructed from the cumulative hazard differences across
#' observation intervals for each individual, using a counting-process representation.
#'
#' For each individual, the data must contain several rows:
#' one per time-varying covariate measurement, along with the corresponding time.
#'
#----------------------------------------------------------------------------------------
#' @param init    : initial point for optimisation step
#' under the parameterisation (log(scale), log(shape1), log(shape2), beta) for scale-shape1-shape2 models or
#' (mu, log(scale), beta) for log-location scale models.
#----------------------------------------------------------------------------------------
#' @param df
#' A data frame in **long format**, containing one row per individual per
#' covariate-measurement time. Required columns:
#'
#' * `ID` — individual identifier
#' * `time` — time at which the covariates are measured
#' * `des*` — covariate columns used in the model (e.g., `des1`, `des2`, …)
#'
#' The last row for each ID represents the individual's event/censoring time,
#' even if the event time does not coincide with a measurement time.
#'
#----------------------------------------------------------------------------------------
#' @param status vector of event indicators(1 = event; 0 = censored)
#' of length equal to the NUMBER OF ROWS in df. 
#----------------------------------------------------------------------------------------
#' @param hstr Hazard structure ("PH" or "AFT")
#----------------------------------------------------------------------------------------
#' @param dist    : distribution for the baseline hazard:
#'                 Power Generalised Weibull ("PGW")
#'                 Generalised Gamma ("GenGamma"))
#'                 Exponentiated Weibull ("EW")
#'                 Weibull ("Weibull")
#'                 Gamma ("Gamma")
#'                 LogNormal ("LogNormal")
#'                 LogLogistic ("LogLogistic")
#'
#----------------------------------------------------------------------------------------
#' @param method
#' Optimisation method for the likelihood.
#' Either `"nlminb"` or a valid `optim()` method.
#'
#' @param maxit
#' Maximum number of optimisation iterations.
#'
#----------------------------------------------------------------------------------------
#' @param weights
#' A FUNCTIONAL which allows for the evaluation of time-varying weights. This must be a function
#' of time, t and the patient id, id (so weight(t, id))
#----------------------------------------------------------------------------------------
#' @return
#' A list containing:
#'
#' * The full output from `optim()` or `nlminb()`
#' * The **negative log-likelihood function** used for optimisation
#' * A vector giving, for each ID, the cumulative hazard increments used in the likelihood
#'
#' Returned invisibly where appropriate.
#'
#----------------------------------------------------------------------------------------
#' @details
#'
#' ## Likelihood formulation for PH models
#'
#' For each individual \(i\), let
#' \(t_{i1} < t_{i2} < \cdots < t_{iK_i}\)
#' denote the *observation / measurement times*.
#'
#' The cumulative hazard contribution over interval \((t_{ij-1}, t_{ij})\) is:
#'
#' \deqn{
#' \Delta H_{ij}
#'   = \left[ H_0(t_{ij}) - H_0(t_{ij-1}) \right]
#'     \exp(x_{ij}^\top \beta),
#' }
#'
#' where \(x_{ij}\) is the vector of covariates measured at time \(t_{ij}\).
#'
#' The full log-likelihood is:
#'
#' \deqn{
#' \ell = \sum_i \left(
#'   - \sum_j \Delta H_{ij}
#'   + \delta_i \log \left[
#'        h_0(T_i) \exp(x_{iK}^\top \beta)
#'     \right]
#' \right),
#' }
#'
#' where:
#'
#' * \(\Delta H_{ij}\) comes from cumulative hazard increments
#' * \(T_i = t_{iK}\) is the final event or censoring time
#' * \(\delta_i\) is the event indicator
#' * hazard and cumulative hazard are computed based on `dist`
#'
#' The function internally:
#' 1. Splits the data by ID
#' 2. Computes cumulative hazard at all measurement times
#' 3. Computes increments \(\Delta H_{ij}\) for each ID
#' 4. Constructs the likelihood
#' 5. Optimises over \(\beta\) and baseline parameters
#'
#----------------------------------------------------------------------------------------
#' @section Data structure:
#' The input data frame must contain:
#'
#' * varying number of rows per ID
#' * strictly increasing `time` within each ID
#' * last row containing the event/censoring time
#'
#' @export
HMLE_TVC <-  function (init,
            df,
            status,
            hstr = NULL,
            dist = NULL,
            method = "Nelder-Mead",
            control = list(), 
            ID_nm = "ID", 
            time_nm = "time",
            weights = 1, 
            n_nodes = 32, 
            gl_n = NA, 
            gl_w = NA
)
  {
  if (NA %in% c(gl_n, gl_w)){
    gl = gauss_legendre(n_nodes)
    gl_n = gl$x
    gl_w = gl$w
  }
    df <- df[order(df[, ID_nm], df[, time_nm]),]  # ensure sorted
    colnames(df)[!(colnames(df) %in% c(ID_nm, time_nm) ) ] = 
      sapply(FUN = function(x) paste("des", x, sep = ""), X = as.character(seq_len((ncol(df)-2) ) ) )
    #... and the associated design matrix component. 
    dm_eles = grep("^des", colnames(df))
    status <- as.vector(as.logical(status))
    #get design matrix 
    des = as.matrix(df[, dm_eles])
    times.obs <- df[status, time_nm]
    des.obs <- des[status, ]
    ids.obs <- df[status, ID_nm]
    #weight component regularity step 
    if (!is.function(weights)){
      weights_no = weights
      weights = function(t, id) weights_no * (t >= 0)
    }
    #-------------------------------------------------------------------------------
    # PH
    #-------------------------------------------------------------------------------
    if (hstr == "PH") {
      if (dist == "PGW") {
        p <- ncol(des)
        log.lik <- function(par) {
          ae0 <- exp(par[1])
          be0 <- exp(par[2])
          ce0 <- exp(par[3])
          theta = c(ae0,be0,ce0)
          beta <- par[4:(3 + p)]
          # Hazard calculations
          x.beta <- des %*% beta
          x.beta.obs <- x.beta[status]
          exp.x.beta <- as.vector(exp(x.beta))
          exp.x.beta.obs <- exp.x.beta[status]
          #log-hazard component
          lhaz0 <- sum(weights(times.obs, ids.obs)* (hpgw(times.obs, ae0, be0, ce0, log = TRUE) +
            x.beta.obs))

          #cumulative hazard component
          df = cbind(df, CH_t = CH_TVC(
            df = df,
            beta = beta,
            theta = theta,
            hfun = hpgw,
            hstr = "PH",
            ID_nm = ID_nm, 
            time_nm = time_nm,
            weights = weights,  
            gl_n = gl_n, 
            gl_w = gl_w
          )[, "cum_hazard"])
          #we need the max. observed cum. hazard for each ID
          chaz0 <- as.vector(tapply(df$CH_t, df$ID, sum, na.rm = TRUE))

          # Negative log-likelihood
          val <- -sum(lhaz0) + sum(chaz0)

          return(val)
        }
      }
      if (dist == "EW") {
        p <- ncol(des)
        log.lik <- function(par) {
          ae0 <- exp(par[1])
          be0 <- exp(par[2])
          ce0 <- exp(par[3])
          theta = c(ae0,be0,ce0)
          beta <- par[4:(3 + p)]
          x.beta <- des %*% beta
          x.beta.obs <- x.beta[status]
          exp.x.beta <- as.vector(exp(x.beta))
          lhaz0 <- sum(weights(times.obs, ids.obs )* (hew(times.obs, ae0, be0, ce0, log = TRUE) +
            x.beta.obs))

          # Cumulative hazard calculations
          df = cbind(df, CH_t = CH_TVC(
            df = df,
            beta = beta,
            theta = theta,
            hfun = hew,
            hstr = "PH",
            ID_nm = ID_nm, 
            time_nm = time_nm,
            weights = weights, gl_n = gl_n, gl_w = gl_w
          )[, "cum_hazard"])

          # sum the max for each ID
          chaz0 <- sum(tapply(df$CH_t, df$ID, max, na.rm = TRUE))

          # Negative log-likelihood
          val <- -sum(lhaz0) + sum(chaz0)

          return(val)
        }
      }
      if (dist == "GenGamma") {
        p <- ncol(des)
        log.lik <- function(par) {
          ae0 <- exp(par[1])
          be0 <- exp(par[2])
          ce0 <- exp(par[3])
          theta = c(ae0,be0,ce0)
          beta <- par[4:(3 + p)]
          x.beta <- des %*% beta
          x.beta.obs <- x.beta[status]
          exp.x.beta <- as.vector(exp(x.beta))
          lhaz0 <- sum(weights(times.obs, ids.obs )* (hggamma(times.obs, ae0, be0, ce0, log = TRUE) +
            x.beta.obs))

          # Cumulative hazard calculations
          df = cbind(df, CH_t = CH_TVC(
            df = df,
            beta = beta,
            theta = theta,
            hfun = hggamma,
            hstr = "PH",
            ID_nm = ID_nm, 
            time_nm = time_nm,
            weights = weights, gl_n = gl_n, gl_w = gl_w
          )[, "cum_hazard"])

          # sum the max for each ID
          chaz0 <-sum(tapply(df[, "CH_t"], df[, ID_nm], tail, n = 1))

          # Negative log-likelihood
          val <- -sum(lhaz0) + sum(chaz0)

          return(val)
        }
      }
      if (dist == "LogNormal") {
        p <- ncol(des)
        log.lik <- function(par) {
          ae0 <- par[1]
          be0 <- exp(par[2])
          theta = c(ae0,be0)
          beta <- par[3:(2 + p)]
          x.beta <- des %*% beta
          x.beta.obs <- x.beta[status]
          exp.x.beta <- as.vector(exp(x.beta))
          lhaz0 <- sum(weights(times.obs, ids.obs )* (hlnorm(times.obs, ae0, be0, log = TRUE) +
            x.beta.obs))

          # Cumulative hazard calculations
          df = cbind(df, CH_t = CH_TVC(
            df = df,
            beta = beta,
            theta = theta, 
            hfun = hlnorm,
            hstr = "PH",
            ID_nm = ID_nm, 
            time_nm = time_nm,
            weights = weights, gl_n = gl_n, gl_w = gl_w
          )[, "cum_hazard"])

          # sum the max for each ID
          chaz0 <-sum(tapply(df[, "CH_t"], df[, ID_nm], tail, n = 1))
          # Negative log-likelihood
          val <- -sum(lhaz0) + sum(chaz0)

          return(val)
        }
      }
      if (dist == "LogLogistic") {
        p <- ncol(des)
        log.lik <- function(par) {
          ae0 <- par[1]
          be0 <- exp(par[2])
          theta = c(ae0,be0)
          beta <- par[3:(2 + p)]
          x.beta <- des %*% beta
          x.beta.obs <- x.beta[status]
          exp.x.beta <- as.vector(exp(x.beta))
          lhaz0 <- sum(weights(times.obs, ids.obs )* (hllogis(times.obs, ae0, be0, log = TRUE) +
            x.beta.obs))

          # Cumulative hazard calculations
          df = cbind(df, CH_t = CH_TVC(
            df = df,
            beta = beta,
            theta = theta,
            hfun = hllogis,
            hstr = "PH",
            ID_nm = ID_nm, 
            time_nm = time_nm,
            weights = weights, gl_n = gl_n, gl_w = gl_w
          )[, "cum_hazard"])

          # sum the max for each ID
          chaz0 <-sum(tapply(df[, "CH_t"], df[, ID_nm], tail, n = 1))

          # Negative log-likelihood
          val <- -sum(lhaz0) + sum(chaz0)


        }
      }
      if (dist == "Gamma") {
        p <- ncol(des)
        log.lik <- function(par) {
          ae0 <- exp(par[1])
          be0 <- exp(par[2])
          theta = c(ae0,be0)
          beta <- par[3:(2 + p)]
          x.beta <- des %*% beta
          x.beta.obs <- x.beta[status]
          exp.x.beta <- as.vector(exp(x.beta))
          lhaz0 <- sum(weights(times.obs, ids.obs )*( hgamma(times.obs, ae0, be0, log = TRUE) +
            x.beta.obs))

          # Cumulative hazard calculations
          df = cbind(df, CH_t = CH_TVC(
            df = df,
            beta = beta,
            theta = theta,
            hfun = hgamma,
            hstr = "PH",
            ID_nm = ID_nm, 
            time_nm = time_nm,
            weights = weights, gl_n = gl_n, gl_w = gl_w
          )[, "cum_hazard"])

          # sum the max for each ID
          chaz0 <-sum(tapply(df[, "CH_t"], df[, ID_nm], tail, n = 1))

          # Negative log-likelihood
          val <- -sum(lhaz0) + sum(chaz0)

          return(val)
        }
      }
      if (dist == "Weibull") {
        p <- ncol(des)
        log.lik <- function(par) {
          ae0 <- exp(par[1])
          be0 <- exp(par[2])
          theta = c(ae0,be0)
          beta <- par[3:(2 + p)]
          x.beta <- des %*% beta
          x.beta.obs <- x.beta[status]
          exp.x.beta <- as.vector(exp(x.beta))
          lhaz0 <- sum(weights(times.obs, ids.obs )* (hweibull(times.obs, ae0, be0, log = TRUE) +
            x.beta.obs))

          # Cumulative hazard calculations
          df = cbind(df, CH_t = CH_TVC(
            df = df,
            beta = beta,
            theta = theta,
            hfun = hweibull,
            hstr = "PH",
            ID_nm = ID_nm, 
            time_nm = time_nm,
            weights = weights, gl_n = gl_n, gl_w = gl_w
          )[, "cum_hazard"])

          # sum the max for each ID
          chaz0 <-sum(tapply(df[, "CH_t"], df[, ID_nm], tail, n = 1))

          # Negative log-likelihood
          val <- -sum(lhaz0) + sum(chaz0)

          return(val)
        }
      }
    }
    #-------------------------------------------------------------------------------
    # AFT
    #-------------------------------------------------------------------------------
    if (hstr == "AFT") {
      if (dist == "PGW") {
        p <- ncol(des)
        log.lik <- function(par) {
          ae0 <- exp(par[1])
          be0 <- exp(par[2])
          ce0 <- exp(par[3])
          theta = c(ae0,be0,ce0)
          beta <- par[4:(3 + p)]
          x.beta <- des %*% beta
          x.beta.obs <- x.beta[status]
          exp.x.beta <- as.vector(exp(x.beta))
          exp.x.beta.obs <- exp.x.beta[status]
          lhaz0 <- sum(weights(times.obs, ids.obs )* (hpgw(times.obs * exp.x.beta.obs, ae0,
                        be0, ce0, log = TRUE) + x.beta.obs))

          # Cumulative hazard calculations
          df = cbind(df, CH_t = CH_TVC(
            df = df,
            beta = beta,
            theta = theta,
            hfun = hpgw,
            hstr = "AFT",
            ID_nm = ID_nm, 
            time_nm = time_nm,
            weights = weights, gl_n = gl_n, gl_w = gl_w
          )[, "cum_hazard"])

          # sum the max for each ID
          chaz0 <-sum(tapply(df[, "CH_t"], df[, ID_nm], tail, n = 1))

          # Negative log-likelihood
          val <- -sum(lhaz0) + sum(chaz0)

          return(val)
        }
      }
      if (dist == "EW") {
        p <- ncol(des)
        log.lik <- function(par) {
          ae0 <- exp(par[1])
          be0 <- exp(par[2])
          ce0 <- exp(par[3])
          theta = c(ae0,be0,ce0)
          beta <- par[4:(3 + p)]
          x.beta <- des %*% beta
          x.beta.obs <- x.beta[status]
          exp.x.beta <- as.vector(exp(x.beta))
          exp.x.beta.obs <- exp.x.beta[status]
          lhaz0 <- sum(weights(times.obs, ids.obs )* (hew(times.obs * exp.x.beta.obs, ae0,
                       be0, ce0, log = TRUE) + x.beta.obs))

          # Cumulative hazard calculations
          df = cbind(df, CH_t = CH_TVC(
            df = df,
            beta = beta,
            theta = theta,
            hfun = hew,
            hstr = "AFT",
            ID_nm = ID_nm, 
            time_nm = time_nm,
            weights = weights, gl_n = gl_n, gl_w = gl_w
          )[, "cum_hazard"])

          # sum the max for each ID
          chaz0 <-sum(tapply(df[, "CH_t"], df[, ID_nm], tail, n = 1))
          
          # Negative log-likelihood
          val <- -sum(lhaz0) + sum(chaz0)

          return(val)
        }
      }
      if (dist == "GenGamma") {
        p <- ncol(des)
        log.lik <- function(par) {
          ae0 <- exp(par[1])
          be0 <- exp(par[2])
          ce0 <- exp(par[3])
          theta = c(ae0,be0,ce0)
          beta <- par[4:(3 + p)]
          x.beta <- des %*% beta
          x.beta.obs <- x.beta[status]
          exp.x.beta <- as.vector(exp(x.beta))
          exp.x.beta.obs <- exp.x.beta[status]
          lhaz0 <- sum(weights(times.obs, ids.obs )* (hggamma(times.obs * exp.x.beta.obs,
                           ae0, be0, ce0, log = TRUE) + x.beta.obs))

          # Cumulative hazard calculations
          df = cbind(df, CH_t = CH_TVC(
            df = df,
            beta = beta,
            theta = theta,
            hfun = hggamma,
            hstr = "AFT",
            ID_nm = ID_nm, 
            time_nm = time_nm,
            weights = weights, gl_n = gl_n, gl_w = gl_w
          )[, "cum_hazard"])

          # sum the max for each ID
          chaz0 <-sum(tapply(df[, "CH_t"], df[, ID_nm], tail, n = 1))

          # Negative log-likelihood
          val <- -sum(lhaz0) + sum(chaz0)

          return(val)
        }
      }
      if (dist == "LogNormal") {
        p <- ncol(des)
        log.lik <- function(par) {
          ae0 <- par[1]
          be0 <- exp(par[2])
          theta = c(ae0,be0)
          beta <- par[3:(2 + p)]
          x.beta <-  des %*% beta
          x.beta.obs <- x.beta[status]
          exp.x.beta <- as.vector(exp(x.beta))
          exp.x.beta.obs <- exp.x.beta[status]
          #note that because we have length(t) == length(id), we DON'T need to use mapply!

          lhaz0 <- sum(weights(t = times.obs, id = ids.obs) * (hlnorm(times.obs * exp.x.beta.obs, ae0,
                          be0, log = TRUE) + x.beta.obs))
          #print(lhaz0)
          # Cumulative hazard calculations
          df = cbind(df, CH_t = CH_TVC(
            df = df,
            beta = beta,
            theta = theta,
            hfun = hlnorm,
            hstr = "AFT",
            ID_nm = ID_nm, 
            time_nm = time_nm,
            weights = weights, gl_n = gl_n, gl_w = gl_w
          )[, "cum_hazard"])

          # sum the max for each ID
          chaz0 <-sum(tapply(df[, "CH_t"], df[, ID_nm], tail, n = 1))
          # Negative log-likelihood
          val <- -sum(lhaz0) + sum(chaz0)
  
          return(val)
        }
      }
      if (dist == "LogLogistic") {
        p <- ncol(des)
        log.lik <- function(par) {
          ae0 <- par[1]
          be0 <- exp(par[2])
          theta = c(ae0,be0)
          beta <- par[3:(2 + p)]
          x.beta <- des %*% beta
          x.beta.obs <- x.beta[status]
          exp.x.beta <- as.vector(exp(x.beta))
          exp.x.beta.obs <- exp.x.beta[status]
          lhaz0 <- sum(weights(times.obs, ids.obs )* (hllogis(times.obs * exp.x.beta.obs,
                           ae0, be0, log = TRUE) + x.beta.obs))

          # Cumulative hazard calculations
          df[, "CH_t"] <- CH_TVC(
            df = df,
            beta = beta,
            theta = theta,
            hfun = hllogis,
            hstr = "AFT",
            ID_nm = ID_nm, 
            time_nm = time_nm,
            weights = weights, gl_n = gl_n, gl_w = gl_w
          )[, "cum_hazard"]

          # split by ID
          lst <- split(df, df$ID)

          # sum the max for each ID
          chaz0 <-sum(tapply(df[, "CH_t"], df[, ID_nm], tail, n = 1))

          # Negative log-likelihood
          val <- -sum(lhaz0) + sum(chaz0)

          return(val)
        }
      }
      if (dist == "Gamma") {
        p <- ncol(des)
        log.lik <- function(par) {
          ae0 <- exp(par[1])
          be0 <- exp(par[2])
          theta = c(ae0,be0)
          beta <- par[3:(2 + p)]
          x.beta <- des %*% beta
          x.beta.obs <- x.beta[status]
          exp.x.beta <- as.vector(exp(x.beta))
          exp.x.beta.obs <- exp.x.beta[status]
          lhaz0 <- sum(weights(times.obs, ids.obs )* (hgamma(times.obs * exp.x.beta.obs, ae0,
                          be0, log = TRUE) + x.beta.obs))

          # Cumulative hazard calculations
          df = cbind(df, CH_t = CH_TVC(
            df = df,
            beta = beta,
            theta = theta,
            hfun = hgamma,
            hstr = "AFT",
            ID_nm = ID_nm, 
            time_nm = time_nm,
            weights = weights, gl_n = gl_n, gl_w = gl_w
          )[, "cum_hazard"])

          # sum the max for each ID
          chaz0 <-sum(tapply(df[, "CH_t"], df[, ID_nm], tail, n = 1))

          # Negative log-likelihood
          val <- -sum(lhaz0) + sum(chaz0)

          return(val)
        }
      }
      if (dist == "Weibull") {
        p <- ncol(des)
        log.lik <- function(par) {
          ae0 <- exp(par[1])
          be0 <- exp(par[2])
          theta = c(ae0,be0)
          beta <- par[3:(2 + p)]
          x.beta <- des %*% beta
          x.beta.obs <- x.beta[status]
          exp.x.beta <- as.vector(exp(x.beta))
          exp.x.beta.obs <- exp.x.beta[status]
          lhaz0 <- sum(weights(times.obs, ids.obs )* (hweibull(times.obs * exp.x.beta.obs,
                            ae0, be0, log = TRUE) + x.beta.obs))

          # Cumulative hazard calculations
          df = cbind(df, CH_t = CH_TVC(
            df = df,
            beta = beta,
            theta = theta,
            hfun = hweibull,
            hstr = "AFT",
            ID_nm = ID_nm, 
            time_nm = time_nm,
            weights = weights, gl_n = gl_n, gl_w = gl_w
          )[, "cum_hazard"])
          # sum the last for each ID
          chaz0 <-sum(tapply(df[, "CH_t"], df[, ID_nm], tail, n = 1))
          # Negative log-likelihood
          val <- -sum(lhaz0) + sum(chaz0)

          return(val)
        }
      }
    }
    # Optimisation step
    if (method != "nlminb") {
      OPT <- optim(init,
                   log.lik,
                   control = list(maxit = maxit),
                   method = method)
    }
    if (method == "nlminb") {
      OPT <- nlminb(init, log.lik, control = control)
    }
    OUT <- list(log_lik = log.lik, OPT = OPT)
    return(OUT)
}



