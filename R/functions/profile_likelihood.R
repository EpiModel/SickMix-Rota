# Profile likelihood: the full contents of R/ProfLike.R, followed by
# profile_orginal_scale from R/helper_functions.R (Kayoko Shioda, 11/19/26).

# Profile Likelihood Generator
# Marisa Eisenberg (marisae@umich.edu) - 6-24-17

# Input definitions
# params = row vector of starting parameters (all, including the one to be profiled)
# profparam = index within params for the parameter to be profiled
#   ---reminder to make this allow you to pass the name instead later on
# costfun = cost function for the model - should include params, times, and data as arguments.
#   Note costfun doesn't need to be specially set up for fixing the profiled parameter, 
#   it's just the regular function you would use to estimate all the parameters
#   (it will get reworked to fix one of them inside ProfLike)
# times, data = data set (times & values, or whatever makes sense)
#   ---possibly change this so it's included in costfun and not a separate set of inputs? Hmm.
# perrange = the percent/fraction range to profile the parameter over (default is 0.5)
# numpoints = number of points to profile at in each direction (default is 10)

# Output
# A list with:
#   - profparvals: the values of the profiled parameter that were used
#   - fnvals: the cost function value at each profiled parameter value
#   - convergence: the convergence value at each profiled parameter value
#   - paramestvals: the estimates of the other parameters at each profiled parameter value

# ProfLike_test2 <- function(params, profindex, costfun, times, data,
#                      perrange = 0.5, numpoints = 10,
#                      profparvals = NULL) {
#   
#   fixcostfun <- function(shortparams, profparam, profindex, times, data, costfun) {
#     paramstemp <- append(shortparams, profparam, after = (profindex - 1))
#     costfun(params = paramstemp, times = times, data = data)
#   }
#   
#   # -----------------------------
#   # Case 1: DEFAULT grid (original code)
#   # -----------------------------
#   if (is.null(profparvals)) {
#     
#     profrangeDown <- seq(params[profindex], params[profindex] * (1 - perrange), length.out = numpoints)
#     profrangeUp   <- seq(params[profindex], params[profindex] * (1 + perrange), length.out = numpoints)
#     profrange     <- cbind(profrangeDown, profrangeUp)
#     
#     currfvals  <- numeric(2 * numpoints)
#     currparams <- matrix(NA_real_, 2 * numpoints, length(params))
#     currflags  <- integer(2 * numpoints)
#     colnames(currparams) <- names(params)
#     
#     cat("Starting profile...\n")
#     for (i in 1:2) {
#       shortparams <- params[-profindex]
#       for (j in 1:numpoints) {
#         cat(i, j, "\n")
#         res <- optim(shortparams, fn = fixcostfun,
#                      profparam = profrange[j, i], profindex = profindex,
#                      times = times, data = data, costfun = costfun,
#                      method = "Nelder-Mead")
#         shortparams <- res$par
#         idx <- j + numpoints * (i - 1)
#         currfvals[idx] <- res$value
#         currflags[idx] <- res$convergence
#         currparams[idx, ] <- append(res$par, profrange[j, i], after = profindex - 1)
#       }
#     }
#     
#     # reorder for nice left->right plotting
#     prof_out <- c(profrangeDown[numpoints:1], profrangeUp)
#     f_out    <- c(currfvals[numpoints:1], currfvals[(numpoints + 1):(2 * numpoints)])
#     fl_out   <- c(currflags[numpoints:1], currflags[(numpoints + 1):(2 * numpoints)])
#     p_out    <- rbind(currparams[numpoints:1, , drop = FALSE],
#                       currparams[(numpoints + 1):(2 * numpoints), , drop = FALSE])
#     
#     return(list(profparvals = prof_out, fnvals = f_out, convergence = fl_out, paramestvals = p_out))
#   }
#   
#   # -----------------------------
#   # Case 2: CUSTOM grid supplied (profparvals)
#   # -----------------------------
#   profrange <- sort(as.numeric(profparvals))
#   # warm-start: start near MLE, go left, then go right
#   mle_val <- params[profindex]
#   k <- which.min(abs(profrange - mle_val))
#   left  <- rev(profrange[1:k])
#   right <- if (k < length(profrange)) profrange[(k + 1):length(profrange)] else numeric(0)
#   run_seq <- c(left, right)
#   
#   n <- length(run_seq)
#   currfvals  <- numeric(n)
#   currparams <- matrix(NA_real_, n, length(params))
#   currflags  <- integer(n)
#   colnames(currparams) <- names(params)
#   
#   cat("Starting profile...\n")
#   shortparams <- params[-profindex]
#   for (j in seq_len(n)) {
#     cat("1", j, "\n")
#     res <- optim(shortparams, fn = fixcostfun,
#                  profparam = run_seq[j], profindex = profindex,
#                  times = times, data = data, costfun = costfun,
#                  method = "Nelder-Mead")
#     shortparams <- res$par
#     currfvals[j] <- res$value
#     currflags[j] <- res$convergence
#     currparams[j, ] <- append(res$par, run_seq[j], after = profindex - 1)
#   }
#   
#   # reorder output by profiled parameter for plotting
#   o <- order(run_seq)
#   return(list(profparvals = run_seq[o],
#               fnvals = currfvals[o],
#               convergence = currflags[o],
#               paramestvals = currparams[o, , drop = FALSE]))
# }


ProfLike = function(params,profindex,costfun,times,data,perrange=0.5,numpoints=10,
                    profparvals = NULL){
  
  # Setup
  if (is.null(profparvals)) {
    # split into up and down so we can use last fitted value as starting value for next run
    profrangeDown = seq(params[profindex],params[profindex]*(1-perrange),length.out = numpoints)
    profrangeUp = seq(params[profindex],params[profindex]*(1+perrange),length.out = numpoints)
    profrange = cbind(profrangeDown, profrangeUp)
    
    #Make holders for all the cost function values, params, and convergence flags
    currfvals = numeric(2*numpoints)
    currparams = matrix(NA,2*numpoints,length(params))
    currflags = numeric(2*numpoints)
    currfvals1 = NULL
    
  }else {
    profrange_vec <- sort(as.numeric(profparvals))
    numpoints     <- length(profrange_vec)
    
    #Make holders for all the cost function values, params, and convergence flags
    currfvals = numeric(numpoints)
    currparams = matrix(NA,numpoints,length(params))
    currflags = numeric(numpoints)
    currfvals1 = numeric(numpoints) # NLL after the first Nelder-Mead call
  }
  
  
  # Make a little wrapper around costfun so that it's only fitting the non-profiled parameters
  fixcostfun = function(shortparams,profparam,profindex,times,data,costfun){
    paramstemp = append(shortparams,profparam,after=(profindex-1))
    costfun(params=paramstemp,times=times,data=data)
  }
  # Loop over all values for the profiled parameter and fit the remaining parameter
  print("Starting profile...")
  
  if (is.null(profparvals)) {
    for (i in 1:2){
      shortparams = params[-profindex]
      for (j in 1:numpoints){
        print(c(i,j)) # track progress
        res = optim(shortparams,fn=fixcostfun,profparam=profrange[j,i],profindex=profindex,times=times,data=data,costfun=costfun,method='Nelder-Mead')
        shortparams = res$par #save current fitted params as starting values for next round
        currfvals[j+numpoints*(i-1)] = res$value
        currflags[j+numpoints*(i-1)] = res$convergence
        currparams[j+numpoints*(i-1),] = append(res$par,profrange[j,i],after=profindex-1)  #recording the  full set of params (even though it includes the profparam), to make it easier to just run the model with the profile output after ProfLike is done (i.e. you don't have to recombine the profiled param with the rest to run the model)
      }
    }
  }else{
    shortparams = params[-profindex]
    for (j in 1:numpoints){
      print(j) # track progress
      res = optim(shortparams,fn=fixcostfun,profparam=profrange_vec[j],profindex=profindex,times=times,data=data,costfun=costfun,method='Nelder-Mead')
      # Restart once from the first solution with a fresh simplex, as in
      # 01-fit_mle.R. beta_0 and phi are strongly correlated at the MLE, and
      # one Nelder-Mead call can stop short along that ridge, which leaves the
      # profile jagged. fnvals_call1 keeps the first call's NLL for checking.
      currfvals1[j] = res$value
      res = optim(res$par,fn=fixcostfun,profparam=profrange_vec[j],profindex=profindex,times=times,data=data,costfun=costfun,method='Nelder-Mead')
      shortparams = res$par #save current fitted params as starting values for next round
      currfvals[j] = res$value
      currflags[j] = res$convergence
      currparams[j,] = append(res$par,profrange_vec[j],after=profindex-1)  #recording the  full set of params (even though it includes the profparam), to make it easier to just run the model with the profile output after ProfLike is done (i.e. you don't have to recombine the profiled param with the rest to run the model)
    }
  }
  
  if (is.null(profparvals)) {
    # clean up the lists so they go in nice order for returning
    profrange = c(profrangeDown[numpoints:1],profrangeUp)
    currfvals = c(currfvals[numpoints:1],currfvals[(numpoints+1):(2*numpoints)])
    currflags = c(currflags[numpoints:1],currflags[(numpoints+1):(2*numpoints)])
    
    names(currparams)[profindex] = names(params)[profindex]
    # original: currparams = rbind(currparams[numpoints:1],currparams[(numpoints+1):(2*numpoints)])
    # current:
    currparams = rbind(
      currparams[numpoints:1, , drop = FALSE],
      currparams[(numpoints+1):(2*numpoints), , drop = FALSE]
    )
    colnames(currparams) <- names(params)
    
  }else{
    profrange <- profrange_vec
    
    names(currparams)[profindex] <- names(params)[profindex]
    
    o <- order(profrange)
    profrange <- profrange[o]
    currfvals <- currfvals[o]
    currfvals1 <- currfvals1[o]
    currflags <- currflags[o]
    currparams <- currparams[o, , drop = FALSE]
    colnames(currparams) <- names(params)
  }
  output = list("profparvals"=profrange,"fnvals"=currfvals,"convergence"=currflags,"paramestvals"=currparams,"fnvals_call1"=currfvals1)
}

# original script
# ProfLike = function(params,profindex,costfun,times,data,perrange=0.5,numpoints=10){
# 
#   # Setup
#   # split into up and down so we can use last fitted value as starting value for next run
#   profrangeDown = seq(params[profindex],params[profindex]*(1-perrange),length.out = numpoints)
#   profrangeUp = seq(params[profindex],params[profindex]*(1+perrange),length.out = numpoints)
#   profrange = cbind(profrangeDown, profrangeUp)
# 
#   #Make holders for all the cost function values, params, and convergence flags
#   currfvals = numeric(2*numpoints)
#   currparams = matrix(NA,2*numpoints,length(params))
#   currflags = numeric(2*numpoints)
# 
#   # Make a little wrapper around costfun so that it's only fitting the non-profiled parameters
#   fixcostfun = function(shortparams,profparam,profindex,times,data,costfun){
#     paramstemp = append(shortparams,profparam,after=(profindex-1))
#     costfun(params=paramstemp,times=times,data=data)
#   }
#   # Loop over all values for the profiled parameter and fit the remaining parameter
#   print("Starting profile...")
#   for (i in 1:2){
#     shortparams = params[-profindex]
#     for (j in 1:numpoints){
#       print(c(i,j)) # track progress
#       res = optim(shortparams,fn=fixcostfun,profparam=profrange[j,i],profindex=profindex,times=times,data=data,costfun=costfun,method='Nelder-Mead')
#       shortparams = res$par #save current fitted params as starting values for next round
#       currfvals[j+numpoints*(i-1)] = res$value
#       currflags[j+numpoints*(i-1)] = res$convergence
#       currparams[j+numpoints*(i-1),] = append(res$par,profrange[j,i],after=profindex-1)  #recording the  full set of params (even though it includes the profparam), to make it easier to just run the model with the profile output after ProfLike is done (i.e. you don't have to recombine the profiled param with the rest to run the model)
#     }
#   }
# 
#   # clean up the lists so they go in nice order for returning
#   profrange = c(profrangeDown[numpoints:1],profrangeUp)
#   currfvals = c(currfvals[numpoints:1],currfvals[(numpoints+1):(2*numpoints)])
#   currflags = c(currflags[numpoints:1],currflags[(numpoints+1):(2*numpoints)])
# 
#   names(currparams)[profindex] = names(params)[profindex]
#   currparams = rbind(currparams[numpoints:1],currparams[(numpoints+1):(2*numpoints)])
#   output = list("profparvals"=profrange,"fnvals"=currfvals,"convergence"=currflags,"paramestvals"=currparams)
# }
# 

# helper function
costfun <- function(params, times, data) {
  params <- as.numeric(params)
  if (length(params) != length(par_names)) {
    stop("params length mismatch: got ", length(params), " expected ", length(par_names))
  }
  names(params) <- par_names
  
  likl_function(
    params = params,                 # transformed scale vector (log/expit etc.)
    observed_incidence = data,        # ProfLike passes this as `data`
    times = times,
    xstart = start_compart                  # read from environment
  )
}


# assume columns correspond to: beta_0, phi, amplitude, disperse_par
profile_orginal_scale <- function(mat_trans){
par_names <- c("beta_0","phi","amplitude","disperse_par")

colnames(mat_trans) <- par_names

mat_orig <- mat_trans
for (nm in par_names) {
  mat_orig[, nm] <- to_orig(mat_trans[, nm], nm)
}
mat_orig
}
