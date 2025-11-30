#
#     R-code to generate data for F79MA Assignment 1.  This code MUST be
#     placed at the start of your own R-script.  You must edit
#     the argument to the set.seed( ) function to fit your own
#     registration number
#
#     Please also ensure you have created all required variables 
#     (Quantity1, Quantity2, Quantity3, Quantity4, Quantity5, 
#     Quantity6, Quantity7, Quantity8, Quantity9, Quantity10) 
#     and include code for all of your plots
#
RNGkind(sample.kind = "Rejection")
set.seed(0287) ## Change this number
#
My_theta <- runif(1)
if (My_theta < 0.01){ # ensure My_theta at least 0.01
  My_theta <- 0.01
}
if (My_theta > 0.99){ # ensure My_theta at most 0.99
  My_theta <- 0.99
}
#
#     Generate pseudorandom data for Parts 1 and 2
#
n <- 100  # size of each sample
m <- 1000 # number of samples
# generate m*n U(0,1) sample
u <- runif(n*m,-0.5, 0.5) 
# generate samples for my distribution using inverse transform method
x<- My_theta - sign(u) * log(1 - 2*abs(u))
samples <- matrix(x, nrow = m, ncol = n)
#
#####################################################################
# Please insert your R code after this line
#####################################################################
# create variable for first sample from matrix, just for reference going forward
first_sample_vector <- samples[1, ]

# MLE is the median, so take median of first row/first simulated sample
Quantity1 <- median(first_sample_vector) # median of first sample

# First we create the log likelihood function
log_likelihood_func <- function(theta){   # where theta is the parameter
  
  return(-n * log(2) - sum(abs(first_sample_vector - theta)))
} 

# Then subbing in the MLE into the log-likelihood function
Quantity2 <- log_likelihood_func(Quantity1) 

# Create a vector ordering 100 data points from the first sample, evenly spaced out
theta_values <- seq(min(first_sample_vector), max(first_sample_vector), length.out = 100)

# Empty vector to store log-likelihood values for each "theta"
log_likelihood_values <- numeric(length(theta_values))

# Calculate log-likelihood for each "theta" value
for (i in 1:length(log_likelihood_values)) {
  log_likelihood_values[i] <- log_likelihood_func(theta_values[i])
}
# Plot to show log-likelihood function, notice MLE is consistent with Quantity1
plot(theta_values, log_likelihood_values, type = 'l', col = "chocolate4",
     main = "Graph of Log-Likelihood Function", 
     xlab = expression(theta), ylab = 'Log-Likelihood')

# confidence intervals
confidence_level_quantile <- qnorm(0.95, 0, 1)

# 1 / I(theta)
inverse_information <- 1 / length(first_sample_vector)

# Asymptotic normality of the MLE

# Lower bound
Quantity3 <- Quantity1 - (confidence_level_quantile * sqrt(inverse_information))

# Upper bound
Quantity4 <- Quantity1 + (confidence_level_quantile * sqrt(inverse_information))

# Asymptotic distribution of likelihood-ratio statistic

# Create the deviance function
deviance_func <- function(theta){
  2 * (log_likelihood_func(Quantity1) - log_likelihood_func(theta))
}

# Threshold for 90% CI
thresh <- qchisq(0.9, 1)

# Create a sequence of theta values around the MLE
# The same as theta_values 
theta_seq <- seq(min(first_sample_vector), max(first_sample_vector), length.out = 100)

# Vector to store deviance values
dev <- numeric(length(theta_seq))

# Compute deviance for each "theta"
for (i in 1:length(theta_seq)) {
  dev[i] <- deviance_func(theta_seq[i])
}

# theta values where deviance < threshold
theta_ci <- theta_seq[dev < thresh]

# End points for 90% CI

# Lower bound
Quantity5 <- theta_ci[1]

# Upper bound
Quantity6 <- theta_ci[length(theta_ci)]

# We will create a vector to store the median for each random sample
theta_hat <- numeric(m)

# for loop to place medians(MLE) into the vector 
for(i in 1:m){
  theta_hat[i] = median(samples[i, ])
}

# Bias
Quantity7 <- mean(theta_hat - My_theta)

# Variance
Quantity8 <- var(theta_hat)

# MSE
Quantity9 <- mean((theta_hat - My_theta)^2)

# CRLB

# Fisher information for one observation from our PDF
Information_theta <- 1

# Formula for CRLB
CRLB <- 1 / (n * Information_theta)
Quantity10 <- CRLB

# below we will plot what happens as n increases
n_levels <- c(100, 200, 500, 750, 1000, 2500, 5000, 10000)  # different values for increasing n

# Empty vectors to place values
bias_vector <- numeric(length(n_levels))
var_vector  <- numeric(length(n_levels))
mse_vector  <- numeric(length(n_levels))

# Loop along the values of increasing n, the rest is basically the same as the given code
for (i in seq_along(n_levels)){
  n2 = n_levels[i]
  
  # generate m*n U(0,1) sample
  u = runif(n2 * m, -0.5, 0.5)
  # generate samples for my distribution using inverse transform method
  x = My_theta - sign(u) * log(1 - 2 * abs(u))
  samples2 = matrix(x, nrow = m, ncol = n2)
  
  # Compute MLE for each sample
  mle_estimates <- numeric(m)
  
  for (j in 1:m){
    mle_estimates[j] <- median(samples2[j, ])
  }
  
  # fill empty vectors with calculated results
  bias_vector[i] <- mean(mle_estimates) - My_theta
  var_vector[i]  <- var(mle_estimates)
  mse_vector[i]  <- bias_vector[i]^2 + var_vector[i]
}

# Plots
plot(n_levels, bias_vector, type='l', col='darkslategrey',
     main='Bias of MLE as Sample Size Increases',
     xlab='n', ylab='Bias')

plot(n_levels, var_vector, type='l', col='darkred',
     main='Variance of MLE as Sample Size Increases',
     xlab='n', ylab='Variance')

plot(n_levels, mse_vector, type='l', col='darkgreen',
     main='MSE of MLE as Sample Size Increases',
     xlab='n', ylab='MSE')

