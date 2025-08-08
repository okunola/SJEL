# Read the CSV file
data = read.csv("/Users/deborah/Documents/Bayesian project/project data.csv")
head(data)

# Subset data for benign and malignant groups
benign <- data$radius_mean[data$diagnosis == 'B']
malign <- data$radius_mean[data$diagnosis == 'M']

# Display lengths of the subsets
length(benign)
length(malign)

# Histogram before log transformation
par(mfrow = c(2, 2))
hist(benign, 50, main = "Benign Cancer before log transformation", col = "black", xlab = 'radius')
hist(malign, 50, main = "Malignant Cancer before log transformation", col = "red", xlab = 'radius')

# Log transformation
benign <- log(benign)
malign <- log(malign)

# Histogram after log transformation
hist(benign, 50, main = "Benign cancer after log transformation", col = "black", xlab = 'radius')
hist(malign, 50, main = "Malignant cancer after log transformation", col = "red", xlab = 'radius')

# Calculate mean for benign and malignant groups
mean(benign)
mean(malign)

# Calculate sd for benign and malignant groups
sd(benign)
sd(malign)

# Calculate variance for benign and malignant groups
var(benign)
var(malign)

# Likelihood Function
like <- function(th) {
  mu1 <- th[1]; sig1 <- th[2]; mu2 <- th[3]; sig2 <- th[4]
  prod(dnorm(benign, mean = mu1, sd = sig1)) * prod(dnorm(malign, mean = mu2, sd = sig2))
}

# Prior Distribution
Prior <- function(th) {
  mu1 <- th[1]; sig1 <- th[2]; mu2 <- th[3]; sig2 <- th[4]
  if (sig1 <= 0 | sig2 <= 0) return(0)
  dnorm(mu1,2.485875, 0.1516604) * dnorm(mu2, 2.843529, 0.1824263) * dexp(sig1, rate = 1 / 2.485875) * dexp(sig2, rate = 1 / 2.843529)
}

# Posterior
posterior <- function(th) { Prior(th) * like(th) }

# Starting values
mu1 <- 2.485875; sig1 <- 0.1516604; mu2 <- 2.843529; sig2 <- 0.1824263
th0 <- c(mu1, sig1, mu2, sig2)

# Number of iterations
nit <- 1000000

# Matrix to store results
results <- matrix(0, nrow = nit, ncol = 4)
th <- th0
results[1, ] <- th0

# MCMC simulation
for (it in 2:nit) {
  Cand <- th + rnorm(4, sd = 0.0002)
  ratio <- posterior(Cand) / posterior(th)
  if (runif(1) < ratio) th <- Cand
  results[it, ] <- th
}

# Plotting results
par(mfrow = c(4, 1))
plot(results[, 1], main = "Trace Plot for mu1")
plot(results[, 2], main = "Trace Plot for sigma1")
plot(results[, 3], main = "Trace Plot for mu2")
plot(results[, 4], main = "Trace Plot for sigma2")

# Extracting results
mu1s <- results[, 1]
sig1s <- results[, 2]
mu2s <- results[, 3]
sig2s <- results[, 4]

par(mfrow = c(1, 2))
plot(mu1s - mu2s, main = "Plot of mu1s-mu2s")
plot(sig1s - sig2s, main = "Plot of sig1s-sig2s")

# Histograms
hist(mu1s - mu2s, main = "Histogram of mu1s-mu2s")
hist(sig1s - sig2s, main = "Histogram of sig1s-sig2s")

# Calculate means
mean(mu1s - mu2s < 0)
mean(sig1s - sig2s < 0)

# Close plotting device
dev.off()
