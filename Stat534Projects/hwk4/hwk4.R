posterior <- function(x, y, betaMode){
  m <- betaMode[1]+betaMode[2]*x;
  pI <- exp(m)/(1+exp(m));
  aux <- y*log(pI)+(1-y)*log(1-pI);
  val <- -log(2*pi)-(1/2)*(betaMode[1]^2+betaMode[2]^2) + sum(aux);
  return(val);
}

hessian <- function(pI, x){
  h1 <- sum(pI*(1-pI));
  h2 <- sum(pI*(1-pI)*x);
  h3 <- sum(pI*(1-pI)*x^2);
  hessian <- matrix(c(h1, h2, h2, h3), nrow = 2, byrow = TRUE);
  return (hessian);
}

newtonRaphsonMode <- function(response, explanatory, data){
  x <- data[, explanatory];
  y <- data[, response];
  betaMode <- c(0, 0);
  bool <- TRUE;
  aux <- betaMode[1]+betaMode[2]*x;
  pI <- exp(aux)/(1+exp(aux));
  
  while(bool){
    val1 <- y-pI-betaMode[1];
    val2 <- y*x-pI*x+betaMode[2];
    gradL <- c(val1, val2);
    
    hessianInv <- solve(hessian(pI, x));
    
    betaMode2 <- betaMode-hessianInv%*%gradL;
    if(abs(betaMode-betaMode2)<0.0001){
      bool <- FALSE;
    }else{
      betaMode <- betaMode2;
    }
  }
  
  return (betaMode);
}

getPosteriorMeans <- function(response, explanatory, data, betaMode, niter){
  x <- data[, explanatory];
  y <- data[, response];
  
  samples <- matrix(NA, niter, 2);
  samples[1, ] <- betaMode;
  
  aux <- betaMode[1]+betaMode[2]*x;
  pI <- exp(aux)/(1+exp(aux));
  
  for(i in 2:niter){
    beta <- samples[i-1, ];

    hessianInv <- -solve(hessian(pI, x));
    
    proposed <- MASS::mvrnorm(n=1, mu=beta, sigma=hessianInv);
    
    posteriorCurrent <- posterior(x, y, beta);
    posteriorProposed <- posterior(x, y, proposed);
    
    if(posteriorCurrent <= posteriorProposed){
      samples[i, ] <- proposed;
    }else{
      u <- runif(0,1);
      if(log(u) <= (posteriorProposed-posteriorCurrent)){
        samples[i, ] <- proposed;
      }else{
        samples[i, ] <- beta;
      }
    }
  }
  
  return(samples);
}

getLaplaceApprox = function(response,explanatory,data,betaMode){
  x <- data[, explanatory];
  y <- data[, response];
  m <- betaMode[1]+betaMode[2]*x;
  pI <- exp(m)/(1+exp(m));
  
  aux <- y*log(pI)+(1-y)*log(1-pI);
  val <- -log(2*pi)-(1/2)*(betaMode[1]^2+betaMode[2]^2)+sum(aux);

  hessian <- det(-hessian(pI, x))^(-1/2);
  
  return (log(2*pi*val*hessian));
}

bayesLogistic <- function(apredictor, response, data, NumberOfIterations) {
  x <- data[, apredictor];
  y <- data[, response];
  
  betaMode <- c(0, 0);
  
  posterior_samples <- getPosteriorMeans(response, apredictor, data, betaMode, NumberOfIterations);
  
  return(list(
    apredictor = apredictor,
    logmarglik = getLaplaceApprox(response, apredictor, data, betaMode),
    beta0bayes = mean(posterior_samples[, 1]),
    beta1bayes = mean(posterior_samples[, 2]),
  ))
}

#PARALLEL VERSION
#datafile = the name of the file with the data
#NumberOfIterations = number of iterations of the Metropolis-Hastings algorithm
#clusterSize = number of separate processes; each process performs one or more
#univariate regressions
main <- function(datafile,NumberOfIterations,clusterSize)
{
  #read the data
  data = read.table(datafile,header=FALSE);
  
  #the sample size is 148 (number of rows)
  #the explanatory variables are the first 60 columns for '534binarydata.txt'
  #the last column is the binary response
  response = ncol(data);
  lastPredictor = ncol(data)-1;
  
  #initialize a cluster for parallel computing
  cluster <- makeCluster(clusterSize, type = "SOCK")
  
  #run the MC3 algorithm from several times
  results = clusterApply(cluster, 1:lastPredictor, bayesLogistic,
                         response,data,NumberOfIterations);
  
  #print out the results
  for(i in 1:lastPredictor)
  {
    cat('Regression of Y on explanatory variable ',results[[i]]$apredictor,
        ' has log marginal likelihood ',results[[i]]$logmarglik,
        ' with beta0 = ',results[[i]]$beta0bayes,' (',results[[i]]$beta0mle,')',
        ' and beta1 = ',results[[i]]$beta1bayes,' (',results[[i]]$beta1mle,')',
        '\n');    
  }
  
  #destroy the cluster
  stopCluster(cluster);  
}

#NOTE: YOU NEED THE PACKAGE 'SNOW' FOR PARALLEL COMPUTING
require(snow);

#this is where the program starts
main('534binarydata-1.txt',10000,10);