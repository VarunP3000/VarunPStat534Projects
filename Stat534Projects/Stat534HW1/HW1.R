logdet <- function(R){
  v <- eigen(R)$values
  num <- 1
  for (i in 1:length(v)){
    num <- num * v[i]
  }
  return(log(num))
}

logmarglik <- function(data, A){
  n <- nrow(data)
  D1 <- data[,1]
  DA <- as.matrix(data[,A])
  MA <- diag(length(A)) + t(DA)%*%DA
  invMA <- solve(MA)
  aux <- (1 + t(D1)%*%D1 - t(D1)%*%DA%*%invMA%*%t(DA)%*%D1)
  
  log_marg <- lgamma((n+length(A)+2)/2) - lgamma((length(A)+2)/2) 
  + (-1/2)*logdet(MA) - ((n+length(A)+2)/2)*log(aux)
  return(log_marg)
}

data <- read.delim("erdata.txt")
print(logmarglik(data,c(2,5,10)))
