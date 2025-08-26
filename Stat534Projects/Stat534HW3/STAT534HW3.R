library(rcdd);

#this is the version of the 'isValidLogistic' function
#based on Charles Geyers RCDD package
#returns TRUE if the calculated MLEs can be trusted
#returns FALSE otherwise
isValidLogisticRCDD <- function(response,explanatory,data)
{
  if(0==length(explanatory))
  {
    #we assume that the empty logistic regresion is valid
    return(TRUE);
  }
  logisticreg = suppressWarnings(glm(data[,response] ~ as.matrix(data[,as.numeric(explanatory)]),family=binomial(link=logit),x=TRUE));
  tanv = logisticreg$x;
  tanv[data[,response] == 1, ] <- (-tanv[data[,response] == 1, ]);
  vrep = cbind(0, 0, tanv);
  #with exact arithmetic; takes a long time
  #lout = linearity(d2q(vrep), rep = "V");
  
  lout = linearity(vrep, rep = "V");
  return(length(lout)==nrow(data));
}

getLogisticAIC <- function(response,explanatory,data)
{
  if(0==length(explanatory))
  {
    result = glm(data[,response] ~ 1,family=binomial(link=logit));
  }
  else
  {
    result = suppressWarnings(glm(data[,response] ~ as.matrix(data[,as.numeric(explanatory)]),
                                  family=binomial(link=logit)));
  }
  AIC = result$deviance + 2*(1+length(explanatory));
  return(ifelse(result$converged, AIC, NA))
}

#Problem 1
MC3 <- function(response,data,R){
  explanatory = 1:(ncol(data)-1);
  #Iteration 0
  k = sample.int((ncol(data)-1),1);
  A_0 = sample(explanatory, k, replace = FALSE);
  check = isValidLogisticRCDD(response, A_0, data);
  while(!check){
    k = sample.int((ncol(data)-1),1);
    A_0 = sample(explanatory, k, replace = FALSE);
    check = isValidLogisticRCDD(response, A_0, data);
  }
  B_0 = A_0;
  bestAIC = getLogisticAIC(response, A_0, data);
  A_r = A_0;
  
  #iteration R
  for(i in 1:R){
    neighbors = findNeighbors(A_r, response, explanatory, data);
    index = sample.int(length(neighbors), 1, replace = TRUE);
    model_a = neighbors[[index]];
    neighbors_a = findNeighbors(model_a, response, explanatory, data);
    modelA_AIC = getLogisticAIC(response, model_a, data);
    pa = -modelA_AIC-log(length(neighbors_a));
    pa_r = -getLogisticAIC(response, A_r, data)-log(length(neighbors));
    
    if(pa > pa_r){
      A_r = model_a;
    }else{
      u = runif(1, 0, 1);
      if(log(u) < (pa - pa_r)){
        A_r = model_a;
      }
    }
    if(modelA_AIC < bestAIC){
      bestAIC = modelA_AIC;
      B_0 = model_a;
    }
  }
  return (list(bestModel = B_0, best_AIC = bestAIC));
}

findNeighbors <- function(A_r,response,explanatory,data){
  neighbors = list();
  addVariables = setdiff(explanatory, A_r);
  for(i in 1:length(addVariables)){
    A_aux = union(A_r, addVariables[i]);
    if(isValidLogisticRCDD(response,A_aux,data)){
      neighbors[[length(neighbors)+1]] = A_aux;
    }
  }
  for(i in 1:length(A_r)){
    A_aux = setdiff(A_r, A_r[i])
    if(isValidLogisticRCDD(response,A_aux,data)){
      neighbors[[length(neighbors)+1]] = A_aux;
    }
  }
  return (neighbors);
}

data = read.table("534binarydata.txt", header = FALSE);
response = ncol(data);

#Problem 2
print(MC3(response, data, 25));
print(MC3(response, data, 25));
print(MC3(response, data, 25));
print(MC3(response, data, 25));
print(MC3(response, data, 25));
print(MC3(response, data, 25));
print(MC3(response, data, 25));
print(MC3(response, data, 25));
print(MC3(response, data, 25));
print(MC3(response, data, 25));