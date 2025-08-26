getLogisticBIC <- function(response,explanatory,data)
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
  BIC = result$deviance + log(nrow(data))*(1+length(explanatory));
  return(ifelse(result$converged, BIC, NA))
}

#HOMEWORK 2, PROBLEM 1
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

#HOMEWORK 2, PROBLEM 2: Forward greedy search
forwardSearchAIC <- function(response,data,lastPredictor)
{
  bestRegression = NULL;
  bestRegressionAIC = getLogisticAIC(response,bestRegression,data);
  cat('\n\n\n\nforwardSearch :: The empty logistic regression has AIC = ',bestRegressionAIC,'\n');
  
  VariablesNotInModel = 1:lastPredictor;
  
  stepNumber = 0;
  while(length(VariablesNotInModel)>=1)
  {
    stepNumber = stepNumber + 1;
    regAIC = vector('numeric',length(VariablesNotInModel));
    for (i in 1:length(regAIC)){
      regAIC[i] = getLogisticAIC(response,union(bestRegression, VariablesNotInModel[i]),data);
    }
    
    if(all(is.na(regAIC)))
    {
      cat("Convergence failure. Returning best AIC so far. \n")
      break;
    }
    
    min = min(regAIC, na.rm = TRUE)
    minIndex = which.min(regAIC);
    
    if(min < bestRegressionAIC){
      bestRegressionAIC = min
      bestRegression = union(bestRegression, VariablesNotInModel[minIndex]);
      VariablesNotInModel = setdiff(VariablesNotInModel, VariablesNotInModel[minIndex])
    }else{
      break;
    }
  }
  
  return(list(aic=bestRegressionAIC,reg=bestRegression));
}

##HOMEWORK 2, PROBLEM 3: Backward greedy search
backwardSearchAIC <- function(response,data,lastPredictor)
{
  bestRegression = 1:lastPredictor;
  bestRegressionAIC = getLogisticAIC(response,bestRegression,data);
  cat('\n\n\n\nbackwardSearch :: The full logistic regression has AIC = ',bestRegressionAIC,'\n');
  
  stepNumber = 0;
  while(length(bestRegression)>=1)
  {
    stepNumber = stepNumber + 1;

    regAIC = vector('numeric',length(bestRegression));
    
    for (i in 1:length(regAIC)){
      regAIC[i] = getLogisticAIC(response, setdiff(bestRegression, bestRegression[i]), data);
    }
    
    if(all(is.na(regAIC)))
    {
      cat("Convergence failure. Returning best AIC so far. \n")
      break;
    }
    
    min = min(regAIC, na.rm = TRUE)
    minIndex = which.min(regAIC);
    
    if(min < bestRegressionAIC){
      bestRegressionAIC = min;
      bestRegression = setdiff(bestRegression, bestRegression[minIndex]);
    }else{
      break;
    }
  }
  
  return(list(aic=bestRegressionAIC,reg=bestRegression));
}

main <- function(datafile)
{
  data = read.table(datafile,header=FALSE);
  
  response = ncol(data);
  lastPredictor = ncol(data)-1;
  
  forwardResults = forwardSearchAIC(response,data,lastPredictor);
  
  backwardResults = backwardSearchAIC(response,data,lastPredictor);
  
  cat('\n\nForward search gives regression with ',length(forwardResults$reg),'explanatory variables [');
  if(length(forwardResults$reg)>=1)
  {
    for(i in 1:length(forwardResults$reg)) cat(' ',forwardResults$reg[i]);
  }
  cat('] with AIC = ',forwardResults$aic,'\n');
  
  cat('\n\nBackward search gives regression with ',length(backwardResults$reg),'explanatory variables [');
  if(length(backwardResults$reg)>=1)
  {
    for(i in 1:length(backwardResults$reg)) cat(' ',backwardResults$reg[i]);
  }
  cat('] with AIC = ',backwardResults$aic,'\n');
}

main('534binarydata.txt');

##HOMEWORK 2, PROBLEM 4: BIC forwards and backwards greedy search

forwardSearchBIC <- function(response,data,lastPredictor)
{
  bestRegression = NULL;

  bestRegressionBIC = getLogisticBIC(response,bestRegression,data);
  cat('\n\n\n\nforwardSearch :: The empty logistic regression has BIC = ',bestRegressionBIC,'\n');

  VariablesNotInModel = 1:lastPredictor;
  
  stepNumber = 0;
  while(length(VariablesNotInModel)>=1)
  {
    stepNumber = stepNumber + 1;
    
    regBIC = vector('numeric',length(VariablesNotInModel));
    
    for (i in 1:length(regBIC)){
      regBIC[i] = getLogisticBIC(response,union(bestRegression, VariablesNotInModel[i]),data);
    }
    
    if(all(is.na(regBIC)))
    {
      cat("Convergence failure. Returning best BIC so far. \n")
      break;
    }
    
    min = min(regBIC, na.rm = TRUE)
    minIndex = which.min(regBIC);
    
    if(min < bestRegressionBIC){
      bestRegressionBIC = min
      bestRegression = union(bestRegression, VariablesNotInModel[minIndex]);
      VariablesNotInModel = setdiff(VariablesNotInModel, VariablesNotInModel[minIndex])
    }else{
      break;
    }
  }
  
  return(list(bic=bestRegressionBIC,reg=bestRegression));
}

backwardSearchBIC <- function(response,data,lastPredictor)
{
  bestRegression = 1:lastPredictor;
  
  bestRegressionBIC = getLogisticBIC(response,bestRegression,data);
  cat('\n\n\n\nbackwardSearch :: The full logistic regression has BIC = ',bestRegressionBIC,'\n');

  stepNumber = 0;
  while(length(bestRegression)>=1)
  {
    stepNumber = stepNumber + 1;
    
    regBIC = vector('numeric',length(bestRegression));
    
    for (i in 1:length(regBIC)){
      regBIC[i] = getLogisticBIC(response, setdiff(bestRegression, bestRegression[i]), data);
    }
    
    if(all(is.na(regBIC)))
    {
      cat("Convergence failure. Returning best BIC so far. \n")
      break;
    }
  
    min = min(regBIC, na.rm = TRUE)
    minIndex = which.min(regBIC);
    
    if(min < bestRegressionBIC){
      bestRegressionBIC = min;
      bestRegression = setdiff(bestRegression, bestRegression[minIndex]);
    }else{
      break;
    }
  }
  
  return(list(bic=bestRegressionBIC,reg=bestRegression));
}

data = read.table("534binarydata.txt", header = FALSE);
response = ncol(data);
lastPredictor = ncol(data)-1;


print("Final Checker")
forwardSearchAIC(response,data,lastPredictor);
backwardSearchAIC(response,data,lastPredictor);
forwardSearchBIC(response,data,lastPredictor);
backwardSearchBIC(response,data,lastPredictor);

#The logistic regression models from question 1 and question 2 are not the same. 
#The forward step model actually returned a value wlhich was 35.04561
#The backward step model ran into a convergence error and is not comparable to the forward one
#When repeating the forward and backward greedy procedures with BIC, I got similar results
#The AIC and BIC forward searches returned the same coefficients and models. The BIC value returned was 68.01494
#Once again, the backward step model ran into a convergence error
