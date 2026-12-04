

utility.truncated.linear <- function(probt,probe,tlow,tupp,elow,eupp)
{
  ld  <- length(probt)
  fpe <- numeric(ld)
  fpt <- numeric(ld)

  for(d in 1:ld){
    if(probe[d]<=elow){
      fpe[d] <- 0
    }else if(probe[d]>=eupp){
      fpe[d] <- 1
    }else{
      fpe[d] <- (probe[d]-elow)/(eupp-elow)
    }
    if(probt[d]<=tlow){
      fpt[d] <- 1
    }else if(probt[d]>=tupp){
      fpt[d] <- 0
    }else{
      fpt[d] <- 1-(probt[d]-tlow)/(tupp-tlow)
    }
  }

  return(fpe*fpt)
}

