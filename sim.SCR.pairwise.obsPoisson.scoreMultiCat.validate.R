get.area <- function(X,buff){
  return(prod(apply(X,2,function(x){
    return(diff(range(x))+2*buff)
  })))
}

e2dist <- function(x,y){
  return(sqrt(outer(x[,1],y[,1],"-")^2+outer(x[,2],y[,2],"-")^2))
}

expand.score.init <- function(score.init,n.classifiers,n.cat){
  if(is.matrix(score.init)){
    if(any(dim(score.init)!=c(2,n.cat))){
      stop("Shared probabilities must have two rows and n.cat columns.")
    }

    score.init <- array(rep(as.vector(score.init),each=n.classifiers),c(n.classifiers,2,n.cat))
  }

  if(length(dim(score.init))!=3||any(dim(score.init)!=c(n.classifiers,2,n.cat))||
     any(!is.finite(score.init))||any(score.init<=0)||any(abs(apply(score.init,c(1,2),sum)-1)>1e-8)){
    stop("Supply positive normalized classifier x match-status x category probabilities.")
  }

  return(score.init)
}

score.init.LLR <- function(scores,i,j,score.init){
  a <- min(i,j)
  b <- max(i,j)
  if(is.null(score.init)){
    return(0)
  }

  out <- 0
  if(is.matrix(scores)){
    ss <- scores[a,b]
    if(!is.na(ss)){
      out <- dpois(ss,score.init[1],log=TRUE)-dpois(ss,score.init[2],log=TRUE)
    }
  }else{
    for(o in seq_len(dim(scores)[1])){
      ss <- scores[o,a,b]
      if(!is.na(ss)){
        out <- out+log(score.init[o,1,ss])-log(score.init[o,2,ss])
      }
    }
  }

  return(out)
}

#Supply either shared probabilities or a classifier-specific array independently
#of the grouping used in the fitted model.
prepare.score.init <- function(data,score.init){
  if(is.null(score.init)){
    return(NULL)
  }

  if(is.matrix(data$scores)){
    if(length(score.init)!=2||any(!is.finite(score.init))||any(score.init<=0)){
      stop("Poisson score.init must contain two positive finite means.")
    }
  }else{
    score.init <- expand.score.init(score.init,dim(data$scores)[1],data$n.cat)
  }

  return(score.init)
}

#Human validation selection uses observed scores only; true identities are used
#only after pairs have been selected. Same-cell Bernoulli pairs are already known nonmatches.
validate.pairs <- function(data,n.validate=0,validation.strategy="high",validation.fraction=NULL,
                           validation.score=NULL,validation.prior=0.02,
                           validation.strata=5,validation.seed=NULL){
  validation.strategy <- match.arg(validation.strategy,c("random","high","match-favoring","ambiguous","stratified"))
  if(length(n.validate)!=1||!is.finite(n.validate)||n.validate<0||n.validate!=floor(n.validate)){
    stop("n.validate must be a nonnegative integer.")
  }

  if(!is.null(validation.seed)){
    set.seed(validation.seed)
  }

  multicat <- length(dim(data$scores))==3
  if(multicat){
    observed <- apply(!is.na(data$scores),c(2,3),any)
  }else{
    observed <- !is.na(data$scores)
  }

  pairs <- which(upper.tri(observed)&observed,arr.ind=TRUE)
  if(data$obsmod=="Bernoulli"){
    pairs <- pairs[data$this.j[pairs[,1]]!=data$this.j[pairs[,2]]|
                     data$this.k[pairs[,1]]!=data$this.k[pairs[,2]],,drop=FALSE]
  }

  n.eligible <- nrow(pairs)
  if(!is.null(validation.fraction)){
    if(length(validation.fraction)!=1||!is.finite(validation.fraction)||validation.fraction<0||
       validation.fraction>1||n.validate!=0){
      stop("Supply either an absolute budget or a fraction in [0,1] with n.validate=0.")
    }

    n.validate <- round(validation.fraction*n.eligible)
  }

  if(n.validate>n.eligible){
    warning("Validation budget exceeds eligible pairs; validating all eligible pairs.")
    n.validate <- n.eligible
  }

  selected <- integer(0)
  if(n.validate>0){
    if(validation.strategy=="random"){
      selected <- sample.int(n.eligible,n.validate)
    }else{
      if(is.null(validation.score)){
        if(multicat){
          validation.score <- matrix(0.05,2,data$n.cat)
          validation.score[1,1] <- 0.95
          validation.score[2,data$n.cat] <- 0.95
          validation.score <- validation.score/rowSums(validation.score)
        }else{
          validation.score <- c(16,6)
        }
      }

      validation.score <- prepare.score.init(data,validation.score)
      ss <- numeric(n.eligible)
      if(!multicat&&validation.strategy=="high"){
        ss <- data$scores[pairs]
      }else{
        for(r in seq_len(n.eligible)){
          ss[r] <- score.init.LLR(data$scores,pairs[r,1],pairs[r,2],validation.score)
        }
      }

      if(validation.strategy=="high"){
        selected <- order(-ss,runif(n.eligible))[seq_len(n.validate)]
      }else if(validation.strategy %in% c("match-favoring","ambiguous")){
        if(length(validation.prior)!=1||!is.finite(validation.prior)||validation.prior<=0||validation.prior>=1){
          stop("validation.prior must lie in (0,1).")
        }

        log.odds <- qlogis(validation.prior)+ss
        if(validation.strategy=="ambiguous"){
          selected <- order(abs(log.odds),runif(n.eligible))[seq_len(n.validate)]
        }else{
          selected <- order(-log.odds,runif(n.eligible))[seq_len(n.validate)]
        }
      }else{
        if(length(validation.strata)!=1||!is.finite(validation.strata)||validation.strata<1||
           validation.strata!=floor(validation.strata)){
          stop("validation.strata must be a positive integer.")
        }

        n.strata <- min(validation.strata,n.eligible)
        ord <- order(ss,runif(n.eligible))
        strata <- split(ord,ceiling(seq_len(n.eligible)*n.strata/n.eligible))
        strata <- lapply(strata,function(x){
          return(x[sample.int(length(x))])
        })
        selected <- integer(n.validate)
        pos <- 0
        for(r in seq_len(max(lengths(strata)))){
          for(h in sample.int(n.strata)){
            if(pos<n.validate&&length(strata[[h]])>=r){
              pos <- pos+1
              selected[pos] <- strata[[h]][r]
            }
          }
        }
      }
    }
  }

  validation <- matrix(0,data$n.samples,data$n.samples)
  if(length(selected)>0){
    chosen <- pairs[selected,,drop=FALSE]
    validation[chosen] <- data$match.type[chosen]
  }

  data$validation <- validation
  data$n.validate <- length(selected)
  data$validation.strategy <- validation.strategy
  data$n.validation.eligible <- n.eligible
  return(data)
}

#Simulate from the same half-normal rate or probability model used for inference.
sim.SCR.pairwise <- function(D,area=NULL,lam0,sigma,K,X,buff,lambda.match=NULL,pi.match=NULL,n.classifiers=NULL,
                             seed=NULL,obsmod="Poisson",scoremod="Poisson"){
  obsmod <- match.arg(obsmod,c("Poisson","Bernoulli"))
  scoremod <- match.arg(scoremod,c("Poisson","MultiCat"))
  if(!is.null(seed)&&!is.na(seed)){
    set.seed(seed)
  }

  X <- as.matrix(X)
  if(ncol(X)!=2||nrow(X)<2||any(!is.finite(X))||length(K)!=1||!is.finite(K)||K<1||K!=floor(K)||
     any(!is.finite(c(D,lam0,sigma,buff)))||D<=0||lam0<=0||sigma<=0||buff<=0){
    stop("Supply at least two traps, positive D, lam0, sigma and buff, and integer K>=1.")
  }

  if(obsmod=="Bernoulli"&&lam0>=1){
    stop("Bernoulli lam0 must be a baseline detection probability in (0,1).")
  }

  J <- nrow(X)
  xlim <- range(X[,1])+c(-buff,buff)
  ylim <- range(X[,2])+c(-buff,buff)
  area0 <- diff(xlim)*diff(ylim)
  if(!is.null(area)&&!isTRUE(all.equal(area,area0))){
    stop("area must equal the rectangular state-space area.")
  }

  area <- area0
  lambda <- D*area
  N <- rpois(1,lambda)
  if(N<1){
    stop("No individuals simulated; increase D or area.")
  }

  s <- cbind(runif(N,xlim[1],xlim[2]),runif(N,ylim[1],ylim[2]))
  lamd <- lam0*exp(-e2dist(s,X)^2/(2*sigma^2))
  y.true <- array(0,c(N,J,K))
  for(k in seq_len(K)){
    for(j in seq_len(J)){
      if(obsmod=="Bernoulli"){
        y.true[,j,k] <- rbinom(N,1,lamd[,j])
      }else{
        y.true[,j,k] <- rpois(N,lamd[,j])
      }
    }
  }

  caught <- which(apply(y.true,1,sum)>0)
  y <- y.true[caught,,,drop=FALSE]
  n <- length(caught)
  n.samples <- as.integer(sum(y))
  if(n.samples<2){
    stop("Fewer than two samples simulated; increase D or detection.")
  }

  ID <- this.j <- this.k <- integer(n.samples)
  idx <- 1L
  for(i in seq_len(n)){
    for(j in seq_len(J)){
      for(k in seq_len(K)){
        if(y[i,j,k]>0){
          ix <- seq.int(idx,length.out=y[i,j,k])
          ID[ix] <- i
          this.j[ix] <- j
          this.k[ix] <- k
          idx <- idx+y[i,j,k]
        }
      }
    }
  }

  match.type <- matrix(NA_integer_,n.samples,n.samples)
  if(scoremod=="Poisson"){
    if(length(lambda.match)!=2||any(!is.finite(lambda.match))||any(lambda.match<=0)){
      stop("lambda.match must contain two positive means.")
    }

    scores <- matrix(NA_integer_,n.samples,n.samples)
    n.cat <- NULL
  }else{
    if(is.null(n.classifiers)||n.classifiers<2||n.classifiers!=floor(n.classifiers)){
      stop("At least two classifiers are required.")
    }

    if(is.matrix(pi.match)){
      n.cat <- ncol(pi.match)
    }else{
      n.cat <- dim(pi.match)[3]
    }

    if(is.null(n.cat)||n.cat<2){
      stop("At least two categories are required.")
    }

    pi.match <- expand.score.init(pi.match,n.classifiers,n.cat)
    scores <- array(NA_integer_,c(n.classifiers,n.samples,n.samples))
  }

  for(i in seq_len(n.samples-1)){
    for(j in (i+1):n.samples){
      q <- 2L-as.integer(ID[i]==ID[j])
      match.type[i,j] <- q
      if(scoremod=="Poisson"){
        scores[i,j] <- rpois(1,lambda.match[q])
      }else{
        for(o in seq_len(n.classifiers)){
          scores[o,i,j] <- sample.int(n.cat,1,prob=pi.match[o,q,])
        }
      }
    }
  }

  if(obsmod=="Poisson"){
    K1D <- rep(K,J)
    K2D <- NULL
    y.true <- apply(y.true,c(1,2),sum)
    y <- y.true[caught,,drop=FALSE]
  }else{
    K1D <- NULL
    K2D <- matrix(1,J,K)
  }

  return(list(this.j=this.j,this.k=this.k,scores=scores,match.type=match.type,ID=ID,n.samples=n.samples,
              X=X,K=K,K1D=K1D,K2D=K2D,buff=buff,N=N,n=n,y=y,y.true=y.true,s.true=s,caught=caught,
              xlim=xlim,ylim=ylim,seed=seed,area=area,lambda=lambda,obsmod=obsmod,scoremod=scoremod,n.cat=n.cat))
}

sim.SCR.pairwise.obsPoisson.scoreMultiCat.validate <- function(D,area=NULL,lam0,sigma,K,X,buff,pi.match,n.classifiers,seed=NULL,
    n.validate=0,validation.strategy="high",validation.fraction=NULL,validation.score=NULL,
    validation.prior=0.02,validation.strata=5,validation.seed=NULL){
  data <- sim.SCR.pairwise(D=D,area=area,lam0=lam0,sigma=sigma,K=K,X=X,buff=buff,pi.match=pi.match,n.classifiers=n.classifiers,
    seed=seed,obsmod="Poisson",scoremod="MultiCat")
  data <- validate.pairs(data,n.validate=n.validate,validation.strategy=validation.strategy,
    validation.fraction=validation.fraction,validation.score=validation.score,validation.prior=validation.prior,
    validation.strata=validation.strata,validation.seed=validation.seed)
  return(data)
}
