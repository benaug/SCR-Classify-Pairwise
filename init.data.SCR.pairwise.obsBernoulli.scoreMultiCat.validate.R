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

#Normalize trap and occasion indices and check trap operation.
prepare.SCR.data <- function(data,obsmod,scoremod){
  X <- as.matrix(data$X)
  J <- nrow(X)
  K <- data$K
  n.samples <- length(data$this.j)
  if(n.samples<2||length(data$this.k)!=n.samples||ncol(X)!=2||J<2||any(!is.finite(X))||
     length(K)!=1||!is.finite(K)||K<1||K!=floor(K)||anyNA(data$this.j)||anyNA(data$this.k)||
     any(data$this.j<1|data$this.j>J|data$this.j!=floor(data$this.j))||
     any(data$this.k<1|data$this.k>K|data$this.k!=floor(data$this.k))){
    stop("Invalid sample locations, occasion indices or trap coordinates.")
  }

  if(obsmod=="Poisson"){
    if(is.null(data$K1D)){
      K1D <- rep(K,J)
    }else{
      K1D <- data$K1D
    }

    if(!is.numeric(K1D)||!is.null(dim(K1D))||length(K1D)!=J||any(!is.finite(K1D))||
       any(K1D<0|K1D>K|K1D!=floor(K1D))||any(K1D[data$this.j]==0)){
      stop("K1D must contain the number of operating occasions (0 to K) for each trap; captures require K1D>0.")
    }
  }else{
    if(is.null(data$K2D)){
      K2D <- matrix(1,J,K)
    }else{
      K2D <- data$K2D
    }

    if(!is.matrix(K2D)||(!is.numeric(K2D)&&!is.logical(K2D))||any(dim(K2D)!=c(J,K))||any(!K2D %in% 0:1)||
       any(K2D[cbind(data$this.j,data$this.k)]!=1)){
      stop("K2D must be a binary J x K operation matrix; captures require K2D[j,k]=1.")
    }
  }

  if(is.null(data$xlim)||is.null(data$ylim)){
    if(length(data$buff)!=1||!is.finite(data$buff)||data$buff<=0){
      stop("Supply xlim and ylim or a positive state-space buffer.")
    }

    data$xlim <- range(X[,1])+c(-data$buff,data$buff)
    data$ylim <- range(X[,2])+c(-data$buff,data$buff)
  }

  if(length(data$xlim)!=2||length(data$ylim)!=2||any(!is.finite(c(data$xlim,data$ylim)))||
     diff(data$xlim)<=0||diff(data$ylim)<=0||any(X[,1]<data$xlim[1]|X[,1]>data$xlim[2])||
     any(X[,2]<data$ylim[1]|X[,2]>data$ylim[2])){
    stop("Invalid rectangular state space; traps must lie within its bounds.")
  }

  area <- diff(data$xlim)*diff(data$ylim)
  if(!is.null(data$area)&&!isTRUE(all.equal(data$area,area))){
    stop("area does not match xlim and ylim.")
  }

  if(scoremod=="Poisson"){
    if(!is.matrix(data$scores)||any(dim(data$scores)!=c(n.samples,n.samples))){
      stop("Poisson scores must be an n.samples x n.samples matrix.")
    }

    ss <- data$scores[upper.tri(data$scores)]
    ss <- ss[!is.na(ss)]
    if(any(!is.finite(ss)|ss<0|ss!=floor(ss))){
      stop("Observed Poisson scores must be nonnegative integers.")
    }
  }else{
    ds <- dim(data$scores)
    if(length(ds)!=3||ds[1]<2||any(ds[2:3]!=n.samples)||length(data$n.cat)!=1||
       !is.finite(data$n.cat)||data$n.cat<2||data$n.cat!=floor(data$n.cat)){
      stop("MultiCat requires classifier x sample x sample scores and n.cat>=2.")
    }

    ss <- data$scores[!is.na(data$scores)]
    if(any(!is.finite(ss)|ss<1|ss>data$n.cat|ss!=floor(ss))){
      stop("Observed categorical scores must be integers in 1:n.cat.")
    }
  }

  data$X <- X
  data$J <- J
  data$n.samples <- n.samples
  data$area <- area
  if(obsmod=="Poisson"){
    data$K1D <- K1D
  }else{
    data$K2D <- K2D
  }
  data$obsmod <- obsmod
  data$scoremod <- scoremod
  return(data)
}

#Confirmed matches form indivisible components; confirmed nonmatches propagate
#to entire components. The separate overlap matrix is used for Bernoulli exchanges.
prepare.validation <- function(data,validated=TRUE){
  n.samples <- data$n.samples
  if(is.null(data$validation)){
    validation <- matrix(0,n.samples,n.samples)
  }else{
    validation <- data$validation
  }

  if(!is.matrix(validation)||any(dim(validation)!=c(n.samples,n.samples))){
    stop("validation must be an n.samples x n.samples matrix.")
  }

  validation[is.na(validation)] <- 0
  if(any(!validation %in% 0:2)||any(diag(validation)==2)){
    stop("Validation codes: 0 or NA unknown, 1 match, 2 nonmatch.")
  }

  both <- validation>0&t(validation)>0
  if(any(both&validation!=t(validation))){
    stop("Conflicting validation labels in the two triangles.")
  }

  validation <- pmax(validation,t(validation))
  diag(validation) <- 0
  validation[lower.tri(validation)] <- 0
  if(!validated&&any(validation>0)){
    stop("Use a validation-enabled model for nonzero validation labels.")
  }

  component <- seq_len(n.samples)
  matches <- which(validation==1,arr.ind=TRUE)
  for(r in seq_len(nrow(matches))){
    a <- component[matches[r,1]]
    b <- component[matches[r,2]]
    if(a!=b){
      component[component==b] <- a
    }
  }

  component <- match(component,unique(component))
  n.groups <- max(component)
  members <- split(seq_len(n.samples),component)
  group.size <- lengths(members)
  group.members <- matrix(0,n.groups,max(group.size))
  group.y <- array(0,c(n.groups,data$J,data$K))
  group.center <- matrix(0,n.groups,2)
  for(g in seq_len(n.groups)){
    ix <- members[[g]]
    group.members[g,seq_len(group.size[g])] <- ix
    for(l in ix){
      j <- data$this.j[l]
      k <- data$this.k[l]
      group.y[g,j,k] <- group.y[g,j,k]+1
    }
    group.center[g,] <- colMeans(data$X[data$this.j[ix],,drop=FALSE])
  }

  incompatible <- overlap <- matrix(0,n.groups,n.groups)
  if(data$obsmod=="Bernoulli"){
    if(any(group.y>1)){
      stop("Confirmed matches imply multiple captures at the same trap on the same occasion.")
    }

    #Only groups sharing a trap-occasion cell are incompatible. Avoid scanning
    #all J*K cells repeatedly inside the compiled identity sampler.
    by.cell <- split(component,paste(data$this.j,data$this.k,sep=":"))
    for(g in by.cell){
      if(length(g)>1){
        overlap[g,g] <- 1
      }
    }

    diag(overlap) <- 0
    incompatible <- overlap
  }

  nonmatches <- which(validation==2,arr.ind=TRUE)
  for(r in seq_len(nrow(nonmatches))){
    a <- component[nonmatches[r,1]]
    b <- component[nonmatches[r,2]]
    if(a==b){
      stop("Confirmed nonmatch contradicts transitive confirmed matches.")
    }

    incompatible[a,b] <- incompatible[b,a] <- 1
  }

  return(list(validation=validation,component=component,n.groups=n.groups,group.size=group.size,
              group.members=group.members,group.y=group.y,group.center=group.center,
              incompatible=incompatible,overlap=overlap))
}

#Approximate spatial log Bayes factor from the product of half-normal kernels
#integrated over an unbounded plane with a uniform AC density 1/area.
#Used only to initialize or select proposals, never as the likelihood.
spatial.affinity <- function(a,b,v,sigma,area){
  na <- v$group.size[a]
  nb <- v$group.size[b]
  w <- na*nb/(na+nb)
  d2 <- sum((v$group.center[a,]-v$group.center[b,])^2)
  return(log(area/(2*pi*sigma^2))+log(w)-w*d2/(2*sigma^2))
}

#Initialize groups with complete-linkage score/spatial evidence, respecting all
#hard constraints. Initialize detected ACs at their capture centroids.
init.SCR.pairwise <- function(data,M,inits,initTrue=FALSE,score.init=NULL,cluster=TRUE,
                              obsmod="Poisson",scoremod="Poisson",validated=FALSE){
  data <- prepare.SCR.data(data,obsmod,scoremod)
  if(length(M)!=1||!is.finite(M)||M<2||M!=floor(M)||length(inits$sigma)!=1||
     !is.finite(inits$sigma)||inits$sigma<=0){
    stop("Supply integer M>=2 and a positive initial sigma.")
  }

  v <- prepare.validation(data,validated)
  score.init <- prepare.score.init(data,score.init)
  if(initTrue){
    ID <- match(data$ID,unique(data$ID))
  }else{
    group.ID <- seq_len(v$n.groups)
    if(cluster&&v$n.groups>1){
      #Minimum score LLR across component pairs, as in the classical CR
      #initializer, plus a spatial proximity penalty. No hard distance threshold.
      llr <- matrix(Inf,v$n.groups,v$n.groups)
      for(i in seq_len(data$n.samples-1)){
        for(j in (i+1):data$n.samples){
          a <- v$component[i]
          b <- v$component[j]
          if(a!=b){
            val <- score.init.LLR(data$scores,i,j,score.init)
            llr[a,b] <- llr[b,a] <- min(llr[a,b],val)
          }
        }
      }

      for(a in seq_len(v$n.groups-1)){
        for(b in (a+1):v$n.groups){
          llr[a,b] <- llr[b,a] <- llr[a,b]+spatial.affinity(a,b,v,inits$sigma,data$area)
        }
      }

      diag(llr) <- 0
      if(any(!is.finite(llr))){
        stop("Nonfinite initialization scores; check sigma and score.init.")
      }

      mx <- max(llr,log(10))
      dd <- mx-llr
      diag(dd) <- 0
      dd[v$incompatible>0] <- max(dd)+max(1,abs(mx))+1
      hc <- hclust(as.dist(dd),method="complete")
      if(mx>log(10)){
        group.ID <- cutree(hc,h=max(0,mx-log(10)-1e-10))
      }

      if(max(group.ID)>M){
        group.ID <- cutree(hc,k=M)
      }
    }

    ID <- group.ID[v$component]
  }

  if(length(ID)!=data$n.samples||anyNA(ID)||any(ID<1|ID>M|ID!=floor(ID))){
    stop("Initialization exceeds M; increase M or improve initialization parameters.")
  }

  group.ID <- ID[v$group.members[,1]]
  if(any(ID!=group.ID[v$component])||any(v$incompatible>0&outer(group.ID,group.ID,"=="))){
    stop("Initialization violates validation or trap-occasion constraints; increase M or revise initialization.")
  }

  y.true <- array(0,c(M,data$J,data$K))
  for(l in seq_len(data$n.samples)){
    j <- data$this.j[l]
    k <- data$this.k[l]
    y.true[ID[l],j,k] <- y.true[ID[l],j,k]+1
  }

  z <- as.numeric(rowSums(y.true,dims=1)>0)
  s <- cbind(runif(M,data$xlim[1],data$xlim[2]),runif(M,data$ylim[1],data$ylim[2]))
  for(i in which(z==1)){
    s[i,] <- colMeans(data$X[data$this.j[ID==i],,drop=FALSE])
  }

  return(c(list(data=data,M=M,y.true=y.true,z=z,s=s,ID=ID,N=sum(z),n.samples=data$n.samples,
                this.j=data$this.j,this.k=data$this.k,J=data$J,K=data$K),v))
}

init.data.SCR.pairwise.obsBernoulli.scoreMultiCat.validate <- function(data,M,inits,initTrue=FALSE,score.init=NULL,cluster=TRUE){
  return(init.SCR.pairwise(data=data,M=M,inits=inits,initTrue=initTrue,score.init=score.init,cluster=cluster,
    obsmod="Bernoulli",scoremod="MultiCat",validated=TRUE))
}
