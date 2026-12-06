#Enumerate all identity partitions and feasible N, integrating continuous ACs
#by independent tensor-product Gauss-Legendre quadrature. Run in a fresh R session.
obs <- "Bernoulli" #"Poisson" or "Bernoulli"
score <- "Poisson" #"Poisson" or "MultiCat"
validation.mode <- "none" #"none", "zero", or "validate"
samplers <- c("Z","SM") #c("ID","Z"), c("Z","SM"), c("ID","Z","SM")
niter <- 300000
seed <- 1
lambda.N <- 4 #increase to 20 to test behavior near M
napair <- c(2,6) #same trap, different occasions; integer(0) disables missing scores
shared.score.pars <- FALSE
burn <- 0.1
quad.order <- 48 #compare this and twice this order before running MCMC

stopifnot(obs %in% c("Poisson","Bernoulli"),score %in% c("Poisson","MultiCat"),
          validation.mode %in% c("none","zero","validate"),niter>=100,burn>=0,burn<1,
          lambda.N>0,quad.order>=8)
validated <- validation.mode!="none"
multicat <- score=="MultiCat"
suffix <- paste0("obs",obs," score",score)
if(validated){
  suffix <- paste(suffix,"validate")
}

init.name <- paste0("init.data.SCR.pairwise.",gsub(" ",".",suffix,fixed=TRUE))
source(paste0(init.name,".R"))

#Six samples with a mixture of spatial and score evidence. Samples 1 and 2
#share an occasion at different traps; 1 and 4 share a trap-occasion cell.
M <- 7
X <- rbind(c(0,0),c(0.8,0),c(0,1))
K <- 2
J <- nrow(X)
buff <- 1.5
xlim <- range(X[,1])+c(-buff,buff)
ylim <- range(X[,2])+c(-buff,buff)
area <- diff(xlim)*diff(ylim)
D <- lambda.N/area
lam0 <- 0.5
sigma <- 0.7
if(obs=="Poisson"){
  K1D <- c(K,K,K-1) #vary the number of operating occasions by trap
  K2D <- NULL
}else{
  K1D <- NULL
  K2D <- matrix(1,J,K)
  K2D[3,1] <- 0 #inactive cell
}

this.j <- c(1,2,1,1,3,2)
this.k <- c(1,1,2,1,2,2)
if(obs=="Poisson"){
  this.k[3] <- 1 #true repeated capture in one trap-occasion cell
}

n.samples <- length(this.j)
trueID <- c(1,1,1,2,2,3)
set.seed(99)
if(multicat){
  n.classifiers <- 2
  n.cat <- 3
  score.group <- c(1L,2L)
  if(shared.score.pars){
    score.group <- c(1L,1L)
  }

  pm <- array(0,c(max(score.group),2,n.cat))
  pm[1,1,] <- c(.65,.25,.10)
  pm[1,2,] <- c(.20,.35,.45)
  if(!shared.score.pars){
    pm[2,1,] <- c(.50,.35,.15)
    pm[2,2,] <- c(.15,.30,.55)
  }

  score.init <- pm[score.group,,,drop=FALSE]
  scores <- array(NA_integer_,c(n.classifiers,n.samples,n.samples))
}else{
  score.group <- NULL
  score.init <- c(7,4)
  n.cat <- NULL
  scores <- matrix(NA_integer_,n.samples,n.samples)
}

for(i in seq_len(n.samples-1)){
  for(j in (i+1):n.samples){
    q <- 2-as.integer(trueID[i]==trueID[j])
    if(multicat){
      for(o in seq_len(n.classifiers)){
        scores[o,i,j] <- sample.int(n.cat,1,prob=score.init[o,q,])
      }
    }else{
      scores[i,j] <- rpois(1,score.init[q])
    }
  }
}

if(length(napair)==2){
  stopifnot(napair[1]>=1,napair[2]<=n.samples,napair[1]<napair[2])
  if(multicat){
    scores[,napair[1],napair[2]] <- NA_integer_
    scores[1,1,6] <- NA_integer_ #also a partially missing classifier pair
  }else{
    scores[napair[1],napair[2]] <- NA_integer_
  }
}else{
  stopifnot(length(napair)==0)
}

#Exercise compiled handling of integer NA scores, independently of the model likelihood.
stopifnot(is.integer(scores))
validation <- matrix(0,n.samples,n.samples)
if(validation.mode=="validate"){
  validation[1,2] <- 1 #cross-trap same-occasion match is legal in SCR Bernoulli
  validation[2,5] <- 2
}

data <- list(X=X,K=K,K1D=K1D,K2D=K2D,buff=buff,xlim=xlim,ylim=ylim,area=area,
             this.j=this.j,this.k=this.k,scores=scores,n.cat=n.cat,validation=validation,ID=trueID)
data <- prepare.SCR.data(data,obs,score)
inits <- list(D=D,lam0=lam0,sigma=sigma)
nimbuild <- get(init.name)(data=data,M=M,inits=inits,initTrue=FALSE,cluster=FALSE,score.init=score.init)

#Uniform-prior quadrature in one dimension: weights sum to one, not interval length.
#Golub-Welsch eigenvalue algorithm, implemented using base R.
quad <- function(order,lim){
  i <- seq_len(order-1)
  b <- i/sqrt(4*i^2-1)
  A <- matrix(0,order,order)
  A[cbind(i,i+1)] <- b
  A[cbind(i+1,i)] <- b
  e <- eigen(A,symmetric=TRUE)
  return(list(x=mean(lim)+diff(lim)*e$values/2,w=e$vectors[1,]^2))
}

logsumexp <- function(x){
  m <- max(x)
  if(!is.finite(m)){
    return(m)
  }

  return(m+log(sum(exp(x-m))))
}

#A bit mask identifies any subset of the six observed samples assigned to
#one individual. Integrate its encounter likelihood times the allocation
#factor. The empty subset gives the probability of remaining undetected.
row.integrals <- function(order){
  qx <- quad(order,xlim)
  qy <- quad(order,ylim)
  grid <- as.matrix(expand.grid(qx$x,qy$x))
  lw <- log(as.vector(outer(qx$w,qy$w)))
  rate <- lam0*exp(-e2dist(grid,X)^2/(2*sigma^2))
  if(obs=="Poisson"){
    lp0 <- -drop(rate%*%K1D)

    #Aggregated Poisson probabilities with the individual factorials cancelled.
    lp.capture <- log(sweep(rate,2,K1D,"*"))[,this.j,drop=FALSE]
  }else{
    #Here rate is the half-normal detection probability, despite its name.
    #Independently calculate the all-zero history and detection log-odds.
    lp.fail <- log1p(-rate)
    lp0 <- drop(lp.fail%*%rowSums(K2D))
    lp.capture <- (log(rate)-lp.fail)[,this.j,drop=FALSE]
  }

  lp <- rep(-Inf,2^n.samples)
  lp[1] <- logsumexp(lw+lp0)
  for(mask in seq_len(2^n.samples-1)){
    members <- which(bitwAnd(mask,2^(seq_len(n.samples)-1))>0)
    if(obs=="Poisson"||!anyDuplicated(cbind(this.j[members],this.k[members]))){
      lp[mask+1] <- logsumexp(lw+lp0+rowSums(lp.capture[,members,drop=FALSE]))
    }
  }

  return(lp)
}

#Restricted-growth strings: one representative per unlabeled partition.
setparts <- function(n){
  out <- list()
  rec <- function(v,mx){
    if(length(v)==n){
      out[[length(out)+1]] <<- v
      return()
    }

    for(b in seq_len(mx+1)){
      rec(c(v,b),max(mx,b))
    }
  }

  rec(1,1)
  return(do.call(rbind,out))
}

key <- function(id){
  return(paste(match(id,unique(id)),collapse=""))
}

P <- setparts(n.samples)
stopifnot(nrow(P)==203)

score.lp <- function(i,j,q){
  out <- 0
  if(multicat){
    for(o in seq_len(n.classifiers)){
      ss <- scores[o,i,j]
      if(!is.na(ss)){
        out <- out+log(score.init[o,q,ss])
      }
    }
  }else{
    ss <- scores[i,j]
    if(!is.na(ss)){
      out <- dpois(ss,score.init[q],log=TRUE)
    }
  }

  return(out)
}

posterior.enumerate <- function(order){
  ilp <- row.integrals(order)
  res <- list()
  for(r in seq_len(nrow(P))){
    id <- P[r,]
    C <- max(id)
    if(C<=M){
      lp <- 0
      for(b in seq_len(C)){
        mask <- sum(2^(which(id==b)-1))
        lp <- lp+ilp[mask+1]
      }

      for(i in seq_len(n.samples-1)){
        for(j in (i+1):n.samples){
          q <- 2-as.integer(id[i]==id[j])
          if(validation[i,j]>0&&validation[i,j]!=q){
            lp <- -Inf
          }else{
            lp <- lp+score.lp(i,j,q)
          }
        }
      }

      if(is.finite(lp)){
        for(N in C:M){
          #Integrating out ACs makes the augmented labels exchangeable again.
          #Summing label configurations gives (N)_C; p0 is already integrated.
          l <- lp+dpois(N,lambda.N,log=TRUE)+lfactorial(N)-lfactorial(N-C)+(N-C)*ilp[1]
          res[[length(res)+1]] <- data.frame(key=key(id),N=N,lp=l)
        }
      }
    }
  }

  ex <- do.call(rbind,res)
  ex$p <- exp(ex$lp-logsumexp(ex$lp))
  return(ex)
}

ex.low <- posterior.enumerate(quad.order)
ex <- posterior.enumerate(2*quad.order)
stopifnot(identical(ex.low[,c("key","N")],ex[,c("key","N")]))
quad.TV <- 0.5*sum(abs(ex.low$p-ex$p))
cat("Quadrature convergence, joint TV:",quad.TV,"\n")
if(quad.TV>1e-6){
  stop("Increase quad.order before comparing MCMC to the numerical posterior.")
}

exN <- tapply(ex$p,ex$N,sum)
exP <- tapply(ex$p,ex$key,sum)

#Build the actual SCR model with ecological and score parameters held fixed.
#ACs must still be sampled: fixing them would change the reference posterior.
library(nimble)
nimbleOptions(determinePredictiveNodesInModel=FALSE)
nimbleOptions(buildInterfacesForCompiledNestedNimbleFunctions=TRUE)
source(paste0("Nimble Functions SCR pairwise ",suffix,".R"))
source(paste0("NimbleModel SCR pairwise ",suffix,".R"))
setup <- setup.SCR.model(nimbuild,inits,score.init,validated,score.group)
Rmodel <- nimbleModel(NimModel,constants=setup$constants,data=setup$Nimdata,inits=setup$Niminits,check=FALSE)
stopifnot(is.finite(Rmodel$calculate()))
conf <- configureMCMC(Rmodel,nodes=NULL,monitors=c("N","ID"),useConjugacy=FALSE)
configure.SCR.samplers(conf,Rmodel,nimbuild,score.init,sigma.anchor=sigma,samplers=samplers,
  z.ups=3,sm.ups=3,sm.anchor.probs=c(0.05,0.95),s.scale=sigma)
if("SM" %in% samplers){
  sm.idx <- which(vapply(conf$getSamplers(),function(x){
    return(x$name)
  },character(1))=="IDSamplerSM")
  stopifnot(length(sm.idx)==1)
}

Rmcmc <- buildMCMC(conf)
Cmodel <- compileNimble(Rmodel,showCompilerOutput=TRUE)
Cmcmc <- compileNimble(Rmcmc,project=Rmodel,showCompilerOutput=TRUE)
set.seed(seed)
Cmcmc$run(niter)
S <- as.matrix(Cmcmc$mvSamples)
S <- S[complete.cases(S),,drop=FALSE]
S <- S[(floor(nrow(S)*burn)+1):nrow(S),,drop=FALSE]
Ns <- S[,"N"]
IDs <- S[,paste0("ID[",seq_len(n.samples),"]"),drop=FALSE]
keys <- apply(IDs,1,key)
exJ <- setNames(ex$p,paste(ex$key,ex$N,sep=":"))
mc.keys <- paste(keys,Ns,sep=":")
stopifnot(all(mc.keys %in% names(exJ)))
mcJ <- table(factor(mc.keys,levels=names(exJ)))/length(mc.keys)
mcN <- table(factor(Ns,levels=names(exN)))/length(Ns)
mcP <- table(factor(keys,levels=names(exP)))/length(keys)
tvN <- 0.5*sum(abs(mcN-exN))
tvP <- 0.5*sum(abs(mcP-exP))
tvJ <- 0.5*sum(abs(mcJ-exJ))
h <- floor(length(keys)/2)
tvHalf <- 0.5*sum(abs(table(factor(keys[1:h],levels=names(exP)))/h-
                     table(factor(keys[(h+1):(2*h)],levels=names(exP)))/h))
cat(sprintf("%s [%s] niter=%d TV(N)=%.4f TV(partition)=%.4f TV(joint)=%.4f TV(half vs half)=%.4f E[N] reference=%.3f mcmc=%.3f\n",
  suffix,paste(samplers,collapse="+"),niter,tvN,tvP,tvJ,tvHalf,sum(as.numeric(names(exN))*exN),mean(Ns)))
if(length(napair)==2){
  matched <- vapply(strsplit(ex$key,""),function(x){
    return(x[napair[1]]==x[napair[2]])
  },logical(1))
  cat("Missing-score pair match probability: reference",sum(ex$p[matched]),"MCMC",mean(IDs[,napair[1]]==IDs[,napair[2]]),"\n")
}

cat("N reference:",round(exN,4),"\nN MCMC:",round(as.numeric(mcN),4),"\n")
top <- head(order(-exP),6)
print(round(rbind(reference=exP[top],mcmc=as.numeric(mcP[top])),4))
print(check.SCR.state(Cmodel,nimbuild))
if("SM" %in% samplers){
  print(Cmcmc$samplerFunctions[[sm.idx]]$getDiagnostics())
}
