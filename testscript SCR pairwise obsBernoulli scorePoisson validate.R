#Run in a fresh R session from the repository root.
source("sim.SCR.pairwise.obsBernoulli.scorePoisson.validate.R")

buff <- 3
X <- as.matrix(expand.grid(3:11,3:11))
area <- get.area(X,buff)

D <- 0.3

lam0 <- 0.25
sigma <- 0.5
K <- 5

seed <- NULL

lambda.match <- c(16,6)
score.init <- c(16,6) #rough initial score means; can differ from simulation values

n.validate <- 100
validation.strategy <- "high" #random, high, match-favoring, ambiguous, stratified
validation.fraction <- NULL #alternative to absolute budget; set n.validate=0
validation.score <- NULL #defaults to rough design parameters
validation.prior <- 0.02
validation.strata <- 5
validation.seed <- NULL

data <- sim.SCR.pairwise.obsBernoulli.scorePoisson.validate(D=D,area=area,lam0=lam0,sigma=sigma,K=K,X=X,buff=buff,
  lambda.match=lambda.match,seed=seed,n.validate=n.validate,validation.strategy=validation.strategy,validation.fraction=validation.fraction,
  validation.score=validation.score,validation.prior=validation.prior,validation.strata=validation.strata,
  validation.seed=validation.seed)

#some capture recapture stats
print(c(N=data$N,n=data$n,n.samples=data$n.samples))
#validation results
table(factor(data$validation[data$validation>0],levels=1:2,labels=c("match","nonmatch")))

library(nimble)
library(coda)
nimbleOptions(determinePredictiveNodesInModel=FALSE)
nimbleOptions(buildInterfacesForCompiledNestedNimbleFunctions=TRUE)
source("init.data.SCR.pairwise.obsBernoulli.scorePoisson.validate.R")
source("Nimble Functions SCR pairwise obsBernoulli scorePoisson validate.R")
source("NimbleModel SCR pairwise obsBernoulli scorePoisson validate.R")

M <- 150
if(M<=data$N){
  stop("Increase M above simulated N.")
}

inits <- list(D=0.3,lam0=0.25,sigma=0.5)
initTrue <- FALSE

K2D <- matrix(1,nrow(X),K) #1 if trap operates on occasion, 0 otherwise
data$K2D <- K2D

nimbuild <- init.data.SCR.pairwise.obsBernoulli.scorePoisson.validate(data=data,M=M,inits=inits,initTrue=initTrue,score.init=score.init)

score.group <- NULL

setup <- setup.SCR.model(nimbuild,inits,score.init,validated=TRUE,score.group=score.group)
Niminits <- setup$Niminits
constants <- setup$constants
Nimdata <- setup$Nimdata

parameters <- c("D","lambda","lam0","sigma",setup$score.param,"N","n")

nt <- 2 #thinning rate

#Custom sampler controls. The AC sampler is always included.
use.SM <- TRUE
sm.ups <- 100
sm.anchor.probs <- c(0.05,0.95) #uniform, match-favoring
sm.anchor.spatial <- 1 #weight of spatial affinity in fixed anchor evidence
sm.spatial <- 1 #weight of spatial affinity in sequential split allocation
sm.ac.scale <- 1.5 #AC proposal SD multiplier, relative to sigma/sqrt(captures)
sm.ac.uniform <- 0.1 #uniform mixture weight in AC proposal
id.uniform <- 0.05 #uniform mixture weight in fixed-N spatial ID proposals
sm.report <- 0
z.ups <- round(M*0.5)

samplers <- c("ID","Z")
if(use.SM){
  samplers <- c(samplers,"SM")
}

start.time <- Sys.time()
Rmodel <- nimbleModel(NimModel,constants=constants,data=Nimdata,inits=Niminits,check=FALSE)
if(!is.finite(Rmodel$calculate())){
  stop("Initial model log probability is not finite; check inits and initialization.")
}

conf <- configureMCMC(Rmodel,nodes=c("D","lam0","sigma",setup$score.param),
  monitors=parameters,thin=nt,useConjugacy=FALSE)

configure.SCR.samplers(conf,Rmodel,nimbuild,score.init,sigma.anchor=inits$sigma,samplers=samplers,
  z.ups=z.ups,sm.ups=sm.ups,sm.report=sm.report,sm.anchor.probs=sm.anchor.probs,
  sm.anchor.spatial=sm.anchor.spatial,sm.spatial=sm.spatial,
  sm.ac.scale=sm.ac.scale,sm.ac.uniform=sm.ac.uniform,id.uniform=id.uniform)

conf$addSampler(target=c("lam0","sigma"),type="RW_block",control = list(adaptive=TRUE,tries=1),silent=TRUE)

if(use.SM){
  sm.idx <- which(vapply(conf$getSamplers(),function(x){
    return(x$name)
  },character(1))=="IDSamplerSM")
  stopifnot(length(sm.idx)==1)
}

Rmcmc <- buildMCMC(conf)
Cmodel <- compileNimble(Rmodel)
Cmcmc <- compileNimble(Rmcmc,project=Rmodel)

start.time2 <- Sys.time()
Cmcmc$run(2500,reset=FALSE) #can keep running this line to extend sampler
end.time <- Sys.time()

print(end.time-start.time)
print(end.time-start.time2)

print(check.SCR.state(Cmodel,nimbuild))

mvSamples <- as.matrix(Cmcmc$mvSamples)
plot(mcmc(mvSamples[500:nrow(mvSamples),])) #discarding some burnin here. Can't plot 1st sample which is all NA

#some targets
print(c(N=data$N,n=data$n,D=D,lambda=D*area))

#Inspect cumulative split-merge acceptance statistics.
getSMdiagnostics <- function(){
  d <- Cmcmc$samplerFunctions[[sm.idx]]$getDiagnostics()
  out <- data.frame(anchor=rep(c("uniform","match-favoring"),each=2),
                    move=rep(c("split","merge"),2),attempts=d[,1],accepted=d[,2],
                    acceptance.rate=ifelse(d[,1]>0,d[,2]/d[,1],NA),
                    mean.MH.prob=ifelse(d[,1]>0,d[,3]/d[,1],NA))
  return(out)
}
if(use.SM){
  print(getSMdiagnostics(),row.names=FALSE)
  #Optional: reset acceptance statistics without
  #resetting the MCMC or discarding posterior samples.
  #Cmcmc$samplerFunctions[[sm.idx]]$resetDiagnostics()
}
