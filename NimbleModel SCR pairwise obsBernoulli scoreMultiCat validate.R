NimModel <- nimbleCode({
  #N-prior data augmentation and uniform ACs over the rectangular state space.
  D ~ dunif(0,10)
  lam0 ~ dunif(0,1) #baseline detection probability per operating occasion
  sigma ~ dunif(0,10)

  #Independent match/nonmatch score distributions for each parameter group.
  for(g in 1:n.score.groups){
    for(q in 1:2){ #q=1 match, q=2 nonmatch
      for(c in 1:n.cat){
        alpha.match[g,q,c] <- 1
      }
      pi.match[g,q,1:n.cat] ~ ddirch(alpha.match[g,q,1:n.cat])
    }
  }

  lambda <- D*area
  N ~ dpois(lambda)
  for(i in 1:M){
    s[i,1] ~ dunif(xlim[1],xlim[2])
    s[i,2] ~ dunif(ylim[1],ylim[2])
    lam[i,1:J] <- GetDetectionRate(s=s[i,1:2],X=X[1:J,1:2],J=J,sigma=sigma,lam0=lam0,z=z[i])
    y.true[i,1:J,1:K] ~ dBernoulliMatrix(lam=lam[i,1:J],K2D=K2D[1:J,1:K],z=z[i])
  }
  for(o in 1:n.classifiers){
    for(q in 1:2){
      pi.match.use[o,q,1:n.cat] <- pi.match[score.group[o],q,1:n.cat]
    }
  }

  #Pairwise score likelihood evaluated in a single node
  scores.dummy ~ dPairScores(pi.match=pi.match.use[1:n.classifiers,1:2,1:n.cat],ID=ID[1:n.samples],
                             scores=scores[1:n.classifiers,1:n.samples,1:n.samples],
                             validation=validation[1:n.samples,1:n.samples],
                             n.samples=n.samples,n.classifiers=n.classifiers)

  #latent ID derived variables
  #number of detections per individual
  capcounts[1:M] <- Getcapcounts(y.true=y.true[1:M,1:J,1:K])

  #number of detected individuals
  n <- Getncap(capcounts=capcounts[1:M],ID=ID[1:n.samples])
})#end model

