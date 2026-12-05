GetDetectionRate <- nimbleFunction(
  run = function(s = double(1), lam0=double(0), sigma=double(0), 
                 X=double(2), J=double(0), z=double(0)){ 
    returnType(double(1))
    if(z==0) return(rep(0,J))
    if(z==1){
      d2 <- ((s[1]-X[1:J,1])^2 + (s[2]-X[1:J,2])^2)
      ans <- lam0*exp(-d2/(2*sigma^2))
      return(ans)
    }
  }
)

dPoissonVector <- nimbleFunction(
  run = function(x = double(1), lam = double(1), z = double(0),
                 log = integer(0)) {
    returnType(double(0))
    if(z==0){
      if(sum(x)>0){ #need this so z is not turned off if samples allocated to individual
        return(-Inf)
      }else{
        return(0)
      }
    }else{
      logProb <- sum(dpois(x, lambda = lam, log = TRUE))
      return(logProb)
    }
  }
)

#make dummy random vector generator to make nimble happy
rPoissonVector <- nimbleFunction(
  run = function(n = integer(0),lam = double(1),z = double(0)) {
    returnType(double(1))
    J=nimDim(lam)[1]
    out=numeric(J,value=0)
    return(out)
  }
)

Getcapcounts <- nimbleFunction(
  run = function(y.true=double(2)){
    returnType(double(1))
    M <- nimDim(y.true)[1]
    J <- nimDim(y.true)[2]
    capcounts=numeric(M, value = 0)
    for(i in 1:M){
      capcounts[i]=sum(y.true[i,1:J])
    }
    return(capcounts)
  }
)
Getncap <- nimbleFunction(
  run = function(capcounts=double(1),ID=double(1)){ #don't need ID, but nimble requires is it used in a function 
    returnType(double(0))
    M <- nimDim(capcounts)[1]
    nstate <- numeric(M, value = 0)
    for(i in 1:M){
      if(capcounts[i]>0){
        nstate[i] <- 1
      }
    }
    n.cap <- sum(nstate)
    return(n.cap)
  }
)

#Required custom update for N/z
zSampler <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model, mvSaved, target, control) {
    M <- control$M
    z.ups <- control$z.ups
    y.nodes <- control$y.nodes
    lam.nodes <- control$lam.nodes
    N.node <- control$N.node
    z.nodes <- control$z.nodes
    calcNodes <- control$calcNodes
  },
  run = function() {
    #build lists once per sweep using current latent IDs
    z.on <- rep(0,M)
    z.off <- rep(0,M)
    non.curr <- 0
    noff.curr <- 0
    for(i in 1:M){
      if(model$capcounts[i]==0){
        if(model$z[i]==1){
          non.curr <- non.curr+1
          z.on[non.curr] <- i
        }else{
          noff.curr <- noff.curr+1
          z.off[noff.curr] <- i
        }
      }
    }
    for(up in 1:z.ups){ #how many updates per iteration?
      #propose to add/subtract 1
      updown <- rbinom(1,1,0.5) #p=0.5 is symmetric. If you change this, must account for asymmetric proposal
      if(updown==0){#subtract
        #sample only undetected included individuals
        non.init <- non.curr
        if(non.init>0){
          pick.pos <- rcat(1,rep(1/non.init,non.init))
          pick <- z.on[pick.pos]
          N.init <- model$N[1]
          #get initial logprobs for N and y
          lp.initial.N <- model$getLogProb(N.node)
          lp.initial.y <- model$getLogProb(y.nodes[pick])

          #propose new N/z
          model$N[1] <<-  model$N[1] - 1
          model$z[pick] <<- 0
          
          #turn lam off
          model$calculate(lam.nodes[pick])

          #get proposed logprobs for N and y
          lp.proposed.N <- model$calculate(N.node)
          lp.proposed.y <- model$calculate(y.nodes[pick]) #will always be 0

          #MH step
          log_MH_ratio <- (lp.proposed.N + lp.proposed.y) - (lp.initial.N + lp.initial.y) + log(non.init/N.init) #removal proposal correction
          accept <- decide(log_MH_ratio)

          if(accept) {
            mvSaved["N",1][1] <<- model[["N"]]
            mvSaved["lam",1][pick,] <<- model[["lam"]][pick,]
            mvSaved["z",1][pick] <<- model[["z"]][pick]
            # move accepted individual from on list to off list.
            z.on[pick.pos] <- z.on[non.curr]
            z.on[non.curr] <- 0
            non.curr <- non.curr-1
            noff.curr <- noff.curr+1
            z.off[noff.curr] <- pick
          }else{
            model[["N"]] <<- mvSaved["N",1][1]
            model[["lam"]][pick,] <<- mvSaved["lam",1][pick,]
            model[["z"]][pick] <<- mvSaved["z",1][pick]
            model$calculate(y.nodes[pick])
            model$calculate(N.node)
          }
        }
      }else{#add
        if(noff.curr>0){
          pick.pos <- rcat(1,rep(1/noff.curr,noff.curr))
          pick <- z.off[pick.pos]
          N.init <- model$N[1]
          #get initial logprobs for N and y
          lp.initial.N <- model$getLogProb(N.node)
          lp.initial.y <- model$getLogProb(y.nodes[pick]) #will always be 0
          
          #propose new N/z
          model$N[1] <<-  model$N[1] + 1
          model$z[pick] <<- 1
          
          #turn lam on
          model$calculate(lam.nodes[pick])
          
          #get proposed logprobs for N and y
          lp.proposed.N <- model$calculate(N.node)
          lp.proposed.y <- model$calculate(y.nodes[pick])
          
          #MH step
          log_MH_ratio <- (lp.proposed.N + lp.proposed.y) - (lp.initial.N + lp.initial.y) + log((N.init+1)/(non.curr+1)) #addition proposal correction
          accept <- decide(log_MH_ratio)
          if(accept) {
            mvSaved["N",1][1] <<- model[["N"]]
            mvSaved["lam",1][pick,] <<- model[["lam"]][pick,]
            mvSaved["z",1][pick] <<- model[["z"]][pick]
            #move accepted individual from off list to on list.
            z.off[pick.pos] <- z.off[noff.curr]
            z.off[noff.curr] <- 0
            noff.curr <- noff.curr-1
            non.curr <- non.curr+1
            z.on[non.curr] <- pick
          }else{
            model[["N"]] <<- mvSaved["N",1][1]
            model[["lam"]][pick,] <<- mvSaved["lam",1][pick,]
            model[["z"]][pick] <<- mvSaved["z",1][pick]
            model$calculate(y.nodes[pick])
            model$calculate(N.node)
          }
        }
      }
    }
    #copy back to mySaved to update logProbs which was not done above
    copy(from = model, to = mvSaved, row = 1, nodes = calcNodes, logProb = TRUE)
  },
  methods = list( reset = function () {} )
)

#Log density of one pairwise score, match type q (1 = same ID, 2 = different ID).
#Categorical score s in 1:n.cat from classifier o, same as dcat(s, pi.match[o,q,1:n.cat]).
#pi.match is [classifier, match type, category]; the model decides whether classifiers share parameters.
pairLogDens <- nimbleFunction(
  run = function(s = double(0), q = double(0), o = double(0), pi.match = double(3)) {
    returnType(double(0))
    return(log(pi.match[o,q,s]))
  }
)

#Same pairs and classifiers as the old scores[o,i,j] nodes (upper triangle); NA scores are skipped.
dPairScores <- nimbleFunction(
  run = function(x = double(0), pi.match = double(3), ID = double(1), scores = double(3),
                 n.samples = integer(0), n.classifiers = integer(0), log = integer(0)) {
    returnType(double(0))
    logProb <- 0
    for(l1 in 1:(n.samples-1)){
      for(l2 in (l1+1):n.samples){
        q <- 2
        if(ID[l1]==ID[l2]){
          q <- 1
        }
        for(o in 1:n.classifiers){
          if(!is.na(scores[o,l1,l2])){
            logProb <- logProb + pairLogDens(s=scores[o,l1,l2], q=q, o=o, pi.match=pi.match)
          }
        }
      }
    }
    if(log){
      return(logProb)
    }else{
      return(exp(logProb))
    }
  }
)

#used to make nimble happy, not used.
rPairScores <- nimbleFunction(
  run = function(n = integer(0), pi.match = double(3), ID = double(1), scores = double(3),
                 n.samples = integer(0), n.classifiers = integer(0)) {
    returnType(double(0))
    return(0)
  }
)

IDSampler <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model, mvSaved, target, control) {
    M <-control$M
    J <- control$J
    n.samples <- control$n.samples
    this.j <- control$this.j
    calcNodes.y.true <- control$calcNodes.y.true
    scores <- control$scores
    n.classifiers <- control$n.classifiers
    score.node <- control$score.node
    calcNodes.all <- control$calcNodes.all
  },
  run = function() {
    s <- model$s
    z <- model$z

    for(l in 1:n.samples){
      propprobs <- model$lam[,this.j[l]]*z
      propprobs <- propprobs/sum(propprobs)
      pick <- rcat(1,prob=propprobs)
      if(model$ID[l]!=pick){ #skip if propose same ID.
        swapped <- c(mvSaved["ID",1][l],pick) #order swap.out then swap.in
        propprob <- propprobs[swapped[2]]
        backprob <- propprobs[swapped[1]]
        lp.initial.y.true <- model$getLogProb(calcNodes.y.true[swapped])
        lp.initial.total <- lp.initial.y.true
        model[["ID"]][l] <<- pick
        #p(select sample from this individual at this trap on this occasion)
        focalprob <- sum(mvSaved["ID",1]==mvSaved["ID",1][l]&this.j==this.j[l])/n.samples
        focalbackprob <- sum(model[["ID"]]==model[["ID"]][l]&this.j==this.j[l])/n.samples

        #forgive me, but this is just easier for me to track here
        ID.curr <- swapped[1]
        ID.cand <- swapped[2]

        #update y.true - swap em
        # model[["y.true"]][ID.curr,this.j[l]] <<- mvSaved["y.true",1][ID.cand,this.j[l]]
        # model[["y.true"]][ID.cand,this.j[l]] <<- mvSaved["y.true",1][ID.curr,this.j[l]]

        model[["y.true"]][ID.curr,this.j[l]] <<- model[["y.true"]][ID.curr,this.j[l]] - 1
        model[["y.true"]][ID.cand,this.j[l]] <<- model[["y.true"]][ID.cand,this.j[l]] + 1

        #score terms for pairs involving l, before (mvSaved IDs) and after (model IDs).
        #sameLLR counts only same-ID pairs; different-ID terms cancel in the MH ratio.
        ID.init <- mvSaved["ID",1][1:n.samples]
        ID.prop <- model[["ID"]][1:n.samples]
        lp.initial.scores <- sameLLR(l,ID.init)
        lp.proposed.scores <- sameLLR(l,ID.prop)
        lp.initial.total <- lp.initial.total + lp.initial.scores

        lp.proposed.y.true <- model$calculate(calcNodes.y.true[swapped])
        lp.proposed.total <- lp.proposed.y.true + lp.proposed.scores

        #MH step
        log_MH_ratio <- (lp.proposed.total + log(backprob) + log(focalbackprob)) -
          (lp.initial.total + log(propprob) + log(focalprob))
        accept <- decide(log_MH_ratio)

        if(accept){
          #copy model to mvSaved - dont need to keep up with logprobs
          mvSaved["y.true",1][ID.curr,this.j[l]] <<- model[["y.true"]][ID.curr,this.j[l]]
          mvSaved["y.true",1][ID.cand,this.j[l]] <<- model[["y.true"]][ID.cand,this.j[l]]
          mvSaved["ID",1][l] <<- model[["ID"]][l]
        }else{
          #set model back to mvSaved states
          model[["y.true"]][ID.curr,this.j[l]] <<- mvSaved["y.true",1][ID.curr,this.j[l]]
          model[["y.true"]][ID.cand,this.j[l]] <<- mvSaved["y.true",1][ID.cand,this.j[l]]
          #need to set logProbs back, not updated in mvSaved, so recalculate. not most efficient
          model$calculate(calcNodes.y.true[swapped])
          model[["ID"]][l] <<- mvSaved["ID",1][l]
        }
      }
    }
    #update score logProb
    model$calculate(score.node)

    capcounts <- Getcapcounts(y.true=model$y.true[1:M,1:J])
    n <- Getncap(capcounts=capcounts,ID=model$ID)
    model$capcounts <<- capcounts
    model$n[1] <<- n
    copy(from = model, to = mvSaved, row = 1, nodes = calcNodes.all, logProb = TRUE)
  },
  methods = list(
    #Sum over sample j's same-ID partners (under the ID vector given) of
    #log f(score | same ID) - log f(score | different ID), over classifiers.
    #Reads the upper triangle only and skips NA scores.
    sameLLR = function(j = double(0), ID = double(1)) {
      returnType(double(0))
      pm <- model$pi.match.use
      out <- 0
      for(m in 1:n.samples){
        if(m!=j){
          if(ID[m]==ID[j]){
            a <- min(j,m)
            b <- max(j,m)
            for(o in 1:n.classifiers){
              if(!is.na(scores[o,a,b])){
                out <- out + pairLogDens(s=scores[o,a,b],q=1,o=o,pi.match=pm) -
                  pairLogDens(s=scores[o,a,b],q=2,o=o,pi.match=pm)
              }
            }
          }
        }
      }
      return(out)
    },
    reset = function () {}
  )
)
