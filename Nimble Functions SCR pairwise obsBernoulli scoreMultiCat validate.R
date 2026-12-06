#Half-normal detection probability, shared across operating occasions within each trap.
GetDetectionRate <- nimbleFunction(
  run = function(s=double(1),lam0=double(0),sigma=double(0),X=double(2),J=double(0),z=double(0)){
    returnType(double(1))
    if(z==0){
      return(rep(0,J))
    }
    d2 <- (s[1]-X[1:J,1])^2+(s[2]-X[1:J,2])^2
    return(lam0*exp(-d2/(2*sigma^2)))
  }
)

#Bernoulli detection at operating trap-occasion cells; inactive cells require zero captures.
#Retain lam/lam0 names for compatibility; here they are probabilities.
dBernoulliMatrix <- nimbleFunction(
  run = function(x=double(2),lam=double(1),K2D=double(2),z=double(0),log=integer(0)){
    returnType(double(0))
    lp <- 0.0
    J <- nimDim(K2D)[1]
    K <- nimDim(K2D)[2]
    if(z==0){
      if(sum(x)>0){
        lp <- -Inf
      }
    }else{
      for(k in 1:K){
        for(j in 1:J){
          p <- lam[j]
          if(p<0|p>1|(x[j,k]!=0&x[j,k]!=1)){
            lp <- -Inf
          }else if(K2D[j,k]==0){
            if(x[j,k]==1){
              lp <- -Inf
            }
          }else if(x[j,k]==0){
            lp <- lp+log1p(-p)
          }else{
            lp <- lp+log(p)
          }
        }
      }
    }
    if(log){
      return(lp)
    }else{
      return(exp(lp))
    }
  }
)

rBernoulliMatrix <- nimbleFunction(
  run = function(n=integer(0),lam=double(1),K2D=double(2),z=double(0)){
    returnType(double(2))
    return(matrix(0,nimDim(K2D)[1],nimDim(K2D)[2]))
  }
)

Getcapcounts <- nimbleFunction(
  run = function(y.true=double(3)){
    returnType(double(1))
    M <- nimDim(y.true)[1]
    J <- nimDim(y.true)[2]
    K <- nimDim(y.true)[3]
    capcounts=numeric(M,value=0)
    for(i in 1:M){
      capcounts[i]=sum(y.true[i,1:J,1:K])
    }
    return(capcounts)
  }
)

Getncap <- nimbleFunction(
  run = function(capcounts=double(1),ID=double(1)){ #don't need ID, but nimble requires is it used in a function
    returnType(double(0))
    M <- nimDim(capcounts)[1]
    nstate <- numeric(M,value=0)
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
  setup = function(model,mvSaved,target,control){
    M <- control$M
    z.ups <- control$z.ups
    y.nodes <- control$y.nodes
    lam.nodes <- control$lam.nodes
    N.node <- control$N.node
    z.nodes <- control$z.nodes
    calcNodes <- control$calcNodes
  },
  run = function(){
    if(z.ups<1){
      return()
    }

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
          model$N[1] <<- model$N[1]-1
          model$z[pick] <<- 0

          #turn lam off
          model$calculate(lam.nodes[pick])

          #get proposed logprobs for N and y
          lp.proposed.N <- model$calculate(N.node)
          lp.proposed.y <- model$calculate(y.nodes[pick]) #will always be 0

          #MH step
          log_MH_ratio <- (lp.proposed.N+lp.proposed.y)-(lp.initial.N+lp.initial.y)+log(non.init/N.init) #removal proposal correction
          accept <- FALSE
          if(!is.nan(log_MH_ratio)){
            accept <- decide(log_MH_ratio)
          }

          if(accept){
            mvSaved["N",1][1] <<- model[["N"]]
            mvSaved["lam",1][pick,] <<- model[["lam"]][pick,]
            mvSaved["z",1][pick] <<- model[["z"]][pick]

            #move accepted individual from on list to off list.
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
          model$N[1] <<- model$N[1]+1
          model$z[pick] <<- 1

          #turn lam on
          model$calculate(lam.nodes[pick])

          #get proposed logprobs for N and y
          lp.proposed.N <- model$calculate(N.node)
          lp.proposed.y <- model$calculate(y.nodes[pick])

          #MH step
          log_MH_ratio <- (lp.proposed.N+lp.proposed.y)-(lp.initial.N+lp.initial.y)+log((N.init+1)/(non.curr+1)) #addition proposal correction
          accept <- FALSE
          if(!is.nan(log_MH_ratio)){
            accept <- decide(log_MH_ratio)
          }
          if(accept){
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
    copy(from=model,to=mvSaved,row=1,nodes=calcNodes,logProb=TRUE)
  },
  methods = list( reset = function(){} )
)

#fused likelihood from SCR V2.
#Log density of one pairwise score, match type q (1 = same ID, 2 = different ID).
pairLogDens <- nimbleFunction(
  run = function(s=double(0),q=double(0),o=double(0),pi.match=double(3)){
    returnType(double(0))
    return(log(pi.match[o,q,s]))
  }
)

#Scores matrix distribution
dPairScores <- nimbleFunction(
  run = function(x=double(0),pi.match=double(3),ID=double(1),scores=double(3),validation=double(2),
                 n.samples=integer(0),n.classifiers=integer(0),log=integer(0)){
    returnType(double(0))
    logProb <- 0
    if(n.samples<2){
      return(1-log) #empty pair likelihood
    }
    for(l1 in 1:(n.samples-1)){
      for(l2 in (l1+1):n.samples){
        q <- 2
        if(ID[l1]==ID[l2]){
          q <- 1
        }
        if(validation[l1,l2]>0&validation[l1,l2]!=q){
          if(log){
            return(-Inf)
          }else{
            return(0)
          }
        }
        for(o in 1:n.classifiers){
          if(!is.na(scores[o,l1,l2])){
            logProb <- logProb+pairLogDens(s=scores[o,l1,l2],q=q,o=o,pi.match=pi.match)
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
  run = function(n=integer(0),pi.match=double(3),ID=double(1),scores=double(3),validation=double(2),
                 n.samples=integer(0),n.classifiers=integer(0)){
    returnType(double(0))
    return(0)
  }
)


#Independence proposal on the rectangular state space. The uniform component
#preserves support when capture centroids are poor approximations to the AC posterior.
acProposalLogDens <- nimbleFunction(
  run = function(s=double(1),center=double(1),sd=double(0),xlim=double(1),ylim=double(1),uniform=double(0)){
    returnType(double(0))
    if(s[1]<xlim[1]|s[1]>xlim[2]|s[2]<ylim[1]|s[2]>ylim[2]){
      return(-Inf)
    }
    area <- (xlim[2]-xlim[1])*(ylim[2]-ylim[1])
    zx <- pnorm(xlim[2],mean=center[1],sd=sd)-pnorm(xlim[1],mean=center[1],sd=sd)
    zy <- pnorm(ylim[2],mean=center[2],sd=sd)-pnorm(ylim[1],mean=center[2],sd=sd)
    lnorm <- log(1-uniform)+dnorm(s[1],mean=center[1],sd=sd,log=TRUE)+
      dnorm(s[2],mean=center[2],sd=sd,log=TRUE)-log(zx)-log(zy)
    lunif <- log(uniform)-log(area)
    mx <- max(lnorm,lunif)
    return(mx+log(exp(lnorm-mx)+exp(lunif-mx)))
  }
)

rACProposal <- nimbleFunction(
  run = function(center=double(1),sd=double(0),xlim=double(1),ylim=double(1),uniform=double(0)){
    returnType(double(1))
    s <- numeric(2)
    if(runif(1,0,1)<uniform){
      s[1] <- runif(1,xlim[1],xlim[2])
      s[2] <- runif(1,ylim[1],ylim[2])
    }else{
      lx <- pnorm(xlim[1],mean=center[1],sd=sd)
      ux <- pnorm(xlim[2],mean=center[1],sd=sd)
      ly <- pnorm(ylim[1],mean=center[2],sd=sd)
      uy <- pnorm(ylim[2],mean=center[2],sd=sd)
      s[1] <- qnorm(runif(1,lx,ux),mean=center[1],sd=sd)
      s[2] <- qnorm(runif(1,ly,uy),mean=center[2],sd=sd)
    }
    return(s)
  }
)

#Fixed-N component transfer (and Bernoulli exchange) sampler.
#Each known-match component is an indivisible unit; incompatible moves are rejected.
IDSampler <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model,mvSaved,target,control){
    M <- control$M
    J <- control$J
    K <- control$K
    n.samples <- control$n.samples
    n.groups <- control$n.groups
    group.size <- control$group.size
    group.members <- control$group.members
    group.y <- control$group.y
    incompatible <- control$incompatible
    group.center <- control$group.center
    id.uniform <- control$id.uniform
    overlap <- control$overlap
    n.classifiers <- control$n.classifiers
    scores <- control$scores
    storage.mode(scores) <- "double"
    calcNodes.y.true <- control$calcNodes.y.true
    score.node <- control$score.node
    calcNodes.all <- control$calcNodes.all
  },
  run = function(){
    z <- model$z
    s <- model$s
    sigma <- model$sigma[1]
    y.true <- model$y.true
    ID <- model$ID
    z.on <- which(z==1)
    N.on <- length(z.on)
    if(n.groups<1|N.on<2){
      return()
    }
    pm <- model$pi.match.use
    head <- rep(0,M)
    next.group <- rep(0,n.groups)
    prev.group <- rep(0,n.groups)
    group.ID <- rep(0,n.groups)
    pos.on <- rep(0,M)
    for(h in 1:N.on){
      pos.on[z.on[h]] <- h
    }
    for(g in 1:n.groups){
      i <- ID[group.members[g,1]]
      group.ID[g] <- i
      next.group[g] <- head[i]
      if(head[i]>0){
        prev.group[head[i]] <- g
      }
      head[i] <- g
    }
    any.accept <- FALSE

    for(g in 1:n.groups){
      a <- group.ID[g]

      #Spatial recipient weights from the product of the focal component's
      #half-normal kernels. ACs and membership are unchanged by this update,
      #so the same normalized weights are used for the reverse focal move.
      lp <- rep(0,N.on)
      for(h in 1:N.on){
        i <- z.on[h]
        d2 <- (s[i,1]-group.center[g,1])^2+(s[i,2]-group.center[g,2])^2
        lp[h] <- -group.size[g]*d2/(2*max(sigma,1e-12)^2)
      }
      weights <- exp(lp-max(lp))
      weights <- (1-id.uniform)*weights/sum(weights)+id.uniform/N.on
      pick.pos <- rcat(1,prob=weights)
      b <- z.on[pick.pos]
      if(b!=a){
        exchange <- 0
        valid.move <- TRUE

        #Overlap means sharing an exact trap-occasion cell, not just an occasion.
        #A single overlapping recipient component is exchanged; multiple are rejected.
        h <- head[b]
        while(h>0){
          if(overlap[g,h]>0){
            if(exchange>0){
              valid.move <- FALSE
            }else{
              exchange <- h
            }
          }
          h <- next.group[h]
        }

        #Check all proposed recipient partners; group-internal links are unchanged.
        h <- head[b]
        while(h>0){
          if(h!=exchange){
            if(incompatible[g,h]>0){
              valid.move <- FALSE
            }
          }
          h <- next.group[h]
        }
        if(exchange>0){
          h <- head[a]
          while(h>0){
            if(h!=g){
              if(incompatible[exchange,h]>0){
                valid.move <- FALSE
              }
            }
            h <- next.group[h]
          }
        }
        if(valid.move){
          y.old.a <- y.true[a,1:J,1:K]
          y.old.b <- y.true[b,1:J,1:K]
          y.new.a <- y.old.a-group.y[g,1:J,1:K]
          y.new.b <- y.old.b+group.y[g,1:J,1:K]
          if(exchange>0){
            y.new.a <- y.new.a+group.y[exchange,1:J,1:K]
            y.new.b <- y.new.b-group.y[exchange,1:J,1:K]
          }
          log.q <- log(weights[pos.on[a]])-log(weights[pick.pos])
          log.alloc <- 0

          #Compute LLR differences by visiting only the two affected component lists.
          delta.scores <- 0
          h <- head[a]
          while(h>0){
            if(h!=g){
              delta.scores <- delta.scores-pairLLR(g,h,pm)
              if(exchange>0){
                delta.scores <- delta.scores+pairLLR(exchange,h,pm)
              }
            }
            h <- next.group[h]
          }
          h <- head[b]
          while(h>0){
            if(h!=exchange){
              delta.scores <- delta.scores+pairLLR(g,h,pm)
              if(exchange>0){
                delta.scores <- delta.scores-pairLLR(exchange,h,pm)
              }
            }
            h <- next.group[h]
          }
          swapped <- c(a,b)
          delta.y <- 0
          changed.y <- FALSE
          for(k in 1:K){
            for(j in 1:J){
              if(y.new.a[j,k]!=y.old.a[j,k]|y.new.b[j,k]!=y.old.b[j,k]){
                changed.y <- TRUE
              }
            }
          }
          if(changed.y){
            lp.old <- model$getLogProb(calcNodes.y.true[swapped])
            model$y.true[a,1:J,1:K] <<- y.new.a
            model$y.true[b,1:J,1:K] <<- y.new.b
            delta.y <- model$calculate(calcNodes.y.true[swapped])-lp.old
          }
          log.MH <- delta.y+delta.scores+log.q+log.alloc
          accept <- FALSE
          if(!is.nan(log.MH)){
            accept <- decide(log.MH)
          }
          if(accept){
            any.accept <- TRUE
            y.true[a,1:J,1:K] <- y.new.a
            y.true[b,1:J,1:K] <- y.new.b
            group.ID[g] <- b
            for(r in 1:group.size[g]){
              l <- group.members[g,r]
              ID[l] <- b
              model$ID[l] <<- b
            }
            if(exchange>0){
              group.ID[exchange] <- a
              for(r in 1:group.size[exchange]){
                l <- group.members[exchange,r]
                ID[l] <- a
                model$ID[l] <<- a
              }
            }

            #Replace the two linked-list entries, or transfer g to the head of b.
            prev.g <- prev.group[g]
            next.g <- next.group[g]
            if(exchange>0){
              prev.e <- prev.group[exchange]
              next.e <- next.group[exchange]
              if(prev.g>0){
                next.group[prev.g] <- exchange
              }else{
                head[a] <- exchange
              }
              if(next.g>0){
                prev.group[next.g] <- exchange
              }
              if(prev.e>0){
                next.group[prev.e] <- g
              }else{
                head[b] <- g
              }
              if(next.e>0){
                prev.group[next.e] <- g
              }
              prev.group[exchange] <- prev.g
              next.group[exchange] <- next.g
              prev.group[g] <- prev.e
              next.group[g] <- next.e
            }else{
              if(prev.g>0){
                next.group[prev.g] <- next.g
              }else{
                head[a] <- next.g
              }
              if(next.g>0){
                prev.group[next.g] <- prev.g
              }
              next.group[g] <- head[b]
              prev.group[g] <- 0
              if(head[b]>0){
                prev.group[head[b]] <- g
              }
              head[b] <- g
            }
          }else{
            if(changed.y){
              model$y.true[a,1:J,1:K] <<- y.old.a
              model$y.true[b,1:J,1:K] <<- y.old.b
              model$calculate(calcNodes.y.true[swapped])
            }
          }
        }
      }
    }
    if(any.accept){
      model$calculate(score.node)
      capcounts <- Getcapcounts(model$y.true)
      model$capcounts <<- capcounts
      model$n[1] <<- Getncap(capcounts,ID)
      mvSaved["ID",1] <<- ID
      mvSaved["capcounts",1] <<- model$capcounts
      mvSaved["n",1][1] <<- model$n[1]
      copy(from=model,to=mvSaved,row=1,nodes=calcNodes.all,logProb=TRUE)
    }
  },
  methods = list(
    #Sum individual score log likelihood ratios between two components.
    pairLLR = function(l=double(0),r=double(0),pm=double(3)){
      returnType(double(0))
      out <- 0.0
      for(i in 1:group.size[l]){
        for(j in 1:group.size[r]){
          a <- min(group.members[l,i],group.members[r,j])
          b <- max(group.members[l,i],group.members[r,j])
          for(o in 1:n.classifiers){
            if(!is.na(scores[o,a,b])){
              out <- out+pairLogDens(scores[o,a,b],1,o,pm)-pairLogDens(scores[o,a,b],2,o,pm)
            }
          }
        }
      }
      return(out)
    },
    reset = function(){}
  )
)

#Joint birth-split / death-merge sampler over indivisible components.
IDSamplerSM <- nimbleFunction(
  contains = sampler_BASE,
  setup = function(model,mvSaved,target,control){
    M <- control$M
    J <- control$J
    K <- control$K
    n.samples <- control$n.samples
    n.groups <- control$n.groups
    group.size <- control$group.size
    group.members <- control$group.members
    group.y <- control$group.y
    incompatible <- control$incompatible
    group.center <- control$group.center
    xlim <- control$xlim
    ylim <- control$ylim
    log.area <- log(control$area)
    sm.ac.scale <- control$sm.ac.scale
    sm.ac.uniform <- control$sm.ac.uniform
    sm.spatial <- control$sm.spatial
    lam.nodes <- control$lam.nodes
    s.nodes <- control$s.nodes
    n.classifiers <- control$n.classifiers
    scores <- control$scores
    storage.mode(scores) <- "double"

    calcNodes.y.true <- control$calcNodes.y.true
    score.node <- control$score.node
    N.node <- control$N.node
    calcNodes.all <- control$calcNodes.all
    sm.ups <- control$sm.ups
    sm.report <- control$sm.report
    calls <- 0
    anchor.probs <- control$sm.anchor.probs
    anchor.pairs <- control$sm.anchor.pairs
    anchor.cdf <- control$sm.anchor.cdf
    n.pairs <- nrow(anchor.pairs)

    #Rows: uniform split/merge, ambiguous split/merge, match-favoring split/merge.
    #Columns: attempts (including incompatible merges and splits at N=M), accepted, sum MH probabilities.
    diagnostics <- matrix(0,6,3)
  },
  run = function(){
    if(n.groups<2|sm.ups<1){
      return()
    }
    ID <- model$ID
    sigma <- max(model$sigma[1],1e-12)
    z <- model$z
    N <- model$N[1]

    #Build linked lists and excluded-ID list once per call.
    head <- rep(0,M)
    next.group <- rep(0,n.groups)
    group.ID <- rep(0,n.groups)
    z.off <- rep(0,M)
    noff <- 0
    for(i in 1:M){
      if(z[i]==0){
        noff <- noff+1
        z.off[noff] <- i
      }
    }
    for(l in 1:n.groups){
      i <- ID[group.members[l,1]]
      group.ID[l] <- i
      next.group[l] <- head[i]
      head[i] <- l
    }
    group <- rep(0,n.groups)
    side <- rep(0,n.groups)
    y.old.a <- matrix(0,J,K)
    y.old.b <- matrix(0,J,K)
    y.new.a <- matrix(0,J,K)
    y.new.b <- matrix(0,J,K)
    any.accept <- FALSE
    pm <- model$pi.match.use
    for(up in 1:sm.ups){
      #Fixed mixture: each component is reversible conditional on ordered anchors.
      method <- rcat(1,prob=anchor.probs)
      if(method==1){
        lo <- floor(runif(1,0,n.pairs))+1
      }else{
        u <- runif(1,0,1)
        lo <- 1
        hi <- n.pairs
        while(lo<hi){
          mid <- floor((lo+hi)/2)
          if(u<anchor.cdf[mid,method-1]){
            hi <- mid
          }else{
            lo <- mid+1
          }
        }
      }
      l1 <- anchor.pairs[lo,1]
      l2 <- anchor.pairs[lo,2]
      if(rbinom(1,1,0.5)==1){
        tmp <- l1
        l1 <- l2
        l2 <- tmp
      }
      a <- group.ID[l1]
      b <- group.ID[l2]
      split <- (a==b)
      diag.row <- 2*method
      if(split){
        diag.row <- diag.row-1
      }
      diagnostics[diag.row,1] <<- diagnostics[diag.row,1]+1
      pick.pos <- 0
      valid.move <- TRUE
      if(split){
        if(noff==0){
          valid.move <- FALSE
        }
      }else{
        #A merge must satisfy every cross-component constraint.
        #Bernoulli trap-occasion overlap is included in incompatible.
        l <- head[a]
        while(l>0&valid.move){
          r <- head[b]
          while(r>0&valid.move){
            if(incompatible[l,r]>0){
              valid.move <- FALSE
            }
            r <- next.group[r]
          }
          l <- next.group[l]
        }
      }
      if(valid.move){
        if(split){
          pick.pos <- floor(runif(1,0,noff))+1
          b <- z.off[pick.pos]
        }

        #Anchors first; collect remaining components from the affected linked lists.
        group[1] <- l1
        group[2] <- l2
        m <- 2
        for(g in 1:2){
          i <- a
          if(g==2){
            i <- b
          }
          l <- head[i]
          while(l>0){
            if(l!=l1&l!=l2){
              m <- m+1
              group[m] <- l
            }
            l <- next.group[l]
          }
        }

        #Insertion sort only the non-anchor components: canonical order independent
        #of linked-list history or whether the current move is a split or merge.
        if(m>3){
          for(t in 4:m){
            key <- group[t]
            j <- t-1
            keep.shifting <- TRUE
            while(j>=3&keep.shifting){
              if(group[j]>key){
                group[j+1] <- group[j]
                j <- j-1
              }else{
                keep.shifting <- FALSE
              }
            }
            group[j+1] <- key
          }
        }
        side[1] <- 1
        side[2] <- 2
        log.p.split <- 0

        #Running capture centroids of the two partial groups. Spatial affinity
        #approximates the integrated half-normal product for positive captures.
        center.a <- group.center[l1,1:2]
        center.b <- group.center[l2,1:2]
        count.a <- group.size[l1]
        count.b <- group.size[l2]

        #Cross-group LLR: negative for split, positive for merge.
        cross.llr <- pairLLR(l1,l2,pm)
        if(m>2){
          for(t in 3:m){
            l <- group[t]
            w1 <- 0
            w2 <- 0
            for(j in 1:(t-1)){
              llr <- pairLLR(l,group[j],pm)
              if(side[j]==1){
                w1 <- w1+llr
              }else{
                w2 <- w2+llr
              }
            }

            #Score- and spatially informed allocation, with a small probability floor to
            #preserve support for the reverse move (and avoid log(0)).
            ng <- group.size[l]
            d2a <- (center.a[1]-group.center[l,1])^2+(center.a[2]-group.center[l,2])^2
            d2b <- (center.b[1]-group.center[l,1])^2+(center.b[2]-group.center[l,2])^2
            spatial.a <- log(count.a/(count.a+ng))-count.a*ng/(count.a+ng)*d2a/(2*sigma^2)
            spatial.b <- log(count.b/(count.b+ng))-count.b*ng/(count.b+ng)*d2b/(2*sigma^2)
            diff <- w1-w2+sm.spatial*(spatial.a-spatial.b)
            if(is.nan(diff)){
              diff <- 0
            }
            diff <- max(-30,min(30,diff))
            prob.a <- 1/(1+exp(-diff))
            prob.a <- max(0.000001,min(0.999999,prob.a))
            if(split){
              side[t] <- 2-rbinom(1,1,prob.a)
            }else{
              #Replay the reverse split: force the original assignment.
              side[t] <- 1
              if(group.ID[l]==b){
                side[t] <- 2
              }
            }
            if(side[t]==1){
              log.p.split <- log.p.split+log(prob.a)
              cross.llr <- cross.llr+w2
              center.a <- (count.a*center.a+ng*group.center[l,1:2])/(count.a+ng)
              count.a <- count.a+ng
            }else{
              log.p.split <- log.p.split+log(1-prob.a)
              cross.llr <- cross.llr+w1
              center.b <- (count.b*center.b+ng*group.center[l,1:2])/(count.b+ng)
              count.b <- count.b+ng
            }
          }
        }

        #Construct proposed encounter histories. Full row likelihoods are used.
        y.old.a <- model$y.true[a,1:J,1:K]
        y.old.b <- model$y.true[b,1:J,1:K]
        for(k in 1:K){
          for(j in 1:J){
            y.new.a[j,k] <- 0
            y.new.b[j,k] <- 0
          }
        }
        for(t in 1:m){
          l <- group[t]
          for(k in 1:K){
            for(j in 1:J){
              if(split&side[t]==2){
                y.new.b[j,k] <- y.new.b[j,k]+group.y[l,j,k]
              }else{
                y.new.a[j,k] <- y.new.a[j,k]+group.y[l,j,k]
              }
            }
          }
        }
        log.alloc <- 0

        #Propose both ACs after allocating the samples. The reverse merge draws
        #the combined AC around the pooled centroid and refreshes the excluded
        #AC from its uniform prior. The reverse split replays the same allocation
        #and evaluates the original two ACs at their side-specific densities.
        center.all <- (count.a*center.a+count.b*center.b)/(count.a+count.b)
        sd.a <- max(1e-6,sm.ac.scale*sigma/sqrt(count.a))
        sd.b <- max(1e-6,sm.ac.scale*sigma/sqrt(count.b))
        sd.all <- max(1e-6,sm.ac.scale*sigma/sqrt(count.a+count.b))
        s.old.a <- model$s[a,1:2]
        s.old.b <- model$s[b,1:2]
        if(split){
          s.new.a <- rACProposal(center.a,sd.a,xlim,ylim,sm.ac.uniform)
          s.new.b <- rACProposal(center.b,sd.b,xlim,ylim,sm.ac.uniform)
          log.q.s <- acProposalLogDens(s.old.a,center.all,sd.all,xlim,ylim,sm.ac.uniform)-log.area-
            acProposalLogDens(s.new.a,center.a,sd.a,xlim,ylim,sm.ac.uniform)-
            acProposalLogDens(s.new.b,center.b,sd.b,xlim,ylim,sm.ac.uniform)
        }else{
          s.new.a <- rACProposal(center.all,sd.all,xlim,ylim,sm.ac.uniform)
          s.new.b <- c(runif(1,xlim[1],xlim[2]),runif(1,ylim[1],ylim[2]))
          log.q.s <- acProposalLogDens(s.old.a,center.a,sd.a,xlim,ylim,sm.ac.uniform)+
            acProposalLogDens(s.old.b,center.b,sd.b,xlim,ylim,sm.ac.uniform)-
            acProposalLogDens(s.new.a,center.all,sd.all,xlim,ylim,sm.ac.uniform)+log.area
        }
        swapped <- c(a,b)
        lp.old <- model$getLogProb(calcNodes.y.true[swapped])+model$getLogProb(N.node)

        #Augmentation prior 1/choose(M,N) and uniform excluded-ID proposal
        #cancel to log(N+1) for split and -log(N) for merge. Keep actual N prior.
        if(split){
          model$z[b] <<- 1
          model$N[1] <<- N+1
          log.q <- log(N+1)-log.p.split
          delta.scores <- -cross.llr
        }else{
          model$z[b] <<- 0
          model$N[1] <<- N-1
          log.q <- -log(N)+log.p.split
          delta.scores <- cross.llr
        }
        model$s[a,1:2] <<- s.new.a
        model$s[b,1:2] <<- s.new.b
        model$calculate(lam.nodes[swapped])
        model$y.true[a,1:J,1:K] <<- y.new.a
        model$y.true[b,1:J,1:K] <<- y.new.b
        lp.new <- model$calculate(calcNodes.y.true[swapped])+model$calculate(N.node)

        #All four AC priors are uniform, so their densities cancel. Check
        #support explicitly in case of an inverse-CDF numerical endpoint error.
        log.MH <- lp.new-lp.old+log.alloc+delta.scores+log.q+log.q.s
        if(s.new.a[1]<xlim[1]|s.new.a[1]>xlim[2]|s.new.a[2]<ylim[1]|s.new.a[2]>ylim[2]|
           s.new.b[1]<xlim[1]|s.new.b[1]>xlim[2]|s.new.b[2]<ylim[1]|s.new.b[2]>ylim[2]){
          log.MH <- -Inf
        }
        accept <- FALSE
        if(!is.nan(log.MH)){
          diagnostics[diag.row,3] <<- diagnostics[diag.row,3]+exp(min(0,log.MH))
          accept <- decide(log.MH)
        }
        if(accept){
          any.accept <- TRUE
          diagnostics[diag.row,2] <<- diagnostics[diag.row,2]+1
          if(split){
            N <- N+1
            z[b] <- 1
            z.off[pick.pos] <- z.off[noff]
            z.off[noff] <- 0
            noff <- noff-1
          }else{
            N <- N-1
            z[b] <- 0
            noff <- noff+1
            z.off[noff] <- b
          }

          #Rebuild only the two affected linked lists.
          head[a] <- 0
          head[b] <- 0
          for(t in 1:m){
            l <- group[t]
            i <- a
            if(split&side[t]==2){
              i <- b
            }
            group.ID[l] <- i
            for(r in 1:group.size[l]){
              sample.l <- group.members[l,r]
              ID[sample.l] <- i
              model$ID[sample.l] <<- i
            }
            next.group[l] <- head[i]
            head[i] <- l
          }
        }else{
          #Restore all changed state, then refresh the affected log probabilities.
          model$s[a,1:2] <<- s.old.a
          model$s[b,1:2] <<- s.old.b
          model$z[b] <<- z[b]
          model$N[1] <<- N
          model$y.true[a,1:J,1:K] <<- y.old.a
          model$y.true[b,1:J,1:K] <<- y.old.b
          model$calculate(lam.nodes[swapped])
          model$calculate(calcNodes.y.true[swapped])
          model$calculate(N.node)
        }
      }
    }

    #Full score likelihood is stale during local updates but not used there.
    #Synchronize once per sampler call after all proposals.
    if(any.accept){
      model$calculate(s.nodes)
      model$calculate(score.node)
      capcounts <- Getcapcounts(model$y.true)
      model$capcounts <<- capcounts
      model$n[1] <<- Getncap(capcounts,ID)
      mvSaved["ID",1] <<- ID
      mvSaved["capcounts",1] <<- model$capcounts
      mvSaved["n",1][1] <<- model$n[1]
      mvSaved["z",1] <<- z
      copy(from=model,to=mvSaved,row=1,nodes=calcNodes.all,logProb=TRUE)
    }
    calls <<- calls+1
    if(sm.report>0){
      if(calls %% sm.report==0){
        print("IDSamplerSM: uniform S/M, ambiguous S/M, match-favoring S/M; attempts, accepted, sum MH probability")
        print(diagnostics)
      }
    }
  },
  methods = list(
    #Sum individual score log likelihood ratios between two components.
    pairLLR = function(l=double(0),r=double(0),pm=double(3)){
      returnType(double(0))
      out <- 0.0
      for(i in 1:group.size[l]){
        for(j in 1:group.size[r]){
          a <- min(group.members[l,i],group.members[r,j])
          b <- max(group.members[l,i],group.members[r,j])
          for(o in 1:n.classifiers){
            if(!is.na(scores[o,a,b])){
              out <- out+pairLogDens(scores[o,a,b],1,o,pm)-pairLogDens(scores[o,a,b],2,o,pm)
            }
          }
        }
      }
      return(out)
    },
    getDiagnostics = function(){
      returnType(double(2))
      return(diagnostics)
    },
    resetDiagnostics = function(){
      calls <<- 0
      for(i in 1:6){
        for(j in 1:3){
          diagnostics[i,j] <<- 0
        }
      }
    },
    reset = function(){
      resetDiagnostics()
    }
  )
)

sSampler <- nimbleFunction(
  #name = 'sampler_RW',
  contains = sampler_BASE,
  setup = function(model,mvSaved,target,control){
    i <- control$i
    xlim <- control$xlim
    ylim <- control$ylim

    ##control list extraction
    #logScale            <- extractControlElement(control, 'log',                 FALSE)
    #reflective          <- extractControlElement(control, 'reflective',          FALSE)
    adaptive <- extractControlElement(control,'adaptive',TRUE)
    adaptInterval <- extractControlElement(control,'adaptInterval',200)
    adaptFactorExponent <- extractControlElement(control,'adaptFactorExponent',0.8)
    scale <- extractControlElement(control,'scale',1)

    ##node list generation
    #targetAsScalar <- model$expandNodeNames(target, returnScalarComponents = TRUE)
    calcNodes <- model$getDependencies(target)

    #calcNodesNoSelf <- model$getDependencies(target, self = FALSE)
    #isStochCalcNodesNoSelf <- model$isStoch(calcNodesNoSelf)   ## should be made faster
    #calcNodesNoSelfDeterm <- calcNodesNoSelf[!isStochCalcNodesNoSelf]
    #calcNodesNoSelfStoch <- calcNodesNoSelf[isStochCalcNodesNoSelf]
    ##numeric value generation
    scaleOriginal <- scale
    timesRan <- 0
    timesAccepted <- 0
    timesAdapted <- 0
    scaleHistory <- c(0,0) ##scaleHistory
    acceptanceHistory <- c(0,0) ##scaleHistory
    if(nimbleOptions('MCMCsaveHistory')){
      saveMCMChistory <- TRUE
    }else{
      saveMCMChistory <- FALSE
    }
    optimalAR <- 0.44
    gamma1 <- 0

    ##checks
    #if(length(targetAsScalar) > 1)   stop('cannot use RW sampler on more than one target; try RW_block sampler')
    #if(model$isDiscrete(target))     stop('cannot use RW sampler on discrete-valued target; try slice sampler')
    #if(logScale & reflective)        stop('cannot use reflective RW sampler on a log scale (i.e. with options log=TRUE and reflective=TRUE')
    if(adaptFactorExponent<0){
      stop('cannot use RW sampler with adaptFactorExponent control parameter less than 0')
    }
    if(scale<0){
      stop('cannot use RW sampler with scale control parameter less than 0')
    }
  },
  run = function(){
    z <- model$z[i]
    if(z==0){#propose from uniform prior
      model$s[i,1:2] <<- c(runif(1,xlim[1],xlim[2]),runif(1,ylim[1],ylim[2]))
      model$calculate(calcNodes)
      copy(from=model,to=mvSaved,row=1,nodes=calcNodes,logProb=TRUE)
    }else{#MH
      s.cand=c(rnorm(1,model$s[i,1],scale),rnorm(1,model$s[i,2],scale))
      inbox=s.cand[1]<xlim[2]&s.cand[1]>xlim[1]&s.cand[2]<ylim[2]&s.cand[2]>ylim[1]
      if(inbox){
        model_lp_initial <- model$getLogProb(calcNodes)
        model$s[i,1:2] <<- s.cand
        model_lp_proposed <- model$calculate(calcNodes)
        log_MH_ratio <- model_lp_proposed-model_lp_initial
        accept <- decide(log_MH_ratio)
        if(accept){
          copy(from=model,to=mvSaved,row=1,nodes=calcNodes,logProb=TRUE)
        }else{
          copy(from=mvSaved,to=model,row=1,nodes=calcNodes,logProb=TRUE)
        }
        if(adaptive){ #we only tune for z=1 proposals
          adaptiveProcedure(accept)
        }
      }
    }
  },
  methods = list(
    adaptiveProcedure = function(jump=logical()){
      timesRan <<- timesRan+1
      if(jump){
        timesAccepted <<- timesAccepted+1
      }
      if(timesRan %% adaptInterval==0){
        acceptanceRate <- timesAccepted/timesRan
        timesAdapted <<- timesAdapted+1
        if(saveMCMChistory){
          setSize(scaleHistory,timesAdapted) ##scaleHistory
          scaleHistory[timesAdapted] <<- scale ##scaleHistory
          setSize(acceptanceHistory,timesAdapted) ##scaleHistory
          acceptanceHistory[timesAdapted] <<- acceptanceRate ##scaleHistory
        }
        gamma1 <<- 1/((timesAdapted+3)^adaptFactorExponent)
        gamma2 <- 10*gamma1
        adaptFactor <- exp(gamma2*(acceptanceRate-optimalAR))
        scale <<- scale*adaptFactor

        ##If there are upper and lower bounds, enforce a maximum scale of
        ##0.5 * (upper-lower).  This is arbitrary but reasonable.
        ##Otherwise, for a poorly-informed posterior,
        ##the scale could grow without bound to try to reduce
        ##acceptance probability.  This creates enormous cost of
        ##reflections.
        #if(reflective) {
        #lower <- model$getBound(target, 'lower')
        #upper <- model$getBound(target, 'upper')
        #if(scale >= 0.5*(upper-lower)) {
        #scale <<- 0.5*(upper-lower)
        #}
        #}
        timesRan <<- 0
        timesAccepted <<- 0
      }
    },
    getScaleHistory = function(){ ##scaleHistory
      returnType(double(1))
      if(saveMCMChistory){
        return(scaleHistory)
      }else{
        print("Please set 'nimbleOptions(MCMCsaveHistory = TRUE)' before building the MCMC")
        return(numeric(1,0))
      }
    },
    getAcceptanceHistory = function(){ ##scaleHistory
      returnType(double(1))
      if(saveMCMChistory){
        return(acceptanceHistory)
      }else{
        print("Please set 'nimbleOptions(MCMCsaveHistory = TRUE)' before building the MCMC")
        return(numeric(1,0))
      }
    },
    ##getScaleHistoryExpanded = function() {                                                 ## scaleHistory
    ##scaleHistoryExpanded <- numeric(timesAdapted*adaptInterval, init=FALSE)            ## scaleHistory
    ##for(iTA in 1:timesAdapted)                                                         ## scaleHistory
    ##for(j in 1:adaptInterval)                                                      ## scaleHistory
    ##scaleHistoryExpanded[(iTA-1)*adaptInterval+j] <- scaleHistory[iTA]         ## scaleHistory
    ##returnType(double(1)); return(scaleHistoryExpanded) },                             ## scaleHistory
    reset = function(){
      scale <<- scaleOriginal
      timesRan <<- 0
      timesAccepted <<- 0
      timesAdapted <<- 0
      if(saveMCMChistory){
        scaleHistory <<- c(0,0) ##scaleHistory
        acceptanceHistory <<- c(0,0)
      }
      gamma1 <<- 0
    }
  )
)

#State-independent anchor mixture. Initial sigma and score parameters remain
#fixed in this calculation; both ordered anchor orientations are equiprobable.
prepare.SM.anchors <- function(nimbuild,score.init,sigma.anchor,sm.anchor.probs=c(0.05,0.10,0.85),
                               sm.anchor.c=0.5,sm.anchor.spatial=1){
  data <- nimbuild$data
  if(length(sm.anchor.probs)!=3||any(!is.finite(sm.anchor.probs))||any(sm.anchor.probs<0)||
     sm.anchor.probs[1]<=0||length(sm.anchor.c)!=1||!is.finite(sm.anchor.c)||sm.anchor.c<0||
     length(sm.anchor.spatial)!=1||!is.finite(sm.anchor.spatial)||sm.anchor.spatial<0||
     length(sigma.anchor)!=1||!is.finite(sigma.anchor)||sigma.anchor<=0){
    stop("Invalid anchor settings; retain positive uniform anchor probability.")
  }
  score.init <- prepare.score.init(data,score.init)
  sm.anchor.probs <- sm.anchor.probs/sum(sm.anchor.probs)
  pairs <- which(upper.tri(nimbuild$incompatible)&nimbuild$incompatible==0,arr.ind=TRUE)
  if(nrow(pairs)==0){
    return(list(sm.anchor.probs=sm.anchor.probs,sm.anchor.pairs=matrix(c(1,1),1,2),
                sm.anchor.cdf=matrix(1,1,2),has.pairs=FALSE))
  }
  llr <- numeric(nrow(pairs))
  for(r in seq_len(nrow(pairs))){
    a <- pairs[r,1]
    b <- pairs[r,2]
    aa <- nimbuild$group.members[a,seq_len(nimbuild$group.size[a])]
    bb <- nimbuild$group.members[b,seq_len(nimbuild$group.size[b])]
    for(i in aa){
      for(j in bb){
        llr[r] <- llr[r]+score.init.LLR(data$scores,i,j,score.init)
      }
    }
    llr[r] <- llr[r]+sm.anchor.spatial*spatial.affinity(a,b,nimbuild,sigma.anchor,data$area)
  }
  if(any(!is.finite(llr))){
    stop("Anchor evidence must be finite.")
  }
  wa <- -sm.anchor.c*abs(llr)
  wm <- plogis(llr,log.p=TRUE)
  wa <- exp(wa-max(wa))
  wm <- exp(wm-max(wm))
  cdf <- cbind(cumsum(wa/sum(wa)),cumsum(wm/sum(wm)))
  cdf[nrow(cdf),] <- 1
  return(list(sm.anchor.probs=sm.anchor.probs,sm.anchor.pairs=unname(pairs),sm.anchor.cdf=cdf,has.pairs=TRUE))
}

#Assemble the NIMBLE data, constants and initial values. Parameter groups in
#the fitted categorical model are independent of the simulated classifier probabilities.
setup.SCR.model <- function(nimbuild,inits,score.init,validated=FALSE,score.group=NULL){
  data <- nimbuild$data
  M <- nimbuild$M
  lam0.upper <- ifelse(data$obsmod=="Bernoulli",1,5)
  if(length(inits$D)!=1||!is.finite(inits$D)||inits$D<=0||inits$D>=10||
     length(inits$lam0)!=1||!is.finite(inits$lam0)||inits$lam0<=0||inits$lam0>=lam0.upper||
     length(inits$sigma)!=1||!is.finite(inits$sigma)||inits$sigma<=0||inits$sigma>=10){
    stop("Initial D, lam0 and sigma must lie inside their prior supports.")
  }
  constants <- list(M=M,n.samples=data$n.samples,J=data$J,K=data$K,area=data$area,X=data$X,
                    xlim=data$xlim,ylim=data$ylim,scores=data$scores)
  constants$K2D <- data$K2D
  if(validated){
    constants$validation <- nimbuild$validation
  }
  Niminits <- list(z=nimbuild$z,s=nimbuild$s,ID=nimbuild$ID,y.true=nimbuild$y.true,N=nimbuild$N,
                   capcounts=rowSums(nimbuild$y.true,dims=1),D=inits$D,lam0=inits$lam0,sigma=inits$sigma)
  if(data$scoremod=="Poisson"){
    Niminits$lambda.match <- prepare.score.init(data,score.init)
    if(is.null(Niminits$lambda.match)||any(Niminits$lambda.match>=50)){
      stop("Initial Poisson score means must lie in (0,50).")
    }
    score.param <- "lambda.match"
  }else{
    n.classifiers <- dim(data$scores)[1]
    if(is.null(score.group)){
      score.group <- seq_len(n.classifiers)
    }
    if(length(score.group)!=n.classifiers||any(!is.finite(score.group))||any(score.group<1)||
       any(score.group!=floor(score.group))||!identical(sort(unique(as.integer(score.group))),seq_len(max(score.group)))){
      stop("score.group must contain consecutive positive group numbers starting at 1.")
    }
    n.score.groups <- max(score.group)
    pm <- prepare.score.init(data,score.init)
    if(is.null(pm)){
      pm <- array(1/data$n.cat,c(n.classifiers,2,data$n.cat))
    }
    pm.group <- array(0,c(n.score.groups,2,data$n.cat))
    for(g in seq_len(n.score.groups)){
      pm.group[g,,] <- apply(pm[score.group==g,,,drop=FALSE],c(2,3),mean)
    }
    constants <- c(constants,list(n.classifiers=n.classifiers,n.cat=data$n.cat,score.group=score.group,n.score.groups=n.score.groups))
    Niminits$pi.match <- pm.group
    score.param <- "pi.match"
  }
  Nimdata <- list(y.true=array(NA_real_,c(M,data$J,data$K)),scores.dummy=0)
  return(list(constants=constants,Niminits=Niminits,Nimdata=Nimdata,score.param=score.param))
}

#Add the same custom samplers to simulation scripts and the numerical posterior test.
#Restrict parameter samplers using configureMCMC(nodes=...) before calling this.
configure.SCR.samplers <- function(conf,Rmodel,nimbuild,score.init,sigma.anchor,
                                   samplers=c("ID","Z","SM"),z.ups=round(nimbuild$M*0.5),
                                   sm.ups=100,sm.report=0,sm.anchor.probs=c(0.05,0.10,0.85),sm.anchor.c=0.5,
                                   sm.anchor.spatial=1,sm.spatial=1,sm.ac.scale=1.5,sm.ac.uniform=0.1,
                                   id.uniform=0.05,s.scale=0.5){
  M <- nimbuild$M
  data <- nimbuild$data
  J <- data$J
  K <- data$K
  if(any(!samplers %in% c("ID","Z","SM"))||!"Z" %in% samplers||!any(c("ID","SM") %in% samplers)||
     anyDuplicated(samplers)||!is.finite(z.ups)||z.ups<1||z.ups!=floor(z.ups)||
     !is.finite(sm.ups)||sm.ups<0||sm.ups!=floor(sm.ups)||!is.finite(sm.report)||sm.report<0||
     sm.report!=floor(sm.report)||!is.finite(sm.spatial)||sm.spatial<0||!is.finite(sm.ac.scale)||
     sm.ac.scale<=0||!is.finite(sm.ac.uniform)||sm.ac.uniform<=0||sm.ac.uniform>=1||
     !is.finite(id.uniform)||id.uniform<=0||id.uniform>1||!is.finite(s.scale)||s.scale<=0){
    stop("Invalid sampler controls. Use ID+Z, Z+SM, or ID+Z+SM; retain positive proposal support.")
  }

  #Explicit row-wise node names avoid assumptions about expansion order.
  y.nodes <- vapply(seq_len(M),function(i){
    return(Rmodel$expandNodeNames(paste0("y.true[",i,",1:",J,",1:",K,"]")))
  },character(1))
  lam.nodes <- vapply(seq_len(M),function(i){
    return(Rmodel$expandNodeNames(paste0("lam[",i,",1:",J,"]")))
  },character(1))
  s.nodes <- Rmodel$expandNodeNames("s")
  score.node <- Rmodel$expandNodeNames("scores.dummy")
  N.node <- Rmodel$expandNodeNames("N")
  base <- c(list(M=M,J=J,K=K,n.samples=data$n.samples,scores=data$scores,
                 calcNodes.y.true=y.nodes,score.node=score.node),
            nimbuild[c("n.groups","group.size","group.members","group.y","group.center","incompatible")])
  if(data$scoremod=="MultiCat"){
    base$n.classifiers <- dim(data$scores)[1]
  }
  if("ID" %in% samplers){
    id.control <- c(base,list(id.uniform=id.uniform,calcNodes.all=c(y.nodes,score.node)))
    if(data$obsmod=="Bernoulli"){
      id.control$overlap <- nimbuild$overlap
    }
    conf$addSampler(target="y.true",type="IDSampler",control=id.control,silent=TRUE)
  }
  conf$addSampler(target="N",type="zSampler",control = list(M=M,z.ups=z.ups,y.nodes=y.nodes,
    lam.nodes=lam.nodes,N.node=N.node,z.nodes=Rmodel$expandNodeNames("z"),
    calcNodes=c(N.node,lam.nodes,y.nodes)),silent=TRUE)
  if("SM" %in% samplers){
    anchors <- prepare.SM.anchors(nimbuild,score.init,sigma.anchor,sm.anchor.probs,sm.anchor.c,sm.anchor.spatial)
    if(!anchors$has.pairs){
      sm.ups <- 0
    }
    if(!"ID" %in% samplers&&sm.ups==0&&anchors$has.pairs){
      stop("No identity-changing sampler enabled.")
    }
    sm.control <- c(base,anchors[setdiff(names(anchors),"has.pairs")],list(N.node=N.node,lam.nodes=lam.nodes,
      s.nodes=s.nodes,calcNodes.all=c(N.node,s.nodes,lam.nodes,y.nodes,score.node),sm.ups=sm.ups,
      sm.report=sm.report,xlim=data$xlim,ylim=data$ylim,area=data$area,sm.spatial=sm.spatial,
      sm.ac.scale=sm.ac.scale,sm.ac.uniform=sm.ac.uniform))
    conf$addSampler(target="y.true",type="IDSamplerSM",control=sm.control,silent=TRUE)
  }

  #Every AC remains in the augmented state, including excluded individuals.
  for(i in seq_len(M)){
    conf$addSampler(target=paste0("s[",i,",1:2]"),type="sSampler",control = list(i=i,xlim=data$xlim,
      ylim=data$ylim,scale=s.scale),silent=TRUE)
  }
  return(invisible(conf))
}

#Verify final ID/count/membership consistency, validation, and spatial support.
check.SCR.state <- function(model,nimbuild,tolerance=1e-8){
  data <- nimbuild$data
  M <- nimbuild$M
  ID <- as.numeric(model$ID)
  z <- as.numeric(model$z)
  if(anyNA(ID)||any(ID<1|ID>M|ID!=floor(ID))||any(!z %in% 0:1)||any(z[ID]!=1)){
    stop("Invalid latent IDs or membership.")
  }
  y.check <- array(0,c(M,data$J,data$K))
  for(l in seq_len(data$n.samples)){
    j <- data$this.j[l]
    k <- data$this.k[l]
    y.check[ID[l],j,k] <- y.check[ID[l],j,k]+1
  }
  stopifnot(all(y.check==model$y.true),all(rowSums(y.check,dims=1)==model$capcounts),
            sum(rowSums(y.check,dims=1)>0)==model$n,sum(z)==model$N,model$N<=M)
  if(data$obsmod=="Bernoulli"){
    stopifnot(all(y.check<=1))
    for(k in seq_len(data$K)){
      for(j in seq_len(data$J)){
        if(data$K2D[j,k]==0){
          stopifnot(all(y.check[,j,k]==0))
        }
      }
    }
  }
  group.ID <- ID[nimbuild$group.members[,1]]
  stopifnot(all(ID==group.ID[nimbuild$component]),!any(nimbuild$incompatible>0&outer(group.ID,group.ID,"==")))
  s <- model$s
  stopifnot(all(s[,1]>=data$xlim[1]&s[,1]<=data$xlim[2]),all(s[,2]>=data$ylim[1]&s[,2]<=data$ylim[2]))
  lam.check <- model$lam0*exp(-e2dist(s,data$X)^2/(2*model$sigma^2))*z
  stopifnot(isTRUE(all.equal(unname(model$lam),unname(lam.check),tolerance=tolerance)))
  stored <- model$getLogProb()
  recalc <- model$calculate()
  stopifnot(is.finite(stored),isTRUE(all.equal(stored,recalc,tolerance=tolerance)))
  return(invisible(c(stored=stored,recalculated=recalc)))
}
