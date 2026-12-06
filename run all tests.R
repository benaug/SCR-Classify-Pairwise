#Automated CR and SCR sampler tests and assessment. Source from either repository root.
#Run the last two lines to execute and assess tests, or only the last line to assess saved results.

#Settings
wd <- "."
is.SCR <- file.exists(file.path(wd,"numerical posterior test samplers.R"))
is.CR <- file.exists(file.path(wd,"exact test samplers.R"))
if(is.SCR==is.CR){
  stop("Set wd to a single CR or SCR repository root.")
}
test.level <- "full" #"quick" or "full"
n.cores <- 18
niter.quick <- 1000
niter.full <- 2000000
seeds <- 1
if(is.SCR){
  obs.models <- c("Poisson","Bernoulli")
}else{
  obs.models <- c("Hurdle","Bernoulli")
}
score.models <- c("Poisson","MultiCat")
validation.modes <- c("none","zero","validate")
sampler.sets <- c("ID+Z","Z+SM","ID+Z+SM")
lambda.N.values <- 4 #c(4,20) also tests behavior near M
shared.score.values <- FALSE #c(FALSE,TRUE) tests both MultiCat parameter groupings
if(is.SCR){
  napairs <- list(c(2,6))
}else{
  napairs <- list(c(1,5))
}
#Add integer(0) to napairs to also test without missing scores.
burn <- 0.1
quad.order <- 48 #SCR only
resume <- TRUE #skip completed, successful tests with unchanged code and settings
output.dir <- "automated tests"
tv.tolerance <- 0.03 #maximum acceptable joint posterior TV discrepancy
half.tolerance <- 0.03 #half-chain TV screening tolerance
assessment.confidence <- 0.99 #approximate per-configuration confidence level

#Assess saved CR or SCR sampler tests without running MCMC.
#Source from the repository root. Only base R is required.

assess.tests <- function(out=file.path(wd,output.dir,test.level),
                         tv.tolerance=get("tv.tolerance",envir=.GlobalEnv),
                         half.tolerance=get("half.tolerance",envir=.GlobalEnv),
                         confidence=assessment.confidence,quad.tolerance=1e-6,
                         reference.tolerance=1e-8,n.sim=4000){
  stopifnot(tv.tolerance>0,tv.tolerance<1,half.tolerance>0,half.tolerance<1,
            confidence>0,confidence<1,quad.tolerance>0,reference.tolerance>0,n.sim>=1000)
  out <- normalizePath(out,mustWork=TRUE)
  file <- file.path(out,"test.results.rds")
  if(!file.exists(file)){
    stop(paste("No aggregate test results found:",file))
  }
  results <- readRDS(file)
  stopifnot(is.list(results),length(results)>0)
  quick <- basename(out)=="quick"

  #Preserve the user's RNG state. Simulation below only estimates a diagnostic cutoff.
  had.seed <- exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
  if(had.seed){
    old.seed <- get(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
  }
  on.exit({
    if(had.seed){
      assign(".Random.seed",old.seed,envir=.GlobalEnv)
    }else if(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)){
      rm(".Random.seed",envir=.GlobalEnv)
    }
  },add=TRUE)
  set.seed(719)

  metric <- function(r,nm){
    x <- unname(r$metrics[nm])
    if(length(x)!=1){
      return(NA_real_)
    }
    return(as.numeric(x))
  }

  reference <- function(r){
    ex <- r$reference
    if(!is.data.frame(ex)||!all(c("key","N","p") %in% names(ex))){
      stop("Missing reference posterior.")
    }
    k <- paste(ex$key,ex$N,sep=":")
    p <- setNames(as.numeric(ex$p),k)
    stopifnot(length(p)>0,!anyDuplicated(k),all(is.finite(p)),all(p>=0),abs(sum(p)-1)<1e-8)
    return(p)
  }

  #Align by state labels rather than relying on table ordering.
  align <- function(p,q){
    stopifnot(!is.null(names(q)),!anyDuplicated(names(q)),all(is.finite(q)),all(q>=0),abs(sum(q)-1)<1e-8)
    if(any(!names(q) %in% names(p))){
      stop("Sampled joint posterior contains states outside reference support.")
    }
    ans <- setNames(numeric(length(p)),names(p))
    ans[names(q)] <- as.numeric(q)
    return(ans)
  }

  tv <- function(p,q){
    return(0.5*sum(abs(p-q)))
  }

  #Nonoverlapping batch means estimate the covariance of the joint probability
  #vector. A Gaussian multiplier simulation estimates a confidence radius in TV
  #under a Markov chain CLT. Use two batch lengths to check sensitivity.
  batch.radius <- function(x,S,b){
    m <- floor(length(x)/b)
    if(m<20){
      return(NA_real_)
    }
    used <- b*m
    ix <- (rep(seq_len(b),each=m)-1)*S+x[seq_len(used)]
    f <- matrix(tabulate(ix,nbins=b*S),nrow=b,byrow=TRUE)/m
    f <- sweep(f,2,colMeans(f),"-")
    f <- f[,colSums(abs(f))>0,drop=FALSE]
    if(ncol(f)==0){
      return(0)
    }
    g <- matrix(rnorm(n.sim*b),nrow=n.sim,ncol=b)
    delta <- g%*%f/sqrt(b*(b-1))
    radius <- as.numeric(quantile(rowSums(abs(delta))/2,confidence,names=FALSE))
    return(radius*sqrt(used/length(x)))
  }

  #Check standard and zero-validation reference posteriors for matching settings.
  #Do not require identical random trajectories from the two implementations.
  group.key <- function(r){
    s <- r$job$settings
    s$validation.mode <- NULL
    return(paste(capture.output(dput(s)),collapse=""))
  }
  group <- vapply(results,group.key,character(1))
  mode <- vapply(results,function(r){
    return(as.character(r$job$settings$validation.mode))
  },character(1))

  assess.one <- function(i){
    r <- results[[i]]
    s <- r$job$settings
    z <- data.frame(id=r$job$id,obs=s$obs,score=s$score,validation.mode=s$validation.mode,
      samplers=paste(s$samplers,collapse="+"),seed=s$seed,niter=s$niter,
      execution=r$status,state.checks="NOT_CHECKED",cached.likelihood="NOT_CHECKED",
      quadrature="N/A",reference.equivalence="N/A",reference.TV=NA_real_,
      tv.N=metric(r,"tv.N"),tv.partition=metric(r,"tv.partition"),
      tv.joint=metric(r,"tv.joint"),tv.half.partition=metric(r,"tv.half"),
      tv.half.joint=NA_real_,mc.radius=NA_real_,mc.radius.50=NA_real_,mc.radius.100=NA_real_,
      tv.lower=NA_real_,tv.upper=NA_real_,unvisited.mass=NA_real_,
      mixing="NOT_CHECKED",posterior="NOT_CHECKED",verdict="INCOMPLETE",reason="",
      mean.N.reference=metric(r,"mean.N.reference"),mean.N.MCMC=metric(r,"mean.N.MCMC"),
      missing.match.reference=metric(r,"missing.match.reference"),
      missing.match.MCMC=metric(r,"missing.match.MCMC"),n.retained=metric(r,"n.retained"),
      seconds=if(is.null(r$seconds)){NA_real_}else{r$seconds},
      warnings=paste(unique(r$warnings),collapse=" | "),
      log=file.path(r$job$path,"test.log"),stringsAsFactors=FALSE)

    if(r$status!="completed"){
      if(r$status=="failed"){
        z$verdict <- "FAIL_EXECUTION"
        z$reason <- paste(r$error,collapse=" ")
      }else{
        z$reason <- "Test not completed."
      }
      return(z)
    }

    #The existing test scripts stop on invalid latent states or cached likelihoods.
    z$state.checks <- "PASS"
    lp <- c(r$storedLP,r$recalcLP)
    if(length(lp)==0&&length(r$state)==2){
      lp <- as.numeric(r$state)
    }
    if(length(lp)==2){
      if(all(is.finite(lp))&&isTRUE(all.equal(lp[1],lp[2],tolerance=1e-8))){
        z$cached.likelihood <- "PASS"
      }else{
        z$cached.likelihood <- "FAIL"
        z$verdict <- "FAIL_STATE"
        z$reason <- "Stored and recalculated likelihoods disagree."
        return(z)
      }
    }else{
      z$cached.likelihood <- "PASS_RUNNER_CHECK"
    }

    if("quad.order" %in% names(s)){
      qv <- metric(r,"quad.TV")
      if(!is.finite(qv)||qv>quad.tolerance||qv<0){
        z$quadrature <- "FAIL"
        z$verdict <- "FAIL_REFERENCE"
        z$reason <- "SCR quadrature convergence check failed."
        return(z)
      }
      z$quadrature <- "PASS"
    }

    p <- reference(r)
    q <- align(p,r$mc.joint)
    z$tv.joint <- tv(p,q)
    stopifnot(is.finite(metric(r,"tv.joint")),abs(z$tv.joint-metric(r,"tv.joint"))<1e-8,
              all(is.finite(c(z$tv.N,z$tv.partition,z$tv.half.partition))),
              all(c(z$tv.N,z$tv.partition,z$tv.half.partition)>=0),
              z$tv.N<=z$tv.joint+1e-8,z$tv.partition<=z$tv.joint+1e-8)
    z$unvisited.mass <- sum(p[q==0])

    if(mode[i] %in% c("none","zero")){
      other <- if(mode[i]=="none"){"zero"}else{"none"}
      j <- which(group==group[i]&mode==other)
      if(length(j)==1&&identical(results[[j]]$status,"completed")){
        p2 <- reference(results[[j]])
        u <- union(names(p),names(p2))
        z$reference.TV <- tv(align(setNames(numeric(length(u)),u),p),
                             align(setNames(numeric(length(u)),u),p2))
        if(z$reference.TV>reference.tolerance){
          z$reference.equivalence <- "FAIL"
          z$verdict <- "FAIL_REFERENCE"
          z$reason <- "Standard and zero-validation reference posteriors differ."
          return(z)
        }
        z$reference.equivalence <- "PASS"
      }else{
        z$reference.equivalence <- "NOT_AVAILABLE"
      }
    }

    if(quick){
      z$posterior <- "NOT_TESTED_QUICK"
      z$verdict <- "QUICK_PASS"
      z$reason <- "Execution, state and available reference checks passed; short run not used to assess posterior agreement."
      return(z)
    }

    #Older result files contain distributions and one half-chain partition TV,
    #but not ordered draws. Apply a transparent practical screen, not a calibrated
    #Monte Carlo test. Never infer an ESS from one half-chain discrepancy.
    if(is.null(r$chain.index)){
      if(z$tv.half.partition>half.tolerance){
        z$mixing <- "REVIEW_SCREEN"
      }else{
        z$mixing <- "PASS_SCREEN"
      }
      if(z$tv.joint<=tv.tolerance&&z$mixing=="PASS_SCREEN"){
        z$posterior <- "PASS_SCREEN"
        z$verdict <- "SCREEN_PASS"
        z$reason <- "Joint and half-chain partition TV are within tolerances; ordered draws unavailable for Monte Carlo uncertainty."
      }else{
        z$posterior <- "INCONCLUSIVE"
        z$verdict <- "REVIEW_SCREEN"
        z$reason <- "Joint or half-chain TV exceeds tolerance; cannot distinguish Monte Carlo error from sampler error using saved summaries."
      }
      return(z)
    }

    #New result files retain one integer joint-state index per retained iteration.
    x <- r$chain.index
    stopifnot(length(x)==z$n.retained,all(is.finite(x)),all(x==floor(x)),all(x>=1&x<=length(p)))
    empirical <- tabulate(x,nbins=length(p))/length(x)
    stopifnot(max(abs(empirical-q))<1e-8)
    h <- floor(length(x)/2)
    z$tv.half.joint <- tv(tabulate(x[seq_len(h)],nbins=length(p))/h,
                         tabulate(x[h+seq_len(h)],nbins=length(p))/h)
    if(length(x)<10000){
      z$mixing <- "INCONCLUSIVE"
      z$posterior <- "INCONCLUSIVE"
      z$verdict <- "INCONCLUSIVE"
      z$reason <- "Fewer than 10,000 retained draws for batch-means assessment."
      return(z)
    }

    z$mc.radius.50 <- batch.radius(x,length(p),50)
    z$mc.radius.100 <- batch.radius(x,length(p),100)
    z$mc.radius <- max(z$mc.radius.50,z$mc.radius.100)
    z$tv.lower <- max(0,z$tv.joint-z$mc.radius)
    z$tv.upper <- min(1,z$tv.joint+z$mc.radius)

    #Approximate checks for nonstationarity and unresolved autocorrelation.
    if((length(unique(x))==1&&max(p)<1-reference.tolerance)||
       z$unvisited.mass>tv.tolerance||
       z$tv.half.joint>max(2*z$mc.radius,half.tolerance)||
       z$mc.radius.50>1.5*max(z$mc.radius.100,1e-12)||
       z$mc.radius.100>1.5*max(z$mc.radius.50,1e-12)){
      z$mixing <- "INCONCLUSIVE"
      z$posterior <- "INCONCLUSIVE"
      z$verdict <- "INCONCLUSIVE"
      z$reason <- "Unvisited reference mass, half-chain disagreement or batch-length sensitivity indicates inadequate evidence of mixing."
    }else if(z$tv.lower>tv.tolerance){
      z$mixing <- "NO_FLAG"
      z$posterior <- "FAIL"
      z$verdict <- "FAIL_POSTERIOR"
      z$reason <- "Joint posterior TV exceeds tolerance even after accounting for estimated Monte Carlo uncertainty."
    }else if(z$tv.lower>0){
      z$mixing <- "NO_FLAG"
      z$posterior <- "REVIEW"
      z$verdict <- "REVIEW_POSTERIOR"
      z$reason <- "Discrepancy exceeds estimated Monte Carlo uncertainty; investigate even if practically small."
    }else if(z$tv.upper<=tv.tolerance){
      z$mixing <- "NO_FLAG"
      z$posterior <- "PASS"
      z$verdict <- "PASS"
      z$reason <- "Agreement is consistent with Monte Carlo uncertainty and the upper TV bound is within tolerance."
    }else{
      z$mixing <- "LOW_PRECISION"
      z$posterior <- "INCONCLUSIVE"
      z$verdict <- "INCONCLUSIVE"
      z$reason <- "Monte Carlo uncertainty is too large to establish agreement within tolerance; increase iterations."
    }
    return(z)
  }

  rows <- lapply(seq_along(results),function(i){
    tryCatch(assess.one(i),error=function(e){
      #Malformed saved data should not prevent assessment of remaining tests.
      return(data.frame(id=results[[i]]$job$id,verdict="FAIL_ASSESSMENT",
                        reason=conditionMessage(e),stringsAsFactors=FALSE))
    })
  })
  fields <- unique(unlist(lapply(rows,names)))
  rows <- lapply(rows,function(x){
    for(nm in setdiff(fields,names(x))){
      x[[nm]] <- NA
    }
    return(x[,fields,drop=FALSE])
  })
  assessment <- do.call(rbind,rows)
  write.csv(assessment,file.path(out,"test.assessment.csv"),row.names=FALSE,na="")
  saveRDS(assessment,file.path(out,"test.assessment.rds"))

  cat("\nAUTOMATED TEST ASSESSMENT\n")
  cat("Results:",out,"\n")
  cat("Joint TV tolerance:",tv.tolerance,"; half-chain TV tolerance:",half.tolerance,"\n")
  cat("Batch-means confidence level (approximate, per configuration):",confidence,"\n\n")
  print(table(assessment$verdict))
  cols <- intersect(c("id","verdict","tv.joint","tv.half.partition","mc.radius","tv.upper","reason"),names(assessment))
  review <- !assessment$verdict %in% c("PASS","SCREEN_PASS","QUICK_PASS")
  if(any(review)){
    cat("\nConfigurations requiring attention:\n")
    print(assessment[review,cols,drop=FALSE],row.names=FALSE)
  }else{
    cat("\nNo configurations flagged for review.\n")
  }
  if(any(assessment$verdict %in% c("SCREEN_PASS","REVIEW_SCREEN"))){
    cat("SCREEN_PASS is a practical screen, not an autocorrelation-adjusted pass. Older runs did not save ordered draws.\n")
  }
  if(quick){
    cat("Quick tests assess execution and consistency only. Run full tests after resolving failures.\n")
  }else{
    cat("Full results have been assessed; do not rerun passing tests solely because this report was generated.\n")
  }
  cat("No finite-chain test establishes stationarity or correctness for every dataset.\n")
  cat("Detailed results: test.assessment.csv\n")
  return(invisible(assessment))
}


run.CR.tests <- function(){
  root <- normalizePath(wd,mustWork=TRUE)
  test.file <- file.path(root,"exact test samplers.R")
  if(!file.exists(test.file)){
    stop("Run from the classical CR repository root or set wd to that directory.")
  }
  stopifnot(test.level %in% c("quick","full"),n.cores>=1,
            all(obs.models %in% c("Hurdle","Bernoulli")),
            all(score.models %in% c("Poisson","MultiCat")),
            all(validation.modes %in% c("none","zero","validate")),
            all(sampler.sets %in% c("ID+Z","Z+SM","ID+Z+SM")),
            all(lambda.N.values>0),burn>=0,burn<1)
  if(test.level=="quick"){
    niter <- niter.quick
  }else{
    niter <- niter.full
  }
  stopifnot(niter>=100,floor(niter*(1-burn))>=2)
  if(.Platform$OS.type=="windows"){
    exe <- file.path(R.home("bin"),"Rscript.exe")
  }else{
    exe <- file.path(R.home("bin"),"Rscript")
  }
  stopifnot(file.exists(exe))
  out <- file.path(root,output.dir,test.level)
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  out <- normalizePath(out,mustWork=TRUE)
  #Include source hashes so editing a model or sampler invalidates old successes.
  src <- sort(list.files(root,pattern="\\.[Rr]$",full.names=TRUE))
  hashes <- tools::md5sum(src)
  names(hashes) <- basename(names(hashes))
  grid <- expand.grid(obs=obs.models,score=score.models,validation.mode=validation.modes,
                      sampler.set=sampler.sets,seed=seeds,lambda.N=lambda.N.values,
                      shared.score.pars=shared.score.values,na.idx=seq_along(napairs),
                      stringsAsFactors=FALSE)
  #Score grouping is irrelevant for Poisson: run only once for each configuration.
  grid <- grid[grid$score!="Poisson"|grid$shared.score.pars==shared.score.values[1],,drop=FALSE]
  grid <- unique(grid)
  stopifnot(nrow(grid)>0)
  jobs <- vector("list",nrow(grid))
  for(i in seq_len(nrow(grid))){
    g <- as.list(grid[i,,drop=FALSE])
    na <- napairs[[g$na.idx]]
    stopifnot(length(na) %in% c(0,2))
    if(length(na)==0){
      na.tag <- "none"
    }else{
      na.tag <- paste(na,collapse="-")
    }
    if(g$score=="Poisson"){
      group.tag <- "groupNA"
    }else if(g$shared.score.pars){
      group.tag <- "shared"
    }else{
      group.tag <- "separate"
    }
    id <- paste(g$obs,g$score,g$validation.mode,gsub("+","-",g$sampler.set,fixed=TRUE),
                paste0("seed",g$seed),paste0("LN",g$lambda.N),
                group.tag,
                paste0("NA",na.tag),sep="_")
    path <- file.path(out,id)
    dir.create(path,showWarnings=FALSE)
    settings <- list(obs=g$obs,score=g$score,validation.mode=g$validation.mode,
                     samplers=strsplit(g$sampler.set,"+",fixed=TRUE)[[1]],niter=niter,
                     seed=g$seed,lambda.N=g$lambda.N,napair=na,
                     shared.score.pars=g$shared.score.pars,burn=burn)
    jobs[[i]] <- list(id=id,path=path,settings=settings,root=root,hashes=hashes,
                      R.version=R.version.string,nimble.version=as.character(utils::packageVersion("nimble")))
  }
  #Child wrapper replaces only the settings assignments in the existing test,
  #then evaluates its original code unchanged. A fresh Rscript process is used per job.
  child <- function(){
    args <- commandArgs(trailingOnly=TRUE)
    job <- readRDS(args[1])
    setwd(job$root)
    Sys.setenv(MAKEFLAGS="-j1",OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
    started <- Sys.time()
    warnings <- character()
    result <- NULL
    e <- new.env(parent=.GlobalEnv)
    #Prevent the exact test command-line parser from reading wrapper arguments.
    e$commandArgs <- function(trailingOnly=FALSE){
      return(character(0))
    }
    tryCatch({
      expr <- parse("exact test samplers.R")
      replaced <- character()
      for(i in seq_along(expr)){
        x <- expr[[i]]
        if(is.call(x)&&identical(x[[1]],as.name("<-"))&&is.symbol(x[[2]])){
          nm <- as.character(x[[2]])
          if(nm %in% names(job$settings)&&!nm %in% replaced){
            expr[[i]] <- substitute(NAME <- VALUE,list(NAME=as.name(nm),VALUE=job$settings[[nm]]))
            replaced <- c(replaced,nm)
          }
        }
      }
      stopifnot(setequal(replaced,names(job$settings)))
      withCallingHandlers(eval(expr,envir=e),warning=function(w){
        warnings <<- c(warnings,conditionMessage(w))
      })
      #Existing test checks posterior support and final state. Also reject missing
      #monitored rows rather than allowing complete.cases() to conceal them.
      raw <- as.matrix(e$Cmcmc$mvSamples)
      stopifnot(nrow(raw)==job$settings$niter,all(is.finite(raw)))
      #The exact test already checks final counts, inclusion and cached likelihoods.
      #Check binary membership, Bernoulli constraints and validation explicitly.
      stopifnot(all(e$Cmodel$z %in% c(0,1)),all(e$Cmodel$ID %in% seq_len(e$M)),
                is.finite(e$storedLP),is.finite(e$recalcLP))
      if(job$settings$obs=="Bernoulli"){
        stopifnot(all(e$y.check %in% c(0,1)))
      }
      if(job$settings$validation.mode=="validate"){
        pairs <- which(upper.tri(e$validation)&e$validation>0,arr.ind=TRUE)
        for(i in seq_len(nrow(pairs))){
          a <- pairs[i,1]
          b <- pairs[i,2]
          stopifnot(2-(e$Cmodel$ID[a]==e$Cmodel$ID[b])==e$validation[a,b])
        }
      }
      stopifnot(all(is.finite(c(e$tvN,e$tvP,e$tvJ,e$tvHalf))))
      result <- list(status="completed",error="",warnings=warnings,
        metrics=c(tv.N=e$tvN,tv.partition=e$tvP,tv.joint=e$tvJ,tv.half=e$tvHalf,
                  mean.N.reference=sum(as.numeric(names(e$exN))*e$exN),
                  mean.N.MCMC=mean(e$Ns),n.retained=length(e$Ns)),
        reference=e$ex,mc.joint=e$mcJ,mc.N=e$mcN,mc.partition=e$mcP,
        storedLP=e$storedLP,recalcLP=e$recalcLP)
      #Retain the joint state sequence for autocorrelation-adjusted posterior assessment.
      result$chain.index <- match(e$mc.keys,paste(e$ex$key,e$ex$N,sep=":"))
      stopifnot(!anyNA(result$chain.index))

      if(length(job$settings$napair)==2){
        result$metrics <- c(result$metrics,missing.match.reference=sum(e$ex$p[e$matched]),
                            missing.match.MCMC=mean(e$IDs[,job$settings$napair[1]]==e$IDs[,job$settings$napair[2]]))
      }
    },error=function(err){
      result <<- list(status="failed",error=conditionMessage(err),warnings=warnings)
      message("TEST FAILED: ",conditionMessage(err))
    })
    result$seconds <- as.numeric(difftime(Sys.time(),started,units="secs"))
    result$job <- job
    saveRDS(result,args[2])
    if(result$status!="completed"){
      quit(save="no",status=1)
    }
  }
  wrapper <- file.path(out,"test child.R")
  writeLines(c("child <-",deparse(child,width.cutoff=120),"child()"),wrapper)
  #A wrapper change invalidates previous results even when model code is unchanged.
  wrapper.hash <- unname(tools::md5sum(wrapper))
  for(i in seq_along(jobs)){
    jobs[[i]]$wrapper.hash <- wrapper.hash
  }
  run.one <- function(job){
    resfile <- file.path(job$path,"result.rds")
    logfile <- file.path(job$path,"test.log")
    old <- NULL
    if(file.exists(resfile)){
      old <- tryCatch(readRDS(resfile),error=function(e){
        return(NULL)
      })
    }
    if(resume&&!is.null(old)&&identical(old$job,job)&&identical(old$status,"completed")){
      return(old)
    }
    unlink(resfile)
    config <- file.path(job$path,"settings.rds")
    saveRDS(job,config)
    started <- Sys.time()
    #Separate compiler processes; avoid nested make parallelism.
    status <- tryCatch(suppressWarnings(system2(exe,
      args=c("--vanilla",shQuote(wrapper),shQuote(config),shQuote(resfile)),
      stdout=logfile,stderr=logfile)),error=function(e){
      return(e)
    })
    result <- NULL
    if(file.exists(resfile)){
      result <- tryCatch(readRDS(resfile),error=function(e){
        return(NULL)
      })
    }
    if(is.null(result)||inherits(status,"error")||(status!=0&&identical(result$status,"completed"))){
      if(inherits(status,"error")){
        exit.info <- conditionMessage(status)
      }else{
        exit.info <- status
      }
      result <- list(status="failed",error=paste("Child process did not finish successfully; exit:",exit.info),
                     warnings=character(),job=job,seconds=as.numeric(difftime(Sys.time(),started,units="secs")))
      saveRDS(result,resfile)
    }
    return(result)
  }
  #Avoid serializing the entire runner environment into each worker.
  environment(run.one) <- list2env(list(resume=resume,exe=exe,wrapper=wrapper),parent=baseenv())
  summarize <- function(){
    results <- lapply(jobs,function(job){
      resfile <- file.path(job$path,"result.rds")
      r <- NULL
      if(file.exists(resfile)){
        r <- tryCatch(readRDS(resfile),error=function(e){
          return(NULL)
        })
      }
      if(!is.null(r)&&identical(r$job,job)){
        return(r)
      }
      return(list(status="pending",error="",warnings=character(),job=job,seconds=NA_real_))
    })
    fields <- c("tv.N","tv.partition","tv.joint","tv.half","mean.N.reference","mean.N.MCMC",
                "n.retained","missing.match.reference","missing.match.MCMC")
    rows <- lapply(results,function(r){
      s <- r$job$settings
      metrics <- setNames(rep(NA_real_,length(fields)),fields)
      if(length(r$metrics)>0){
        metrics[names(r$metrics)] <- r$metrics
      }
      group <- NA
      if(s$score=="MultiCat"){
        group <- s$shared.score.pars
      }
      return(data.frame(id=r$job$id,obs=s$obs,score=s$score,validation.mode=s$validation.mode,
        samplers=paste(s$samplers,collapse="+"),seed=s$seed,lambda.N=s$lambda.N,
        shared.score.pars=group,
        napair=paste(s$napair,collapse=","),niter=s$niter,status=r$status,
        seconds=r$seconds,as.list(metrics),warnings=paste(unique(r$warnings),collapse=" | "),
        error=r$error,log=file.path(r$job$path,"test.log"),check.names=FALSE))
    })
    summary <- do.call(rbind,rows)
    utils::write.csv(summary,file.path(out,"test.summary.csv"),row.names=FALSE,na="")
    saveRDS(results,file.path(out,"test.results.rds"))
    return(summary)
  }
  cat("Running",length(jobs),test.level,"configurations with",niter,"iterations each.\n")
  cat("Output:",out,"\n")
  workers <- min(as.integer(n.cores),length(jobs))
  if(workers>1){
    cl <- parallel::makeCluster(workers)
    on.exit(parallel::stopCluster(cl),add=TRUE)
  }
  summary <- summarize()
  #Run small batches so the aggregate summary is updated throughout the run.
  #Individual result files and logs are written immediately by each child.
  for(start in seq.int(1,length(jobs),by=workers)){
    idx <- start:min(start+workers-1,length(jobs))
    if(workers>1){
      batch <- parallel::parLapplyLB(cl,jobs[idx],run.one)
    }else{
      batch <- lapply(jobs[idx],run.one)
    }
    for(r in batch){
      cat(r$job$id,":",r$status,"\n")
    }
    summary <- summarize()
  }
  print(table(summary$status))
  return(invisible(summary))
}


run.SCR.tests <- function(){
  root <- normalizePath(wd,mustWork=TRUE)
  test.file <- file.path(root,"numerical posterior test samplers.R")
  if(!file.exists(test.file)){
    stop("Run from the SCR repository root or set wd to that directory.")
  }

  stopifnot(test.level %in% c("quick","full"),n.cores>=1,
            all(obs.models %in% c("Poisson","Bernoulli")),
            all(score.models %in% c("Poisson","MultiCat")),
            all(validation.modes %in% c("none","zero","validate")),
            all(sampler.sets %in% c("ID+Z","Z+SM","ID+Z+SM")),
            all(lambda.N.values>0),burn>=0,burn<1,quad.order>=8)
  if(test.level=="quick"){
    niter <- niter.quick
  }else{
    niter <- niter.full
  }

  stopifnot(niter>=100,floor(niter*(1-burn))>=2)
  if(.Platform$OS.type=="windows"){
    exe <- file.path(R.home("bin"),"Rscript.exe")
  }else{
    exe <- file.path(R.home("bin"),"Rscript")
  }

  stopifnot(file.exists(exe))
  out <- file.path(root,output.dir,test.level)
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  out <- normalizePath(out,mustWork=TRUE)

  #Include source hashes so editing a model or sampler invalidates old successes.
  src <- sort(list.files(root,pattern="\\.[Rr]$",full.names=TRUE))
  #Check that every selected model has its required files before launching tests.
  for(obs in obs.models){
    for(score in score.models){
      for(mode in validation.modes){
        suffix <- paste0("obs",obs," score",score,ifelse(mode=="none",""," validate"))
        init.suffix <- gsub(" ",".",suffix,fixed=TRUE)
        required <- file.path(root,c(paste0("Nimble Functions SCR pairwise ",suffix,".R"),
          paste0("NimbleModel SCR pairwise ",suffix,".R"),
          paste0("init.data.SCR.pairwise.",init.suffix,".R")))
        if(any(!file.exists(required))){
          stop(paste("Missing source files:",paste(required[!file.exists(required)],collapse="\n")))
        }
      }
    }
  }

  hashes <- tools::md5sum(src)
  names(hashes) <- basename(names(hashes))
  grid <- expand.grid(obs=obs.models,score=score.models,validation.mode=validation.modes,
                      sampler.set=sampler.sets,seed=seeds,lambda.N=lambda.N.values,
                      shared.score.pars=shared.score.values,na.idx=seq_along(napairs),
                      stringsAsFactors=FALSE)

  #Score grouping is irrelevant for Poisson: run only once for each configuration.
  grid <- grid[grid$score!="Poisson"|grid$shared.score.pars==shared.score.values[1],,drop=FALSE]
  grid <- unique(grid)
  stopifnot(nrow(grid)>0)
  jobs <- vector("list",nrow(grid))
  for(i in seq_len(nrow(grid))){
    g <- as.list(grid[i,,drop=FALSE])
    na <- napairs[[g$na.idx]]
    stopifnot(length(na) %in% c(0,2))
    if(length(na)==0){
      na.tag <- "none"
    }else{
      na.tag <- paste(na,collapse="-")
    }

    if(g$score=="Poisson"){
      group.tag <- "groupNA"
    }else if(g$shared.score.pars){
      group.tag <- "shared"
    }else{
      group.tag <- "separate"
    }

    id <- paste(g$obs,g$score,g$validation.mode,gsub("+","-",g$sampler.set,fixed=TRUE),
                paste0("seed",g$seed),paste0("LN",g$lambda.N),
                group.tag,
                paste0("NA",na.tag),sep="_")
    path <- file.path(out,id)
    dir.create(path,showWarnings=FALSE)
    settings <- list(obs=g$obs,score=g$score,validation.mode=g$validation.mode,
                     samplers=strsplit(g$sampler.set,"+",fixed=TRUE)[[1]],niter=niter,
                     seed=g$seed,lambda.N=g$lambda.N,napair=na,
                     shared.score.pars=g$shared.score.pars,burn=burn,quad.order=quad.order)
    jobs[[i]] <- list(id=id,path=path,settings=settings,root=root,hashes=hashes,
                      R.version=R.version.string,nimble.version=as.character(utils::packageVersion("nimble")))
  }

  #Child wrapper replaces only the settings assignments in the existing test,
  #then evaluates its original code unchanged. A fresh Rscript process is used per job.
  child <- function(){
    args <- commandArgs(trailingOnly=TRUE)
    job <- readRDS(args[1])
    setwd(job$root)
    Sys.setenv(MAKEFLAGS="-j1",OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
    started <- Sys.time()
    warnings <- character()
    result <- NULL
    e <- new.env(parent=.GlobalEnv)
    tryCatch({
      expr <- parse("numerical posterior test samplers.R")
      replaced <- character()
      for(i in seq_along(expr)){
        x <- expr[[i]]
        if(is.call(x)&&identical(x[[1]],as.name("<-"))&&is.symbol(x[[2]])){
          nm <- as.character(x[[2]])
          if(nm %in% names(job$settings)&&!nm %in% replaced){
            expr[[i]] <- substitute(NAME <- VALUE,list(NAME=as.name(nm),VALUE=job$settings[[nm]]))
            replaced <- c(replaced,nm)
          }
        }
      }

      stopifnot(setequal(replaced,names(job$settings)))
      withCallingHandlers(eval(expr,envir=e),warning = function(w){
        warnings <<- c(warnings,conditionMessage(w))
      })

      #Existing test checks posterior support and final state. Also reject missing
      #monitored rows rather than allowing complete.cases() to conceal them.
      raw <- as.matrix(e$Cmcmc$mvSamples)
      stopifnot(nrow(raw)==job$settings$niter,all(is.finite(raw)))
      check.state <- get("check.SCR.state",envir=e,inherits=TRUE)
      state <- check.state(e$Cmodel,e$nimbuild)
      stopifnot(all(is.finite(c(e$tvN,e$tvP,e$tvJ,e$tvHalf,e$quad.TV))))
      result <- list(status="completed",error="",warnings=warnings,
        metrics=c(tv.N=e$tvN,tv.partition=e$tvP,tv.joint=e$tvJ,tv.half=e$tvHalf,
                  quad.TV=e$quad.TV,mean.N.reference=sum(as.numeric(names(e$exN))*e$exN),
                  mean.N.MCMC=mean(e$Ns),n.retained=length(e$Ns)),
        reference=e$ex,mc.joint=e$mcJ,mc.N=e$mcN,mc.partition=e$mcP,state=state)
      #Retain the joint state sequence for autocorrelation-adjusted posterior assessment.
      result$chain.index <- match(e$mc.keys,paste(e$ex$key,e$ex$N,sep=":"))
      stopifnot(!anyNA(result$chain.index))

      if(length(job$settings$napair)==2){
        result$metrics <- c(result$metrics,missing.match.reference=sum(e$ex$p[e$matched]),
                            missing.match.MCMC=mean(e$IDs[,job$settings$napair[1]]==e$IDs[,job$settings$napair[2]]))
      }

      if("SM" %in% job$settings$samplers){
        result$SM.diagnostics <- e$Cmcmc$samplerFunctions[[e$sm.idx]]$getDiagnostics()
      }
    },error = function(err){
      result <<- list(status="failed",error=conditionMessage(err),warnings=warnings)
      message("TEST FAILED: ",conditionMessage(err))
    })
    result$seconds <- as.numeric(difftime(Sys.time(),started,units="secs"))
    result$job <- job
    saveRDS(result,args[2])
    if(result$status!="completed"){
      quit(save="no",status=1)
    }
  }

  wrapper <- file.path(out,"test child.R")
  writeLines(c("child <-",deparse(child,width.cutoff=120),"child()"),wrapper)

  #A wrapper change invalidates previous results even when model code is unchanged.
  wrapper.hash <- unname(tools::md5sum(wrapper))
  for(i in seq_along(jobs)){
    jobs[[i]]$wrapper.hash <- wrapper.hash
  }

  run.one <- function(job){
    resfile <- file.path(job$path,"result.rds")
    logfile <- file.path(job$path,"test.log")
    old <- tryCatch(if(file.exists(resfile)){
      readRDS(resfile)
    }else{
      NULL
    },error = function(e){
      return(NULL)
    })
    if(resume&&!is.null(old)&&identical(old$job,job)&&identical(old$status,"completed")){
      return(old)
    }

    unlink(resfile)
    config <- file.path(job$path,"settings.rds")
    saveRDS(job,config)
    started <- Sys.time()

    #Separate compiler processes; avoid nested make parallelism.
    status <- tryCatch(suppressWarnings(system2(exe,
      args=c("--vanilla",shQuote(wrapper),shQuote(config),shQuote(resfile)),
      stdout=logfile,stderr=logfile)),error = function(e){
      return(e)
    })
    result <- tryCatch(if(file.exists(resfile)){
      readRDS(resfile)
    }else{
      NULL
    },error = function(e){
      return(NULL)
    })
    if(is.null(result)||inherits(status,"error")||(status!=0&&identical(result$status,"completed"))){
      if(inherits(status,"error")){
        exit.info <- conditionMessage(status)
      }else{
        exit.info <- status
      }

      result <- list(status="failed",error=paste("Child process did not finish successfully; exit:",exit.info),
                     warnings=character(),job=job,seconds=as.numeric(difftime(Sys.time(),started,units="secs")))
      saveRDS(result,resfile)
    }

    return(result)
  }

  #Avoid serializing the entire runner environment into each worker.
  environment(run.one) <- list2env(list(resume=resume,exe=exe,wrapper=wrapper),parent=baseenv())
  summarize <- function(){
    results <- lapply(jobs,function(job){
      resfile <- file.path(job$path,"result.rds")
      r <- tryCatch(if(file.exists(resfile)){
        readRDS(resfile)
      }else{
        NULL
      },error = function(e){
        return(NULL)
      })
      if(!is.null(r)&&identical(r$job,job)){
        return(r)
      }

      return(list(status="pending",error="",warnings=character(),job=job,seconds=NA_real_))
    })
    fields <- c("tv.N","tv.partition","tv.joint","tv.half","quad.TV","mean.N.reference","mean.N.MCMC",
                "n.retained","missing.match.reference","missing.match.MCMC")
    rows <- lapply(results,function(r){
      s <- r$job$settings
      metrics <- setNames(rep(NA_real_,length(fields)),fields)
      if(length(r$metrics)>0){
        metrics[names(r$metrics)] <- r$metrics
      }

      group <- NA
      if(s$score=="MultiCat"){
        group <- s$shared.score.pars
      }

      return(data.frame(id=r$job$id,obs=s$obs,score=s$score,validation.mode=s$validation.mode,
        samplers=paste(s$samplers,collapse="+"),seed=s$seed,lambda.N=s$lambda.N,
        shared.score.pars=group,
        napair=paste(s$napair,collapse=","),niter=s$niter,status=r$status,
        seconds=r$seconds,as.list(metrics),warnings=paste(unique(r$warnings),collapse=" | "),
        error=r$error,log=file.path(r$job$path,"test.log"),check.names=FALSE))
    })
    summary <- do.call(rbind,rows)
    utils::write.csv(summary,file.path(out,"test.summary.csv"),row.names=FALSE,na="")
    saveRDS(results,file.path(out,"test.results.rds"))
    return(summary)
  }

  cat("Running",length(jobs),test.level,"configurations with",niter,"iterations each.\n")
  cat("Output:",out,"\n")
  workers <- min(as.integer(n.cores),length(jobs))
  if(workers>1){
    cl <- parallel::makeCluster(workers)
    on.exit(parallel::stopCluster(cl),add=TRUE)
  }

  summary <- summarize()

  #Run small batches so the aggregate summary is updated throughout the run.
  #Individual result files and logs are written immediately by each child.
  for(start in seq.int(1,length(jobs),by=workers)){
    idx <- start:min(start+workers-1,length(jobs))
    if(workers>1){
      batch <- parallel::parLapplyLB(cl,jobs[idx],run.one)
    }else{
      batch <- lapply(jobs[idx],run.one)
    }

    for(r in batch){
      cat(r$job$id,":",r$status,"\n")
    }

    summary <- summarize()
  }

  print(table(summary$status))
  return(invisible(summary))
}


#Run tests
run.tests <- function(){
  if(is.SCR){
    return(invisible(run.SCR.tests()))
  }else{
    return(invisible(run.CR.tests()))
  }
}

test.summary <- run.tests()

#Assess saved results (run this line alone to assess without rerunning MCMC)
test.assessment <- assess.tests()
