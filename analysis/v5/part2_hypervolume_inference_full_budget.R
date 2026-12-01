# Standard stochastic Gaussian hypervolumes, not fixed-grid HDR approximation.
# Pilot comparison; no unregistered significance search. No raw observations exported.
suppressPackageStartupMessages(library(hypervolume))
args <- commandArgs(trailingOnly=TRUE)
out <- "work/submission/part2_direct_hv_full_budget"
input <- "work/submission/private/r_hypervolume_inputs.csv"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
fit <- function(x, name, h=.5, q=.95, target=60000L) {
  stopifnot(is.matrix(x), nrow(x)>=20, all(is.finite(x)))
  b <- estimate_bandwidth(x,method="fixed",value=rep(h,ncol(x)))
  v <- hypervolume_gaussian(x,name=name,
    samples.per.point=max(20L,ceiling(target/nrow(x))),kde.bandwidth=b,
    sd.count=3,quantile.requested=q,quantile.requested.type="probability",
    verbose=FALSE)
  stopifnot(is(v,"Hypervolume"),is.finite(v@Volume),v@Volume>0,
    ncol(v@RandomPoints)==ncol(x),nrow(v@RandomPoints)>500)
  v
}
compare <- function(a,b,h=.5,q=.95,target=60000L,cap=12000L,seed=20261128L,
                    export=FALSE) {
  set.seed(seed)
  v1 <- fit(a,"Reference",h,q,target)
  v2 <- fit(b,"Comparison",h,q,target)
  z <- hypervolume_set(v1,v2,num.points.max=cap,check.memory=FALSE,verbose=FALSE)
  stopifnot(is(z,"HypervolumeList"))
  s <- z@HVList
  w <- hypervolume_overlap_statistics(z)
  va <- v1@Volume;vb <- v2@Volume;i <- s$Intersection@Volume
  ua <- s$Unique_1@Volume;ub <- s$Unique_2@Volume;u <- s$Union@Volume
  stopifnot(all(is.finite(c(va,vb,i,ua,ub,u))),
    i>=0,ua>=0,ub>=0,abs(va-i-ua)<1e-7*max(1,va),
    abs(vb-i-ub)<1e-7*max(1,vb),abs(u-va-vb+i)<1e-7*max(1,u))
  stat <- data.frame(reference_n=nrow(a),comparison_n=nrow(b),dimensions=ncol(a),
    bandwidth=h,coverage=q,seed=seed,target=target,set_cap=cap,
    reference_points=nrow(v1@RandomPoints),comparison_points=nrow(v2@RandomPoints),
    reference_volume=va,comparison_volume=vb,volume_ratio=vb/va,
    intersection=i,union=u,reference_unique=ua,comparison_unique=ub,
    jaccard=i/u,sorensen=2*i/(va+vb),comparison_unique_fraction=ub/vb,
    turnover=2*min(ua,ub)/(va+vb),net_volume_difference=abs(ua-ub)/(va+vb))
  stopifnot(abs(stat$jaccard-w[["jaccard"]])<1e-8,
            abs(stat$sorensen-w[["sorensen"]])<1e-8)
  pts <- NULL
  if(export){
    # Export only stochastic volume points, never @Data or original observations.
    set.seed(seed+101L)
    pts <- lapply(c("Unique_1","Intersection","Unique_2"),function(k){
      p <- s[[k]]@RandomPoints
      if(nrow(p)==0) return(NULL)
      ix <- sample.int(nrow(p),min(nrow(p),4000L))
      d <- as.data.frame(p[ix,,drop=FALSE]);names(d) <- paste0("x",seq_len(ncol(p)))
      d$component <- k
      d
    })
    pts <- do.call(rbind,pts)
  }
  list(stat=stat,points=pts)
}

# Chen et al. 2024: resample observations and rebuild the same Gaussian HV.
# Adaptation for geographic dependence: resample 20-degree blocks within
# membership strata (reference only, comparison only, shared), preserving
# shared block dependence. Native scale, h=.5, q=.95, sd.count=3 fixed.
# Numerical retry only: use the original 5D fit target and set cap.
# The original reduced-budget attempt failed the numerical replay gate before
# any biological resampling. Keep the original gates, draws and seeds.
B <- 199L
REPLAY <- 5L
R_TARGET <- 100000L
R_CAP <- 12000L
SEED <- 20261201L
block_resample <- function(ga,gb) {
  all <- sort(unique(c(ga,gb)))
  stratum <- as.integer(all %in% ga) + 2L*as.integer(all %in% gb)
  mult <- integer(length(all))
  for(k in unique(stratum)) {
    ix <- which(stratum==k)
    draw <- ix[sample.int(length(ix),length(ix),replace=TRUE)]
    mult <- mult+tabulate(draw,nbins=length(all))
  }
  list(a=rep(seq_along(ga),mult[match(ga,all)]),
       b=rep(seq_along(gb),mult[match(gb,all)]))
}
fit_safe <- function(x,name,target) {
  # Smaller bootstrap sample sizes are allowed when whole blocks are redrawn;
  # at least 10 rows and >=3 distinct coordinates are required.
  if(nrow(x)<10L || nrow(unique(x))<3L) stop("insufficient distinct bootstrap support")
  b <- estimate_bandwidth(x,method="fixed",value=rep(.5,ncol(x)))
  v <- hypervolume_gaussian(x,name=name,
     samples.per.point=max(20L,ceiling(target/nrow(x))),kde.bandwidth=b,
     sd.count=3,quantile.requested=.95,quantile.requested.type="probability",
     verbose=FALSE)
  stopifnot(is(v,"Hypervolume"),is.finite(v@Volume),v@Volume>0)
  v
}
metrics <- function(a,b,space,seed,target=R_TARGET,cap=R_CAP) {
  set.seed(seed)
  v1 <- fit_safe(a,"Reference",target)
  v2 <- fit_safe(b,"Comparison",target)
  va <- v1@Volume;vb <- v2@Volume
  shared <- jac <- NA_real_
  if(space=="trait") {
    s <- hypervolume_set(v1,v2,num.points.max=cap,check.memory=FALSE,verbose=FALSE)@HVList
    shared <- s$Intersection@Volume/vb
    jac <- s$Intersection@Volume/s$Union@Volume
    stopifnot(is.finite(shared),shared>=0,shared<=1+1e-8,
              is.finite(jac),jac>=0,jac<=1+1e-8)
  }
  c(volume_ratio=vb/va,shared_fraction=shared,jaccard=jac)
}
selftest <- function() {
  set.seed(42)
  ga <- rep(1:8,each=8); gb <- rep(5:12,each=8)
  x <- block_resample(ga,gb)
  ma <- tabulate(x$a,nbins=length(ga));mb <- tabulate(x$b,nbins=length(gb))
  stopifnot(length(unique(ma[ga==5]))==1,identical(ma[ga==5],mb[gb==5]))
  a <- matrix(rnorm(180),60,3);b <- a+0.25
  z <- metrics(a,b,"trait",42L,target=6000L,cap=1500L)
  stopifnot(all(is.finite(z)),z[1]>0,z[2]>=0,z[2]<=1)
  cat("Cluster resampling + actual R HV smoke test passed\n")
}
if("--self-test" %in% args) { selftest();quit(save="no",status=0) }
stopifnot(length(args)==2L,args[1]%in%c("arvense","vulgare"),
          args[2]%in%c("climate_raw","trait"))
stopifnot(as.character(packageVersion("hypervolume"))=="3.1.7")
species <- paste("Cirsium",args[1]);space <- args[2]
design <- if(space=="trait") "native_novel" else "native_all"
tag <- paste(args,collapse="_")
out <- file.path(out,tag)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
d <- read.csv(input,stringsAsFactors=FALSE,check.names=FALSE)
g <- d[d$species==species & d$space==space & d$design==design,,drop=FALSE]
k <- if(space=="trait") 3L else 5L
lab <- if(space=="trait") "novel" else "introduced"
ga <- g$block[g$group=="native"];gb <- g$block[g$group==lab]
a <- as.matrix(g[g$group=="native",paste0("x",seq_len(k)),drop=FALSE])
b <- as.matrix(g[g$group==lab,paste0("x",seq_len(k)),drop=FALSE])
stopifnot(length(ga)==nrow(a),length(gb)==nrow(b),all(is.finite(a)),all(is.finite(b)))
expected <- if(args[1]=="arvense") {
  if(space=="trait") c(1366,30,.334951,.983080,.327428) else c(1366,860,.911608,NA,NA)
} else {
  if(space=="trait") c(1113,190,.866290,.815296,.608861) else c(1113,1139,2.158066,NA,NA)
}
stopifnot(all(c(nrow(a),nrow(b))==expected[1:2]))
# Exact original seeds/budgets and original comparison function.
orig <- compare(a,b,target=if(k==5L)100000L else 60000L,cap=12000L)$stat
truth <- c(volume_ratio=orig$volume_ratio,
           shared_fraction=if(k==3L)orig$intersection/orig$comparison_volume else NA_real_,
           jaccard=if(k==3L)orig$jaccard else NA_real_)
for(j in which(is.finite(expected[3:5])))
  stopifnot(abs(truth[j]-expected[j+2])<1e-5)
replay <- t(sapply(seq_len(REPLAY),function(i) metrics(a,b,space,SEED+1000L+i)))
write.csv(data.frame(draw=seq_len(REPLAY),replay),file.path(out,"numerical_replay.csv"),row.names=FALSE)
write.csv(data.frame(species=species,space=space,native_n=nrow(a),comparison_n=nrow(b),
          native_blocks=length(unique(ga)),comparison_blocks=length(unique(gb)),
          shared_blocks=length(intersect(ga,gb)),t(truth)),file.path(out,"original.csv"),row.names=FALSE)
# A predeclared replay tolerance on the average estimate and each draw.
# If the gate fails, stop rather than switch to a favorable analysis.
stopifnot(abs(mean(log(replay[,1]))-log(truth[1]))<=log(1.08),
          max(abs(log(replay[,1]/truth[1])))<=log(1.15))
if(k==3L) stopifnot(max(abs(colMeans(replay)[2:3]-truth[2:3]))<=.05,
                    max(abs(sweep(replay[,2:3,drop=FALSE],2,truth[2:3],"-")))<=.10)
one <- function(i) {
  set.seed(SEED+i)
  ix <- block_resample(ga,gb)
  tryCatch({
    z <- metrics(a[ix$a,,drop=FALSE],b[ix$b,,drop=FALSE],space,SEED+100000L+i)
    data.frame(draw=i,native_n=length(ix$a),comparison_n=length(ix$b),
               native_blocks=length(unique(ga[ix$a])),comparison_blocks=length(unique(gb[ix$b])),
               status="ok",t(z))
  },error=function(e) data.frame(draw=i,native_n=length(ix$a),comparison_n=length(ix$b),
                native_blocks=length(unique(ga[ix$a])),comparison_blocks=length(unique(gb[ix$b])),
                status="failed",volume_ratio=NA_real_,shared_fraction=NA_real_,jaccard=NA_real_))
}
# Save after each fixed batch; do not use incomplete draws as final inference.
rows <- list()
for(start in seq(1L,B,by=10L)) {
  jj <- start:min(start+9L,B)
  rr <- parallel::mclapply(jj,one,mc.cores=2L,mc.set.seed=FALSE)
  rows <- c(rows,rr)
  write.csv(do.call(rbind,rows),file.path(out,"bootstrap.csv"),row.names=FALSE)
  cat(tag,"completed",length(rows),"of",B,"cluster resamples\n");flush.console()
}
boot <- do.call(rbind,rows)
ok <- boot$status=="ok"
stopifnot(nrow(boot)==B,sum(ok)>=ceiling(.95*B))
summ <- do.call(rbind,lapply(names(truth)[is.finite(truth)],function(nm) {
  z <- boot[[nm]][ok]
  q <- quantile(z,c(.0125,.025,.5,.975,.9875),names=FALSE,type=7)
  data.frame(species=species,space=space,metric=nm,estimate=truth[[nm]],
             successful=sum(ok),attempted=B,q0125=q[1],q025=q[2],median=q[3],
             q975=q[4],q9875=q[5],
             target=R_TARGET,set_cap=R_CAP)
}))
write.csv(summ,file.path(out,"intervals.csv"),row.names=FALSE)
# Equal sample-size, geographically disjoint native benchmark: same native
# reference is used for a held-out native and a novel-climate comparison.
# Descriptive calibration only; overlapping repeated splits are not replicates.
if(k==3L) {
  set.seed(SEED+200000L)
  m <- min(128L,nrow(b));blocks <- sort(unique(ga));splits <- list()
  for(attempt in seq_len(10000L)) {
    held <- sample(blocks,max(2L,length(blocks)%/%4L))
    train <- which(!ga%in%held);cal <- which(ga%in%held)
    if(length(train)<256L || length(cal)<m) next
    splits[[length(splits)+1L]] <- list(ref=sample(train,256L),cal=sample(cal,m),nov=sample.int(nrow(b),m))
    if(length(splits)==32L) break
  }
  stopifnot(length(splits)==32L)
  one_cal <- function(i) {
    s <- splits[[i]]
    x <- metrics(a[s$ref,,drop=FALSE],a[s$cal,,drop=FALSE],"trait",SEED+300000L+i)
    y <- metrics(a[s$ref,,drop=FALSE],b[s$nov,,drop=FALSE],"trait",SEED+300000L+i)
    data.frame(draw=i,reference_n=256L,comparison_n=m,native_heldout_shared=x[2],
               novel_shared=y[2],difference=y[2]-x[2],native_heldout_jaccard=x[3],novel_jaccard=y[3])
  }
  cal <- do.call(rbind,parallel::mclapply(seq_len(32L),one_cal,mc.cores=2L,mc.set.seed=FALSE))
  write.csv(cal,file.path(out,"native_benchmark.csv"),row.names=FALSE)
}
writeLines(capture.output(sessionInfo()),file.path(out,"session_info.txt"))
cat("Complete; aggregate metrics only. No original observations exported.\n")
