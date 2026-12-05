# Standard stochastic Gaussian hypervolumes, not fixed-grid HDR approximation.
# Pilot comparison; no unregistered significance search. No raw observations exported.
suppressPackageStartupMessages(library(hypervolume))
args <- commandArgs(trailingOnly=TRUE)
out <- "work/submission/part2_r_hypervolume"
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
  list(stat=stat,points=pts,reference=v1,comparison=v2)
}
if("--self-test" %in% args) {
  set.seed(119L)
  a <- matrix(rnorm(180),60,3);b <- a+matrix(rep(c(.2,.5,0),each=60),60,3)
  x <- compare(a,b,target=6000L,cap=1500L,export=TRUE)
  stopifnot(nrow(x$stat)==1,nrow(x$points)>0, x$stat$jaccard>=0,x$stat$jaccard<=1)
  cat("Actual R hypervolume Gaussian/set synthetic smoke test passed; version ",
      as.character(packageVersion("hypervolume")),"\n")
  quit(save="no",status=0)
}
stopifnot(as.character(packageVersion("hypervolume"))=="3.1.7")
d <- read.csv(input,stringsAsFactors=FALSE,check.names=FALSE)
stopifnot(setequal(unique(d$species),c("Cirsium arvense","Cirsium vulgare")))
meta <- unique(d[c("species","space","design")])
# Fixed priority: exact original primary fits, without changing h/q/seed/target/cap.
meta <- meta[(meta$space=="trait" & meta$design=="native_novel") |
             (meta$space=="climate_raw" & meta$design=="native_all"),,drop=FALSE]
stopifnot(nrow(meta)==4L)
stats <- list();points <- list();models <- list()
add <- function(row,a,b,h=.5,q=.95,dim=ncol(a),seed=20261128L,
                scenario="primary",target=60000L,cap=12000L,export=FALSE) {
  aa <- a[,seq_len(dim),drop=FALSE];bb <- b[,seq_len(dim),drop=FALSE]
  ans <- compare(aa,bb,h,q,target,cap,seed,export)
  z <- cbind(row,scenario=scenario,ans$stat)
  stats[[length(stats)+1L]] <<- z
  models[[paste(row$species,row$space,sep="|")]] <<- list(reference=ans$reference,comparison=ans$comparison)
  if(export && !is.null(ans$points)) {
    pp <- ans$points
    # Uniform columns across dimensions, for straightforward downstream CSV.
    for(k in setdiff(paste0("x",1:5),names(pp))) pp[[k]] <- NA_real_
    pp <- pp[c(paste0("x",1:5),"component")]
    points[[length(points)+1L]] <<- cbind(row[rep(1,nrow(pp)),,drop=FALSE],
                                          dimensions=dim,pp)
  }
  cat("completed",row$species,row$space,row$design,scenario,dim,
      "ratio",signif(z$volume_ratio,4),"J",signif(z$jaccard,4),"\n")
  flush.console()
  write.csv(do.call(rbind,stats),file.path(out,"comparisons.csv"),row.names=FALSE)
  if(length(points)) write.csv(do.call(rbind,points),file.path(out,"modeled_set_points.csv"),row.names=FALSE)
}
for(k in seq_len(nrow(meta))) {
  row <- meta[k,,drop=FALSE]
  g <- d[d$species==row$species & d$space==row$space & d$design==row$design,,drop=FALSE]
  labs <- if(startsWith(row$design,"matched_")) c("analogous","novel") else
          if(row$design=="native_novel") c("native","novel") else c("native","introduced")
  dim <- if(row$space=="trait") 3L else 5L
  a <- as.matrix(g[g$group==labs[1],paste0("x",seq_len(dim)),drop=FALSE])
  b <- as.matrix(g[g$group==labs[2],paste0("x",seq_len(dim)),drop=FALSE])
  stopifnot(nrow(a)>=20,nrow(b)>=20)
  if(startsWith(row$design,"matched_")) stopifnot(nrow(a)==nrow(b))
  target <- if(dim==5L) 100000L else 60000L
  add(row,a,b,dim=dim,target=target,export=FALSE)
}
z <- do.call(rbind,stats)
stopifnot(nrow(z)==4L,all(is.finite(z$volume_ratio)))
writeLines(capture.output(sessionInfo()),file.path(out,"session_info.txt"))
cat("Four original primary comparisons complete; evaluating memberships.\n")

# Retain exact replayed native objects and their retained density floors.
# The package's sampled set is a numerical estimate: min retained density
# is a conservative approximation to the original continuous cutoff.
direct_density <- function(ref, query, h=.5) {
  stopifnot(is.matrix(ref),is.matrix(query),ncol(ref)==ncol(query))
  logd <- near <- numeric(nrow(query))
  for (start in seq.int(1L,nrow(query),by=512L)) {
    ix <- start:min(start+511L,nrow(query))
    a <- query[ix,,drop=FALSE]
    sq <- outer(rowSums(a*a),rowSums(ref*ref),"+")-2*tcrossprod(a,ref)
    sq <- pmax(sq,0)
    z <- -sq/(2*h*h)
    mx <- apply(z,1,max)
    logd[ix] <- mx+log(rowMeans(exp(z-mx)))-ncol(ref)*log(h*sqrt(2*pi))
    near[ix] <- apply(sq,1,min)
  }
  list(logdensity=logd,nearest_squared=near)
}
model_boundary <- function(v) {
  ref <- as.matrix(v@Data)
  pts <- as.matrix(v@RandomPoints)
  val <- v@ValueAtRandomPoints
  stopifnot(length(val)==nrow(pts),all(is.finite(val)),all(val>0))
  ix <- unique(round(seq(1,nrow(pts),length.out=100)))
  exact <- direct_density(ref,pts[ix,,drop=FALSE])
  scale <- log(val[ix])-exact$logdensity
  # Package implementations may multiply all KDE values by a constant.
  # The boundary comparison is invariant to such a factor.
  stopifnot(max(abs(scale-median(scale)))<1e-7)
  list(ref=ref,log_cutoff=min(log(val))-median(scale),
       scale=median(scale),density_agreement=max(abs(scale-median(scale))),
       retained_points=nrow(pts),volume=v@Volume)
}
classify <- function(model,pts) {
  e <- direct_density(model$ref,pts)
  d <- model$log_cutoff-e$logdensity
  inside <- (d<=0) & (e$nearest_squared<=2.25+1e-10)
  list(inside=inside,rarity=d,
       domain_disagreement=sum((d<=0)&(e$nearest_squared>2.25+1e-10)))
}
membership <- list(); thresholds <- list(); core <- list()
for(sp in c("Cirsium arvense","Cirsium vulgare")) {
  cm <- model_boundary(models[[paste(sp,"climate_raw",sep="|")]]$reference)
  tm <- model_boundary(models[[paste(sp,"trait",sep="|")]]$reference)
  nm <- model_boundary(models[[paste(sp,"trait",sep="|")]]$comparison)
  get <- function(space,design,group,dim) {
    as.matrix(d[d$species==sp & d$space==space & d$design==design & d$group==group,
                paste0("x",seq_len(dim)),drop=FALSE])
  }
  cc <- get("climate_raw","native_all","introduced",5)
  tt <- get("trait","native_all","introduced",3)
  tn <- get("trait","native_novel","novel",3)
  stopifnot(nrow(cc)==nrow(tt),nrow(tt)==if(sp=="Cirsium arvense") 860 else 1139)
  a <- classify(cm,cc); b <- classify(tm,tt)
  k <- 2L*as.integer(!a$inside)+as.integer(!b$inside)
  cnt <- tabulate(k+1L,nbins=4)
  stopifnot(sum(cnt)==nrow(tt))
  membership[[sp]] <- data.frame(species=sp,
    category=c("both_familiar","climate_familiar_trait_novel","climate_novel_trait_familiar","both_novel"),
    cells=nrow(tt),observed_cells=cnt,fraction=cnt/nrow(tt),
    conditional_familiar_given_climate_novel=if(sum(cnt[3:4])>0) cnt[3]/sum(cnt[3:4]) else NA_real_)
  a2 <- classify(tm,tn);b2 <- classify(nm,tn)
  cnt2 <- tabulate(2L*as.integer(!a2$inside)+as.integer(!b2$inside)+1L,nbins=4)
  core[[sp]] <- data.frame(species=sp,
    category=c("shared_native_novel_HDR","native_only_HDR","novel_only_HDR","outside_both_HDR"),
    cells=nrow(tn),observed_cells=cnt2,fraction=cnt2/nrow(tn))
  for (s in c("native_climate","native_trait","novel_trait")) {
    m <- switch(s,native_climate=cm,native_trait=tm,novel_trait=nm)
    thresholds[[paste(sp,s)]] <- data.frame(species=sp,space=s,
      volume=m$volume,retained_points=m$retained_points,log_density_floor=m$log_cutoff,
      log_kernel_scale=m$scale,max_log_density_agreement_error=m$density_agreement)
  }
}
o <- "work/v143_r_membership_aggregate"
dir.create(o,recursive=TRUE,showWarnings=FALSE)
write.csv(do.call(rbind,membership),file.path(o,"joint_membership.csv"),row.names=FALSE)
write.csv(do.call(rbind,core),file.path(o,"core_membership.csv"),row.names=FALSE)
write.csv(do.call(rbind,thresholds),file.path(o,"density_boundary.csv"),row.names=FALSE)
writeLines(c("Original R 3.1.7 hypervolume objects refitted with original settings.",
 "Direct KDE values validated against 100 stored random-point densities per fitted reference.",
 "Min retained density approximates the threshold; 3h domain condition retained.",
 "Counts are observed memberships, not set-volume fractions. No raw points exported."),
 file.path(o,"scope.txt"))
cat("Original R object membership aggregate tables complete.\n")
