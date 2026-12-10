# Deterministic exact density from the successfully completed full-observation R fit.
# Exact allocation of original supported pooled-rank slope, not another log-scale regression.
suppressPackageStartupMessages({library(hypervolume);library(Rcpp)})
stopifnot(as.character(packageVersion("hypervolume"))=="3.1.7")
args<-commandArgs(trailingOnly=TRUE)
H<-.5;SEED<-20261128L;sp<-"Cirsium vulgare"
out<-"work/submission/part2_raw_r_rank_attribution"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
Rcpp::cppFunction('Rcpp::NumericMatrix raw_log_density(Rcpp::NumericMatrix ref, Rcpp::NumericMatrix query, double h) {
  int n=ref.nrow(), m=query.nrow(), d=ref.ncol();
  Rcpp::NumericMatrix ans(m,2);
  const double con=-2.0*std::log((double)n)-d*std::log(h*std::sqrt(2.0*3.14159265358979323846));
  for (int i=0;i<m;++i){
    double mx=-1e300,s=0.0,near=1e300;
    for (int j=0;j<n;++j){
      double dist=0.0;
      for(int k=0;k<d;++k){double v=query(i,k)-ref(j,k);dist+=v*v;}
      if(dist<near)near=dist;
      double a=-dist/(2*h*h);
      if(a>mx){s=s*std::exp(mx-a)+1.0;mx=a;}
      else{s+=std::exp(a-mx);}
    }
    ans(i,0)=con+mx+std::log(s);
    ans(i,1)=near;
  }
  return ans;
}')
center<-function(v,g,w){
  v-ave(v*w,g,FUN=sum)/ave(w,g,FUN=sum)
}
arm_weights<-function(x,mode){
  w<-numeric(nrow(x))
  for(j in unique(as.character(x$g))){
    ix<-which(as.character(x$g)==j)
    if(mode=="observer_balanced"){
      counts<-table(x$observer[ix])
      v<-1/as.numeric(counts[as.character(x$observer[ix])])
    }else v<-rep(1,length(ix))
    w[ix]<-v/sum(v)
  }
  w/sum(w)
}
project<-function(x,mode,scope,scale){
  if(nrow(x)<20)return(NULL)
  w<-arm_weights(x,mode);g<-x$g
  xx<-cbind(center(x$cr,g,w),center(x$log_native_km/scale,g,w))
  yy<-center(x$tr,g,w);bl<-unique(x$block);k<-length(bl)
  aa<-lapply(bl,function(b){ix<-x$block==b;crossprod(xx[ix,,drop=FALSE],xx[ix,,drop=FALSE]*w[ix])})
  bb<-lapply(bl,function(b){ix<-x$block==b;as.numeric(crossprod(xx[ix,,drop=FALSE],yy[ix]*w[ix]))})
  fit<-function(m){
    h<-Reduce("+",Map("*",aa,m));v<-Reduce("+",Map("*",bb,m))
    if(any(diag(h)<=1e-14))return(rep(NA_real_,2))
    ss<-sqrt(diag(h))
    if(kappa(h/outer(ss,ss),exact=TRUE)>900)return(rep(NA_real_,2))
    as.numeric(solve(h,v))
  }
  pt<-fit(rep(1,k));lo<-hi<-rep(NA_real_,2);valid<-0L
  if(k>=8L && all(is.finite(pt))){
    set.seed(SEED);m<-rmultinom(399L,k,rep(1/k,k))
    vv<-t(apply(m,2,fit));vv<-vv[complete.cases(vv),,drop=FALSE];valid<-nrow(vv)
    if(valid>=380L){lo<-apply(vv,2,quantile,.025);hi<-apply(vv,2,quantile,.975)}
  }
  data.frame(species=sp,scope=scope,weight=mode,records=nrow(x),blocks=k,strata=length(unique(g)),
    observers=length(unique(x$observer)),geo_scale=scale,term=c("climate_rarity","geo_log_distance"),
    estimate=pt,lo=lo,hi=hi,valid_bootstrap=valid)
}

# Exact Gaussian marginal densities: package divides by n twice; add log n
# to obtain a normalized KDE. The extra constant cannot affect ranks/slopes.
density_components<-function(ref,x,names){
  lj<-raw_log_density(ref,x,H)[,1]+log(nrow(ref))
  m<-sapply(seq_len(ncol(ref)),function(j){
    cat("Computing exact marginal log density",names[j],"\n");flush.console()
    -(raw_log_density(ref[,j,drop=FALSE],x[,j,drop=FALSE],H)[,1]+log(nrow(ref)))
  })
  m<-matrix(m,nrow=nrow(x),ncol=ncol(ref))
  ans<-cbind(m,-lj-rowSums(m))
  colnames(ans)<-c(names,"joint_dependence")
  stopifnot(all(is.finite(ans)),max(abs(rowSums(ans)+lj))<1e-9)
  list(parts=ans,joint=-lj)
}
# Weighted, within-stratum projection, block bootstrap and two-way cluster.
# Each stratum is nested in a spatial block. The same block multiplicities
# are used for all components. No new significance tests.
calc<-function(x,y,w,g,bl,us,bootstrap=TRUE){
  x<-as.matrix(x);y<-as.numeric(y);w<-w/sum(w)
  xc<-sapply(seq_len(ncol(x)),function(j)center(x[,j],g,w))
  xc<-matrix(xc,ncol=ncol(x));yc<-center(y,g,w)
  p<-ncol(xc);k<-length(unique(bl));n<-length(y)
  xx<-crossprod(xc,xc*w);xy<-as.numeric(crossprod(xc,yc*w))
  sc<-sqrt(diag(xx));bad<-any(sc<=1e-12)
  if(!bad)bad<-kappa(xx/outer(sc,sc),exact=TRUE)>900
  if(bad||n<20L||k<3L)return(list(b=rep(NA_real_,p),lo=rep(NA_real_,p),hi=rep(NA_real_,p),tl=rep(NA_real_,p),th=rep(NA_real_,p),valid=0L))
  iv<-solve(xx);beta<-as.numeric(iv%*%xy)
  lo<-hi<-tl<-th<-rep(NA_real_,p);valid<-0L
  if(bootstrap&&k>=8L){
    ids<-unique(bl);aa<-lapply(ids,function(b){ix<-bl==b;crossprod(xc[ix,,drop=FALSE],xc[ix,,drop=FALSE]*w[ix])})
    bb<-lapply(ids,function(b){ix<-bl==b;as.numeric(crossprod(xc[ix,,drop=FALSE],yc[ix]*w[ix]))})
    f<-function(m){
      a<-Reduce("+",Map("*",aa,m));v<-Reduce("+",Map("*",bb,m));ss<-sqrt(diag(a))
      if(any(ss<=1e-12)||kappa(a/outer(ss,ss),exact=TRUE)>900)return(rep(NA_real_,p))
      as.numeric(solve(a,v))
    }
    set.seed(SEED);dr<-rmultinom(399L,k,rep(1/k,k))
    vv<-t(apply(dr,2,f));vv<-vv[complete.cases(vv),,drop=FALSE];valid<-nrow(vv)
    if(valid>=380L){lo<-apply(vv,2,quantile,.025);hi<-apply(vv,2,quantile,.975)}
  }
  score<-xc*(w*(yc-as.numeric(xc%*%beta)))
  meat<-function(id){
    z<-rowsum(score,id,reorder=FALSE);k<-nrow(z)
    if(k<2L)return(matrix(NA_real_,p,p))
    k/(k-1)*crossprod(z)
  }
  ng<-length(unique(g));nu<-length(unique(us))
  if(min(k,nu)>=10L&&n>ng+p){
    v<-iv%*%((n-1)/(n-ng-p)*(meat(bl)+meat(us)-meat(interaction(bl,us,drop=TRUE))))%*%iv
    v<-(v+t(v))/2
    if(all(is.finite(v))&&min(eigen(v,symmetric=TRUE,only.values=TRUE)$values)>=-1e-12){
      se<-sqrt(pmax(diag(v),0));crit<-qt(.975,min(k,nu)-1)
      tl<-beta-crit*se;th<-beta+crit*se
    }
  }
  list(b=beta,lo=lo,hi=hi,tl=tl,th=th,valid=valid)
}
# Signed covariance decomposition of any additive score representation.
# From centered within-stratum crossproducts, partial out geo from each
# component. Sum of the 6x4 contributions is the direct climate-log ->
# trait-log regression coefficient after geographic adjustment.
decomp<-function(c,t,geo,w,g,bl){
  stopifnot(nrow(c)==nrow(t),length(geo)==nrow(c),ncol(c)==6L,ncol(t)==4L)
  z<-cbind(c,t,geo)
  z<-sapply(seq_len(ncol(z)),function(j)center(z[,j],g,w))
  ids<-unique(bl);k<-length(ids)
  ss<-lapply(ids,function(b){ix<-bl==b;crossprod(z[ix,,drop=FALSE],z[ix,,drop=FALSE]*w[ix])})
  f<-function(m){
    a<-Reduce("+",Map("*",ss,m))
    if(a[11,11]<=1e-14)return(rep(NA_real_,35))
    v<-a[1:10,1:10]-outer(a[1:10,11],a[1:10,11])/a[11,11]
    den<-sum(v[1:6,1:6])
    if(den<=1e-14)return(rep(NA_real_,35))
    b<-v[1:6,7:10]/den
    c(as.vector(b),rowSums(b),colSums(b),sum(b))
  }
  pt<-f(rep(1,k))
  lo<-hi<-rep(NA_real_,length(pt));valid<-0L
  if(k>=8L&&all(is.finite(pt))){
    set.seed(SEED);dr<-rmultinom(399L,k,rep(1/k,k))
    vv<-t(apply(dr,2,f));vv<-vv[complete.cases(vv),,drop=FALSE];valid<-nrow(vv)
    if(valid>=380L){lo<-apply(vv,2,quantile,.025);hi<-apply(vv,2,quantile,.975)}
  }
  cn<-colnames(c);tn<-colnames(t)
  grid<-expand.grid(climate_component=cn,trait_component=tn,stringsAsFactors=FALSE)
  grid<-rbind(grid,data.frame(climate_component=cn,trait_component="all"),data.frame(climate_component="all",trait_component=tn),data.frame(climate_component="all",trait_component="all"))
  cbind(grid,estimate=pt,lo=lo,hi=hi,valid_bootstrap=valid)
}

# Shapley allocation of a nonlinear rank transform of an additive log score.
# v(S) is the pooled percentile rank of the partial sum, not a fitted
# lower-dimensional probability density or an intervention on climate/traits.
# Empty subset has constant average tied rank. Full subset uses exact
# original joint log score to preserve ties to machine precision.
rank_alloc<-function(parts,joint){
  p<-ncol(parts);n<-nrow(parts);K<-2^p
  stopifnot(p%in%c(3L,4L,6L),length(joint)==n,
    all(is.finite(parts)),max(abs(rowSums(parts)-joint))<1e-9)
  bits<-2L^(seq_len(p)-1L)
  values<-matrix(NA_real_,n,K)
  sizes<-integer(K)
  base<-(n+1)/(2*n)
  values[,1]<-base
  for(mask in 1:(K-1L)){
    keep<-bitwAnd(as.integer(mask),as.integer(bits))!=0L
    sizes[mask+1L]<-sum(keep)
    z<-if(mask==K-1L)joint else rowSums(parts[,keep,drop=FALSE])
    values[,mask+1L]<-rank(z,ties.method="average")/n
  }
  phi<-matrix(0,n,p,dimnames=list(NULL,colnames(parts)))
  for(j in seq_len(p)){
    for(mask in 0:(K-1L)){
      if(bitwAnd(as.integer(mask),as.integer(bits[j]))!=0L)next
      s<-sizes[mask+1L]
      w<-1/(p*choose(p-1L,s))
      phi[,j]<-phi[,j]+w*(values[,mask+1L+bits[j]]-values[,mask+1L])
    }
  }
  r<-values[,K]
  err<-max(abs(rowSums(phi)-(r-base)))
  stopifnot(err<1e-12)
  list(parts=phi,joint_rank=r,base=base,max_efficiency_error=err)
}
if("--self-test"%in%args){
  set.seed(21)
  n<-120;g<-rep(1:12,each=10);w<-rep(1/n,n);geo<-rnorm(n)
  x<-matrix(rnorm(n*6),n,6);colnames(x)<-paste0("c",1:6)
  y<-matrix(rnorm(n*4),n,4);colnames(y)<-paste0("t",1:4)
  x[,6]<-0
  xj<-rowSums(x);yj<-rowSums(y)
  a<-rank_alloc(x,xj);b<-rank_alloc(y,yj)
  stopifnot(max(abs(a$parts[,6]))<1e-12,
            max(abs(rowSums(a$parts)+a$base-a$joint_rank))<1e-12)
  d<-decomp(a$parts,b$parts,geo,w,g,g)
  f<-calc(cbind(a$joint_rank,geo),b$joint_rank,w,g,g,1:n)
  stopifnot(abs(tail(d$estimate,1)-f$b[1])<1e-10)
  # Synchronized conditional bootstrap quantiles match original rank model.
  stopifnot(abs(tail(d$lo,1)-f$lo[1])<1e-10,abs(tail(d$hi,1)-f$hi[1])<1e-10)
  cat("PASS exact Shapley efficiency, dummy component, rank slope and synchronized bootstrap identities\n")
  quit(save="no",status=0)
}
d<-read.csv("work/submission/private/raw_r_hypervolume/input.csv",stringsAsFactors=FALSE)
n<-d[d$group=="native",];q<-d[d$group=="introduced",]
stopifnot(nrow(n)==30560L,nrow(q)==44077L,sum(q$south)==7249L,sum(q$core95==1)==13536L)
cn<-c("mean_temperature","temperature_seasonality","annual_precipitation","precipitation_seasonality","shortwave_radiation")
tn<-c("angle","chroma","outline")
clim<-density_components(as.matrix(n[,paste0("c",1:5)]),as.matrix(q[,paste0("c",1:5)]),cn)
trait<-density_components(as.matrix(n[,paste0("t",1:3)]),as.matrix(q[,paste0("t",1:3)]),tn)
ca<-rank_alloc(clim$parts,clim$joint)
ta<-rank_alloc(trait$parts,trait$joint)
q$cr<-ca$joint_rank;q$tr<-ta$joint_rank
q$g<-interaction(q$destination,q$block,q$south,drop=TRUE)
baseline<-read.csv("work/raw_r_baseline/rarity_geography.csv",stringsAsFactors=FALSE)
prev<-read.csv("work/raw_r_components/replay.csv",stringsAsFactors=FALSE)
oldlog<-read.csv("work/raw_r_components/components.csv",stringsAsFactors=FALSE)
outrows<-list();replay<-list();logcheck<-list()
for(mode in c("observer_balanced","record_balanced")){
  w0<-arm_weights(q,mode);scale<-sqrt(sum(w0*center(q$log_native_km,q$g,w0)^2))
  stopifnot(scale>0)
  for(scope in c("all","north","south")){
    ix<-if(scope=="all")rep(TRUE,nrow(q)) else q$south==as.integer(scope=="south")
    a<-q[ix,];w<-arm_weights(a,mode)
    p<-project(a,mode,scope,scale)
    b<-baseline[baseline$scope==scope&baseline$weight==mode,]
    prior<-prev[prev$scope==scope&prev$weight==mode,]
    stopifnot(nrow(b)==2L,nrow(prior)==2L,
      identical(as.character(p$term),as.character(b$term)),
      identical(as.character(p$term),as.character(prior$term)))
    for(k in c("estimate","lo","hi","geo_scale"))
      stopifnot(max(abs(p[[k]]-b[[k]]))<1e-7,max(abs(p[[k]]-prior[[k]]))<1e-7)
    replay[[length(replay)+1L]]<-p
    # Replay previous raw log attribution too, to anchor the change of scale.
    dd<-decomp(clim$parts[ix,,drop=FALSE],trait$parts[ix,,drop=FALSE],a$log_native_km,w,a$g,a$block)
    ll<-oldlog[oldlog$scope==scope&oldlog$weight==mode,]
    stopifnot(nrow(ll)==nrow(dd),identical(as.character(dd$climate_component),as.character(ll$climate_component)),
       identical(as.character(dd$trait_component),as.character(ll$trait_component)))
    err<-max(abs(dd$estimate-ll$estimate))
    stopifnot(err<1e-8)
    logcheck[[length(logcheck)+1L]]<-data.frame(scope=scope,weight=mode,rows=nrow(dd),max_log_attribution_replay_error=err)
    de<-decomp(ca$parts[ix,,drop=FALSE],ta$parts[ix,,drop=FALSE],a$log_native_km,w,a$g,a$block)
    # Same complete rows, block order and seed: total exactly equals original
    # supported rank coefficient, including its conditional bootstrap interval.
    last<-tail(de,1)
    stopifnot(abs(last$estimate-p$estimate[1])<1e-10,
       abs(last$lo-p$lo[1])<1e-10,abs(last$hi-p$hi[1])<1e-10)
    outrows[[length(outrows)+1L]]<-cbind(species=sp,scope=scope,weight=mode,records=nrow(a),blocks=length(unique(a$block)),de)
  }
}
z<-do.call(rbind,outrows);stopifnot(nrow(z)==210L)
write.csv(z,file.path(out,"rank_components.csv"),row.names=FALSE)
write.csv(do.call(rbind,replay),file.path(out,"replay.csv"),row.names=FALSE)
write.csv(do.call(rbind,logcheck),file.path(out,"log_replay.csv"),row.names=FALSE)
write.csv(data.frame(species=sp,climate_components=6L,trait_components=4L,climate_rank_efficiency_error=ca$max_efficiency_error,trait_rank_efficiency_error=ta$max_efficiency_error),file.path(out,"efficiency.csv"),row.names=FALSE)
print(z[z$scope=="south"&(z$climate_component=="all"|z$trait_component=="all"),],row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,"session_info.txt"))
writeLines("COMPLETE: original rank and prior log attribution replayed; exact Shapley allocation of same pooled ranks and additive partial covariance contributions; no new biological model or R fit",file.path(out,"receipt.txt"))
