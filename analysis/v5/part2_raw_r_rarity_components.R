# Deterministic exact density from the successfully completed full-observation R fit.
# No new hypervolume fit; no cutpoint search. Only CV focal follow-up.
suppressPackageStartupMessages({library(hypervolume);library(Rcpp)})
stopifnot(as.character(packageVersion("hypervolume"))=="3.1.7")
args<-commandArgs(trailingOnly=TRUE)
H<-.5;SEED<-20261128L;sp<-"Cirsium vulgare"
out<-"work/submission/part2_raw_r_rarity_components"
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
# Signed additive decomposition of the log-density slope, not of rank slope.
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
if("--self-test"%in%args){
  set.seed(11);ref<-matrix(rnorm(120),40,3);x<-matrix(rnorm(90),30,3)
  z<-density_components(ref,x,c("angle","chroma","outline"))
  b<-hypervolume:::calculate_density(x,ref,rep(H,3),rep(1/nrow(ref),nrow(ref)),verbose=FALSE)
  stopifnot(max(abs(log(b)+log(nrow(ref))+z$joint))<1e-8)
  n<-120;g<-rep(1:12,each=10);w<-rep(1/n,n);geo<-rnorm(n)
  c<-matrix(rnorm(n*6),n,6);colnames(c)<-paste0("c",1:6)
  t<-matrix(rnorm(n*4),n,4);colnames(t)<-paste0("t",1:4)
  d<-decomp(c,t,geo,w,g,g)
  f<-calc(cbind(rowSums(c),geo),rowSums(t),w,g,g,1:n)
  stopifnot(abs(tail(d$estimate,1)-f$b[1])<1e-10)
  stopifnot(abs(sum(d$estimate[1:24])-tail(d$estimate,1))<1e-10)
  cat("PASS marginal KDE normalization and exact covariance decomposition identities\n")
  quit(save="no",status=0)
}
d<-read.csv("work/submission/private/raw_r_hypervolume/input.csv",stringsAsFactors=FALSE)
n<-d[d$group=="native",];q<-d[d$group=="introduced",]
stopifnot(nrow(n)==30560L,nrow(q)==44077L,sum(q$south)==7249L,sum(q$core95==1)==13536L)
cn<-c("mean_temperature","temperature_seasonality","annual_precipitation","precipitation_seasonality","shortwave_radiation")
tn<-c("angle","chroma","outline")
# Column order verified from original prep G.VARIABLES/G.T.
c<-density_components(as.matrix(n[,paste0("c",1:5)]),as.matrix(q[,paste0("c",1:5)]),cn)
t<-density_components(as.matrix(n[,paste0("t",1:3)]),as.matrix(q[,paste0("t",1:3)]),tn)
q$cr<-rank(c$joint,ties.method="average")/nrow(q)
q$tr<-rank(t$joint,ties.method="average")/nrow(q)
q$g<-interaction(q$destination,q$block,q$south,drop=TRUE)
baseline<-read.csv("work/raw_r_baseline/rarity_geography.csv",stringsAsFactors=FALSE)
replay<-list();robust<-list();components<-list();support<-list();interactions<-list();signed<-list()
for(mode in c("observer_balanced","record_balanced")){
  w0<-arm_weights(q,mode);scale<-sqrt(sum(w0*center(q$log_native_km,q$g,w0)^2))
  stopifnot(scale>0)
  for(scope in c("all","north","south")){
    ix<-if(scope=="all")rep(TRUE,nrow(q)) else q$south==as.integer(scope=="south")
    a<-q[ix,];w<-arm_weights(a,mode)
    p<-project(a,mode,scope,scale)
    ref<-baseline[baseline$scope==scope&baseline$weight==mode,]
    stopifnot(nrow(ref)==2L,identical(as.character(p$term),as.character(ref$term)))
    stopifnot(max(abs(p$estimate-ref$estimate))<1e-7,abs(scale-ref$geo_scale[1])<1e-10)
    stopifnot(max(abs(p$lo-ref$lo))<1e-7,max(abs(p$hi-ref$hi))<1e-7,p$valid_bootstrap[1]==ref$valid_bootstrap[1])
    f<-calc(cbind(a$cr,a$log_native_km/scale),a$tr,w,a$g,a$block,a$observer)
    stopifnot(max(abs(p$estimate-f$b))<1e-10)
    p$two_way_lo<-f$tl;p$two_way_hi<-f$th
    replay[[length(replay)+1L]]<-p
    dec<-decomp(c$parts[ix,,drop=FALSE],t$parts[ix,,drop=FALSE],a$log_native_km,w,a$g,a$block)
    test<-calc(cbind(c$joint[ix],a$log_native_km),t$joint[ix],w,a$g,a$block,a$observer)
    stopifnot(abs(tail(dec$estimate,1)-test$b[1])<1e-9)
    components[[length(components)+1L]]<-cbind(species=sp,scope=scope,weight=mode,records=nrow(a),blocks=length(unique(a$block)),dec)
    # Three signed raw standardized trait responses, not new tests; all retained.
    for(j in 1:3){
      f<-calc(cbind(a$cr,a$log_native_km/scale),a[[paste0("t",j)]],w,a$g,a$block,a$observer)
      signed[[length(signed)+1L]]<-data.frame(species=sp,scope=scope,weight=mode,trait=tn[j],records=nrow(a),blocks=length(unique(a$block)),estimate=f$b[1],lo=f$lo[1],hi=f$hi[1],two_way_lo=f$tl[1],two_way_hi=f$th[1])
    }
    if(scope!="south")next
    dest<-unique(a$destination);bl<-unique(a$block)
    for(k in dest){
      b<-a[a$destination!=k,];w<-arm_weights(b,mode)
      f<-calc(cbind(b$cr,b$log_native_km/scale),b$tr,w,b$g,b$block,b$observer)
      robust[[length(robust)+1L]]<-data.frame(species=sp,weight=mode,check="omit_destination",destination=k,records=nrow(b),blocks=length(unique(b$block)),estimate=f$b[1],lo=f$lo[1],hi=f$hi[1],two_way_lo=f$tl[1],two_way_hi=f$th[1],evaluated=1L,negative=as.integer(f$b[1]<0),min_estimate=f$b[1],max_estimate=f$b[1])
    }
    loo<-sapply(bl,function(k){b<-a[a$block!=k,];w<-arm_weights(b,mode);calc(cbind(b$cr,b$log_native_km/scale),b$tr,w,b$g,b$block,b$observer,FALSE)$b[1]})
    robust[[length(robust)+1L]]<-data.frame(species=sp,weight=mode,check="omit_block_summary",destination="all",records=nrow(a),blocks=length(bl),estimate=NA_real_,lo=NA_real_,hi=NA_real_,two_way_lo=NA_real_,two_way_hi=NA_real_,evaluated=sum(is.finite(loo)),negative=sum(loo<0,na.rm=TRUE),min_estimate=min(loo,na.rm=TRUE),max_estimate=max(loo,na.rm=TRUE))
  }
  # Same coarse common-support gates used in previous R3 rarity comparison.
  gb<-findInterval(expm1(q$log_native_km),c(0,100,900,2000,5000,10000,Inf))
  cb<-pmin(5L,1L+floor(q$cr*5))
  key<-paste(gb,cb,sep=":")
  keep<-rep(FALSE,nrow(q))
  for(k in unique(key)){
    aa<-key==k&q$south==0;bb<-key==k&q$south==1
    n1<-sum(aa);n2<-sum(bb);b1<-length(unique(q$block[aa]));b2<-length(unique(q$block[bb]))
    ok<-min(n1,n2)>=20L&&min(b1,b2)>=2L
    if(ok)keep<-keep|key==k
    if(mode=="observer_balanced")support[[length(support)+1L]]<-data.frame(species=sp,bin=k,north_records=n1,south_records=n2,north_blocks=b1,south_blocks=b2,eligible=ok)
  }
  a<-q[keep,];b1<-length(unique(a$block[a$south==0]));b2<-length(unique(a$block[a$south==1]))
  n1<-sum(a$south==0);n2<-sum(a$south==1)
  if(min(b1,b2)>=8L&&min(n1,n2)>=20L){
    x<-cbind(a$cr,a$log_native_km/scale,a$cr*a$south,(a$log_native_km/scale)*a$south)
    f<-calc(x,a$tr,arm_weights(a,mode),a$g,a$block,a$observer)
    interactions[[length(interactions)+1L]]<-data.frame(species=sp,weight=mode,north_records=n1,south_records=n2,north_blocks=b1,south_blocks=b2,term=c("climate_north","geo_north","climate_south_minus_north","geo_south_minus_north"),estimate=f$b,lo=f$lo,hi=f$hi,two_way_lo=f$tl,two_way_hi=f$th,valid_bootstrap=f$valid)
  }else{
    interactions[[length(interactions)+1L]]<-data.frame(species=sp,weight=mode,north_records=n1,south_records=n2,north_blocks=b1,south_blocks=b2,term="insufficient_common_support",estimate=NA_real_,lo=NA_real_,hi=NA_real_,two_way_lo=NA_real_,two_way_hi=NA_real_,valid_bootstrap=0L)
  }
}
for(k in c("replay","robust","components","support","interactions","signed")){
  z<-do.call(rbind,get(k));stopifnot(!any(c("obs_id","user_id","latitude","longitude","block","observer")%in%names(z)))
  write.csv(z,file.path(out,paste0(k,".csv")),row.names=FALSE)
  if(k=="components")z<-z[z$climate_component=="all"|z$trait_component=="all",]
  print(z);flush.console()
}
stopifnot(sum(sapply(replay,nrow))==12L,sum(sapply(components,nrow))==210L)
writeLines(capture.output(sessionInfo()),file.path(out,"session_info.txt"))
writeLines("COMPLETE: deterministic same R native raw KDE, exact prior rank replay, signed log density components, two-way and hemisphere support audit; no new R hypervolume fit",file.path(out,"receipt.txt"))
