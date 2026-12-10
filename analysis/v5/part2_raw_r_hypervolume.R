# Actual, unmodified R hypervolume Gaussian estimator on EVERY eligible record.
# Only aggregate results; do not serialize/export Hypervolume objects or raw rows.
suppressPackageStartupMessages({library(hypervolume);library(Rcpp)})
stopifnot(as.character(packageVersion("hypervolume"))=="3.1.7")
args<-commandArgs(trailingOnly=TRUE)
out<-"work/submission/part2_raw_r_hypervolume"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
H<-.5;Q<-.95;SEED<-20261128L
# Reduced numerical pilot budget, not subsampling the input data. Package
# samplers.R uses ceiling(samples.per.point*nrow(data)); fractional value
# is deliberate. chunk.size is proposals PER input center per batch.
CAP<-6000L;CHUNK<-64L
# Exact log Gaussian density evaluated on ALL original native kernel centers.
# Matches package calculate_density including its extra division by n.
# Stable online rescaling avoids underflow in rare-tail rank calculations.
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
fit<-function(x,name,target,seed){
  stopifnot(is.matrix(x),all(is.finite(x)),nrow(x)>=20L)
  set.seed(seed)
  b<-estimate_bandwidth(x,method="fixed",value=rep(H,ncol(x)))
  cat("START actual R hypervolume_gaussian",name,nrow(x),ncol(x),"target",target,"chunk",CHUNK,"\n");flush.console()
  tm<-proc.time()[3]
  v<-hypervolume_gaussian(x,name=name,samples.per.point=target/nrow(x),
    kde.bandwidth=b,sd.count=3,quantile.requested=Q,quantile.requested.type="probability",
    chunk.size=CHUNK,verbose=FALSE)
  stopifnot(is(v,"Hypervolume"),nrow(v@Data)==nrow(x),
    isTRUE(all.equal(unname(v@Data),unname(x),check.attributes=FALSE)),
    v@Volume>0,nrow(v@RandomPoints)>500L,all(v@ValueAtRandomPoints>0))
  q<-seq(1,nrow(v@RandomPoints),length.out=min(32L,nrow(v@RandomPoints)))
  q<-unique(as.integer(q))
  chk<-raw_log_density(x,v@RandomPoints[q,,drop=FALSE],H)[,1]
  err<-max(abs(chk-log(v@ValueAtRandomPoints[q])))
  stopifnot(err<1e-7)
  cat("PASS full data retained and exact density audit",name,"volume",v@Volume,"retained",nrow(v@RandomPoints),"elapsed_sec",proc.time()[3]-tm,"\n");flush.console()
  list(hv=v,elapsed=unname(proc.time()[3]-tm),error=err,target=target)
}
overlap<-function(a,b,sp,space,comparison,seed){
  set.seed(seed)
  z<-hypervolume_set(a$hv,b$hv,num.points.max=CAP,check.memory=FALSE,verbose=FALSE)
  s<-z@HVList;w<-hypervolume_overlap_statistics(z)
  va<-a$hv@Volume;vb<-b$hv@Volume;i<-s$Intersection@Volume
  ua<-s$Unique_1@Volume;ub<-s$Unique_2@Volume;u<-s$Union@Volume
  stopifnot(all(is.finite(c(va,vb,i,ua,ub,u))),min(i,ua,ub)>=0,
    abs(va-i-ua)<1e-7*max(1,va),abs(vb-i-ub)<1e-7*max(1,vb),
    abs(u-va-vb+i)<1e-7*max(1,u),abs(i/u-w[["jaccard"]])<1e-8)
  data.frame(species=sp,space=space,comparison=comparison,reference_n=nrow(a$hv@Data),comparison_n=nrow(b$hv@Data),
    dims=a$hv@Dimensionality,h=H,q=Q,sd_count=3,target_reference=a$target,target_comparison=b$target,chunk_size=CHUNK,
    cap=CAP,seed=seed,reference_points=nrow(a$hv@RandomPoints),comparison_points=nrow(b$hv@RandomPoints),
    reference_volume=va,comparison_volume=vb,intersection=i,union=u,reference_unique=ua,comparison_unique=ub,
    volume_ratio=vb/va,share_comparison=i/vb,share_reference=i/va,jaccard=i/u,sorensen=2*i/(va+vb),
    reference_density_error=a$error,comparison_density_error=b$error,reference_elapsed_seconds=a$elapsed,comparison_elapsed_seconds=b$elapsed)
}
score<-function(a,x){
  z<-raw_log_density(a$hv@Data,x,H)
  cut<-min(log(a$hv@ValueAtRandomPoints))
  data.frame(rarity=cut-z[,1],inside=(z[,1]>=cut & z[,2]<=(3*H)^2+1e-12))
}
if("--self-test"%in%args){
  set.seed(19);x<-matrix(rnorm(180),60,3);y<-x+.1
  a<-fit(x,"synthetic native",6000L,SEED);b<-fit(y,"synthetic introduced",6000L,SEED+1L)
  z<-overlap(a,b,"synthetic","trait","all",SEED+2L)
  stopifnot(z$share_comparison>=0,z$share_comparison<=1+1e-8,nrow(score(a,y))==60)
  # Fractional samples.per.point must still retain all input centers.
  stopifnot(nrow(a$hv@Data)==60)
  quit(save="no",status=0)
}
stopifnot(length(args)==1L,args[1]%in%c("arvense","vulgare"))
sp<-paste("Cirsium",args[1])
d<-read.csv("work/submission/private/raw_r_hypervolume/input.csv",stringsAsFactors=FALSE)
n<-d[d$group=="native",];q<-d[d$group=="introduced",]
ex<-if(args[1]=="arvense")c(45875,40577,10182) else c(30560,44077,13536)
stopifnot(all(c(nrow(n),nrow(q),sum(q$core95==1))==ex))
stats<-list();scores<-list()
for(space in c("trait","climate")){
  col<-if(space=="trait")paste0("t",1:3) else paste0("c",1:5)
  # Fixed modest point budgets for stock algorithm's costly all-center
  # ellipsoid inverse-count sampling. No significance based on MC seeds.
  target<-if(space=="trait")12000L else 20000L
  a<-fit(as.matrix(n[,col]),paste(sp,space,"native raw"),target,SEED)
  z<-if(space=="trait")q[q$core95==1,] else q
  b<-fit(as.matrix(z[,col]),paste(sp,space,"comparison raw"),target,SEED+1L)
  comparison<-if(space=="trait")"native_core95_exterior" else "native_all_introduced"
  st<-overlap(a,b,sp,space,comparison,SEED+2L)
  # Secondary set-operation MC seed only (same fitted objects).
  st2<-overlap(a,b,sp,space,comparison,SEED+3L)
  st$set_seed2_share<-st2$share_comparison;st$set_seed2_jaccard<-st2$jaccard
  stats[[space]]<-st
  write.csv(do.call(rbind,stats),file.path(out,"geometry.csv"),row.names=FALSE)
  print(st);flush.console()
  scores[[space]]<-score(a,as.matrix(q[,col]))
  rm(a,b);gc()
}
# Raw density-rarity relationship, including hemisphere and geography.
# Continuous rarity = log retained cutoff minus log native Gaussian density.
# This uses native R-object kernel centers; numerical rank is threshold
# invariant. Native support is continuous density/domain proxy, not exact
# random-cloud membership. No cell-level averages or one-to-one matching.
q$cr<-rank(scores$climate$rarity,ties.method="average")/nrow(q)
q$tr<-rank(scores$trait$rarity,ties.method="average")/nrow(q)
q$g<-interaction(q$destination,q$block,q$south,drop=TRUE)
q$climate_inside<-scores$climate$inside;q$trait_inside<-scores$trait$inside
mem<-list();coefs<-list()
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
for(scope in c("all","north","south")){
  x<-if(scope=="all")q else q[q$south==as.integer(scope=="south"),]
  for(group in c("all","core95_exterior","raw_R_climate_exterior")){
    z<-if(group=="all")x else if(group=="core95_exterior")x[x$core95==1,] else x[!x$climate_inside,]
    mem[[length(mem)+1L]]<-data.frame(species=sp,scope=scope,group=group,records=nrow(z),blocks=length(unique(z$block)),
       inside_native_trait=sum(z$trait_inside),share=if(nrow(z))mean(z$trait_inside) else NA_real_)
  }
}
for(mode in c("observer_balanced","record_balanced")){
  w<-arm_weights(q,mode)
  scale<-sqrt(sum(w*center(q$log_native_km,q$g,w)^2))
  stopifnot(scale>0)
  for(scope in c("all","north","south")){
    x<-if(scope=="all")q else q[q$south==as.integer(scope=="south"),]
    if(nrow(x)>=20L)coefs[[length(coefs)+1L]]<-project(x,mode,scope,scale)
  }
}
write.csv(do.call(rbind,mem),file.path(out,"membership.csv"),row.names=FALSE)
write.csv(do.call(rbind,coefs),file.path(out,"rarity_geography.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,"session_info.txt"))
writeLines("COMPLETE: stock R hypervolume Gaussian; all raw records; point geometry, conditional rarity intervals",file.path(out,"receipt.txt"))
cat("COMPLETE",sp,"\n")
