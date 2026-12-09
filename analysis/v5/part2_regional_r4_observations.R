# Exact replay of regional R niche classification, no new hypervolume fits.
suppressPackageStartupMessages({library(ecospat);library(terra)})
stopifnot(as.character(packageVersion("ecospat"))=="4.1.4")
args<-commandArgs(trailingOnly=TRUE)
expr<-parse("analysis/v5/part2_regional_niche.R")
for(e in expr){
  if(is.call(e)&&identical(e[[1]],as.name("<-"))&&is.symbol(e[[2]])&&as.character(e[[2]]) %in% c("masks","niche"))eval(e)
}
stopifnot(is.function(niche),is.function(masks))
if("--self-test" %in% args){
  set.seed(2L);a<-matrix(rnorm(1500),300,5);b<-matrix(rnorm(1500,1.5),300,5)
  x<-niche(a,b,a[1:80,],b[1:80,],b[1:20,])
  stopifnot(length(x$label)==20L,all(x$label %in% 0:6))
  cat("PASS exact ecospat replay classification test\n");quit(save="no",status=0)
}
priv<-"work/submission/private/regional_r4_observations"
base<-"work/submission/baseline_regional_niche"
out<-"work/submission/part2_regional_r4_observations"
d<-read.csv(file.path(priv,"input.csv"))
raw<-read.csv(file.path(priv,"raw_targets.csv"))
stopifnot(nrow(raw)==84654L,!anyDuplicated(raw[c("species","raw_index")]))
old<-read.csv(file.path(base,"category_support.csv"))
oldclim<-read.csv(file.path(base,"regional_climate.csv"))
oldindices<-read.csv(file.path(base,"ecospat_indices.csv"))
labels<-c("unoccupied","abandonment","unfilling","stability","expansion","pioneering","unclassified")
mat<-function(x)as.matrix(x[,paste0("c",1:5),drop=FALSE])
select<-function(g,r,k)g[g$region==r & g$kind==k,,drop=FALSE]
rows<-list();checks<-list()
for(sp in sort(unique(d$species))){
  g<-d[d$species==sp,,drop=FALSE];on<-select(g,"native","occurrence")
  for(reg in sort(setdiff(unique(g$region),"native"))){
    oi<-select(g,reg,"occurrence");ti<-select(g,reg,"trait")
    ri<-raw[raw$species==sp & raw$region==reg,,drop=FALSE]
    for(setting in c("background_buffer200","background_full_WCVP")){
      bn<-select(g,"native",setting);bi<-select(g,reg,setting)
      ref<-oldclim[oldclim$species==sp & oldclim$region==reg & oldclim$background==setting,,drop=FALSE]
      if(min(nrow(bn),nrow(bi),nrow(on),nrow(oi))<20L){
        stopifnot(nrow(ref)==0L);next
      }
      stopifnot(nrow(ref)==1L,all(c(nrow(bn),nrow(bi),nrow(on),nrow(oi))==as.numeric(ref[,c("native_background","introduced_background","native_occurrence_cells","introduced_occurrence_cells")])))
      ans<-niche(mat(bn),mat(bi),mat(on),mat(oi),rbind(mat(ti),mat(ri)))
      new_labels<-tail(ans$label,nrow(ri))
      ans$label<-head(ans$label,nrow(ti))
      stopifnot(length(new_labels)==nrow(ri))
      stopifnot(abs(ans$D-ref$D)<1e-10,abs(ans$explained-ref$PC2_explained)<1e-10)
      rr<-old[old$species==sp & old$region==reg & old$background==setting,,drop=FALSE]
      rr<-rr[match(labels,rr$category),]
      stopifnot(nrow(rr)==7L,all(rr$introduced_trait_cells==tabulate(ans$label+1L,nbins=7L)),
        all(rr$introduced_climate_cells==tabulate(ans$occ_intro+1L,nbins=7L)),
        max(abs(rr$native_density_mass-ans$n_mass))<1e-10,
        max(abs(rr$introduced_density_mass-ans$i_mass))<1e-10)
      di<-oldindices[oldindices$species==sp & oldindices$region==reg & oldindices$background==setting,,drop=FALSE]
      stopifnot(length(ans$dyn)==nrow(di),max(abs(ans$dyn-di$value[match(names(ans$dyn),di$metric)]))<1e-10)
      if(nrow(ri)>0L) rows[[length(rows)+1L]]<-data.frame(species=sp,background=setting,raw_index=ri$raw_index,category=labels[new_labels+1L])
      checks[[length(checks)+1L]]<-data.frame(species=sp,region=reg,background=setting,D=ans$D,
        trait_cells=nrow(ti),exact_counts=TRUE,density_replay=TRUE)
    }
  }
}
stopifnot(length(checks)==nrow(oldclim))
write.csv(do.call(rbind,rows),file.path(priv,"raw_classified.csv"),row.names=FALSE)
write.csv(do.call(rbind,checks),file.path(out,"regional_replay.csv"),row.names=FALSE)
cat("PASS all archived regional climate/category aggregates replayed\n")
