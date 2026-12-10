# Regional climate niche dynamics and support-first original R hypervolume comparison.
# Public package ecospat 4.x categories; Ronnfeldt et al. used ecospat-style
# regional PCA, th.sp=0, R=100, analogue intersection=0. Here adapted inputs.
suppressPackageStartupMessages({library(ecospat);library(terra);library(hypervolume)})
args <- commandArgs(trailingOnly=TRUE)
out <- "work/submission/part2_regional_niche_r"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
stopifnot(as.character(packageVersion("hypervolume"))=="3.1.7",
          packageVersion("ecospat") >= "4.1.0")
# Evaluate only the unchanged fit and compare function definitions, not the
# historical script's executable body. Keeps h, q and numerical budget.
expr <- parse("analysis/v5/part2_r_hypervolume_primary.R")
for(e in expr) {
  if(is.call(e) && identical(e[[1]],as.name("<-")) &&
     is.symbol(e[[2]]) && as.character(e[[2]]) %in% c("fit","compare")) eval(e)
}
stopifnot(is.function(fit),is.function(compare))
clim <- paste0("c",1:5);traits <- paste0("x",1:3)
labels <- c("unoccupied","abandonment","unfilling","stability","expansion","pioneering","unclassified")
masks <- function(z1,z2){
  stopifnot(terra::compareGeom(z1$w,z2$w,stopOnError=FALSE))
  v <- function(z) as.numeric(terra::values(z))
  a <- v(z1$Z)>0; b <- v(z2$Z)>0
  n <- v(z1$w)>0; i <- v(z2$w)>0
  a[is.na(a)]<-FALSE;b[is.na(b)]<-FALSE;n[is.na(n)]<-FALSE;i[is.na(i)]<-FALSE
  code <- integer(length(a))
  code[a&!b&n]<-1L; code[a&b&n&!i]<-2L
  code[a&b&n&i]<-3L; code[a&b&!n&i]<-4L
  code[!a&b&i]<-5L
  code[(n|i)&code==0L]<-6L
  code
}
niche <- function(bn,bi,on,oi,target){
  # Author's scripts include presences in the pooled accessible background.
  en<-rbind(bn,on);ei<-rbind(bi,oi);global<-rbind(en,ei)
  pca <- prcomp(global,center=TRUE,scale.=TRUE,rank.=2)
  pc <- function(x) predict(pca,newdata=x)[,1:2,drop=FALSE]
  a<-pc(en);b<-pc(ei);g<-pc(global)
  z1<-ecospat.grid.clim.dyn(g,a,pc(on),R=100,th.sp=0,th.env=0)
  z2<-ecospat.grid.clim.dyn(g,b,pc(oi),R=100,th.sp=0,th.env=0)
  dn<-ecospat.niche.dyn.index(z1,z2,intersection=0)
  stopifnot(inherits(dn$dyn,"SpatRaster"))
  code<-masks(z1,z2)
  cc<-as.numeric(terra::values(dn$dyn))
  stopifnot(length(cc)==length(code))
  # Verify current package category identity; no silent axis flipping.
  stopifnot(all(cc==code | (is.na(cc)&code==0)))
  label<-function(x){
    if(!nrow(x))return(integer())
    cell<-terra::cellFromXY(dn$dyn,pc(x))
    ans<-code[cell];ans[is.na(ans)]<-6L;ans
  }
  n<-as.numeric(terra::values(z1$z.uncor));i<-as.numeric(terra::values(z2$z.uncor))
  n[!is.finite(n)]<-0;i[!is.finite(i)]<-0
  stopifnot(sum(n)>0,sum(i)>0)
  n<-n/sum(n);i<-i/sum(i)
  # Direct mass in each mask relative to each range's full density.
  # NOT the paper's renormalized three-way S/E/U percentages.
  n_mass<-vapply(0:6,function(k)sum(n[code==k]),numeric(1))
  i_mass<-vapply(0:6,function(k)sum(i[code==k]),numeric(1))
  stopifnot(abs(sum(n_mass)-1)<1e-10,abs(sum(i_mass)-1)<1e-10)
  list(label=label(target),occ_native=label(on),occ_intro=label(oi),n_mass=n_mass,i_mass=i_mass,
       dyn=unlist(dn$dynamic.index.w),D=ecospat.niche.overlap(z1,z2,cor=TRUE)$D,
       explained=sum(pca$sdev[1:2]^2)/sum(pca$sdev^2))
}
if("--self-test" %in% args){
  set.seed(2L)
  a<-matrix(rnorm(1500),300,5);b<-matrix(rnorm(1500,1.5),300,5)
  x<-niche(a,b,a[1:80,],b[1:80,],b[1:20,])
  stopifnot(length(x$label)==20,all(x$label %in% 0:6),is.finite(x$D))
  cat("PASS actual ecospat regional mask and extraction identities; original R hypervolume version",as.character(packageVersion("hypervolume")),"\n")
  quit(save="no",status=0)
}
d<-read.csv("work/submission/private/regional_niche/input.csv",stringsAsFactors=FALSE)
rows<-list();metrics<-list();cohorts<-list();cross<-list();vol<-list();fail<-list()
mat<-function(x,cols=clim)as.matrix(x[,cols,drop=FALSE])
select<-function(g,region,kind)g[g$region==region & g$kind==kind,,drop=FALSE]
for(sp in sort(unique(d$species))){
  g<-d[d$species==sp,,drop=FALSE]
  on<-select(g,"native","occurrence");tn<-select(g,"native","trait")
  expected<-if(sp=="Cirsium arvense")1366L else 1113L
  stopifnot(nrow(tn)==expected)
  for(reg in sort(setdiff(unique(g$region),"native"))){
    oi<-select(g,reg,"occurrence");ti<-select(g,reg,"trait")
    for(setting in c("background_buffer200","background_full_WCVP")){
      meta<-data.frame(species=sp,region=reg,background=setting)
      bn<-select(g,"native",setting);bi<-select(g,reg,setting)
      cnt<-c(nrow(bn),nrow(bi),nrow(on),nrow(oi))
      if(min(cnt)<20L){
        fail[[length(fail)+1L]]<-cbind(meta,stage="climate",reason="insufficient_20_cell_support")
        next
      }
      # Both the two-range support and the trait comparison use the same
      # regional PCA and the same category mask from the original package.
      ans<-tryCatch(niche(mat(bn),mat(bi),mat(on),mat(oi),mat(ti)),error=function(e)e)
      if(inherits(ans,"error")){
        fail[[length(fail)+1L]]<-cbind(meta,stage="climate",reason=conditionMessage(ans));next
      }
      na<-sum(ans$occ_native %in% c(2L,3L))
      ia<-sum(ans$occ_intro %in% c(3L,4L))
      support<-na>=20L && ia>=20L
      metrics[[length(metrics)+1L]]<-cbind(meta,native_background=cnt[1],introduced_background=cnt[2],
          native_occurrence_cells=cnt[3],introduced_occurrence_cells=cnt[4],
          native_analogue_occurrence_cells=na,introduced_analogue_occurrence_cells=ia,
          comparable=support,D=ans$D,PC2_explained=ans$explained)
      if(length(ans$dyn)){
        rows[[length(rows)+1L]]<-cbind(meta,metric=names(ans$dyn),value=as.numeric(ans$dyn))
      }
      for(k in 0:6){
        use<-ans$label==k
        cohorts[[length(cohorts)+1L]]<-cbind(meta,category=labels[k+1L],native_density_mass=ans$n_mass[k+1L],
          introduced_density_mass=ans$i_mass[k+1L],introduced_climate_cells=sum(ans$occ_intro==k),
          introduced_trait_cells=sum(use),trait_blocks=length(unique(ti$block[use])),
          regional_comparable=support)
        for(legacy in c(0,1,NA_real_)){
          ll<-if(is.na(legacy))is.na(ti$old_core95) else !is.na(ti$old_core95)&ti$old_core95==legacy
          cross[[length(cross)+1L]]<-cbind(meta,category=labels[k+1L],old_core95=legacy,trait_cells=sum(use&ll))
        }
        if(setting!="background_buffer200" || !(k %in% 3:5))next
        # No inferential family until support is known; only fixed R package
        # point comparisons on adequately represented category and region.
        if(!support || sum(use)<20L || length(unique(ti$block[use]))<3L){
          fail[[length(fail)+1L]]<-cbind(meta,stage=paste0("trait_",labels[k+1L]),reason="insufficient_regional_or_category_support");next
        }
        v<-tryCatch(compare(mat(tn,traits),mat(ti[use,,drop=FALSE],traits),
             h=.5,q=.95,target=60000L,cap=12000L,seed=20261128L,export=FALSE),error=function(e)e)
        if(inherits(v,"error")){
          fail[[length(fail)+1L]]<-cbind(meta,stage=paste0("trait_",labels[k+1L]),reason=conditionMessage(v));next
        }
        vol[[length(vol)+1L]]<-cbind(meta,category=labels[k+1L],comparison_blocks=length(unique(ti$block[use])),
           directional_share=v$stat$intersection/v$stat$comparison_volume,v$stat)
      }
      cat(sp,reg,setting,"D",ans$D,"trait S/E/P",sum(ans$label==3),sum(ans$label==4),sum(ans$label==5),"\n");flush.console()
    }
  }
}
write<-function(x,name){
  if(length(x)) write.csv(do.call(rbind,x),file.path(out,paste0(name,".csv")),row.names=FALSE)
  else writeLines("no_rows",file.path(out,paste0(name,".csv")))
}
write(metrics,"regional_climate");write(rows,"ecospat_indices")
write(cohorts,"category_support");write(cross,"old_core95_crosswalk")
write(vol,"r_trait_geometry");write(fail,"failures")
writeLines(capture.output(sessionInfo()),file.path(out,"session_info.txt"))
stopifnot(length(metrics)>0L)
cat("COMPLETE support-first regional niche and eligible descriptive R Gaussian geometry. No new significance tests.\n")
