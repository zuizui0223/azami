# Independent public demographic matrices; no photographic or private data.
# Original database CC BY-SA 4.0. Cite database and original studies.
options(warn=1)
tol <- 1e-8
rho <- function(A) max(Mod(eigen(A, only.values=TRUE)$values))
validmat <- function(A) is.matrix(A) && nrow(A)>0 && nrow(A)==ncol(A) &&
  all(is.finite(A)) && all(A>=0)
calc <- function(A,U,F,C) {
  if (!validmat(A)) return(list(status="invalid_A",lambda=NA_real_))
  er <- eigen(A); ev <- er$values
  lam <- max(Mod(ev)); k <- which.min(Mod(ev-lam))
  ans <- list(status="lambda_only",lambda=lam)
  if (lam<=tol || Mod(ev[k]-lam)>tol*max(1,lam) ||
      sum(abs(Mod(ev)-lam)<=tol*max(1,lam))!=1) return(ans)
  el <- eigen(t(A)); j <- which.min(Mod(el$values-lam))
  if (Mod(el$values[j]-lam)>tol*max(1,lam)) return(ans)
  v <- Re(el$vectors[,j]); w <- Re(er$vectors[,k])
  if(sum(v)<0) v <- -v
  if(sum(w)<0) w <- -w
  d <- sum(v*w)
  if (d<=tol || min(v)< -tol || min(w)< -tol) return(ans)
  S <- outer(v,w)/d
  E <- A*S/lam
  if (abs(sum(E)-1)>1e-6 || min(E)< -1e-7) return(ans)
  ans$status <- "A_elasticity"
  ans$elasticity <- E
  comps <- list(U=U,F=F,C=C)
  if (!all(vapply(comps,validmat,logical(1)))) return(ans)
  if (!all(vapply(comps,function(M) identical(dim(A),dim(M)),logical(1)))) return(ans)
  err <- max(abs(A-U-F-C))
  ans$component_error <- err
  if (err>1e-7*max(1,max(A))) return(ans)
  e <- lapply(comps,function(M) M*S/lam)
  h <- 1e-5
  fd <- vapply(comps,function(M) (rho(A+h*M)-rho(A-h*M))/(2*h*lam),numeric(1))
  analytic <- vapply(e,sum,numeric(1))
  ans$fd_error <- max(abs(fd-analytic))
  if (ans$fd_error>1e-4 || abs(sum(analytic)-1)>1e-6) return(ans)
  ans$status <- "components_verified";ans$parts <- e
  ans
}
selftest <- function() {
  A <- matrix(c(0.3,0.4,1.2,0.5),2)
  U <- A; U[1,2] <- 0
  F <- A-U; C <- A*0
  x <- calc(A,U,F,C)
  stopifnot(x$status=="components_verified", abs(sum(x$elasticity)-1)<1e-8)
  stopifnot(calc(matrix(c(0,1,1,0),2),diag(2),diag(2),diag(2))$status=="lambda_only")
  stopifnot(calc(A,matrix(NA_real_,2,2),F,C)$status=="A_elasticity")
  cat("PASS spectral radius, elasticity, split components, periodic and missing gates\n")
}
selftest()
args <- commandArgs(trailingOnly=TRUE)
if ("--self-test" %in% args) quit(save="no",status=0)
stopifnot(length(args)==2)
suppressPackageStartupMessages(library(Rcompadre))
db <- cdb_fetch(args[1])
x <- as.data.frame(db)
stopifnot(all(c("SpeciesAccepted","Authors","YearPublication","mat") %in% names(x)))
cat("Version information:\n");print(db@version)
cat("Database rows",nrow(x),"species",length(unique(x$SpeciesAccepted)),"\n")
idx <- which(as.character(x$SpeciesAccepted) %in% c("Cirsium arvense","Cirsium vulgare"))
stopifnot(length(idx)>0)
out <- args[2];dir.create(out,recursive=TRUE,showWarnings=FALSE)
# Scalar metadata only; no copying full database, coordinates or unrelated species.
keep <- setdiff(names(x)[vapply(x,function(a) is.atomic(a)&&is.null(dim(a)),logical(1))],
                c("Latitude","Longitude","Lat","Lon","lat","lon"))
m <- x[idx,keep,drop=FALSE]
m$audit_row <- seq_along(idx)
write.csv(m,file.path(out,"focal_metadata.csv"),row.names=FALSE,na="")
rows <- list(); stages <- list(); entries <- list()
for (i in seq_along(idx)) {
  b <- x$mat[[idx[i]]]
  A <- b@matA; U <- b@matU; F <- b@matF; C <- b@matC
  cl <- b@matrixClass
  z <- calc(A,U,F,C)
  meta <- data.frame(audit_row=i,species=as.character(m$SpeciesAccepted[i]),
    authors=as.character(m$Authors[i]),year=as.character(m$YearPublication[i]))
  vals <- c(lambda=z$lambda,status=z$status,dimension=nrow(A),
    component_error=if(is.null(z$component_error)) NA else z$component_error,
    fd_error=if(is.null(z$fd_error)) NA else z$fd_error)
  row <- cbind(meta,as.data.frame(as.list(vals),stringsAsFactors=FALSE))
  for (k in c("U","F","C")) row[[paste0("elasticity_",k)]] <-
    if(is.null(z$parts)) NA_real_ else sum(z$parts[[k]])
  rows[[i]] <- row
  if (nrow(cl)!=nrow(A)) stop("stage class dimension mismatch")
  for (j in seq_len(nrow(cl))) {
    s <- cbind(meta,data.frame(stage=j,author_stage=as.character(cl$MatrixClassAuthor[j]),
      organized_stage=as.character(cl$MatrixClassOrganized[j]),
      source_stage_elasticity=if(is.null(z$elasticity)) NA_real_ else sum(z$elasticity[,j])))
    for(k in c("U","F","C")) s[[paste0("source_stage_",k)]] <-
      if(is.null(z$parts)) NA_real_ else sum(z$parts[[k]][,j])
    stages[[length(stages)+1]] <- s
    for (l in seq_len(nrow(cl))) {
      entries[[length(entries)+1]] <- cbind(meta,data.frame(from_stage=j,to_stage=l,
        elasticity=if(is.null(z$elasticity)) NA_real_ else z$elasticity[l,j],
        U_elasticity=if(is.null(z$parts)) NA_real_ else z$parts$U[l,j],
        F_elasticity=if(is.null(z$parts)) NA_real_ else z$parts$F[l,j],
        C_elasticity=if(is.null(z$parts)) NA_real_ else z$parts$C[l,j]))
    }
  }
}
r <- do.call(rbind,rows)
write.csv(r,file.path(out,"matrix_metrics.csv"),row.names=FALSE,na="")
if(length(stages)) write.csv(do.call(rbind,stages),file.path(out,"stage_metrics.csv"),row.names=FALSE,na="")
if(length(entries)) write.csv(do.call(rbind,entries),file.path(out,"entry_elasticity.csv"),row.names=FALSE,na="")
writeLines(c(capture.output(print(db@version)),capture.output(sessionInfo()),
  paste("database_rows",nrow(x)),paste("focal_rows",length(idx)),
  "No colour, phenotype, introduction-causal or independent population inference."),
  file.path(out,"receipt.txt"))
print(with(r,table(species,status)))
print(r)
