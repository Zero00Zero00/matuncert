#!/usr/bin/env Rscript
# Reproducible replacement for the historical shared-source grid.
# Set the full design here, independently of the archived operating rates.
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1] else "."
dir.create(out, recursive = TRUE, showWarnings = FALSE)
seed <- 20261205L
reps <- 2000L
s_e <- 0.10
s_a <- 0.18
alpha <- 0.05
z <- qnorm(1 - alpha / 2)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(seed)
interval <- function(k,n) {
  p <- k/n
  den <- 1+z^2/n
  mid <- (p+z^2/(2*n))/den
  half <- z*sqrt(p*(1-p)/n+z^2/(4*n^2))/den
  c(max(0,mid-half),min(1,mid+half))
}
# For two equally sized groups with constant known marginal variances,
# orthogonal within-group contrasts and the difference of group means
# give the restricted likelihood up to an additive constant.
reml_diag <- function(y, v1, v2) {
  n <- ncol(y)/2
  a <- y[,seq_len(n),drop=FALSE]
  b <- y[,n+seq_len(n),drop=FALSE]
  ma <- rowMeans(a)
  mb <- rowMeans(b)
  ss <- rowSums((a-ma)^2)
  tt <- rowSums((b-mb)^2)
  dd <- n/2*(ma-mb)^2
  vm <- (v1+v2)/2
  fun <- function(t) {
    (n-1)*log(v1+t)+ss/(v1+t)+(n-1)*log(v2+t)+tt/(v2+t)+log(vm+t)+dd/(vm+t)
  }
  high <- pmax(ss/(n-1)-v1,tt/(n-1)-v2,dd-vm,0)
  grid <- (seq(0,1,length.out=129))^2
  # Bracket every sampled local minimum, including the endpoints, and
  # refine each. The upper bound makes all three score components >=0.
  grid_vals <- vapply(grid,function(q) fun(q*high),numeric(nrow(y)))
  at <- max.col(-grid_vals,ties.method="first")
  lower <- high*grid[pmax(at-1L,1L)]
  upper <- high*grid[pmin(at+1L,length(grid))]
  phi <- (sqrt(5)-1)/2
  for (i in seq_len(52)) {
    l <- upper-phi*(upper-lower)
    h <- lower+phi*(upper-lower)
    take_l <- fun(l)<=fun(h)
    upper <- ifelse(take_l,h,upper)
    lower <- ifelse(take_l,lower,l)
  }
  t <- (lower+upper)/2
  t[fun(0)<=fun(t)] <- 0
  stopifnot(all(is.finite(t)),all(t>=0))
  list(tau2=t, loss=fun(t))
}
analyse <- function(y, sigma_bio, rho) {
  K <- ncol(y)
  n <- K/2
  est <- rowMeans(y)
  empirical <- rowSums((y-est)^2)/(K-1)
  dl_t <- pmax(0, empirical-s_e^2)
  # With equal v, DL and REML give the same nonnegative variance component.
  h0 <- z*sqrt((s_e^2+dl_t)/K)
  h1 <- qt(1-alpha/2,K-1)*sqrt(pmax(s_e^2+dl_t,empirical)/K)
  fit <- reml_diag(y,s_e^2,s_e^2+s_a^2)
  v1 <- s_e^2+fit$tau2
  v2 <- v1+s_a^2
  w <- cbind(matrix(1/v1,nrow(y),n),matrix(1/v2,nrow(y),n))
  sumw <- rowSums(w)
  ed <- rowSums(w*y)/sumw
  q <- rowSums(w*(y-ed)^2)/(K-1)
  h2 <- qt(1-alpha/2,K-1)*sqrt(pmax(1,q)/sumw)
  var_marginal <- (s_e^2+sigma_bio^2)/K+s_a^2*n/K^2
  var_oracle <- var_marginal+s_a^2*rho*n*(n-1)/K^2
  list(DL_z=list(est,h0),REML_mHKSJ=list(est,h1),
       REML_mHKSJ_diagonal=list(ed,h2),
       equal_known_diagonal=list(est,rep(z*sqrt(var_marginal),nrow(y))),
       equal_known_covariance=list(est,rep(z*sqrt(var_oracle),nrow(y))))
}
rows <- list()
verify <- list()
for (K in c(6L,12L)) {
  n <- K/2
  bio <- matrix(rnorm(reps*K),reps,K)
  sam <- matrix(rnorm(reps*K),reps,K)
  sid <- matrix(rnorm(reps*n),reps,n)
  ssh <- rnorm(reps)
  g <- matrix(rep(c(rep(0,n),rep(1,n)),each=reps),reps,K)
  for (tau in c(0,0.05,0.15,0.40)) for (rho in c(0,0.5,1)) {
    err <- cbind(matrix(0,reps,n),s_a*(sqrt(1-rho)*sid+sqrt(rho)*ssh))
    for (b in c(0,0.12)) {
      y <- tau*bio+s_e*sam+err+b*g
      fits <- analyse(y,tau,rho)
      for (mu in c(0,0.15)) for (meth in names(fits)) {
        ee <- fits[[meth]][[1]]+mu
        hh <- fits[[meth]][[2]]
        ok <- is.finite(ee) & is.finite(hh) & hh>=0
        stopifnot(sum(ok)==reps)
        rejects <- sum(abs(ee[ok])>hh[ok])
        covered <- sum(abs(ee[ok]-mu)<=hh[ok])
        mc <- interval(rejects,sum(ok))
        mc_cov <- interval(covered,sum(ok))
        rows[[length(rows)+1L]] <- data.frame(K=K,m=n,tau_bio=tau,rho=rho,fixed_offset=b,mu=mu,
            method=meth,replicates=reps,valid=sum(ok),failed=sum(!ok),rejects=rejects,
            rejection=rejects/sum(ok),lower95=mc[1],upper95=mc[2],covered=covered,
            coverage=covered/sum(ok),coverage_lower95=mc_cov[1],coverage_upper95=mc_cov[2],
            bias=mean(ee[ok]-mu),mean_width=mean(2*hh[ok]))
      }
      if (b==0) {
        a <- (s_e^2+tau^2)/K+s_a^2*n/K^2
        v <- a+s_a^2*rho*n*(n-1)/K^2
        theory <- c(equal_known_diagonal=2*pnorm(-z*sqrt(a/v)),equal_known_covariance=alpha)
        for (key in names(theory)) {
          e <- fits[[key]][[1]]
          h <- fits[[key]][[2]]
          obs <- mean(abs(e)>h)
          se <- sqrt(theory[key]*(1-theory[key])/reps)
          verify[[length(verify)+1L]] <- data.frame(K=K,tau_bio=tau,rho=rho,method=key,
                  exact=unname(theory[key]),simulation=obs,mc_standard_errors=unname((obs-theory[key])/se))
        }
      }
    }
  }
}
stats <- do.call(rbind,rows)
checks <- do.call(rbind,verify)
stopifnot(all(abs(checks$mc_standard_errors)<4))
write.table(stats,file.path(out,"Shared_offset_simulation.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(checks,file.path(out,"Shared_offset_analytic_check.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
settings <- data.frame(setting=c("seed","replicates","sampling_sd","offset_sd","biological_sd_grid","affected_fraction",
    "correlation_grid","fixed_offset_grid","true_mean_grid","test_alpha","random_generator","R"),
    value=c(seed,reps,s_e,s_a,"0,0.05,0.15,0.40","1/2","0,0.5,1","0,0.12","0,0.15",
    alpha,paste(RNGkind(),collapse="/"),R.version.string))
write.table(settings,file.path(out,"Shared_offset_design.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
print(subset(stats,K==12 & tau_bio==0 & fixed_offset==0 & mu==0 & rho %in% c(0,1),
      c(rho,method,rejects,rejection,lower95,upper95)))
cat(nrow(stats),"design-method rows,",sum(stats$failed),"failed fits; all analytic checks within four MC standard errors.\n")

