# Called by scripts/12_upgrade_95plus_data.R; never overwrites frozen DE matrices.
dm <- as.data.frame(dm285); rownames(dm) <- dm$sample
dm$sex <- factor(dm$sex); dm$center <- factor(dm$center)
dm$pnp <- factor(dm$pnp, levels = c("CTRL", "PNP")); dm$age <- as.numeric(dm$age)
U <- intersect(res250$gene, res_sc$gene)
r250 <- res250$stat[match(U, res250$gene)]
primary <- res_sc$stat[match(U, res_sc$gene)]
audit_rows <- list()
for (form in list(~ sex + center + pnp, ~ sex + center + age + pnp)) {
  X <- model.matrix(form, dm); stopifnot(qr(X)$rank == ncol(X), !anyNA(X))
  fit <- DESeq(DESeqDataSetFromMatrix(round(pb_sc[U, dm$sample]), dm, form), quiet = TRUE)
  rr <- as.data.frame(results(fit, contrast = c("pnp", "PNP", "CTRL")))
  label <- if ("age" %in% all.vars(form)) "sex_center_age" else "sex_center"
  fwrite(data.table(gene = U, rr[U, ]), file.path(up_dir, paste0("GSE285983_", label, "_sensitivity.csv")))
  audit_rows[[label]] <- data.table(analysis = label, n = nrow(dm), formula = paste(deparse(form), collapse=""),
    design_rank = qr(X)$rank, design_columns = ncol(X), rho_vs_primary = cor(primary, rr[U,"stat"], method="spearman", use="complete.obs"),
    rho_vs_GSE250152 = cor(r250, rr[U,"stat"], method="spearman", use="complete.obs"), B = 0L)
}
# Same sex-stratified donor-label null as script 06, upgraded to 10k.
# This is a sensitivity to the primary ~sex+pnp model; center remains a
# separate sensitivity, not an unacknowledged exchangeability assumption.
run_donor_perm <- function(d, B=10000L, exact=FALSE) {
  lc <- cpm(calcNormFactors(DGEList(pb_sc[U, d$sample])), log=TRUE, prior.count=2)
  X <- model.matrix(~sex, d); Q <- qr.Q(qr(X)); E <- lc-tcrossprod(lc%*%Q,Q)
  ss <- rowSums(E^2); df <- ncol(E)-ncol(X)-1
  fast_t <- function(y) {
    yr <- y-as.numeric(Q%*%crossprod(Q,y)); sy <- sum(yr^2)
    if (sy<1e-10) return(rep(0,nrow(E)))
    b <- as.numeric(E%*%yr)/sy
    b/sqrt(pmax(ss-b^2*sy,1e-12)/df/sy)
  }
  orfun <- function(a,b) {k<-length(intersect(a,b)); ((k+.5)*(length(U)-length(a)-length(b)+k+.5))/((length(a)-k+.5)*(length(b)-k+.5))}
  up <- head(order(r250,decreasing=TRUE),250); dn <- head(order(r250),250)
  metrics <- function(t) c(rho=cor(r250,t,method="spearman"),OR_up=orfun(up,head(order(t,decreasing=TRUE),250)),OR_dn=orfun(dn,head(order(t),250)))
  y <- as.integer(d$pnp=="PNP"); obs <- metrics(fast_t(y)); set.seed(20261129)
  if (exact) {
    # All 3 females are controls; exchange the sole male control among 12 males.
    male <- which(d$sex=="male"); stopifnot(length(male)==12, sum(y[male]==0)==1, all(y[-male]==0))
    ys <- lapply(male,function(k) {v<-y; v[male]<-1L; v[k]<-0L; v})
    B <- length(ys)
  }
  null <- matrix(NA_real_,B,3)
  for (b in seq_len(B)) {
    yp <- y
    if (exact) yp <- ys[[b]] else for (sx in unique(d$sex)) {ix<-which(d$sex==sx); yp[ix]<-sample(y[ix])}
    null[b,] <- metrics(fast_t(yp))
    if (b%%1000==0) cat("Donor permutations",b,"/",B,"\n")
  }
  hits <- c(sum(abs(null[,1])>=abs(obs[1])-1e-12),sum(null[,2]>=obs[2]-1e-12),sum(null[,3]>=obs[3]-1e-12))
  p <- if (exact) hits/B else (hits+1)/(B+1)
  fwrite(data.table(iteration=seq_len(B),rho=null[,1],OR_up=null[,2],OR_dn=null[,3]),file.path(up_dir,if(exact) "Essen_exact12_null.csv" else "Schwann_sex_stratified_10000_null.csv"))
  data.table(analysis=if(exact) "Essen_exact_sex_stratified" else "all37_sex_stratified_10000",n=nrow(d),
    formula="logCPM residualized ~ sex; donor labels permuted within sex",metric=names(obs), observed=unname(obs),
    p_perm=p, q_BH=p.adjust(p,"BH"), B=B,seed=20261129L, exact_lower_bound=if(exact) 1/B else NA_real_)
}
audit_rows$perm <- run_donor_perm(dm)
audit_rows$essen <- run_donor_perm(droplevels(dm[dm$center=="Essen",]),exact=TRUE)
fwrite(rbindlist(audit_rows,fill=TRUE),file.path(up_dir,"GSE285983_center_age_and_10k_perm_audit.csv"))
