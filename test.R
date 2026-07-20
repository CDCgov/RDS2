## Verifies the ported C and the new Rcpp code work together in one package.
## Run from this directory AFTER:
##   Rscript -e 'Rcpp::compileAttributes("RDS2")'
##   R CMD INSTALL RDS2 --library=/tmp/rdslib
lib <- Sys.getenv("RDS2_LIB", "/tmp/rdslib")
.libPaths(c(lib, .libPaths()))
library(RDS2)

cat("=== 1. New Rcpp code: rev_mle (C++) vs the R prototype ===\n")
t3 <- matrix(c(2,1,3, 1,4,2, 400,30,600), 3, 3, byrow = TRUE)
fp <- function(t, tol = 1e-13, iter = 1e5){        # R reference implementation
  tr <- rowSums(t); cc <- t + base::t(t)
  F <- cc/2 + 1e-12*(cc > 0)
  for(i in 1:iter){
    f <- rowSums(F)
    den <- outer(ifelse(f>0, tr/f, 0), ifelse(f>0, tr/f, 0), "+")
    Fn <- ifelse(cc > 0, cc/den, 0)
    if(max(abs(Fn - F)) < tol){F <- Fn; break}
    F <- Fn
  }
  F
}
th <- function(F) sweep(F, 1, rowSums(F), "/")
d <- max(abs(th(rev_mle(t3)) - th(fp(t3))))
cat("   max|theta_cpp - theta_R| =", signif(d, 3),
    if(d < 1e-12) " OK\n" else " MISMATCH\n")

cat("=== 2. Ported C (getinclCstacked.c, unmodified) called from C++ ===\n")
r <- gile_incl(nbyclass = c(5L,3L,2L), size = c(2,5,9), props2 = c(.5,.3,.2),
               offby = 0L, N = 10L, K = 3L, n = 10L, samplesize = 10L,
               Nk = c(2L,5L,9L))
cat("   nbyclass:", paste(r$nbyclass, collapse = " "),
    "  Nk:", paste(r$Nk, collapse = " "), "\n")

cat("=== 3. Registration: what the DLL actually exposes ===\n")
i <- getDLLRegisteredRoutines("RDS2")
cat("   .Call:", paste(names(i$.Call), collapse = ", "), "\n")
cat("   .C   :", if(length(i$.C)) paste(names(i$.C), collapse = ", ") else "(none)", "\n")

cat("=== 4. Legacy .C() -- works ONLY via the [[Rcpp::init]] hook in init_c.cpp ===\n")
o <- tryCatch({
  z <- .C("getinclCstacked", nbyclass = c(5L,3L,2L), size = c(2,5,9),
          props2 = c(.5,.3,.2), offby = 0L, N = 10L, K = 3L, n = 10L,
          samplesize = 10L, Nk = c(2L,5L,9L), PACKAGE = "RDS2")
  paste("worked; Nk =", paste(z$Nk, collapse = " "))
}, error = function(e) paste("ERROR:", conditionMessage(e)))
cat("  ", o, "\n")
cat("   (delete src/init_c.cpp and this fails with 'not available for .C()')\n")
