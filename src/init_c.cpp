#include <Rcpp.h>
#include <R_ext/Rdynload.h>

extern "C" {
  void getinclCstacked(int*, double*, double*, int*, int*, int*, int*, int*, int*);
}

// Rcpp calls any [[Rcpp::init]] function from its generated R_init_RDS2,
// AFTER its own R_registerRoutines call. So we can add the .C table here.
// [[Rcpp::init]]
void register_legacy_c(DllInfo *dll) {
  static const R_CMethodDef CEntries[] = {
    {"getinclCstacked", (DL_FUNC) &getinclCstacked, 9},
    {NULL, NULL, 0}
  };
  R_registerRoutines(dll, CEntries, NULL, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
