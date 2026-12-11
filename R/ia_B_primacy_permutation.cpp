// ia_B_primacy_permutation.cpp -- native kernel for the first-purchase-date placebo of
// checked there to equal the original kernel and full fixest estimation).
#include <Rcpp.h>
#include <cmath>
#include <vector>
using namespace Rcpp;

// Exact stock-quarter FWL coefficient. Date permutations determine the sample;
// held-row winsorization and quarterly regressor scaling are recomputed each draw.
// [[Rcpp::export]]
NumericVector primacy_permutation(IntegerVector pair, IntegerVector cell,
 IntegerVector quarter, NumericVector alpha, LogicalVector held,
 IntegerVector sorted_held, IntegerVector entry, NumericVector first_return,
 IntegerVector cell_quarter, int qmin, int nq) {
 const R_xlen_t n=alpha.size(); const int nc=cell_quarter.size();
 long long nh=0;
 auto eligible=[&](R_xlen_t i) {
   const int p=pair[i]-1;
   return R_finite(first_return[p]) && quarter[i]>=entry[p]+4;
 };
 // Count in row order: scanning alpha-sorted indices here would cause tens of
 // millions of random accesses per draw. Tail quantiles alone need that order.
 for (R_xlen_t i=0;i<n;++i) if(held[i] && eligible(i)) ++nh;
 if(nh<2) return NumericVector::create(_["b"]=NA_REAL,_["n"]=0);
 auto tail_quantile=[&](bool reverse) {
   double pos=.005*(nh-1); long long k=(long long)std::floor(pos), seen=0;
   double a=0,b=0; const R_xlen_t sz=sorted_held.size();
   for(R_xlen_t j=0;j<sz;++j){
     R_xlen_t i=sorted_held[reverse ? sz-1-j:j]-1;
     if(!eligible(i)) continue;
     if(seen==k) a=alpha[i];
     if(seen==k+1){ b=alpha[i]; return a+(pos-k)*(b-a); }
     ++seen;
   }
   return a;
 };
 const double lo=tail_quantile(false), hi=tail_quantile(true);
 std::vector<double> cn(nc),cx(nc),cxx(nc),cy(nc),cxy(nc);
 double sy=0,syy=0; long long nt=0;
 for(R_xlen_t i=0;i<n;++i){
   if(!eligible(i)) continue;
   const int p=pair[i]-1,c=cell[i]-1; const double x=first_return[p];
   const double y=std::min(hi,std::max(lo,alpha[i]));
   cn[c]+=1;cx[c]+=x;cxx[c]+=x*x;cy[c]+=y;cxy[c]+=x*y;++nt;
   if(held[i]){sy+=y;syy+=y*y;}
 }
 const double sd_y=std::sqrt((syy-sy*sy/nh)/(nh-1));
 std::vector<double> qn(nq),qx(nq),qxx(nq),xx(nq),xy(nq);
 for(int c=0;c<nc;++c){
   if(cn[c]==0) continue;
   int q=cell_quarter[c]-qmin;
   qn[q]+=cn[c];qx[q]+=cx[c];qxx[q]+=cxx[c];
   xx[q]+=cxx[c]-cx[c]*cx[c]/cn[c];
   xy[q]+=cxy[c]-cx[c]*cy[c]/cn[c];
 }
 double denom=0,numer=0; long long used=0;
 for(int q=0;q<nq;++q){
   if(qn[q]<2) continue;
   double v=(qxx[q]-qx[q]*qx[q]/qn[q])/(qn[q]-1);
   if(v<=0) continue;
   denom+=xx[q]/v;numer+=xy[q]/std::sqrt(v);used+=(long long)qn[q];
 }
 return NumericVector::create(_["b"]=numer/denom/sd_y,_["n"]=(double)used,
   _["lo"]=lo,_["hi"]=hi,_["alpha_sd"]=sd_y,_["held"]=(double)nh);
}

RcppExport SEXP cpp_primacy(SEXP pair,SEXP cell,SEXP quarter,SEXP alpha,
 SEXP held,SEXP sorted_held,SEXP entry,SEXP first_return,SEXP cell_quarter,
 SEXP qmin,SEXP nq){
 BEGIN_RCPP
 return wrap(primacy_permutation(as<IntegerVector>(pair),as<IntegerVector>(cell),
  as<IntegerVector>(quarter),as<NumericVector>(alpha),as<LogicalVector>(held),
  as<IntegerVector>(sorted_held),as<IntegerVector>(entry),as<NumericVector>(first_return),
  as<IntegerVector>(cell_quarter),as<int>(qmin),as<int>(nq)));
 END_RCPP
}
