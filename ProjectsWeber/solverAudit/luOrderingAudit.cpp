#include "Vulnerability.h"
#include <chrono>
#include <fstream>
#include <limits>
#include <random>
using AuditMatrix=Eigen::SparseMatrix<double,Eigen::ColMajor>;
using Clock=std::chrono::steady_clock;
double seconds(Clock::time_point t){return std::chrono::duration<double>(Clock::now()-t).count();}
double median(vector<double> values){std::sort(values.begin(),values.end());return values[values.size()/2];}

template<class Ordering>
void measure(const AuditMatrix& a,int sample,const string& name,double pivot,bool symmetric,int repetitions,std::ofstream& out,const string& scaling="none") {
  Eigen::SparseLU<AuditMatrix,Ordering> lu;
  lu.setPivotThreshold(pivot);lu.isSymmetric(symmetric);
  auto start=Clock::now();AuditMatrix scaled=a;
  VectorXd rowScale=VectorXd::Ones(a.rows()),columnScale=VectorXd::Ones(a.cols());
  if(scaling!="none") {
    VectorXd maximum=VectorXd::Zero(a.rows());
    for(int col=0;col<a.outerSize();++col) for(AuditMatrix::InnerIterator it(a,col);it;++it)
      maximum(it.row())=std::max(maximum(it.row()),std::abs(it.value()));
    for(int i=0;i<maximum.size();++i) if(maximum(i)>0.) rowScale(i)=1./maximum(i);
    for(int col=0;col<scaled.outerSize();++col) for(AuditMatrix::InnerIterator it(scaled,col);it;++it) it.valueRef()*=rowScale(it.row());
    if(scaling=="rowcol") for(int col=0;col<scaled.outerSize();++col) {
      double largest=0.;for(AuditMatrix::InnerIterator it(scaled,col);it;++it) largest=std::max(largest,std::abs(it.value()));
      if(largest>0.) columnScale(col)=1./largest;
      for(AuditMatrix::InnerIterator it(scaled,col);it;++it) it.valueRef()*=columnScale(col);
    }
  }
  double scalingTime=seconds(start);
  start=Clock::now();lu.analyzePattern(scaled);double analysis=seconds(start);
  VectorXd known(a.cols());
  std::mt19937 generator(314159);std::uniform_real_distribution<double> random(-1.,1.);
  for(int i=0;i<known.size();++i) known(i)=random(generator);
  VectorXd rhs=a*known,x;
  vector<double> factor,solve;
  bool ok=true;
  for(int i=0;i<repetitions+1;++i) {
    start=Clock::now();lu.factorize(scaled);double ft=seconds(start);
    if(lu.info()!=Eigen::Success){ok=false;break;}
    start=Clock::now();x=columnScale.array()*lu.solve((rowScale.array()*rhs.array()).matrix()).array();double st=seconds(start);
    if(lu.info()!=Eigen::Success || !x.allFinite()){ok=false;break;}
    if(i>0){factor.push_back(ft);solve.push_back(st);}
  }
  double error=std::numeric_limits<double>::quiet_NaN(),backward=error;
  if(ok) {
    error=(x-known).norm()/known.norm();
    VectorXd residual=(a*x-rhs).cwiseAbs(),scale=rhs.cwiseAbs();
    for(int col=0;col<a.outerSize();++col)
      for(AuditMatrix::InnerIterator it(a,col);it;++it) scale(it.row())+=std::abs(it.value())*std::abs(x(it.col()));
    backward=0.;for(int i=0;i<scale.size();++i) backward=std::max(backward,residual(i)/std::max(scale(i),1e-300));
  }
  out<<sample<<','<<name<<','<<pivot<<','<<symmetric<<','<<a.rows()<<','<<a.nonZeros()<<','<<analysis<<','
     <<(ok?median(factor):0.)<<','<<(ok?median(solve):0.)<<','<<(ok?lu.nnzL()+lu.nnzU():0)<<','<<error<<','<<backward<<','<<ok<<','<<scalingTime<<'\n';out.flush();
}
void audit(AuditMatrix a,int sample,int repetitions,std::ofstream& out) {
 a.makeCompressed();
 measure<Eigen::COLAMDOrdering<int>>(a,sample,"COLAMD",1.,false,repetitions,out);
 measure<Eigen::COLAMDOrdering<int>>(a,sample,"COLAMD",.1,false,repetitions,out);
 measure<Eigen::COLAMDOrdering<int>>(a,sample,"COLAMD",.01,false,repetitions,out);
 measure<Eigen::AMDOrdering<int>>(a,sample,"AMD",1.,false,repetitions,out);
 measure<Eigen::NaturalOrdering<int>>(a,sample,"Natural",1.,false,repetitions,out);
 measure<Eigen::COLAMDOrdering<int>>(a,sample,"COLAMD-row",1.,false,repetitions,out,"row");
 measure<Eigen::COLAMDOrdering<int>>(a,sample,"COLAMD-rowcol",1.,false,repetitions,out,"rowcol");
 AuditMatrix pattern=a;for(int i=0;i<pattern.nonZeros();++i)pattern.valuePtr()[i]=1.;
 AuditMatrix transpose=pattern.transpose();
 if((pattern-transpose).norm()==0.) {
  measure<Eigen::COLAMDOrdering<int>>(a,sample,"COLAMD",1.,true,repetitions,out);
  measure<Eigen::AMDOrdering<int>>(a,sample,"AMD",1.,true,repetitions,out);
 }
}
int main(int argc,char** argv) {
 if(argc!=4){std::cerr<<"usage: luOrderingAudit input.inp repetitions output.csv\n";return 2;}
 try {
  Vulnerability s(argv[1]);s.printLevel=0;
  std::ofstream out(argv[3]);out<<std::setprecision(14);
  out<<"sample,ordering,pivot,symmetric,size,matrix_nnz,analysis_s,factor_s,solve_s,factor_nnz,solution_relative_error,componentwise_backward_error,ok,scaling_s\n";
  if(!s.solveSystem()) throw std::runtime_error("Baseline hydraulic failure");
  audit(s.jacobianMatrix,-1,std::stoi(argv[2]),out);
  auto original=s.captureState();
  for(int j=0;j<std::min(8,s.numberSegment);++j) {
    s.openEverything();s.restoreState(original);
    int segment=j*(s.numberSegment-1)/std::max(1,std::min(8,s.numberSegment)-1);
    s.closeSegment(segment);s.isPressureDemand=true;
    if(!s.solveSystem()) throw std::runtime_error("Shutdown hydraulic failure");
    audit(s.jacobianMatrix,segment,std::stoi(argv[2]),out);
  }
  s.openEverything();s.restoreState(original);
 }catch(const std::exception& e){std::cerr<<e.what()<<std::endl;return 1;}
}
