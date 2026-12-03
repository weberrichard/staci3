#include "Vulnerability.h"
#include <chrono>
#include <ctime>
#include <fstream>
#include <limits>
#include <stdexcept>
using Clock=std::chrono::steady_clock;
double elapsed(Clock::time_point t){return std::chrono::duration<double>(Clock::now()-t).count();}
void require(bool ok,const char* message){if(!ok) throw std::runtime_error(message);}
#ifndef AUDIT_BASELINE
struct TestSolver:Vulnerability {
 using Vulnerability::Vulnerability;
 void duration(double seconds){startTime=0.;endTime=seconds;hydraulicTimeStep=60.;}
 void poison(){x(0)=std::numeric_limits<double>::quiet_NaN();}
 void checkJacobian() {
  const VectorXd original=x;
  buildJacobian();const SparseMatrix<double,ColMajor> analytical=jacobianMatrix;
  require(jacobianMatrix.isCompressed(),"Compressed Jacobian storage");
  buildJacobian();require((jacobianMatrix-analytical).norm()==0.,"Repeated topology-preserving rebuild");
  for(int col=0;col<x.size();++col) {
   double step=1e-6*(1.+std::abs(original(col)));
   x=original;x(col)+=step;buildJacobian();const VectorXd plus=f;
   x=original;x(col)-=step;buildJacobian();const VectorXd minus=f;
   VectorXd difference=(plus-minus)/(2.*step)-VectorXd(analytical.col(col));
   require(difference.norm()<1e-5*(1.+analytical.col(col).norm()),"Cached Jacobian agrees with finite differences");
  }
  x=original;buildJacobian();
 }
};
void tests(const string& path) {
 std::ofstream file(path);
 file<<"[JUNCTIONS]\nA 0 0\nB 0 0\nC 0 0\nD 0 1\n[RESERVOIRS]\nR 50\n[PIPES]\nP R A 100 200 100 0 OPEN\nQ C D 100 200 100 0 OPEN\n[VALVES]\nV1 A B 200 ISO 0 0\nV2 B C 200 ISO 0 0\n[OPTIONS]\nUNITS LPS\nHEADLOSS H-W\n[TIMES]\nDURATION 0:02\nHYDRAULIC TIMESTEP 0:01\n[END]\n";file.close();
 {
  TestSolver s(path);require(s.solveSystem(),"Toy hydraulic convergence");
  s.checkJacobian();
  require(s.calculateSensitivity("demand"),"Sensitivity after a converged Jacobian rebuild");
  int demandNode=s.nodeIDtoIndex("D");double expected=0.;
  for(int edge:s.pipeIndex) expected-=1.85185*static_cast<Pipe*>(s.edges[edge])->pipeConst*std::pow(s.nodes[demandNode]->demand,.85185);
  require(std::abs(s.pressureSensitivity(demandNode,demandNode)-expected)<1e-8*(1.+std::abs(expected)),"Line-network demand sensitivity matches its analytical derivative");
  auto state=s.captureState();
  require(s.calculateVulnerability(),"Toy vulnerability convergence");double gamma=s.globalGamma;
  require(gamma>0. && gamma<=1.,"Toy gamma bounds");
  require(s.nodes[0]->head==state.nodes[0].head && s.isPressureDemand==state.pressureDemand,"State restoration");
  require(s.calculateVulnerability() && std::abs(s.globalGamma-gamma)<1e-12,"Repeatability");
  s.calculateBackupVulnerability();
  for(double b:s.backupGamma) require(std::isfinite(b) && b>=0. && b<=1.,"Backup vulnerability handles zero remaining demand");
  s.edges[0]->status=-1;s.closeSegment(s.nodes[1]->segment);s.openEverything();
  require(s.edges[0]->status==-1,"Manual closure preserved");s.restoreState(state);
  s.closeSegment(s.nodes[1]->segment);require(s.solveSystem(),"Closed graph solve");
  for(auto e:s.edges) if(e->status<0) require(std::isfinite(e->volumeFlowRate),"Finite closed flow");
  s.openEverything();s.restoreState(state);
  s.duration(120.);require(s.calculateVulnerabilitySeries(),"EPS vulnerability convergence");
  require(s.relativeDemandLoss.size()==size_t(s.numberSegment) && s.relativeDemandLoss.back()>0.,"EPS covers first 30 segments");
  s.restoreState(state);s.poison();require(!s.solveSystem(),"Nonfinite state rejected");
  require(!s.calculateVulnerability() && !std::isfinite(s.globalGamma),"Failed vulnerability is explicitly invalid");
 }
 {
  TestSolver s(path);int e=s.numberEdges,n=s.numberNodes;
  s.deleteISOValves(vector<string>{"V2","V1","V1"});
  require(s.numberEdges==e-2 && s.numberNodes==n-2,"Bulk chain deletion and duplicate indices");
  require(s.solveSystem(),"Convergence after deletion");
  bool rejected=false;try{s.deleteISOValves(vector<int>{-1});}catch(const std::invalid_argument&){rejected=true;}
  require(rejected && s.numberEdges==e-2,"Invalid deletion is atomic");
 }
 {
  TestSolver s(path);auto initial=s.captureState();
  int pipe=s.edgeIDtoIndex("P");
  s.addToPipeCVIndex(pipe,-1);require(!s.pipeCVIndex.empty() && s.pipeCVIndex.back()==pipe,"Reverse restriction uses a valid edge index");
  s.deleteFromPipeCVIndex(pipe);s.restoreState(initial);
  s.nodes[s.edges[s.edgeIDtoIndex("V1")]->endNodeIndex]->demand=1.;
  bool rejected=false;try{s.deleteISOValves(vector<string>{"V1"});}catch(const std::invalid_argument&){rejected=true;}
  require(rejected && s.numberEdges==int(initial.status.size()),"Demanded-node deletion is atomic");
 }
 {
  string patternPath=path+".pattern.inp";std::ofstream f(patternPath);
  f<<"[JUNCTIONS]\nA 0 0\nB 0 0\nC 0 1 PC\nE 0 1\n[RESERVOIRS]\nR 50\n[PIPES]\nP R A 100 200 100 0 OPEN\nQ B C 100 200 100 0 OPEN\nS A E 100 200 100 0 OPEN\n[VALVES]\nV A B 200 ISO 0 0\n[PATTERNS]\nPC 1 3\n[OPTIONS]\nUNITS LPS\nHEADLOSS H-W\n[TIMES]\nDURATION 0:02\nHYDRAULIC TIMESTEP 0:01\nPATTERN TIMESTEP 0:01\n[END]\n";f.close();
  TestSolver s(patternPath);s.duration(90.);
  require(s.calculateVulnerabilitySeries(),"Pattern EPS convergence");
  require(std::abs(s.globalGamma-.875)<1e-8,"Demand-volume integration with a shortened final step");
 }
 {
  string controlPath=path+".fcv.inp";std::ofstream f(controlPath);
  f<<"[JUNCTIONS]\nA 0 0\nB 0 0\nC 0 2\n[RESERVOIRS]\nR 50\n[PIPES]\nP R A 100 200 100 0 OPEN\nQ B C 1 200 100 0 OPEN\n[VALVES]\nV A B 200 FCV 1 0\n[OPTIONS]\nUNITS LPS\nHEADLOSS H-W\n[END]\n";f.close();
  TestSolver s(controlPath);s.isPressureDemand=true;
  require(s.solveSystem(),"Active FCV hydraulic convergence");
  int valve=s.edgeIDtoIndex("V");
  require(s.edges[valve]->status==2 && std::abs(s.edges[valve]->volumeFlowRate-.001)<1e-6,"FCV penalty model enforces the flow setting");
 }
 {
  Pipe pipe("DW","A","B",1000.,100.,.2,.0001,0.,false,1,1.);
  VectorXd x(3),d(3);x<<0.,0.,0.;require(std::isfinite(pipe.function(x,d)) && d(2)>0.,"DW zero-flow limit");
  for(double q:{1e-5,0.001,0.01}) {
   x(2)=q;double pos=pipe.function(x,d),slope=d(2);x(2)=-q;double neg=pipe.function(x,d);
   require(std::abs(pos+neg)<1e-10 && slope>0.,"DW flow-direction symmetry");
   x(2)=q+q*1e-5;double hi=pipe.function(x,d);x(2)=q-q*1e-5;double lo=pipe.function(x,d);
   require(std::abs((hi-lo)/(2*q*1e-5)-slope)<1e-4*std::max(1.,slope),"DW Jacobian derivative");
  }
 }
 std::cout<<"ALL REGRESSION TESTS PASSED\n";
}
#endif
int main(int argc,char** argv) {
 try {
#ifndef AUDIT_BASELINE
  if(argc==3 && string(argv[1])=="--test") {tests(argv[2]);return 0;}
#endif
  if(argc!=4) {std::cerr<<"usage: solverAudit input.inp repetitions output.csv\n";return 2;}
  std::ofstream out(argv[3]);out<<std::setprecision(12);
  out<<"repeat,nodes,edges,segments,load_s,hydraulic_s,approx_s,vulnerability_s,hydraulic_ok,vulnerability_ok,gamma,load_cpu_s,hydraulic_cpu_s,approx_cpu_s,vulnerability_cpu_s";
#ifndef AUDIT_BASELINE
  out<<",index_s,symbolic_s,segment_build_s,assembly_s,factorization_s,backsolve_s,status_s,shutdown_s,hydraulic_total_s,solves,newton_steps,failed_solves,state_copy_s,hyd_assembly_s,hyd_factor_s,hyd_backsolve_s,hyd_status_s,hyd_state_s,hyd_steps,vul_assembly_s,vul_factor_s,vul_backsolve_s,vul_status_s,vul_shutdown_s,vul_state_s,vul_hydraulic_s,vul_solves,vul_steps";
#endif
  out<<"\n";
  for(int r=0;r<std::stoi(argv[2]);++r) {
   auto cpu=std::clock();auto t=Clock::now();Vulnerability s(argv[1]);double load=elapsed(t),lc=double(std::clock()-cpu)/CLOCKS_PER_SEC;s.printLevel=0;s.presRef=20.;
   cpu=std::clock();t=Clock::now();bool hyd=s.solveSystem();double ht=elapsed(t),hc=double(std::clock()-cpu)/CLOCKS_PER_SEC;
#ifndef AUDIT_BASELINE
   auto h=s.timings;
#endif
   cpu=std::clock();t=Clock::now();s.calculateVulnerabilityApprox();double at=elapsed(t),ac=double(std::clock()-cpu)/CLOCKS_PER_SEC;
#ifndef AUDIT_BASELINE
   auto before=s.timings;
#endif
   cpu=std::clock();t=Clock::now();bool vul=s.calculateVulnerability();double vt=elapsed(t),vc=double(std::clock()-cpu)/CLOCKS_PER_SEC;
   out<<r<<','<<s.numberNodes<<','<<s.numberEdges<<','<<s.numberSegment<<','<<load<<','<<ht<<','<<at<<','<<vt<<','<<hyd<<','<<vul<<','<<s.globalGamma<<','<<lc<<','<<hc<<','<<ac<<','<<vc;
#ifndef AUDIT_BASELINE
   auto d=s.timings;out<<','<<d.indexing<<','<<d.symbolic<<','<<d.segments<<','<<d.assembly<<','<<d.factorization<<','<<d.backsolve<<','<<d.status<<','<<d.shutdown<<','<<d.hydraulics<<','<<d.solves<<','<<d.iterations<<','<<d.failures<<','<<d.stateCopy;
   out<<','<<h.assembly<<','<<h.factorization<<','<<h.backsolve<<','<<h.status<<','<<h.stateCopy<<','<<h.iterations
      <<','<<d.assembly-before.assembly<<','<<d.factorization-before.factorization<<','<<d.backsolve-before.backsolve
      <<','<<d.status-before.status<<','<<d.shutdown-before.shutdown<<','<<d.stateCopy-before.stateCopy
      <<','<<d.hydraulics-before.hydraulics<<','<<d.solves-before.solves<<','<<d.iterations-before.iterations;
#endif
   out<<"\n";out.flush();
   std::cout<<"Repeat "<<r<<" hyd="<<hyd<<" vul="<<vul<<" load="<<load<<" hyd_s="<<ht<<" vul_s="<<vt<<" gamma="<<s.globalGamma<<std::endl;
  }
 }catch(const std::exception& e){std::cerr<<e.what()<<std::endl;return 1;}
}
