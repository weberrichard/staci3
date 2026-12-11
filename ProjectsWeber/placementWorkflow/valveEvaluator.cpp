#include "Vulnerability.h"
#include <filesystem>
#include <set>
#include <map>
#include <chrono>
namespace fs=std::filesystem;
using Clock=std::chrono::steady_clock;

std::string jsonQuote(const std::string& value) {
  std::ostringstream s;s<<'"';
  for(unsigned char c:value) {
    if(c=='"' || c=='\\')s<<'\\'<<c;
    else if(c<32)s<<"\\u"<<std::hex<<std::setw(4)<<std::setfill('0')<<int(c)<<std::dec;
    else s<<c;
  }
  s<<'"';return s.str();
}
void externalOutput(const fs::path& path) {
  for(auto p=fs::weakly_canonical(path).parent_path();!p.empty();p=p.parent_path()) {
    if(fs::exists(p/".git"))throw std::invalid_argument("Outputs must be outside Git worktrees");
    if(p==p.root_path())break;
  }
}
void save(const fs::path& path,const std::string& text) {
  externalOutput(path);fs::create_directories(path.parent_path());
  auto temporary=path;temporary+=".tmp";
  {std::ofstream out(temporary);out<<text<<'\n';if(!out)throw std::runtime_error("Output write failed");}
  fs::rename(temporary,path);
}
struct Candidate {int pipe;bool start;int node;bool junction;};
class PlacementNetwork:public Vulnerability {
public:
  using Vulnerability::Vulnerability;
  std::vector<int> parent,degree;
  std::vector<std::string> logicalName;
  int root(int i){while(parent[i]!=i){parent[i]=parent[parent[i]];i=parent[i];}return i;}
  void redesign() {
    parent.resize(numberNodes);std::iota(parent.begin(),parent.end(),0);
    std::set<int> connectors(valveISOIndex.begin(),valveISOIndex.end());
    for(int i:connectors) {
      auto e=edges[i];
      if(e->status!=1 || e->setting!=0.)throw std::invalid_argument("Redesign requires existing ISO valves to be open and lossless");
      int a=root(e->startNodeIndex),b=root(e->endNodeIndex);if(a!=b)parent[b]=a;
    }
    logicalName.resize(numberNodes);degree.assign(numberNodes,0);
    for(int i=0;i<numberNodes;++i) {
      int r=root(i);if(logicalName[r].empty() || nodes[i]->name<logicalName[r])logicalName[r]=nodes[i]->name;
    }
    for(int i=0;i<numberEdges;++i)if(!connectors.count(i)) {
      ++degree[root(edges[i]->startNodeIndex)];
      if(edges[i]->numberNode==2)++degree[root(edges[i]->endNodeIndex)];
    }
    // FlowMeter has exactly the same lossless/open and penalized/closed
    // equations as ValveISO. Preserve every hydraulic node and elevation;
    // only remove the old element's ability to delimit an isolation segment.
    for(int i:connectors) {
      auto e=edges[i];
      auto c=new FlowMeter(e->name,e->startNodeName,e->endNodeName,e->density,e->referenceCrossSection,e->volumeFlowRate);
      c->startHeight=e->startHeight;c->endHeight=e->endHeight;c->status=e->status;c->status_fix=e->status_fix;
      c->startNodeIndex=e->startNodeIndex;c->endNodeIndex=e->endNodeIndex;
      delete e;edges[i]=c;
    }
    buildIndexing();initialization();buildJacobian();buildSegmentGraph();
  }
  std::string designNode(int i){return logicalName[root(i)];}
};
std::vector<Candidate> catalog(PlacementNetwork& s,const std::string& policy) {
  if(policy!="junction_ends" && policy!="all_pipe_ends")throw std::invalid_argument("Unknown candidate policy");
  std::vector<Candidate> result;
  auto pipes=s.pipeIndex;
  std::sort(pipes.begin(),pipes.end(),[&](int a,int b){return s.edges[a]->name<s.edges[b]->name;});
  for(size_t i=1;i<pipes.size();++i)if(s.edges[pipes[i-1]]->name==s.edges[pipes[i]]->name)
    throw std::invalid_argument("Pipe names must be unique for canonical candidate IDs");
  for(int i:pipes)for(bool start:{true,false}) {
    int n=start?s.edges[i]->startNodeIndex:s.edges[i]->endNodeIndex;
    bool junction=s.degree[s.root(n)]>=3;
    if(policy=="all_pipe_ends" || junction)result.push_back({i,start,n,junction});
  }
  return result;
}
std::vector<int> readSelection(const fs::path& path,int size) {
  std::ifstream in(path);if(!in)throw std::invalid_argument("Cannot read selection");
  std::vector<int> result;std::set<int> seen;std::string line;
  while(std::getline(in,line)) {
    if(line.empty())continue;
    if(line.find_first_not_of("0123456789")!=std::string::npos)throw std::invalid_argument("Selection must contain one nonnegative integer ID per line");
    size_t consumed;int id=std::stoi(line,&consumed);
    if(consumed!=line.size() || id<0 || id>=size || !seen.insert(id).second)
      throw std::invalid_argument("Invalid or duplicated candidate ID");
    result.push_back(id);
  }
  std::sort(result.begin(),result.end());return result;
}
double spread(const std::vector<double>& x) {
  if(x.size()<2)return 0.;
  double mean=std::accumulate(x.begin(),x.end(),0.)/x.size(),v=0.;
  for(double value:x)v+=(value-mean)*(value-mean);
  return std::sqrt(v/(x.size()-1)); // Same sample-standard-deviation convention as the legacy code.
}
int main(int argc,char** argv) {
  fs::path output;
  try {
    std::map<std::string,std::string> args;
    const std::set<std::string> allowed={"--action","--input","--output","--policy","--selection","--fidelity","--desired-pressure","--min-pressure","--pd-exponent"};
    for(int i=1;i<argc;i+=2) {
      if(i+1>=argc || !allowed.count(argv[i]) || !args.emplace(argv[i],argv[i+1]).second)
        throw std::invalid_argument("Unknown, duplicate or unpaired argument");
    }
    for(auto name:{"--action","--input","--output"})if(!args.count(name))throw std::invalid_argument("Missing required argument");
    output=fs::absolute(args.at("--output"));externalOutput(output);
    const std::string action=args.at("--action"),policy=args.count("--policy")?args.at("--policy"):"junction_ends";
    if(action!="describe" && action!="graph" && action!="demands" && action!="evaluate" && action!="original")throw std::invalid_argument("Unknown action");
    auto start=Clock::now();PlacementNetwork s(args.at("--input"));s.printLevel=0;
    const size_t originalCount=s.valveISOIndex.size();
    if(action!="original")s.redesign();
    auto candidates=action=="original"?std::vector<Candidate>{}:catalog(s,policy);
    std::ostringstream out;out<<std::setprecision(17);
    if(action=="demands") {
      std::set<std::string> graphNodes;
      for(int p:s.pipeIndex){graphNodes.insert(s.designNode(s.edges[p]->startNodeIndex));graphNodes.insert(s.designNode(s.edges[p]->endNodeIndex));}
      for(auto e:s.edges)if(e->numberNode==1&&e->status>0)graphNodes.insert(s.designNode(e->startNodeIndex));
      for(auto e:s.edges)if(e->numberNode==2&&e->typeCode!=0&&e->typeCode!=1){graphNodes.insert(s.designNode(e->startNodeIndex));graphNodes.insert(s.designNode(e->endNodeIndex));}
      std::map<std::string,long double> demand;for(const auto& name:graphNodes)demand[name]=0.;long double total=0;
      for(int i=0;i<s.numberNodes;++i){double q=s.nodes[i]->demand;const auto name=s.designNode(i);
        if(!std::isfinite(q)||q<0)throw std::invalid_argument("Demand export requires finite nonnegative base demands");
        if(q>0&&!graphNodes.count(name))throw std::invalid_argument("Demand at an unrepresented graph node");
        if(graphNodes.count(name)){demand[name]+=q;total+=q;}}
      if(!(total>0)||!std::isfinite(total))throw std::invalid_argument("Positive finite total demand required");
      if(s.timings.solves!=0)throw std::runtime_error("Unexpected hydraulic solve in demand export");
      out<<"{\"schema_version\":1,\"kind\":\"graph_base_demands\",\"hydraulic_solves\":0,\"total_demand_m3_s\":"<<static_cast<double>(total)<<",\"nodes\":[";
      bool first=true;for(const auto& row:demand){if(!first)out<<',';first=false;out<<"{\"id\":"<<jsonQuote(row.first)<<",\"base_demand_m3_s\":"<<static_cast<double>(row.second)<<'}';}
      out<<"]}";save(output,out.str());return 0;
    }
    if(action=="graph") {
      // Geometry/source-only contract. Never export demand, elevation, roughness,
      // pressure, head, or flow; graph inference must not depend on calibration.
      std::set<std::string> graphNodes,sources;
      for(int p:s.pipeIndex) {graphNodes.insert(s.designNode(s.edges[p]->startNodeIndex));graphNodes.insert(s.designNode(s.edges[p]->endNodeIndex));}
      for(auto e:s.edges)if(e->numberNode==1 && e->status>0) {sources.insert(s.designNode(e->startNodeIndex));graphNodes.insert(s.designNode(e->startNodeIndex));}
      for(auto e:s.edges)if(e->numberNode==2 && e->typeCode!=0 && e->typeCode!=1) {graphNodes.insert(s.designNode(e->startNodeIndex));graphNodes.insert(s.designNode(e->endNodeIndex));}
      out<<"{\"schema_version\":1,\"status\":\"ok\",\"policy\":"<<jsonQuote(policy)<<",\"nodes\":[";
      bool first=true;for(const auto& name:graphNodes) {if(!first)out<<',';first=false;out<<"{\"id\":"<<jsonQuote(name)<<",\"source\":"<<(sources.count(name)?"true":"false")<<'}';}
      out<<"],\"pipes\":[";
      first=true;for(int p:s.pipeIndex) {auto e=s.edges[p];if(!first)out<<',';first=false;
        out<<"{\"id\":"<<jsonQuote(e->name)<<",\"start\":"<<jsonQuote(s.designNode(e->startNodeIndex))<<",\"end\":"<<jsonQuote(s.designNode(e->endNodeIndex))
           <<",\"length_m\":"<<e->getDoubleProperty("length")<<",\"diameter_m\":"<<std::sqrt(4.*e->referenceCrossSection/M_PI)<<",\"open\":"<<(e->status>0?"true":"false")<<'}';}
      out<<"],\"connectors\":[";first=true;
      for(auto e:s.edges)if(e->numberNode==2 && e->typeCode!=0 && e->typeCode!=1 && s.designNode(e->startNodeIndex)!=s.designNode(e->endNodeIndex)) {
        if(!first)out<<',';first=false;out<<"{\"start\":"<<jsonQuote(s.designNode(e->startNodeIndex))<<",\"end\":"<<jsonQuote(s.designNode(e->endNodeIndex))
          <<",\"type_code\":"<<e->typeCode<<",\"open\":"<<(e->status>0?"true":"false")<<'}';}
      out<<"],\"candidates\":[";
      for(size_t id=0;id<candidates.size();++id) {auto c=candidates[id];if(id)out<<',';
        out<<"{\"id\":"<<id<<",\"pipe\":"<<jsonQuote(s.edges[c.pipe]->name)<<",\"end\":"<<jsonQuote(c.start?"start":"end")<<",\"node\":"<<jsonQuote(s.designNode(c.node))<<'}';}
      if(s.timings.solves!=0)throw std::runtime_error("Unexpected hydraulic solve in graph export");
      out<<"],\"hydraulic_solves\":"<<s.timings.solves<<'}';save(output,out.str());return 0;
    }
    if(action=="describe") {
      out<<"{\"schema_version\":1,\"status\":\"ok\",\"policy\":"<<jsonQuote(policy)
         <<",\"original_iso_count\":"<<originalCount<<",\"base_iso_count\":"<<s.valveISOIndex.size()
         <<",\"node_count\":"<<s.numberNodes<<",\"pipe_count\":"<<s.pipeIndex.size()<<",\"candidates\":[";
      for(size_t id=0;id<candidates.size();++id) {
        auto c=candidates[id];if(id)out<<',';
        out<<"{\"id\":"<<id<<",\"pipe\":"<<jsonQuote(s.edges[c.pipe]->name)<<",\"end\":"<<jsonQuote(c.start?"start":"end")
           <<",\"node\":"<<jsonQuote(s.designNode(c.node))<<",\"hydraulic_node\":"<<jsonQuote(s.nodes[c.node]->name)
           <<",\"diameter_mm\":"<<1000.*std::sqrt(4.*s.edges[c.pipe]->referenceCrossSection/M_PI)
           <<",\"junction\":"<<(c.junction?"true":"false")<<'}';
      }
      out<<"],\"pipes\":[";
      for(size_t j=0;j<s.pipeIndex.size();++j) {
        auto e=s.edges[s.pipeIndex[j]];if(j)out<<',';
        out<<"{\"name\":"<<jsonQuote(e->name)<<",\"start\":"<<jsonQuote(s.designNode(e->startNodeIndex))<<",\"end\":"<<jsonQuote(s.designNode(e->endNodeIndex))
           <<",\"length\":"<<e->getDoubleProperty("length")<<'}';
      }
      out<<"]}";save(output,out.str());return 0;
    }
    std::vector<int> selection;
    if(action=="evaluate") {
      if(!args.count("--selection"))throw std::invalid_argument("Evaluation requires a selection file");
      selection=readSelection(args.at("--selection"),candidates.size());
      std::vector<std::string> names;std::vector<int> pipes;std::vector<bool> ends;std::vector<double> areas;
      std::set<std::string> edgeNames,nodeNames;for(auto e:s.edges)edgeNames.insert(e->name);for(auto n:s.nodes)nodeNames.insert(n->name);
      for(int id:selection) {
        auto c=candidates[id];std::string name="__workflow_iso_"+std::to_string(id);
        if(edgeNames.count(name) || nodeNames.count(name+"_N"))throw std::invalid_argument("Workflow helper-name collision");
        names.push_back(name);pipes.push_back(c.pipe);ends.push_back(c.start);areas.push_back(s.edges[c.pipe]->referenceCrossSection);
      }
      if(!selection.empty())s.addNewISOValves(names,pipes,ends,1000.,areas,0.);
      if(s.valveISOIndex.size()!=selection.size())throw std::logic_error("Actual ISO count differs from requested count");
    }
    double desired=args.count("--desired-pressure")?std::stod(args.at("--desired-pressure")):10.;
    double minimum=args.count("--min-pressure")?std::stod(args.at("--min-pressure")):0.;
    double exponent=args.count("--pd-exponent")?std::stod(args.at("--pd-exponent")):2.5;
    if(!std::isfinite(desired) || !std::isfinite(minimum) || !std::isfinite(exponent) || minimum<0. || desired<=minimum || exponent<=0.)
      throw std::invalid_argument("Invalid pressure-demand parameters");
    for(auto n:s.nodes){n->pdDesiredPressure=desired;n->pdMinPressure=minimum;n->pdExponent=exponent;}
    s.isLeakage=false;s.buildSegmentGraph();
    const std::string fidelity=args.count("--fidelity")?args.at("--fidelity"):"full";
    if(fidelity!="full" && fidelity!="approx")throw std::invalid_argument("Unknown fidelity");
    // Both fidelities evaluate the surrogate before nominal hydraulic status updates.
    s.calculateVulnerabilityApprox();
    double approximation=s.globalGammaDemand,sigmaApprox=spread(s.localGammaDemand);
    if(!std::isfinite(approximation) || !std::isfinite(sigmaApprox))throw std::runtime_error("Nonfinite approximation");
    double gamma=0.,sigma=0.,nominal=0.;
    if(fidelity=="full") {
      s.isPressureDemand=true;
      if(!s.solveSystem())throw std::runtime_error("Nominal hydraulics failed");
      double demand=0.,consumption=0.;for(auto n:s.nodes){demand+=n->demand;consumption+=n->getProperty("consumption");}
      nominal=1.-consumption/demand;
      if(!s.calculateVulnerability())throw std::runtime_error("Vulnerability hydraulics failed");
      gamma=s.globalGamma;sigma=spread(s.localGamma);
      if(!std::isfinite(gamma) || !std::isfinite(sigma) || gamma< -1e-8 || gamma>1.+1e-8)
        throw std::runtime_error("Nonfinite or out-of-range vulnerability");
    }
    out<<"{\"schema_version\":1,\"status\":\"ok\",\"fidelity\":"<<jsonQuote(fidelity)<<",\"actual_valves\":"<<s.valveISOIndex.size()
       <<",\"segment_count\":"<<s.numberSegment<<",\"hydraulic_node_count\":"<<s.numberNodes
       <<",\"total_demand\":"<<std::accumulate(s.nodes.begin(),s.nodes.end(),0.,[](double total,Node* n){return total+n->demand;})
       <<",\"valve_diameters_mm\":[";
    for(size_t j=0;j<s.valveISOIndex.size();++j) {
      double diameter=1000.*std::sqrt(4.*s.edges[s.valveISOIndex[j]]->referenceCrossSection/M_PI);
      if(!std::isfinite(diameter) || diameter<=0.)throw std::runtime_error("Invalid ISO valve diameter for cost calculation");
      if(j)out<<',';out<<diameter;
    }
    out<<"],\"gamma_approx\":"<<approximation<<",\"sigma_gamma_approx\":"<<sigmaApprox;
    if(fidelity=="full")out<<",\"gamma\":"<<gamma<<",\"sigma_gamma\":"<<sigma<<",\"nominal_shortfall\":"<<nominal;
    else out<<",\"gamma\":null,\"sigma_gamma\":null,\"nominal_shortfall\":null";
    out<<",\"elapsed_s\":"<<std::chrono::duration<double>(Clock::now()-start).count()<<",\"hydraulic_solves\":"<<s.timings.solves
       <<",\"newton_steps\":"<<s.timings.iterations<<",\"failed_solves\":"<<s.timings.failures<<'}';
    save(output,out.str());return 0;
  }catch(const std::exception& e) {
    if(!output.empty())try{save(output,"{\"schema_version\":1,\"status\":\"failed\",\"error\":"+jsonQuote(e.what())+"}");}catch(...){}
    std::cerr<<e.what()<<'\n';return 1;
  }
}
