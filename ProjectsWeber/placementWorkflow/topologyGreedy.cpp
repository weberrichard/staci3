// Geometry-only agglomerative isolation design. No hydraulic inputs or solver.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
namespace fs=std::filesystem;
struct Edge {int id,a,b;};
struct DSU {
    std::vector<int> p;
    explicit DSU(int n):p(n){std::iota(p.begin(),p.end(),0);}
    int root(int a){while(a!=p[a]){p[a]=p[p[a]];a=p[a];}return a;}
    void join(int a,int b){a=root(a);b=root(b);if(a!=b)p[b]=a;}
};
struct Graph {std::vector<double> mass,demand;std::vector<int> source;std::vector<Edge> edges;};
Graph readGraph(const fs::path& path){
    std::ifstream in(path);int n,m;
    if(!(in>>n>>m)||n<2||n>2000000||m<1||m>4000000)throw std::runtime_error("Invalid graph size");
    Graph g;g.mass.resize(n);g.source.resize(n);double sum=0;int sources=0;
    for(int i=0;i<n;++i){
        if(!(in>>g.mass[i]>>g.source[i])||!std::isfinite(g.mass[i])||g.mass[i]<0||(g.source[i]!=0&&g.source[i]!=1))throw std::runtime_error("Invalid vertex");
        sum+=g.mass[i];sources+=g.source[i];
    }
    if(!(sum>0)||!sources)throw std::runtime_error("Positive pipe length and source required");
    for(double& v:g.mass)v/=sum;
    for(int i=0;i<m;++i){Edge e;if(!(in>>e.id>>e.a>>e.b)||e.id!=i||e.a<0||e.a>=n||e.b<0||e.b>=n||e.a==e.b)throw std::runtime_error("Invalid candidate edge");g.edges.push_back(e);}
    std::string extra;if(in>>extra)throw std::runtime_error("Unexpected graph fields");return g;
}
Graph compact(const Graph& input,DSU& dsu,const std::vector<char>& active){
    Graph g;std::vector<int> index(input.mass.size(),-1);bool hasDemand=!input.demand.empty();
    for(int i=0;i<(int)input.mass.size();++i){int r=dsu.root(i);if(index[r]<0){index[r]=g.mass.size();g.mass.push_back(0);g.source.push_back(0);if(hasDemand)g.demand.push_back(0);}int v=index[r];g.mass[v]+=input.mass[i];g.source[v]|=input.source[i];if(hasDemand)g.demand[v]+=input.demand[i];}
    for(const Edge& e:input.edges)if(active[e.id])g.edges.push_back({e.id,index[dsu.root(e.a)],index[dsu.root(e.b)]});
    return g;
}
// Weighted articulation losses rooted at a virtual source. O(V+E), including
// parallel valve boundaries, zero-length junction segments and multiple sources.
double score(const Graph& g,int mergeA=-1,int mergeB=-1){
    int n=g.mass.size(),super=n;auto map=[&](int a){return a==mergeB?mergeA:a;};
    std::vector<double> mass=g.mass;
    std::vector<double> consequence=g.demand.empty()?g.mass:g.demand;
    if(mergeA>=0&&mergeA!=mergeB){mass[mergeA]+=mass[mergeB];mass[mergeB]=0;consequence[mergeA]+=consequence[mergeB];consequence[mergeB]=0;}
    std::vector<int> a,b,degree(n+1,0);a.reserve(g.edges.size()+n);b.reserve(g.edges.size()+n);
    auto add=[&](int u,int v){if(u==v)return;a.push_back(u);b.push_back(v);++degree[u];++degree[v];};
    for(const Edge& e:g.edges)add(map(e.a),map(e.b));
    // Parallel virtual links are harmless; each physical source stays available.
    for(int i=0;i<n;++i)if(g.source[i])add(super,map(i));
    std::vector<int> offset(n+2,0);for(int i=0;i<=n;++i)offset[i+1]=offset[i]+degree[i];
    std::vector<int> to(offset.back()),edgeId(offset.back()),cursor=offset;
    for(int i=0;i<(int)a.size();++i){int j=cursor[a[i]]++;to[j]=b[i];edgeId[j]=i;j=cursor[b[i]]++;to[j]=a[i];edgeId[j]=i;}
    std::vector<int> tin(n+1,-1),low(n+1),parent(n+1,-1),parentEdge(n+1,-1),next=offset,stack;
    std::vector<double> subtree=consequence,lost=consequence;subtree.push_back(0);lost.push_back(0);
    tin[super]=low[super]=0;int clock=1;stack.push_back(super);
    while(!stack.empty()){
        int u=stack.back();
        if(next[u]==offset[u+1]){
            stack.pop_back();int p=parent[u];
            if(p>=0){subtree[p]+=subtree[u];low[p]=std::min(low[p],low[u]);if(low[u]>=tin[p])lost[p]+=subtree[u];}
            continue;
        }
        int j=next[u]++,v=to[j],e=edgeId[j];if(e==parentEdge[u])continue;
        if(tin[v]<0){parent[v]=u;parentEdge[v]=e;tin[v]=low[v]=clock++;stack.push_back(v);}
        else low[u]=std::min(low[u],tin[v]);
    }
    long double result=0;
    for(int i=0;i<n;++i){if(tin[i]<0&&(mass[i]>0.||consequence[i]>0.))throw std::runtime_error("Nominal source-disconnected positive-weight segment");result+=(long double)mass[i]*lost[i];}
    return (double)result;
}
void snapshot(const Graph& input,const std::vector<char>& active,const fs::path& out,int k,double value){
    std::ofstream f(out/("layout_"+std::to_string(k)+".json"));if(!f)throw std::runtime_error("Cannot write selection");
    f<<std::setprecision(17)<<"{\"n_valves\":"<<k<<",\"graph_length_score\":"<<value<<",\"positions\":[";bool first=true;
    for(const Edge& e:input.edges)if(active[e.id]){if(!first)f<<',';f<<e.id;first=false;}
    f<<"]}\n";
}
#ifndef TOPOLOGY_LIBRARY
int main(int argc,char** argv){try{
    if(argc<4)throw std::runtime_error("Usage: topologyGreedy score GRAPH SELECTION | design GRAPH OUTPUT BUDGET...");
    std::string action=argv[1];Graph input=readGraph(argv[2]);DSU dsu(input.mass.size());std::vector<char> active(input.edges.size(),1);
    if(action=="score"){
        std::fill(active.begin(),active.end(),0);std::ifstream selection(argv[3]);if(!selection)throw std::runtime_error("Selection missing");int id;
        while(selection>>id){if(id<0||id>=(int)active.size()||active[id])throw std::runtime_error("Invalid/duplicate selection");active[id]=1;}
        if(!selection.eof())throw std::runtime_error("Malformed selection");
        for(const Edge& e:input.edges)if(!active[e.id])dsu.join(e.a,e.b);
        std::cout<<std::setprecision(17)<<"{\"graph_length_score\":"<<score(compact(input,dsu,active))<<"}\n";return 0;
    }
    if(action!="design"||argc<5)throw std::runtime_error("Design and budgets required");
    fs::path out=fs::absolute(argv[3]);for(fs::path p=out;!p.empty();p=p.parent_path()){if(fs::exists(p/".git"))throw std::runtime_error("Output inside Git worktree");if(p==p.parent_path())break;}
    if(fs::exists(out))throw std::runtime_error("Design output already exists");
    std::set<int> budgets;for(int i=4;i<argc;++i){std::string value=argv[i];size_t used=0;int k=std::stoi(value,&used);if(used!=value.size()||k<0||k>(int)active.size())throw std::runtime_error("Invalid budget");budgets.insert(k);}
    fs::create_directories(out);std::ofstream trace(out/"removal_path.jsonl");trace<<std::setprecision(17);
    auto started=std::chrono::steady_clock::now();long long trials=0;int k=active.size();double current=score(compact(input,dsu,active));
    while(true){
        if(budgets.count(k))snapshot(input,active,out,k,current);
        if(k==*budgets.begin())break;
        Graph g=compact(input,dsu,active);int chosen=-1;double best=2;
        // Deleting an isolation boundary cannot decrease the length-weighted
        // loss objective. A zero-delta candidate reaches that lower bound.
        for(const Edge& e:g.edges){
            double trial=e.a==e.b?current:score(g,e.a,e.b);++trials;
            if(trial<current-2e-12)throw std::runtime_error("Removal unexpectedly improved graph objective");
            if(trial<best-1e-14){best=trial;chosen=e.id;}
            if(trial<=current+1e-14){best=trial;chosen=e.id;break;}
        }
        if(chosen<0)throw std::runtime_error("No removal candidate");
        active[chosen]=0;const Edge& e=input.edges[chosen];dsu.join(e.a,e.b);--k;
        double checked=score(compact(input,dsu,active));if(std::abs(checked-best)>2e-12)throw std::runtime_error("Contraction/removal mismatch");current=checked;
        trace<<"{\"n_valves\":"<<k<<",\"removed\":"<<chosen<<",\"graph_length_score\":"<<current<<"}\n";
        if(k%100==0){trace.flush();std::cout<<"Remaining valves: "<<k<<"; G_L="<<current<<std::endl;}
    }
    double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();
    std::ofstream status(out/"status.json");status<<std::setprecision(17)<<"{\"status\":\"complete\",\"candidate_trials\":"<<trials<<",\"elapsed_s\":"<<seconds<<",\"hydraulic_solves\":0,\"start_count\":"<<input.edges.size()<<",\"selected_layouts\":"<<budgets.size()<<"}\n";
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
#endif
