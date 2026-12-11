// Batch C ABI for the exact graph objective. OpenMP workers own their scratch.
#define TOPOLOGY_LIBRARY
#include "topologyGreedy.cpp"
#include <atomic>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <memory>
#include <omp.h>
static void errorText(char* out,size_t size,const char* text){if(out&&size)std::snprintf(out,size,"%s",text);}
extern "C" {
int topology_score_api_version(){return 1;}
int topology_score_max_threads(){return omp_get_max_threads();}
void* topology_graph_open(const char* path,char* error,size_t size){
    try {if(!path)throw std::runtime_error("Missing geometry path");auto graph=std::make_unique<Graph>(readGraph(path));score(*graph);return graph.release();}
    catch(const std::exception& e){errorText(error,size,e.what());return nullptr;}
}
void* topology_graph_open_with_demands(const char* path,const char* demandPath,char* error,size_t size){
    try {
        if(!path||!demandPath)throw std::runtime_error("Missing geometry/demand path");
        auto graph=std::make_unique<Graph>(readGraph(path));std::ifstream in(demandPath);size_t n;
        if(!(in>>n)||n!=graph->mass.size())throw std::runtime_error("Demand vertex count mismatch");
        graph->demand.resize(n);long double total=0;
        for(double& q:graph->demand){if(!(in>>q)||!std::isfinite(q)||q<0)throw std::runtime_error("Finite nonnegative demands required");total+=q;}
        if(!(total>0)||!std::isfinite(total))throw std::runtime_error("Positive finite total demand required");
        std::string extra;if(in>>extra)throw std::runtime_error("Unexpected demand fields");
        for(double& q:graph->demand)q=static_cast<double>(q/total);
        score(*graph);return graph.release();
    }catch(const std::exception& e){errorText(error,size,e.what());return nullptr;}
}
void topology_graph_close(void* handle){delete static_cast<Graph*>(handle);}
int topology_graph_score_batch(void* handle,const int* positions,const int64_t* offsets,int count,int workers,double* result,char* error,size_t size){
    try {
        if(!handle||!offsets||!result||count<1||count>4096||workers<1||workers>64||offsets[0]!=0)throw std::runtime_error("Invalid batch contract");
        const Graph& input=*static_cast<const Graph*>(handle);int m=input.edges.size();
        for(int i=0;i<count;++i)if(offsets[i+1]<offsets[i]||offsets[i+1]-offsets[i]>m)throw std::runtime_error("Invalid selection offsets");
        if(offsets[count]>0&&!positions)throw std::runtime_error("Missing selection buffer");
        std::atomic<bool> failed{false};
        #pragma omp parallel for schedule(static) num_threads(workers) if(workers>1)
        for(int row=0;row<count;++row){
            try {
                std::vector<char> active(m,0);DSU dsu(input.mass.size());
                for(int64_t j=offsets[row];j<offsets[row+1];++j){int id=positions[j];if(id<0||id>=m||active[id])throw std::runtime_error("Invalid/duplicate candidate");active[id]=1;}
                for(const Edge& edge:input.edges)if(!active[edge.id])dsu.join(edge.a,edge.b);
                double value=score(compact(input,dsu,active));
                if(!std::isfinite(value)||value< -1e-12||value>1.+1e-12)throw std::runtime_error("Invalid graph score");
                result[row]=std::clamp(value,0.,1.);
            }catch(...){result[row]=std::numeric_limits<double>::quiet_NaN();failed.store(true);}
        }
        if(failed.load())throw std::runtime_error("Graph score failed: malformed candidate or disconnected graph");
        return 0;
    }catch(const std::exception& e){errorText(error,size,e.what());return 1;}
}
}
