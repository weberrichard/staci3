// Standalone sanitizer harness; writes only a synthetic fixture at argv[1].
#include "topologyScore.cpp"
#include <cassert>
int main(int argc,char** argv){
    if(argc!=2)return 2;
    {std::ofstream f(argv[1]);f<<"7 8\n0 1\n0 0\n0 1\n1 0\n2 0\n3 0\n4 0\n0 0 3\n1 1 3\n2 1 4\n3 2 4\n4 2 5\n5 0 5\n6 0 6\n7 1 6\n";}
    char error[512]{};int positions[]={0,2,1,3};int64_t offsets[]={0,0,2,4};double reference[3]{},parallel[3]{};
    std::string demandPath=std::string(argv[1])+".demands";
    {std::ofstream f(demandPath);f<<"7\n0\n100\n1\n0\n0\n0\n0\n";}
    for(int repetition=0;repetition<10;++repetition){
        void* handle=topology_graph_open(argv[1],error,sizeof(error));assert(handle);
        assert(topology_graph_score_batch(handle,positions,offsets,3,1,reference,error,sizeof(error))==0);
        for(int batch=0;batch<100;++batch){
            assert(topology_graph_score_batch(handle,positions,offsets,3,4,parallel,error,sizeof(error))==0);
            for(int i=0;i<3;++i)assert(parallel[i]==reference[i]);
        }
        int invalid[]={0,0};int64_t badOffsets[]={0,2};
        assert(topology_graph_score_batch(handle,invalid,badOffsets,1,4,parallel,error,sizeof(error))!=0);
        assert(topology_graph_score_batch(handle,positions,offsets,3,0,parallel,error,sizeof(error))!=0);
        topology_graph_close(handle);
        handle=topology_graph_open_with_demands(argv[1],demandPath.c_str(),error,sizeof(error));assert(handle);
        assert(topology_graph_score_batch(handle,positions,offsets,3,1,reference,error,sizeof(error))==0);
        for(int batch=0;batch<100;++batch){
            assert(topology_graph_score_batch(handle,positions,offsets,3,4,parallel,error,sizeof(error))==0);
            for(int i=0;i<3;++i)assert(parallel[i]==reference[i]);
        }
        topology_graph_close(handle);
    }
    std::cout<<"Native thread/buffer/lifetime checks passed\n";
}
