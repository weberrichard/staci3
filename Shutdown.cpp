#include "Shutdown.h"

//--------------------------------------------------------------
Shutdown::Shutdown(string spr_filename) : SeriesHydraulics(spr_filename)
{
  buildSegmentGraph();
}
Shutdown::~Shutdown(){}

//--------------------------------------------------------------
void Shutdown::buildSegmentGraph()
{
  SolverTimer timer(timings.segments);
  shutdownEdgeStatus.clear();shutdownNodeStatus.clear();
  updateEdgeVector();
  vector<int> parent(numberNodes);std::iota(parent.begin(),parent.end(),0);
  auto root=[&](int n){while(parent[n]!=n){parent[n]=parent[parent[n]];n=parent[n];}return n;};
  for(size_t i=0;i<edgeVector.size();i+=2) {int a=root(edgeVector[i]),b=root(edgeVector[i+1]);if(a!=b)parent[b]=a;}
  vector<int> component(numberNodes,-1);numberSegment=0;
  for(int n:edgeVector) if(component[root(n)]<0) component[root(n)]=numberSegment++;
  for(int i=0;i<numberNodes;++i) if(component[root(i)]<0) component[root(i)]=numberSegment++;
  segmentVector.assign(numberSegment,{});
  for(int i=0;i<numberNodes;++i) nodes[i]->segment=component[root(i)];
  for(size_t i=0;i<edgeVector.size();i+=2) {
    auto& v=segmentVector[nodes[edgeVector[i]]->segment];v.push_back(edgeVector[i]);v.push_back(edgeVector[i+1]);
  }
  segmentEdgeVector.clear();segmentRank.assign(numberSegment,0);
  absolutePipeLength.assign(numberSegment,0.);relativePipeLength.assign(numberSegment,0.);
  double sum=0.;
  for(auto e:edges) {
    e->segment=nodes[e->startNodeIndex]->segment;
    if(e->typeCode==9) {
      int a=nodes[e->startNodeIndex]->segment,b=nodes[e->endNodeIndex]->segment;
      e->setIntProperty("startSegment",a);e->setIntProperty("endSegment",b);
      segmentEdgeVector.push_back(a);segmentEdgeVector.push_back(b);++segmentRank[a];++segmentRank[b];
    }
    if(e->typeCode==0 || e->typeCode==1) {
      double length=e->getDoubleProperty("length");absolutePipeLength[e->segment]+=length;sum+=length;
    }
  }
  if(sum>0.) for(int i=0;i<numberSegment;++i) relativePipeLength[i]=absolutePipeLength[i]/sum;
}

//--------------------------------------------------------------
void Shutdown::openEverything()
{
  if(shutdownEdgeStatus.size()==edges.size())
    for(size_t i=0;i<edges.size();++i) edges[i]->status=shutdownEdgeStatus[i];
  if(shutdownNodeStatus.size()==nodes.size())
    for(size_t i=0;i<nodes.size();++i) nodes[i]->status=shutdownNodeStatus[i];
  shutdownEdgeStatus.clear();shutdownNodeStatus.clear();
}

//--------------------------------------------------------------
vector<int> Shutdown::closeSegment(int segmentToClose)
{
  SolverTimer timer(timings.shutdown);
  if(segmentToClose<0 || segmentToClose>=numberSegment) throw std::out_of_range("Invalid segment");
  if(shutdownEdgeStatus.empty()) {
    for(auto e:edges) shutdownEdgeStatus.push_back(e->status);
    for(auto n:nodes) shutdownNodeStatus.push_back(n->status);
  }
  for(auto e:edges) {
    bool close=e->segment==segmentToClose;
    if(e->typeCode==9) close=nodes[e->startNodeIndex]->segment==segmentToClose || nodes[e->endNodeIndex]->segment==segmentToClose;
    if(close) e->status=-1;
  }
  for(auto n:nodes) if(n->segment==segmentToClose) n->status=0;
  return closeDisconnectedSegments(segmentToClose);
}

//--------------------------------------------------------------
vector<int> Shutdown::closeDisconnectedSegments(int segmentToClose)
{
  vector<int> all=closeDisconnectedParts(),additional;
  for(int s:all) if(s!=segmentToClose) additional.push_back(s);
  return additional;
}

//--------------------------------------------------------------
vector<int> Shutdown::closeDisconnectedParts()
{
  if(shutdownEdgeStatus.empty()) {
    for(auto e:edges) shutdownEdgeStatus.push_back(e->status);
    for(auto n:nodes) shutdownNodeStatus.push_back(n->status);
  }
  // Traverse the actual open graph, so multiple simultaneous closures and
  // originally closed pipes/valves are respected.
  vector<vector<int>> adj(numberNodes);
  vector<bool> reached(numberNodes,false);std::queue<int> queue;
  for(auto e:edges) if(e->status>0) {
    int a=e->startNodeIndex;
    if(e->numberNode==1 && nodes[a]->status>0) {if(!reached[a]){reached[a]=true;queue.push(a);}}
    if(e->numberNode==2) {
      int b=e->endNodeIndex;
      if(nodes[a]->status>0 && nodes[b]->status>0) {adj[a].push_back(b);adj[b].push_back(a);}
    }
  }
  while(!queue.empty()) {int a=queue.front();queue.pop();for(int b:adj[a]) if(!reached[b]) {reached[b]=true;queue.push(b);}}
  vector<bool> closed(numberSegment,false);
  for(int i=0;i<numberNodes;++i) if(!reached[i]) {nodes[i]->status=0;closed[nodes[i]->segment]=true;}
  for(auto e:edges) if(!reached[e->startNodeIndex] || (e->numberNode==2 && !reached[e->endNodeIndex])) e->status=-1;
  vector<int> result;for(int s=0;s<numberSegment;++s) if(closed[s]) result.push_back(s);
  return result;
}

//--------------------------------------------------------------
// Building up the edge vector from pipes, pumps and valves (not ISO)
void Shutdown::updateEdgeVector()
{
  // basic edge vector without ISO valves
  edgeVector.clear();
  // full edge vector
  for(int i=0; i<edges.size(); i++)
  {
    if(edges[i]->status > 0)
    {
      int typeCode = edges[i]->typeCode;
      // pressurepoint: -1 | pool: -2 | iso: 9
      if(typeCode != -1 && typeCode != -2 && typeCode != 9)
      {
        edgeVector.push_back(edges[i]->startNodeIndex);
        edgeVector.push_back(edges[i]->endNodeIndex);
      }
    }
  }
}

//--------------------------------------------------------------
vector<int> Shutdown::findConnectionError(vector<int> connectingNodes)
{ 
  vector<int> connectionErrors;
  vector<int> rank(nodes.size());
  for(int i=0; i<edges.size(); i++)
  { 
    int typeCode = edges[i]->typeCode;
    if(typeCode != -1 && typeCode != -2 && typeCode != 9) // -2: pool, -1: pp, 9: iso
    {
      rank[edges[i]->startNodeIndex]++;
      rank[edges[i]->endNodeIndex]++;
    }
    if(typeCode == -1 || typeCode == -2) // -2: pp, -1: pool
    { 
      rank[edges[i]->startNodeIndex]++;
    }
  }

  for(int i=0; i<connectingNodes.size(); i++)
  {
    if(rank[connectingNodes[i]]!=2 && rank[connectingNodes[i]]!=0)
    {
      connectionErrors.push_back(connectingNodes[i]);
    }
  }

  if(connectionErrors.size()>0)
    cout << endl << "[*] Cleared connection nodes (with  rank): ";
  for(int i=0; i<connectionErrors.size(); i++)
  {
    cout << nodes[connectionErrors[i]]->name << "(" << rank[connectionErrors[i]] << ")" << ", ";
  }

  return connectionErrors;
}

//--------------------------------------------------------------
vector<int> Shutdown::calculateRank(const vector<int> &ev)
{
  vector<int> rank;
  if(ev.size() != 0)
  {
    int max_ev = max(ev);
    rank.resize(max_ev+1);
    for(int i=0; i<ev.size(); i++)
    {
      rank[ev[i]]++;
    }
  }
  else
  {
    rank.resize(1);
    rank[0] = 0; 
  }

  return rank;
}


//--------------------------------------------------------------
//vector<string> Shutdown::shutdownPlan(string pipeID)
//{
//  int idx = edgeIDtoIndex(pipeID);
//
//  vector<string> valvesIdx;
//  if(idx == -1)
//  {
//    cout << endl << "Shutdown::shutdownPlan(pipeID) : pipeID (" << pipeID << ") not found" << endl;
//  }
//  else
//  {
//    int segment = edges[idx]->segment;
//    valvesIdx = closeSegment(segment);
//  }
//
//  return valves;
//}
// Clearing the inner isolation valves
// this was for ShutdownPlan, shoud be updated
/*for(int i=0; i<closedValves.size(); i++)
{
  for(int j=0; j<edges.size(); j++)
  {
    if(edges[j]->typeCode == 9) // 9: iso
    {
      if(edges[j]->name == closedValves[i])
      { 
        for(int k=0; k<closedSegment.size(); k++)
        {
          if(edges[j]->getIntProperty("startSegment") == closedSegment[k] || edges[j]->getIntProperty("endSegment") == closedSegment[k])
          {
            closedValves[i] = "no";
          }
        }
      }
    }
  }
}

for(int i=0; i<closedValves.size(); i++)
  if(closedValves[i] == "no")
    closedValves.erase(closedValves.begin() + i);*/
