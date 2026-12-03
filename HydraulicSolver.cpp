#include "HydraulicSolver.h"

//--------------------------------------------------------------
HydraulicSolver::HydraulicSolver(string spr_filename) : Staci(spr_filename)
{
  maxIterationNumber = 100;
  maxPressureError = 1.524e-4*5.;
  
  maxMassFlowError = 2.832e-5*5.;
  relaxationFactor = 1.0;
  relaxationFactorIncrement = 1.1;
  relaxationFactorDecrement = 0.8;

  volumeFlowRateTolerance = 2.832e-5; // 1e-3 cfs
  headTolerance = 1.524e-4; // 5e-4 feet

  // setting the number of equations
  numberEquations = numberEdges + numberNodes;

  // Setting the heights of the edges
  for(int i=0; i<numberEdges; i++)
  {
    if(edges[i]->numberNode == 2)
    {
      int startIndex = edges[i]->startNodeIndex;
      edges[i]->startHeight = nodes[startIndex]->geodeticHeight;

      int endIndex = edges[i]->endNodeIndex;
      edges[i]->endHeight = nodes[endIndex]->geodeticHeight;
    }
    if(edges[i]->numberNode == 1)
    {
      int startIndex = edges[i]->startNodeIndex;
      edges[i]->startHeight = nodes[startIndex]->geodeticHeight;
    }
  }

  // giving initial values to head and volume flow rates
  initialization();

  // resizing Eigen vectors
  x.resize(numberEquations);
  f.resize(numberEquations);

  // Setting initial conditions to x vector
  for(int i=0; i<numberEdges; i++)
    x(i) = edges[i]->volumeFlowRate;
  for(int i=0; i<numberNodes; i++)
    x(numberEdges + i) = nodes[i]->head;

  buildJacobian(); // building the Jacobian matrix
}

HydraulicSolver::~HydraulicSolver(){}

//--------------------------------------------------------------
bool HydraulicSolver::solveSystem()
{
  SolverTimer timer(timings.hydraulics);
  ++timings.solves;
  const auto initial=captureState();
  relaxationFactor=1.;
  bool converged=false;
  double em=1e10,ep=1e10,emOld=1e10,epOld=1e10;
  updateJacobian();
  for(int iter=0;iter<=maxIterationNumber;++iter) {
    computeError(f,em,ep,emOld,epOld,converged);
    if(printLevel>2) iterInfo(iter,em,ep,vector<int>());
    if(printLevel>3) iterInfoDetail();
    if(!f.allFinite()) break;
    if(converged) {
      if(edgeStatusUpdate().empty()) break;
      converged=false;
      updateJacobian();
    }
    if(iter==maxIterationNumber || !linearSolver()) {converged=false;break;}
    ++timings.iterations;
    const vector<int> changed=edgeStatusUpdate();
    // Pressure/leakage line search already evaluated the accepted iterate.
    // Reassemble only if a status changed, or the direct DDA step skipped it.
    if((!isPressureDemand && !isLeakage) || !changed.empty()) updateJacobian();
    if(iter>1) updateRelaxationFactor(em,ep,emOld,epOld);
  }
  if(!converged) { ++timings.failures; restoreState(initial); }
  else {
    for(int i=0;i<numberEdges;++i) edges[i]->volumeFlowRate=x(i);
    for(int i=0;i<numberNodes;++i) nodes[i]->head=x(numberEdges+i);
    checkPumpOperatingPoint();
  }
  relaxationFactor=1.;
  return converged;
}

//--------------------------------------------------------------
bool HydraulicSolver::linearSolver()
{
  { SolverTimer timer(timings.factorization); solver.factorize(jacobianMatrix); }
  if(solver.info()!=Eigen::Success) return false;
  VectorXd dx;
  { SolverTimer timer(timings.backsolve); dx=solver.solve(-f); }
  if(solver.info()!=Eigen::Success || !dx.allFinite()) return false;
  VectorXd next=x+relaxationFactor*dx;
  if(!next.allFinite()) return false;
  if(!isPressureDemand && !isLeakage) {x=next;return true;}
  // Keep a Newton step from jumping across the pressure-demand cutoff.
  // Use dimensionless residuals so continuity and energy have equal weight.
  const VectorXd previous=x;
  const double merit=std::hypot(f.head(numberEdges).norm()/maxPressureError,
                              f.tail(numberNodes).norm()/maxMassFlowError);
  double step=relaxationFactor;
  for(int trial=0;trial<24;++trial) {
    x=previous+step*dx;
    updateJacobian();
    const double candidate=std::hypot(f.head(numberEdges).norm()/maxPressureError,
                                     f.tail(numberNodes).norm()/maxMassFlowError);
    if(f.allFinite() && candidate<merit*(1.-1e-4*step)) return true;
    step*=.5;
  }
  x=previous;
  return false;
}

//--------------------------------------------------------------
void HydraulicSolver::buildJacobian()
{
  edgeArguments.resize(3);edgeDerivatives.resize(3);
  int degreeMax=0;
  for(auto node:nodes) degreeMax=std::max(degreeMax,int(node->edgeIn.size()+node->edgeOut.size()));
  nodeArguments.resize(degreeMax+1);nodeDerivatives.resize(degreeMax+1);
  for(auto node:nodes) {
    int degree=node->edgeIn.size()+node->edgeOut.size();
    nodeArguments[degree].resize(degree+1);nodeDerivatives[degree].resize(degree+1);
  }
  // calculating the max rank of the jacobian matrix
  maxRank = 4;
  for(int i=0; i<numberNodes; i++)
  {
    if(nodes[i]->edgeIn.size() + nodes[i]->edgeOut.size() > maxRank)
    {
      maxRank = nodes[i]->edgeIn.size() + nodes[i]->edgeOut.size();
    }
  }

  int n = x.rows();
  jacobianMatrix.resize(n,n);
  jacobianMatrix.setZero();
  jacobianMatrix.reserve(VectorXi::Constant(n,maxRank));

  for(int i=0; i<numberEdges; i++)
  {
    const VectorXd& funcDer = getEdgeFunction(i);

    int startIndex, endIndex;
    startIndex = edges[i]->startNodeIndex;

    jacobianMatrix.insert(i,numberEdges + startIndex) = funcDer(0);
    if(edges[i]->numberNode == 2)
    {
      endIndex = edges[i]->endNodeIndex;
      jacobianMatrix.insert(i,numberEdges + endIndex) = funcDer(1);
    }
    jacobianMatrix.insert(i,i) = funcDer(2);
  }

  for(int i=0; i<numberNodes; i++)
  {
    int nIn = nodes[i]->edgeIn.size(), nOut = nodes[i]->edgeOut.size();
    const VectorXd& funcDer = getNodeFunction(i);

    jacobianMatrix.insert(numberEdges + i, numberEdges + i) = funcDer(0);
    for(int j=0; j<nIn; j++)
    {
      jacobianMatrix.insert(numberEdges + i, nodes[i]->edgeIn[j]) = funcDer(1+j);
    }
    for(int j=0; j<nOut; j++)
    {
      jacobianMatrix.insert(numberEdges + i, nodes[i]->edgeOut[j]) = funcDer(1+nIn+j);
    }
  }
  jacobianMatrix.makeCompressed();
  cacheJacobianOffsets();
  { SolverTimer timer(timings.symbolic); solver.analyzePattern(jacobianMatrix); }
}

//--------------------------------------------------------------
void HydraulicSolver::updateJacobian()
{
  SolverTimer timer(timings.assembly);
  double* values=jacobianMatrix.valuePtr();
  for(int i=0;i<numberEdges;++i) {
    const VectorXd& derivative=getEdgeFunction(i);
    values[edgeStartValue[i]]=derivative(0);
    if(edgeEndValue[i]>=0) values[edgeEndValue[i]]=derivative(1);
    values[edgeFlowValue[i]]=derivative(2);
  }
  for(int i=0;i<numberNodes;++i) {
    const VectorXd& derivative=getNodeFunction(i);
    values[nodePressureValue[i]]=derivative(0);
    for(size_t j=0;j<nodeFlowValues[i].size();++j) values[nodeFlowValues[i][j]]=derivative(1+j);
  }
}

//--------------------------------------------------------------
const VectorXd& HydraulicSolver::getEdgeFunction(int i)
{
  int startIndex, endIndex;
  startIndex = edges[i]->startNodeIndex;

  VectorXd& ppq=edgeArguments;ppq.setZero(); // contains [Pstart,Pend,Vf]
  ppq(0) = x(numberEdges + startIndex);
  if(edges[i]->numberNode == 2)
  {
    endIndex = edges[i]->endNodeIndex;
    ppq(1) = x(numberEdges + endIndex);
  }
  ppq(2) = x(i);

  VectorXd& funcDer=edgeDerivatives;funcDer.setZero();
  f(i) = edges[i]->function(ppq, funcDer);

  return funcDer;
}

//--------------------------------------------------------------
const VectorXd& HydraulicSolver::getNodeFunction(int i)
{
  int nIn = nodes[i]->edgeIn.size(), nOut = nodes[i]->edgeOut.size();
  VectorXd& pq=nodeArguments[nIn+nOut];

  pq(0) = x(numberEdges + i); // pq = [p, Qin1, Qin2, ..., Qout1, Qout2, ...]
  for(int j=0; j<nIn; j++)
  {
    pq(1+j) = x(nodes[i]->edgeIn[j]);
  }
  for(int j=0; j<nOut; j++)
  {
    pq(1+nIn+j) = x(nodes[i]->edgeOut[j]);
  }

  // calling the functions and function derivatives
  VectorXd& funcDer=nodeDerivatives[nIn+nOut];funcDer.setZero();
  f(numberEdges + i) = nodes[i]->function(pq,isPressureDemand,isLeakage,funcDer);

  return funcDer;
}


//--------------------------------------------------------------
void HydraulicSolver::updateRelaxationFactor(double e_mp, double e_p, double & e_mp_r, double & e_p_r)
{
  double error, error_old;
  if (e_p > e_mp) {
    error = e_p;
    error_old = e_p_r;
  } else {
    error = e_mp;
    error_old = e_mp_r;
  }
  if (error <= error_old)
    relaxationFactor = relaxationFactor * relaxationFactorIncrement;
  else
    relaxationFactor = relaxationFactor * relaxationFactorDecrement;
  if (relaxationFactor < minRelaxationFactor)
    relaxationFactor = minRelaxationFactor;
  if (relaxationFactor > maxRelaxationFactor)
    relaxationFactor = maxRelaxationFactor;

  e_mp_r = e_mp;
  e_p_r = e_p;
}

//--------------------------------------------------------------
void HydraulicSolver::computeError(const VectorXd &f, double & e_mp, double & e_p, double & e_mp_r, double & e_p_r, bool & convergence)
{
  // Saving old errors
  e_mp_r = e_mp;
  e_p_r = e_p;

  // Determining new errors
  e_p = (f.head(numberEdges)).norm();
  e_mp = (f.tail(numberNodes)).norm();

  // Checking the convergence
  convergence = f.allFinite() && e_p < maxPressureError && e_mp < maxMassFlowError;
}

//--------------------------------------------------------------
void HydraulicSolver::initialization()
{
  // Finding an inital base geodetic level of a pressure point or a pool
  double baseGeodeticHeight;
  if(presIndex.size() > 0)
  {
    int idx = edges[presIndex[0]]->startNodeIndex;
    baseGeodeticHeight = nodes[idx]->geodeticHeight;
  }
  else if(poolIndex.size() > 0)
  {
    int idx = edges[poolIndex[0]]->startNodeIndex;
    baseGeodeticHeight = nodes[idx]->geodeticHeight;
  }
  else
  {
    cout << endl << "!WARNING! No PressurePoint, nor Pool has been found in the network! \n EXITING! " << endl;
    exit(-1);
  }

  // Filling up the nodes
  for(int i = 0; i < numberNodes; i++)
  {
    double head = 50. + baseGeodeticHeight;
    nodes[i]->initialization(0., head);
  }

  // Filling up the edges
  for(int i=0; i<pipeIndex.size(); i++)
  {
    double v = 0.2;
    double D = edges[pipeIndex[i]]->getDoubleProperty("diameter");
    edges[pipeIndex[i]]->initialization(1, v*D*D*M_PI/4.);
  }
  for(int i=0; i<pumpIndex.size(); i++)
  {
    int idx = pumpIndex[i];
    int pumpType = edges[idx]->getIntProperty("pumpType");
    if(pumpType >= 0)
    {
      vector<double> qCurve = edges[idx]->getVectorProperty("qCurve");
      double min = *min_element(qCurve.begin(),qCurve.end());
      double max = *max_element(qCurve.begin(),qCurve.end());
      edges[idx]->initialization(1, (min+max)/2.);
    }
    else if(pumpType == -1)
    {
      edges[idx]->initialization(1, 0.1);
    }
  }
  for(int i=0; i<valveIndex.size(); i++)
  {
    if(edges[valveIndex[i]]->typeCode == 6) // FCV
    {
      edges[valveIndex[i]]->initialization(1, edges[valveIndex[i]]->setting*1.1);
    }
    else
    {
      edges[valveIndex[i]]->initialization(1, 1.);
    }
  }

  // Fill up the outflows (pressure points, pools)
  double sumCons = 0.;
  for(int i=0; i<numberNodes; i++)
    sumCons += nodes[i]->demand;
  int np = presIndex.size() + poolIndex.size();
  for(int i=0; i<presIndex.size(); i++)
  {
    edges[presIndex[i]]->initialization(1, sumCons/np);
  }
  for(int i=0; i<poolIndex.size(); i++)
  {
    edges[poolIndex[i]]->initialization(1, sumCons/np);
  }
  numberEquations=numberEdges+numberNodes;
  x.resize(numberEquations); f.resize(numberEquations);
  for(int i=0;i<numberEdges;++i) x(i)=edges[i]->volumeFlowRate;
  for(int i=0;i<numberNodes;++i) x(numberEdges+i)=nodes[i]->head;
}

//--------------------------------------------------------------
void HydraulicSolver::iterInfo(int iter, double e_mp, double e_p, vector<int> idx)
{
  printf(" iter #%3i/%4i | e_mp=%6.3e | e_p=%6.3e | relax=%5.2f | status changes:%3zu", iter, maxIterationNumber, e_mp, e_p, relaxationFactor, idx.size());
  cout << endl;
}

//--------------------------------------------------------------
void HydraulicSolver::iterInfoDetail()
{   
  printf("\n==========================================================");
  printf("\n   WORSTLY CONVERVGED ELEMENTS    ");
  printf("\n=====================+====================================");
  vector<int> idx;
  vector<double> fs = findMaxValues(f.head(numberEdges), idx, 10, true);
  printf("\n      Edge name      |      f     |  vf [m3/s]  | status |");
  printf("\n=====================+====================================");
  for(int i=0; i<fs.size(); i++)
  {
    printf("\n%20s | %10.3e | %10.3e | %6i |",edges[idx[i]]->name.c_str(), fs[i], x(idx[i]), edges[idx[i]]->status);
  }
  printf("\n=====================+====================================");

  fs = findMaxValues(f.tail(numberNodes), idx, 10, true);
  printf("\n      Node name      |     f    |  p  [m]  ");
  printf("\n=====================+====================================");
  for(int i=0; i<fs.size(); i++)
  {
    printf("\n%20s | %8.3e | %8.3f ",nodes[idx[i]]->name.c_str(), fs[i], x(numberEdges + idx[i]));
  }
  printf("\n=====================+====================================");
  cout << endl;
}

//--------------------------------------------------------------
void HydraulicSolver::listResult()
{
  cout << scientific << setprecision(3) << showpos;
  cout << endl << endl << "RESULTS:";
  for(int i = 0; i < numberEdges; i++){
    printf("\n %-12s:",edges[i]->name.c_str());
    cout << "  mp = " << edges[i]->volumeFlowRate << " kg/s" << "   Q = " << edges[i]->volumeFlowRate << " l/s" << "   v = " << edges[i]->getDoubleProperty("velocity") << " m/s";
  }
  cout << endl << "\t" << "-----------------------------------------------------------------";
  for(int i = 0; i < numberNodes; i++){
    printf("\n %-12s:", nodes[i]->name.c_str());
    cout << "  p = " << nodes[i]->head * 1000. * 9.81 / 1.e5 << " bar" << "     H = " << nodes[i]->head << " m" << "      H+height=" << nodes[i]->head + nodes[i]->geodeticHeight << " m";
  }
  cout << endl << endl;
}

//--------------------------------------------------------------
void HydraulicSolver::checkPumpOperatingPoint()
{
  for(int i=0; i<pumpIndex.size(); i++)
  {
    edges[pumpIndex[i]]->checkPump();
  }
}

//--------------------------------------------------------------
vector<int> HydraulicSolver::edgeStatusUpdate()
{
  SolverTimer timer(timings.status);
  vector<int> changedIndex;
  // checking the pipes with check valves
  for(int i=0; i<pipeCVIndex.size(); i++)
  {
    int idx = std::abs(pipeCVIndex[i]); // index of the pipe with cv in the edges list
    if(edges[idx]->status < 0 || edges[idx]->status_fix) continue;
    int ii = edges[idx]->startNodeIndex;
    int ij = edges[idx]->endNodeIndex;
    int direction=pipeCVDirection.size()==edges.size() ? pipeCVDirection[idx] : 1;
    if(direction<0) std::swap(ii,ij);
    double pi = x(numberEdges + ii);
    double pj = x(numberEdges + ij);
    double hi = nodes[ii]->geodeticHeight;
    double hj = nodes[ij]->geodeticHeight;
    double vf = direction*x(idx);
    int status = edges[idx]->status;

    if(abs(pi+hi - pj-hj) > headTolerance)
    {
      if(pi+hi - pj-hj < -headTolerance)
      {
        edges[idx]->status = 0;
      }
      else if(vf < -volumeFlowRateTolerance)
      {
        edges[idx]->status = 0;
      }
      else
      {
        edges[idx]->status = 1;
      }
    }
    else
    {
      if(vf < -volumeFlowRateTolerance)
      {
        edges[idx]->status = 0;
      }
    }

    if(status != edges[idx]->status)
    {
      changedIndex.push_back(idx);
      if(edges[idx]->status == 0)
      {
        x(idx) = 0.0; // setting new "initial" condition
        closeIsolatedNode(ii);
        closeIsolatedNode(ij); 
      }
      else
      {
        nodes[edges[idx]->startNodeIndex]->status = 1;
        nodes[edges[idx]->endNodeIndex]->status = 1;
      }
    }
  }

  for(int i=0; i<valveIndex.size(); i++)
  {
    int idx = valveIndex[i];
    if(edges[idx]->status < 0 || edges[idx]->status_fix) continue; // index of the valves in the edges list
    int ii = edges[idx]->startNodeIndex;
    int ij = edges[idx]->endNodeIndex;
    double pi = x(numberEdges + ii);
    double pj = x(numberEdges + ij);
    double hi = nodes[ii]->geodeticHeight;
    double hj = nodes[ij]->geodeticHeight;
    double vf = x(idx);
    int old_status = edges[idx]->status;
    double setting = edges[idx]->setting;
    if(edges[idx]->typeCode == 3) // PRV: Pressure Reduction Valve
    {
      if(old_status == 2) // ACTIVE
      {
        if(vf < -volumeFlowRateTolerance)
        {
          edges[idx]->status = 0;
        } 
        else if(pi + hi < setting + hj - headTolerance)// todo: minor loss
        {
          edges[idx]->status = 1;
        }
        else
        {
          edges[idx]->status = 2;
        }
      }
      else if(old_status == 1) // OPEN
      {
        if(vf < -volumeFlowRateTolerance)
        {
          edges[idx]->status = 0;
        } 
        else if(pj + hj > setting + hj + headTolerance)// todo: minor loss
        {
          edges[idx]->status = 2;
        }
        else
        {
          edges[idx]->status = 1;
        }
      }
      else if(old_status == 0) // CLOSED
      {
        if(pi + hi > pj + hj + headTolerance && pi + hi < setting + hj - headTolerance)
        {
          edges[idx]->status = 1;
        }
        else if(pi + hi > pj + hj + headTolerance && pj + hj < setting + hj - headTolerance)
        {
          edges[idx]->status = 2;
        }
        else
        {
          edges[idx]->status = 0;
        }
      }

      if(old_status != edges[idx]->status)
      {
        changedIndex.push_back(idx);
        if(edges[idx]->status == 0)
        {
          x(idx) = 0.0;
          closeIsolatedNode(ii);
          closeIsolatedNode(ij);
        }
        else
        {
          nodes[edges[idx]->startNodeIndex]->status = 1;
          nodes[edges[idx]->endNodeIndex]->status = 1;
          if(edges[idx]->status == 2)
          {
            x(numberEdges + ij) = setting;
          }
        }
      }
    }
    else if(edges[idx]->typeCode == 4) // PSV: Pressure Sustaining Valve
    {
      if(old_status == 2) // ACTIVE
      {
        if(vf < -volumeFlowRateTolerance)
        {
          edges[idx]->status = 0;
        } 
        else if(pj + hj > setting + hi + headTolerance)// todo: minor loss
        {
          edges[idx]->status = 1;
        }
        else
        {
          edges[idx]->status = 2;
        }
      }
      else if(old_status == 1) // OPEN
      {
        if(vf < -volumeFlowRateTolerance)
        {
          edges[idx]->status = 0;
        } 
        else if(pi + hi < setting + hi - headTolerance)// todo: minor loss
        {
          edges[idx]->status = 2;
        }
        else
        {
          edges[idx]->status = 1;
        }
      }
      else if(old_status == 0) // CLOSED
      {
        if(pj + hj > setting + hi + headTolerance && pi + hi > pj + hj + headTolerance)
        {
          edges[idx]->status = 1;
        }
        else if(pi + hi > setting + hi + headTolerance && pi + hi > pj + hj + headTolerance)
        {
          edges[idx]->status = 2;
        }
        else
        {
          edges[idx]->status = 0;
        }
      }

      if(edges[idx]->status != old_status)
      {
        changedIndex.push_back(idx);

        // setting new "initial" condition
        if(edges[idx]->status == 0)
          x(idx) = 0.0; 
        else if(edges[idx]->status == 2)
          x(numberEdges + ii) = setting;
      }
    }
    else if(edges[idx]->typeCode == 6) // FCV: Flow Control Valve
    {
      if(pi + hi - pj - hj < -headTolerance)
      {
        edges[idx]->status = 1; // OPEN
      }
      else if(vf < -volumeFlowRateTolerance)
      {
        edges[idx]->status = 1; // OPEN
      }
      else if(old_status == 1 && vf >= setting)
      {
        edges[idx]->status = 2; // ACTIVE
      }

      if(edges[idx]->status != old_status)
      {
        changedIndex.push_back(idx);
        
        // setting new "initial" condition
        if(edges[idx]->status == 0)
        {
          x(idx) = 0.0; 
          closeIsolatedNode(ii);
          closeIsolatedNode(ij);
        }
        else
        {
          nodes[edges[idx]->startNodeIndex]->status = 1;
          nodes[edges[idx]->endNodeIndex]->status = 1;
          if(edges[idx]->status == 2)
          {
            x(idx) = setting;
          }
        }
      }
    }
  }

  if(printLevel > 1)
  {
    if(changedIndex.size() > 0)
    {
      printf(" ************************************* CHANGE BY HYDRAULICS *************************************\n");
      printf(" |       Edge ID        |   type   | status |  setting   | vf [m3/s]  |   p1 [m]   |    p0 [m]  |\n");
      for(int i=0; i<changedIndex.size(); i++)
      {
        int idx = changedIndex[i];
        printf(" | %-20s | %8s |  %3i   | %10.3e | %10.3e | %10.3e | %10.3e | \n", edges[idx]->name.c_str(), edges[idx]->type.c_str(), edges[idx]->status, edges[idx]->setting, x(idx), x(numberEdges + edges[idx]->endNodeIndex), x(numberEdges + edges[idx]->startNodeIndex));
      }
      cout << endl;
    }
  }

  return changedIndex;
}

//--------------------------------------------------------------
void HydraulicSolver::closeIsolatedNode(int idx)
{
  int n_in = nodes[idx]->edgeIn.size();
  int n_out = nodes[idx]->edgeOut.size();
  bool node_active = false;

  for(int i=0; i<n_in; i++)
  {
    if(edges[nodes[idx]->edgeIn[i]]->status >= 1)
      node_active += true;
  }
  for(int i=0; i<n_out; i++)
  {
    if(edges[nodes[idx]->edgeOut[i]]->status >= 1)
      node_active += true;
  }

  if(node_active)
    nodes[idx]->status = 1;
  else
    nodes[idx]->status = 0;
}

//--------------------------------------------------------------
void HydraulicSolver::checkJacobianMatrix()
{
  bool ok = true;
  for(int i=0; i<jacobianMatrix.cols(); i++)
  {
    if(jacobianMatrix.col(i).norm() == 0)
    {
      ok = false;
      cout << "!WARNING! There are only zeros in col " << i;
      if(i<numberEdges)
        cout << "  edge name: " << edges[i]->name << endl;
      else
        cout << "  node name: " << nodes[i-numberEdges]->name << endl;
    }
  }

  if(ok)
    cout << endl << " There is no column in the jacobianMatrix with zero norm. " << endl;
  else
    exit(-1);
}


//--------------------------------------------------------------
void HydraulicSolver::addNewPipe(string name, string nodeFrom, string nodeTo, double density, double length, double diameter, double roughness, double volumeFlowRate, bool isCheckVavle, int frictionModel, double relativeViscosity)
{
  edges.push_back(new Pipe(name, nodeFrom, nodeTo, density, length, diameter, roughness, volumeFlowRate, isCheckVavle, frictionModel, relativeViscosity));
  cout << "nodeFrom: " << nodeFrom << endl;
  numberNodes = nodes.size();
  numberEdges = edges.size();
  numberEquations = numberEdges + numberNodes;
  
  buildSystem();
  buildIndexing();

  int n=edges.size();
  edges[n-1]->startHeight = nodes[edges[n-1]->startNodeIndex]->geodeticHeight;
  edges[n-1]->endHeight = nodes[edges[n-1]->endNodeIndex]->geodeticHeight;

  // giving initial values to head and volume flow rates
  initialization();

  // resizing Eigen vectors
  x.resize(numberEquations);
  f.resize(numberEquations);

  // Setting initial conditions to x vector
  for(int i=0; i<numberEdges; i++)
    x(i) = edges[i]->volumeFlowRate;
  for(int i=0; i<numberNodes; i++)
    x(numberEdges + i) = nodes[i]->head;

  buildJacobian(); // building the Jacobian matrix
}

//--------------------------------------------------------------
void HydraulicSolver::addNewISOValves(vector<string> valveName, vector<string> pipeName, vector<bool> isStart, double density, vector<double> referenceCrossSection, double volumeFlowRate)
{ 
  vector<int> pipeISO;
  for(unsigned int i=0; i<pipeName.size(); i++)
  {
    int pi = edgeIDtoIndex(pipeName[i]); // pipe index
    pipeISO.push_back(pi);
  }

  addNewISOValves(valveName, pipeISO, isStart, density, referenceCrossSection, volumeFlowRate);
}

//--------------------------------------------------------------
void HydraulicSolver::addNewISOValves(vector<string> valveName, vector<int> pipeISO, vector<bool> isStart, double density, vector<double> referenceCrossSection, double volumeFlowRate)
{

  for(unsigned int i=0; i<valveName.size(); i++)
  {
    int pi = pipeISO[i]; // pipe index
    int ns = nodeIDtoIndex(edges[pi]->startNodeName); // start node index
    int ne = nodeIDtoIndex(edges[pi]->endNodeName); // end node index
    double x = (nodes[ns]->xPosition + nodes[ne]->xPosition)*.5; // coordinates of additional node
    double y = (nodes[ns]->yPosition + nodes[ne]->yPosition)*.5;
    string newNode = valveName[i] + "_N";
    if(isStart[i])
    {
      string sn = edges[pi]->startNodeName;
      edges[pi]->startNodeName = newNode;
      nodes.push_back(new Node(newNode, x, y, edges[pi]->startHeight, 0.0, 0.0, density));
      edges.push_back(new ValveISO(valveName[i], sn, newNode, density, referenceCrossSection[i], volumeFlowRate));
      int n=edges.size();
      edges[n-1]->startHeight = edges[pi]->startHeight;
      edges[n-1]->endHeight = edges[pi]->startHeight;
      numberEdges++;
      numberNodes++;
    }
    else
    {
      string en = edges[pi]->endNodeName;
      edges[pi]->endNodeName = newNode;
      nodes.push_back(new Node(newNode, x, y, edges[pi]->endHeight, 0.0, 0.0, density));
      edges.push_back(new ValveISO(valveName[i], en, newNode, density, referenceCrossSection[i], volumeFlowRate));
      int n=edges.size();
      edges[n-1]->startHeight = edges[pi]->endHeight;
      edges[n-1]->endHeight = edges[pi]->endHeight;
      numberEdges++;
      numberNodes++;
    }
  }

  numberEquations = numberEdges + numberNodes;

  buildSystem();
  buildIndexing();

  // giving initial values to head and volume flow rates
  initialization();

  // resizing Eigen vectors
  x.resize(numberEquations);
  f.resize(numberEquations);

  // Setting initial conditions to x vector
  for(int i=0; i<numberEdges; i++)
    x(i) = edges[i]->volumeFlowRate;
  for(int i=0; i<numberNodes; i++)
    x(numberEdges + i) = nodes[i]->head;

  buildJacobian(); // building the Jacobian matrix
}
//--------------------------------------------------------------
void HydraulicSolver::addNewPRVValves(vector<string> valveName, vector<string> pipeName, vector<bool> isStart, double density, vector<double> referenceCrossSection, vector<double> PRVSetting, vector<double> Losses, double volumeFlowRate)
{ 
  vector<int> pipeISO;
  for(unsigned int i=0; i<pipeName.size(); i++)
  {
    int pi = edgeIDtoIndex(pipeName[i]); // pipe index
    pipeISO.push_back(pi);
  }

  addNewPRVValves(valveName, pipeISO, isStart, density, referenceCrossSection, PRVSetting, Losses, volumeFlowRate);
}

//--------------------------------------------------------------
void HydraulicSolver::addNewPRVValves(vector<string> valveName, vector<int> pipeISO, vector<bool> isStart, double density, vector<double> referenceCrossSection, vector<double> PRVSetting, vector<double> Losses, double volumeFlowRate)
{

  for(unsigned int i=0; i<valveName.size(); i++)
  {
    int pi = pipeISO[i]; // pipe index
    int ns = nodeIDtoIndex(edges[pi]->startNodeName); // start node index
    int ne = nodeIDtoIndex(edges[pi]->endNodeName); // end node index
    double x = (nodes[ns]->xPosition + nodes[ne]->xPosition)*.5; // coordinates of additional node
    double y = (nodes[ns]->yPosition + nodes[ne]->yPosition)*.5;
    string newNode = valveName[i] + "_N";
    if(isStart[i])
    {
      string sn = edges[pi]->startNodeName;
      edges[pi]->startNodeName = newNode;
      nodes.push_back(new Node(newNode, x, y, edges[pi]->startHeight, 0.0, 0.0, density));
      if (edges[pi]->getEdgeDoubleProperty("velocity") > 0)
      {
        edges.push_back(new ValvePRV(valveName[i], sn, newNode, density, referenceCrossSection[i], PRVSetting[i], Losses[i], volumeFlowRate));
      }
      else
      {
        edges.push_back(new ValvePRV(valveName[i], newNode, sn, density, referenceCrossSection[i], PRVSetting[i], Losses[i], volumeFlowRate));
      }
      int n=edges.size();
      edges[n-1]->startHeight = edges[pi]->startHeight;
      edges[n-1]->endHeight = edges[pi]->startHeight;
      numberEdges++;
      numberNodes++;
    }
    else
    {
      string en = edges[pi]->endNodeName;
      edges[pi]->endNodeName = newNode;
      nodes.push_back(new Node(newNode, x, y, edges[pi]->endHeight, 0.0, 0.0, density));
      if (edges[pi]->getEdgeDoubleProperty("velocity") > 0)
      {
        edges.push_back(new ValvePRV(valveName[i], en, newNode, density, referenceCrossSection[i], PRVSetting[i], Losses[i], volumeFlowRate));
      }
      else
      {
        edges.push_back(new ValvePRV(valveName[i], newNode, en, density, referenceCrossSection[i], PRVSetting[i], Losses[i], volumeFlowRate));
      }
      int n=edges.size();
      edges[n-1]->startHeight = edges[pi]->endHeight;
      edges[n-1]->endHeight = edges[pi]->endHeight;
      numberEdges++;
      numberNodes++;
    }
  }

  numberEquations = numberEdges + numberNodes;

  buildSystem();
  buildIndexing();

  // giving initial values to head and volume flow rates
  initialization();

  // resizing Eigen vectors
  x.resize(numberEquations);
  f.resize(numberEquations);

  // Setting initial conditions to x vector
  for(int i=0; i<numberEdges; i++)
    x(i) = edges[i]->volumeFlowRate;
  for(int i=0; i<numberNodes; i++)
    x(numberEdges + i) = nodes[i]->head;

  buildJacobian(); // building the Jacobian matrix
}
//--------------------------------------------------------------
void HydraulicSolver::addNewPressurePoint(string name, double referenceCrossSection, string startNodeName, double density, double head, double totalHead, double volumeFlowRate)
{
  edges.push_back(new PressurePoint(name, referenceCrossSection, startNodeName, density, head, totalHead, volumeFlowRate));

  numberNodes = nodes.size();
  numberEdges = edges.size();
  numberEquations = numberEdges + numberNodes;
  
  buildSystem();
  buildIndexing();
  int n=edges.size();
  edges[n-1]->startHeight = nodes[edges[n-1]->startNodeIndex]->geodeticHeight;
  //edges[n-1]->endHeight = nodes[edges[n-1]->endNodeIndex]->geodeticHeight;
  cout <<  " megvan44 " << endl;

  // giving initial values to head and volume flow rates
  initialization();

  // resizing Eigen vectors
  x.resize(numberEquations);
  f.resize(numberEquations);

  // Setting initial conditions to x vector
  for(int i=0; i<numberEdges; i++)
    x(i) = edges[i]->volumeFlowRate;
  for(int i=0; i<numberNodes; i++)
    x(numberEdges + i) = nodes[i]->head;

  buildJacobian(); // building the Jacobian matrix
}

//--------------------------------------------------------------
void HydraulicSolver::deleteISOValves(vector<string> valveName)
{
  vector<int> valveIndex;
  for(unsigned int i=0; i<valveName.size(); i++)
  { 
    int idx = edgeIDtoIndex(valveName[i]);
    valveIndex.push_back(idx);
  }

  deleteISOValves(valveIndex);
}

//--------------------------------------------------------------
void HydraulicSolver::deleteISOValves(vector<int> valveIndex)
{
  if(valveIndex.empty()) return;
  vector<int> parent(numberNodes); std::iota(parent.begin(),parent.end(),0);
  auto root=[&](int n){while(parent[n]!=n){parent[n]=parent[parent[n]];n=parent[n];}return n;};
  vector<bool> remove(numberEdges,false);
  for(int idx:valveIndex) {
    if(idx<0 || idx>=numberEdges || (edges[idx]->typeCode!=9 && edges[idx]->typeCode!=3))
      throw std::invalid_argument("Only existing ISO/PRV valves can be contracted");
    remove[idx]=true;
    int from=root(edges[idx]->startNodeIndex),to=root(edges[idx]->endNodeIndex);
    if(from!=to) parent[to]=from;
  }
  for(int i=0;i<numberNodes;++i) if(root(i)!=i) {
    if(nodes[i]->demand!=0. || std::any_of(nodes[i]->vDemand.begin(),nodes[i]->vDemand.end(),[](double d){return d!=0.;}))
      throw std::invalid_argument("Cannot contract a demanded node; retain it explicitly");
    if(std::abs(nodes[i]->geodeticHeight-nodes[root(i)]->geodeticHeight)>1e-8)
      throw std::invalid_argument("Cannot contract valve endpoints at different elevations");
  }
  vector<Edge*> keptEdges;
  for(int i=0;i<numberEdges;++i) {
    Edge* e=edges[i];
    if(remove[i]) {delete e;continue;}
    int from=root(e->startNodeIndex);
    e->startNodeName=nodes[from]->name; e->startHeight=nodes[from]->geodeticHeight;
    if(e->numberNode==2) {
      int to=root(e->endNodeIndex);
      e->endNodeName=nodes[to]->name; e->endHeight=nodes[to]->geodeticHeight;
    }
    keptEdges.push_back(e);
  }
  edges.swap(keptEdges);
  vector<Node*> keptNodes;
  for(int i=0;i<numberNodes;++i) {if(root(i)==i) keptNodes.push_back(nodes[i]);else delete nodes[i];}
  nodes.swap(keptNodes);
  numberNodes=nodes.size(); numberEdges=edges.size();
  buildSystem();buildIndexing();initialization();buildJacobian();
}
//--------------------------------------------------------------
void HydraulicSolver::deletePRVValves(vector<string> valveName)
{
  vector<int> valveIndex;
  for(unsigned int i=0; i<valveName.size(); i++)
  { 
    int idx = edgeIDtoIndex(valveName[i]);
    valveIndex.push_back(idx);
  }

  deleteISOValves(valveIndex);
}

//--------------------------------------------------------------
void HydraulicSolver::deletePRVValves(vector<int> valveIndex)
{
  deleteISOValves(valveIndex);
}
HydraulicSolver::HydraulicState HydraulicSolver::captureState() const {
  SolverTimer timer(timings.stateCopy);
  HydraulicState s; s.checkValves=pipeCVIndex;s.checkDirections=pipeCVDirection;s.unknowns=x; s.pressureDemand=isPressureDemand; s.leakage=isLeakage;
  for(auto n:nodes) s.nodes.push_back(n->captureHydraulicState());
  for(auto e:edges) {s.status.push_back(e->status);s.flows.push_back(e->volumeFlowRate);s.settings.push_back(e->setting);}
  for(int i:presIndex) s.sourceHeads.push_back(edges[i]->getDoubleProperty("head"));
  for(int i:poolIndex) s.poolLevels.push_back(edges[i]->getDoubleProperty("waterLevel"));
  return s;
}
void HydraulicSolver::restoreState(const HydraulicState& s) {
  if(s.nodes.size()!=nodes.size() || s.status.size()!=edges.size()) throw std::invalid_argument("State topology mismatch");
  SolverTimer timer(timings.stateCopy);
  pipeCVIndex=s.checkValves;pipeCVDirection=s.checkDirections;
  x=s.unknowns;isPressureDemand=s.pressureDemand;isLeakage=s.leakage;
  for(size_t i=0;i<nodes.size();++i) nodes[i]->restoreHydraulicState(s.nodes[i]);
  for(size_t i=0;i<edges.size();++i) {edges[i]->status=s.status[i];edges[i]->volumeFlowRate=s.flows[i];edges[i]->setting=s.settings[i];}
  for(size_t i=0;i<presIndex.size();++i) edges[presIndex[i]]->setDoubleProperty("head",s.sourceHeads[i]);
  for(size_t i=0;i<poolIndex.size();++i) edges[poolIndex[i]]->setDoubleProperty("waterLevel",s.poolLevels[i]);
}

void HydraulicSolver::cacheJacobianOffsets() {
  auto offset=[&](int row,int column) {
    int begin=jacobianMatrix.outerIndexPtr()[column],end=jacobianMatrix.outerIndexPtr()[column+1];
    const int* rows=jacobianMatrix.innerIndexPtr();
    const int* found=std::lower_bound(rows+begin,rows+end,row);
    if(found==rows+end || *found!=row) throw std::logic_error("Jacobian structural entry missing");
    return int(found-rows);
  };
  edgeStartValue.resize(numberEdges);edgeEndValue.assign(numberEdges,-1);edgeFlowValue.resize(numberEdges);
  nodePressureValue.resize(numberNodes);nodeFlowValues.resize(numberNodes);
  for(int i=0;i<numberEdges;++i) {
    edgeStartValue[i]=offset(i,numberEdges+edges[i]->startNodeIndex);
    if(edges[i]->numberNode==2) edgeEndValue[i]=offset(i,numberEdges+edges[i]->endNodeIndex);
    edgeFlowValue[i]=offset(i,i);
  }
  for(int i=0;i<numberNodes;++i) {
    nodePressureValue[i]=offset(numberEdges+i,numberEdges+i);
    auto& flow=nodeFlowValues[i];flow.clear();
    for(int edge:nodes[i]->edgeIn) flow.push_back(offset(numberEdges+i,edge));
    for(int edge:nodes[i]->edgeOut) flow.push_back(offset(numberEdges+i,edge));
  }
}
