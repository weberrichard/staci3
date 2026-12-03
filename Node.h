/*===================================================================*\
                                  Node
                            ---------------

  Node class for organizing every Node property and function.
  Staci has a vector<Node*> type variable, called nodes.
 
  staci3 is using Eigen, see http://eigen.tuxfamily.org

    staci3
    Cs. Hos, R. Weber, T. Huzsvar
    https://github.com/weberrichard/staci3
\*==================================================================*/

#ifndef NODE_H
#define NODE_H

#include <iostream>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <vector>
#include <cmath>
#include <ctime>
#include <stdlib.h>
#include <stdio.h>

#include </usr/include/eigen3/Eigen/Eigen>

using namespace std;
using namespace Eigen;

class Node
{
public:
  struct HydraulicState { double head,demand,consumption,consumptionPercent,leakage; int status; };
  HydraulicState captureHydraulicState() const { return {head,demand,consumption,consumptionPercent,leakageAmount,status}; }
  void restoreHydraulicState(const HydraulicState& s) {
    head=s.head;demand=s.demand;consumption=s.consumption;consumptionPercent=s.consumptionPercent;leakageAmount=s.leakage;status=s.status;
  }
  /// Containing the INgoing and OUTgoing edges, important to create the equation system
  vector<int> edgeIn;
  vector<int> edgeOut;

  Node(const string a_name, const double a_xPosition, const double a_yPosition, const double a_geodeticHeight, const double a_demand, const double a_pressure, const double a_density);
  ~Node();

  /// Giving initial values for pressure
  void initialization(int mode, double value);

  // In case of pressure dependent demands, df/dx i.e. dd/dp is not zero
  double function(const VectorXd &pq, bool isPressureDemand, VectorXd &fDer);

  // In case of pressure dependent leakage, df/dx i.e. d(d+L)/dp is not zero
  double function(const VectorXd &pq, bool isPressureDemand, bool isLeakage, VectorXd &fDer);

  // Getting the consumption in case of pressure dependent consumption
  double getConsumption(double head);

  // Calculating the function derivative with respect to the parameter for sensitivity calculation
  double functionParameterDerivative(bool isPressureDemand);

  // Calculating the function derivative with respect to the parameter for sensitivity calculation
  double functionParameterDerivative(bool isPressureDemand, bool isLeakage);

  /// Setting a certain node double property
  /// demand|head|pressure|density|height|xPosition|yPosition|user1|user2
  void setProperty(string mit, double value);

  /// Getting a certain node double property
  /// demand|head|pressure|density|height|xPosition|yPosition|user1|user2
  double getProperty(string mit);

  void appendTimeSeries(string prop, double value);

  vector<double> getTimeSeries(string prop);

  // saving timeseries results
  void saveTimeResult(string folderName, string hUnit, string qUnit);

  /// Printing basic information about the node to console and log file
  string info(bool check_if_lonely);

  /// If every connecting edges are closed, then the node will be as well, basically closed if edgeIn.size() + edgeOut.size() is zero
  //bool isClosed = false;
  int status = 1;

  // [m] for series calculations
  vector<double> vectorHead;
  // [m3/s] actual served water in time
  vector<double> vectorConsumption;
  // [-] status of the nodes, 1: open, 0: closed
  vector<int> vectorStatus;
  // [m3/s] leakage
  vector<double> vectorLeakage;
  vector<double> vectorDemand;

  // [l/s] for series calculations, node can have multiple demand with different pattern
  vector<double> vDemand;
  // patterns for series calculations
  vector<string> vectorPatternID;
  vector<int> vectorPatternIndex;

  string name;
  double head;
  double density;
  double xPosition, yPosition;
  double geodeticHeight;
  double demand; // independent from pressure, however it can be varying in time
  int segment=-1; // the node takes place in which segment
  int DMAZone=-1; // the node takes place in which DMA zone
  double pdExponent = 2.5, pdDesiredPressure = 10., pdMinPressure = 0.; // in case of pressure dependent consumptions
  double leakageExponent = 1.18, leakageConstant = 1., leakageMinPressure = 10.; // in case of leakage modelling //For Balf 0.00000003
  double userOutput;

  // Quality timeseries
  vector <double> TS;

  // quality variables
  vector <double> waterAge;
  vector <double> chlorineConcentration;

  // biofilm variables
  vector <double> microbesWater;
  vector <double> microbesWall;
  vector <double> substratWater;
  vector <double> substratWall;

private:
  double consumption = 0.0; // in case of presure dependent demands consumption can be smaller than demand
  double consumptionPercent = 0.0; // consumption/demand*100 [%]
  double leakageAmount = 0.0; //amount of leakage [m3/s]
};
#endif