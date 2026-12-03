#ifndef SOLVER_DIAGNOSTICS_H
#define SOLVER_DIAGNOSTICS_H
#include <chrono>
struct SolverTimings {
 double loading=0,indexing=0,symbolic=0,assembly=0,factorization=0,backsolve=0,status=0,hydraulics=0,segments=0,shutdown=0,vulnerability=0,stateCopy=0;
 unsigned long solves=0,iterations=0,failures=0;
};
struct SolverTimer {
 double &total; std::chrono::steady_clock::time_point start;
 explicit SolverTimer(double &v):total(v),start(std::chrono::steady_clock::now()){}
 ~SolverTimer(){total+=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();}
};
#endif
