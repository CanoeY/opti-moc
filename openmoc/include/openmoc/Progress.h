#ifndef PROGRESS_H_
#define PROGRESS_H_


#ifdef __cplusplus
#include <math.h>
#include <map>
#include <vector>
#include <string>
#include <iostream>
#include <sstream>
#include <stdlib.h>
#include <stdio.h>
#include <string>
#include <iomanip>
#include <omp.h>
#include "openmoc/log.h"
#endif

#ifdef MPIx
#include <mpi.h>
#endif
namespace openmoc {

class Geometry;

class Progress {

private:

  std::string _name;
  long _counter;
  long _num_iterations;
  int _curr_interval;
  std::vector<long> _intervals;
  Geometry* _geometry;
  bool _mpi_comm;

public:
  Progress(long num_iterations, std::string name, double interval=0.1,
           Geometry* geometry=NULL, bool mpi_comm=false);
  virtual ~Progress();

  /* Worker functions */
  void incrementCounter();
  void reset();
};

} /* namespace openmoc */
#endif /* PROGRESS_H_ */
