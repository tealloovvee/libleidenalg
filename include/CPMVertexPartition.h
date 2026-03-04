#ifndef CPMVERTEXPARTITION_H
#define CPMVERTEXPARTITION_H

#include <cstddef>
#include <vector>

#include "GraphHelper.h"
#include "LinearResolutionParameterVertexPartition.h"

class LIBLEIDENALG_EXPORT CPMVertexPartition : public LinearResolutionParameterVertexPartition
{
public:
  CPMVertexPartition(Graph* graph, std::vector<size_t> membership, double resolution_parameter);

  CPMVertexPartition(Graph* graph, std::vector<size_t> membership);

  CPMVertexPartition(Graph* graph, double resolution_parameter);

  CPMVertexPartition(Graph* graph);

  virtual ~CPMVertexPartition();

  virtual CPMVertexPartition* create(Graph* graph);

  virtual CPMVertexPartition* create(Graph* graph, std::vector<size_t> const& membership);

  virtual double diff_move(size_t v, size_t new_comm);

  virtual double quality(double resolution_parameter);
};

#endif // CPMVERTEXPARTITION_H
