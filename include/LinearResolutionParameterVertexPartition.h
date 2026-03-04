#ifndef LINEARRESOLUTIONPARAMETERVERTEXPARTITION_H
#define LINEARRESOLUTIONPARAMETERVERTEXPARTITION_H

#include <cstddef>
#include <vector>

#include "GraphHelper.h"
#include "ResolutionParameterVertexPartition.h"

class LIBLEIDENALG_EXPORT LinearResolutionParameterVertexPartition : public ResolutionParameterVertexPartition
{
public:
  LinearResolutionParameterVertexPartition(Graph* graph, std::vector<size_t> membership, double resolution_parameter);

  LinearResolutionParameterVertexPartition(Graph* graph, std::vector<size_t> membership);

  LinearResolutionParameterVertexPartition(Graph* graph, double resolution_parameter);

  LinearResolutionParameterVertexPartition(Graph* graph);

  virtual ~LinearResolutionParameterVertexPartition();
};

#endif // RESOLUTIONPARAMETERVERTEXPARTITION_H
