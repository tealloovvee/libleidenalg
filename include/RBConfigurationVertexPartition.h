#ifndef RBCONFIGURATIONVERTEXPARTITION_H
#define RBCONFIGURATIONVERTEXPARTITION_H

#include <cstddef>
#include <vector>

#include "GraphHelper.h"
#include "LinearResolutionParameterVertexPartition.h"

class LIBLEIDENALG_EXPORT RBConfigurationVertexPartition : public LinearResolutionParameterVertexPartition
{
public:
  RBConfigurationVertexPartition(Graph* graph, std::vector<size_t> const& membership, double resolution_parameter);

  RBConfigurationVertexPartition(Graph* graph, std::vector<size_t> const& membership);

  RBConfigurationVertexPartition(Graph* graph, double resolution_parameter);

  RBConfigurationVertexPartition(Graph* graph);

  virtual ~RBConfigurationVertexPartition();

  virtual RBConfigurationVertexPartition* create(Graph* graph);

  virtual RBConfigurationVertexPartition* create(Graph* graph, std::vector<size_t> const& membership);

  virtual double diff_move(size_t v, size_t new_comm);

  virtual double quality(double resolution_parameter);
};

#endif // RBCONFIGURATIONVERTEXPARTITION_H
