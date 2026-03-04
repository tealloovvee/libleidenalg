#ifndef SURPRISEVERTEXPARTITION_H
#define SURPRISEVERTEXPARTITION_H

#include <cstddef>
#include <vector>

#include "GraphHelper.h"
#include "MutableVertexPartition.h"

class LIBLEIDENALG_EXPORT SurpriseVertexPartition : public MutableVertexPartition
{
public:
  SurpriseVertexPartition(Graph* graph, std::vector<size_t> const& membership);

  SurpriseVertexPartition(Graph* graph, SurpriseVertexPartition* partition);

  SurpriseVertexPartition(Graph* graph);

  virtual ~SurpriseVertexPartition();

  virtual SurpriseVertexPartition* create(Graph* graph);

  virtual SurpriseVertexPartition* create(Graph* graph, std::vector<size_t> const& membership);

  virtual double diff_move(size_t v, size_t new_comm);

  virtual double quality();
};

#endif // SURPRISEVERTEXPARTITION_H
