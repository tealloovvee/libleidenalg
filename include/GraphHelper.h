#ifndef GRAPHHELPER_H
#define GRAPHHELPER_H

#include "libleidenalg_export.h"

#include <cstddef>
#include <utility>
#include <vector>

#include <igraph/igraph.h>

class MutableVertexPartition;

std::vector<size_t> range(size_t n);

inline bool orderCSize(const size_t* A, const size_t* B)
{
  if (A[1] == B[1])
  {
    if (A[2] == B[2])
    {
      return A[0] < B[0];
    }
    return A[2] > B[2];
  }
  return A[1] > B[1];
}

void shuffle(std::vector<size_t>& v, igraph_rng_t* rng);

double KL(double q, double p);

double KLL(double q, double p);

class Exception : public std::exception
{
public:
  explicit Exception(const char* str) : _str(str)
  {
  }

  const char* what() const noexcept override
  {
    return _str;
  }

private:
  const char* _str;
};

inline size_t get_random_int(size_t from, size_t to, igraph_rng_t* rng)
{
  return igraph_rng_get_integer(rng, from, to);
};


class LIBLEIDENALG_EXPORT Graph
{
public:
  // deprecated
  Graph(igraph_t* graph,
        std::vector<double> edge_weights,
        std::vector<double> node_sizes,
        std::vector<double> node_self_weights,
        int correct_self_loops);

  Graph(igraph_t* graph,
        std::vector<double> edge_weights,
        std::vector<double> node_sizes,
        std::vector<double> node_self_weights,
        bool correct_self_loops);

  Graph(igraph_t* graph,
        std::vector<double> edge_weights,
        std::vector<double> node_sizes,
        std::vector<double> node_self_weights);

  // deprecated
  Graph(igraph_t* graph, std::vector<double> edge_weights, std::vector<double> node_sizes, int correct_self_loops);

  Graph(igraph_t* graph, std::vector<double> edge_weights, std::vector<double> node_sizes, bool correct_self_loops);

  Graph(igraph_t* graph, std::vector<double> edge_weights, std::vector<double> node_sizes);

  Graph(igraph_t* graph, std::vector<double> data_vector, bool correct_self_loops, bool is_edge_weights);

  Graph(igraph_t* graph, std::vector<double> data_vector, bool is_edge_weights);

  // deprecated
  Graph(igraph_t* graph, int correct_self_loops);

  Graph(igraph_t* graph, bool correct_self_loops);

  explicit Graph(igraph_t* graph);

  ~Graph();

  Graph(Graph const& other);

  Graph& operator=(Graph const& other);

  Graph(Graph&& other) noexcept;

  Graph& operator=(Graph&& other) noexcept;

  // deprecated
  static Graph* GraphFromEdgeWeights(igraph_t* graph, std::vector<double> edge_weights, int correct_self_loops);

  // deprecated
  static Graph* GraphFromEdgeWeights(igraph_t* graph, std::vector<double> edge_weights);

  // deprecated
  static Graph* GraphFromNodeSizes(igraph_t* graph, std::vector<double> node_sizes, int correct_self_loops);

  // deprecated
  static Graph* GraphFromNodeSizes(igraph_t* graph, std::vector<double> node_sizes);

  bool has_self_loops() const
  {
    igraph_bool_t has_self_loops;
    igraph_has_loop(_graph, &has_self_loops);
    return static_cast<bool>(has_self_loops);
  }

  double possible_edges() const
  {
    return possible_edges(static_cast<double>(igraph_vcount(_graph)));
  }

  double possible_edges(double n) const;

  std::vector<size_t> const& get_neighbour_edges(size_t v, igraph_neimode_t mode);

  std::vector<size_t> const& get_neighbours(size_t v, igraph_neimode_t mode);

  size_t get_random_neighbour(size_t v, igraph_neimode_t mode, igraph_rng_t* rng) const;

  size_t get_random_node(igraph_rng_t* rng) const
  {
    return static_cast<size_t>(igraph_rng_get_integer(rng, 0, igraph_vcount(_graph) - 1));
  };

  const igraph_t* get_igraph() const
  {
    return _graph;
  };

  size_t vcount() const
  {
    return igraph_vcount(_graph);
  };

  size_t ecount() const
  {
    return igraph_ecount(_graph);
  };

  double total_weight() const
  {
    return _total_weight;
  };

  double total_size() const
  {
    return _total_size;
  };

  bool is_directed() const
  {
    return _is_directed;
  };

  double density() const
  {
    return _density;
  };

  bool correct_self_loops() const
  {
    return _correct_self_loops;
  };

  // deprecated
  static constexpr bool is_weighted()
  {
    return true;
  };

  double edge_weight(size_t e) const
  {
#ifdef DEBUG
    if (e >= _edge_weights.size())
      throw Exception("Edges outside of range of edge weights.");
#endif
    return _edge_weights[e];
  };

  void edge(size_t eid, size_t& from, size_t& to) const
  {
    from = IGRAPH_FROM(_graph, eid);
    to = IGRAPH_TO(_graph, eid);
  }

  // deprecated
  std::vector<size_t> edge(size_t e) const
  {
    std::vector<size_t> edge(2);
    edge[0] = IGRAPH_FROM(_graph, e);
    edge[1] = IGRAPH_TO(_graph, e);
    return edge;
  }

  std::pair<size_t, size_t> edge_pair(size_t e) const
  {
    return {IGRAPH_FROM(_graph, e), IGRAPH_TO(_graph, e)};
  }

  double node_size(size_t v) const
  {
    return _node_sizes[v];
  };

  double node_self_weight(size_t v) const
  {
    return _node_self_weights[v];
  };

  size_t degree(size_t v, igraph_neimode_t mode) const
  {
    if (mode == IGRAPH_IN || !_is_directed)
    {
      return _degree_in[v];
    }
    if (mode == IGRAPH_OUT)
    {
      return _degree_out[v];
    }
    if (mode == IGRAPH_ALL)
    {
      return _degree_all[v];
    }
    throw Exception("Incorrect mode specified.");
  };

  double strength(size_t v, igraph_neimode_t mode) const
  {
    if (mode == IGRAPH_IN || !_is_directed)
    {
      return _strength_in[v];
    }
    if (mode == IGRAPH_OUT)
    {
      return _strength_out[v];
    }
    throw Exception("Incorrect mode specified.");
  };

  Graph* collapse_graph(MutableVertexPartition* partition);

protected:
  bool _owns_graph = false;

  const igraph_t* _graph;

  void init_inclist_adjlist();
  void destroy_inclist_adjlist();
  void nullify_inclist_adjlist();
  /* We use lazy inclist and adjlist so that we can easily get whatever
   * we need, without needing additional memory.
   */
  igraph_lazy_inclist_t _inclist_in;
  igraph_lazy_inclist_t _inclist_out;
  igraph_lazy_inclist_t _inclist_all;

  igraph_lazy_adjlist_t _adjlist_in;
  igraph_lazy_adjlist_t _adjlist_out;
  igraph_lazy_adjlist_t _adjlist_all;

  // Utility variables to easily access the strength of each node
  std::vector<double> _strength_in;
  std::vector<double> _strength_out;

  std::vector<size_t> _degree_in;
  std::vector<size_t> _degree_out;
  std::vector<size_t> _degree_all;

  std::vector<double> _edge_weights;      // Used for the weight of the edges.
  std::vector<double> _node_sizes;        // Used for the size of the nodes.
  std::vector<double> _node_self_weights; // Used for the self weight of the nodes.

  std::vector<size_t> _cached_neighs_from;
  size_t _current_node_cache_neigh_from;
  std::vector<size_t> _cached_neighs_to;
  size_t _current_node_cache_neigh_to;
  std::vector<size_t> _cached_neighs_all;
  size_t _current_node_cache_neigh_all;

  std::vector<size_t> _cached_neigh_edges_from;
  size_t _current_node_cache_neigh_edges_from;
  std::vector<size_t> _cached_neigh_edges_to;
  size_t _current_node_cache_neigh_edges_to;
  std::vector<size_t> _cached_neigh_edges_all;
  size_t _current_node_cache_neigh_edges_all;

  double _total_weight = 0.0;
  double _total_size = 0.0;
  bool _is_directed;

  bool _correct_self_loops;
  double _density;

  void set_edge_weight()
  {
    _edge_weights.assign(igraph_ecount(_graph), 1.0);
  }

  void set_edge_weight(std::vector<double>&& edge_weights)
  {
    if (edge_weights.size() != igraph_ecount(_graph))
    {
      throw Exception("Edge weights vector inconsistent length with the edge count of the graph.");
    }
    _edge_weights = std::move(edge_weights);
  }

  void set_node_size()
  {
    _node_sizes.assign(igraph_vcount(_graph), 1.0);
  }

  void set_node_size(std::vector<double>&& node_sizes)
  {
    if (node_sizes.size() != igraph_vcount(_graph))
    {
      throw Exception("Node size vector inconsistent length with the vertex count of the graph.");
    }
    _node_sizes = std::move(node_sizes);
  }

  void set_self_weights();

  void set_self_weights(std::vector<double>&& node_self_weights)
  {
    if (node_self_weights.size() != igraph_vcount(_graph))
    {
      throw Exception("Node self weights vector inconsistent length with the vertex count of the graph.");
    }
    _node_self_weights = std::move(node_self_weights);
  }

  void init_admin();
};

#endif // GRAPHHELPER_H
