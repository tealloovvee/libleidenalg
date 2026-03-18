#include "GraphHelper.h"

#include <cmath>
#include <numeric>

#include "MutableVertexPartition.h"

using std::vector;

#ifdef DEBUG
#include <iostream>
using std::cerr;
using std::endl;
#endif

vector<size_t> range(size_t n)
{
  vector<size_t> range_vec(n);
  for (size_t i = 0; i < n; ++i)
  {
    range_vec[i] = i;
  }
  return range_vec;
}

void shuffle(vector<size_t>& v, igraph_rng_t* rng)
{
  const size_t n = v.size();
  if (n == 0)
  {
    return;
  }
  for (size_t idx = n - 1; idx > 0; --idx)
  {
    std::swap(v[idx], v[get_random_int(0, idx, rng)]);
  }
}

/****************************************************************************
  The binary Kullback-Leibler divergence.
****************************************************************************/
double KL(double q, double p)
{
  double KL = 0.0;
  if (q > 0.0 && p > 0.0)
  {
    KL += q * log(q / p);
  }
  if (q < 1.0 && p < 1.0)
  {
    KL += (1.0 - q) * log((1.0 - q) / (1.0 - p));
  }
  return KL;
}

double KLL(double q, double p)
{
  double KL = 0.0;
  if (q > 0.0 && p > 0.0)
  {
    KL += q * log(q / p);
  }
  if (q < 1.0 && p < 1.0)
  {
    KL += (1.0 - q) * log((1.0 - q) / (1.0 - p));
  }
  if (q < p)
  {
    KL *= -1;
  }
  return KL;
}

// deprecated
Graph::Graph(igraph_t* graph,
             vector<double> edge_weights,
             vector<double> node_sizes,
             vector<double> node_self_weights,
             int correct_self_loops) :
    Graph(graph,
          std::move(edge_weights),
          std::move(node_sizes),
          std::move(node_self_weights),
          static_cast<bool>(correct_self_loops))
{
}

Graph::Graph(igraph_t* graph,
             vector<double> edge_weights,
             vector<double> node_sizes,
             vector<double> node_self_weights,
             bool correct_self_loops) :
    _graph(graph), _correct_self_loops(correct_self_loops)
{
  init_inclist_adjlist();
  set_edge_weight(std::move(edge_weights));
  set_node_size(std::move(node_sizes));
  set_self_weights(std::move(node_self_weights));
  init_admin();
}

Graph::Graph(igraph_t* graph,
             vector<double> edge_weights,
             vector<double> node_sizes,
             vector<double> node_self_weights) :
    _graph(graph)
{
  init_inclist_adjlist();
  set_edge_weight(std::move(edge_weights));
  set_node_size(std::move(node_sizes));
  set_self_weights(std::move(node_self_weights));
  _correct_self_loops = has_self_loops();
  init_admin();
}

// deprecated
Graph::Graph(igraph_t* graph, vector<double> edge_weights, vector<double> node_sizes, int correct_self_loops) :
    Graph(graph, std::move(edge_weights), std::move(node_sizes), static_cast<bool>(correct_self_loops))
{
}

Graph::Graph(igraph_t* graph, vector<double> edge_weights, vector<double> node_sizes, bool correct_self_loops) :
    _graph(graph), _correct_self_loops(correct_self_loops)
{
  init_inclist_adjlist();
  set_edge_weight(std::move(edge_weights));
  set_node_size(std::move(node_sizes));
  set_self_weights();
  init_admin();
}

Graph::Graph(igraph_t* graph, vector<double> edge_weights, vector<double> node_sizes) : _graph(graph)
{
  init_inclist_adjlist();
  set_edge_weight(std::move(edge_weights));
  set_node_size(std::move(node_sizes));
  set_self_weights();
  _correct_self_loops = has_self_loops();
  init_admin();
}

Graph::Graph(igraph_t* graph, vector<double> data_vector, bool correct_self_loops, bool is_edge_weights) :
    _graph(graph), _correct_self_loops(correct_self_loops)
{
  init_inclist_adjlist();
  if (is_edge_weights)
  {
    set_edge_weight(std::move(data_vector));
    set_node_size();
  }
  else
  {
    set_edge_weight();
    set_node_size(std::move(data_vector));
  }
  set_self_weights();
  init_admin();
}

Graph::Graph(igraph_t* graph, vector<double> data_vector, bool is_edge_weights) : _graph(graph)
{
  init_inclist_adjlist();
  if (is_edge_weights)
  {
    set_edge_weight(std::move(data_vector));
    set_node_size();
  }
  else
  {
    set_edge_weight();
    set_node_size(std::move(data_vector));
  }
  set_self_weights();
  _correct_self_loops = has_self_loops();
  init_admin();
}

// deprecated
Graph::Graph(igraph_t* graph, int correct_self_loops) : Graph(graph, static_cast<bool>(correct_self_loops))
{
}

Graph::Graph(igraph_t* graph, bool correct_self_loops) : _graph(graph), _correct_self_loops(correct_self_loops)
{
  init_inclist_adjlist();
  set_edge_weight();
  set_node_size();
  set_self_weights();
  init_admin();
}

Graph::Graph(igraph_t* graph) : _graph(graph)
{
  init_inclist_adjlist();
  set_edge_weight();
  set_node_size();
  set_self_weights();
  _correct_self_loops = has_self_loops();
  init_admin();
}

Graph::~Graph()
{
  if (_owns_graph)
  {
    igraph_destroy(const_cast<igraph_t*>(_graph));
    delete _graph;
  }
  destroy_inclist_adjlist();
}

Graph::Graph(Graph const& other) :
    _owns_graph(other._owns_graph),
    _strength_in(other._strength_in),
    _strength_out(other._strength_out),
    _degree_in(other._degree_in),
    _degree_out(other._degree_out),
    _degree_all(other._degree_all),
    _edge_weights(other._edge_weights),
    _node_sizes(other._node_sizes),
    _node_self_weights(other._node_self_weights),
    _total_weight(other._total_weight),
    _total_size(other._total_size),
    _is_directed(other._is_directed),
    _correct_self_loops(other._correct_self_loops),
    _density(other._density)
{
  if (_owns_graph)
  {
    igraph_copy(const_cast<igraph_t*>(_graph), other._graph);
  }
  else
  {
    _graph = other._graph;
  }
  init_inclist_adjlist();

  _current_node_cache_neigh_from = static_cast<size_t>(igraph_vcount(_graph) + 1);
  _current_node_cache_neigh_edges_to = _current_node_cache_neigh_from;
  _current_node_cache_neigh_edges_all = _current_node_cache_neigh_from;
}

Graph& Graph::operator=(Graph const& other)
{
  if (this == &other)
  {
    return *this;
  }
  if (_owns_graph)
  {
    igraph_destroy(const_cast<igraph_t*>(_graph));
    delete _graph;
  }
  destroy_inclist_adjlist();

  _owns_graph = other._owns_graph;
  if (other._owns_graph)
  {
    igraph_copy(const_cast<igraph_t*>(_graph), other._graph);
  }
  else
  {
    _graph = other._graph;
  }
  init_inclist_adjlist();

  _strength_in = other._strength_in;
  _strength_out = other._strength_out;

  _degree_in = other._degree_in;
  _degree_out = other._degree_out;
  _degree_all = other._degree_all;

  _edge_weights = other._edge_weights;
  _node_sizes = other._node_sizes;
  _node_self_weights = other._node_self_weights;

  _current_node_cache_neigh_from = igraph_vcount(_graph) + 1;
  _current_node_cache_neigh_edges_to = _current_node_cache_neigh_from;
  _current_node_cache_neigh_edges_all = _current_node_cache_neigh_from;

  _total_weight = other._total_weight;
  _total_size = other._total_size;
  _is_directed = other._is_directed;

  _correct_self_loops = other._correct_self_loops;
  _density = other._density;
  return *this;
}

Graph::Graph(Graph&& other) noexcept :
    _owns_graph(other._owns_graph),
    _graph(other._graph),
    _inclist_in(other._inclist_in),
    _inclist_out(other._inclist_out),
    _inclist_all(other._inclist_all),
    _adjlist_in(other._adjlist_in),
    _adjlist_out(other._adjlist_out),
    _adjlist_all(other._adjlist_all),
    _strength_in(std::move(other._strength_in)),
    _strength_out(std::move(other._strength_out)),
    _degree_in(std::move(other._degree_in)),
    _degree_out(std::move(other._degree_out)),
    _degree_all(std::move(other._degree_all)),
    _edge_weights(std::move(other._edge_weights)),
    _node_sizes(std::move(other._node_sizes)),
    _node_self_weights(std::move(other._node_self_weights)),
    _cached_neighs_from(std::move(other._cached_neighs_from)),
    _current_node_cache_neigh_from(other._current_node_cache_neigh_from),
    _cached_neighs_to(std::move(other._cached_neighs_to)),
    _current_node_cache_neigh_to(other._current_node_cache_neigh_to),
    _cached_neighs_all(std::move(other._cached_neighs_all)),
    _current_node_cache_neigh_all(other._current_node_cache_neigh_all),
    _cached_neigh_edges_from(std::move(other._cached_neigh_edges_from)),
    _current_node_cache_neigh_edges_from(other._current_node_cache_neigh_edges_from),
    _cached_neigh_edges_to(std::move(other._cached_neigh_edges_to)),
    _current_node_cache_neigh_edges_to(other._current_node_cache_neigh_edges_to),
    _cached_neigh_edges_all(std::move(other._cached_neigh_edges_all)),
    _current_node_cache_neigh_edges_all(other._current_node_cache_neigh_edges_all),
    _total_weight(other._total_weight),
    _total_size(other._total_size),
    _is_directed(other._is_directed),
    _correct_self_loops(other._correct_self_loops),
    _density(other._density)
{
  other._owns_graph = false;

  other.nullify_inclist_adjlist();
}

Graph& Graph::operator=(Graph&& other) noexcept
{
  if (this == &other)
  {
    return *this;
  }

  if (_owns_graph)
  {
    igraph_destroy(const_cast<igraph_t*>(_graph));
    delete _graph;
  }
  destroy_inclist_adjlist();

  _owns_graph = other._owns_graph;
  _graph = other._graph;
  other._owns_graph = false;

  _inclist_in = other._inclist_in;
  _inclist_out = other._inclist_out;
  _inclist_all = other._inclist_all;
  _adjlist_in = other._adjlist_in;
  _adjlist_out = other._adjlist_out;
  _adjlist_all = other._adjlist_all;

  other.nullify_inclist_adjlist();

  _strength_in = std::move(other._strength_in);
  _strength_out = std::move(other._strength_out);

  _degree_in = std::move(other._degree_in);
  _degree_out = std::move(other._degree_out);
  _degree_all = std::move(other._degree_all);

  _edge_weights = std::move(other._edge_weights);
  _node_sizes = std::move(other._node_sizes);
  _node_self_weights = std::move(other._node_self_weights);

  _current_node_cache_neigh_from = igraph_vcount(_graph) + 1;
  _current_node_cache_neigh_edges_to = _current_node_cache_neigh_from;
  _current_node_cache_neigh_edges_all = _current_node_cache_neigh_from;

  _total_weight = other._total_weight;
  _total_size = other._total_size;
  _is_directed = other._is_directed;

  _correct_self_loops = other._correct_self_loops;
  _density = other._density;
  return *this;
}

// deprecated
Graph* Graph::GraphFromEdgeWeights(igraph_t* graph, vector<double> edge_weights, int correct_self_loops)
{
  auto* g = new Graph(graph, std::move(edge_weights), static_cast<bool>(correct_self_loops), true);
  return g;
}

// deprecated
Graph* Graph::GraphFromEdgeWeights(igraph_t* graph, vector<double> edge_weights)
{
  auto* g = new Graph(graph, std::move(edge_weights), true);
  return g;
}

// deprecated
Graph* Graph::GraphFromNodeSizes(igraph_t* graph, vector<double> node_sizes, int correct_self_loops)
{
  auto* g = new Graph(graph, std::move(node_sizes), static_cast<bool>(correct_self_loops), false);
  return g;
}

// deprecated
Graph* Graph::GraphFromNodeSizes(igraph_t* graph, vector<double> node_sizes)
{
  auto* g = new Graph(graph, std::move(node_sizes), false);
  return g;
}

double Graph::possible_edges(double n) const
{
  double possible_edges = n * (n - 1);
  if (!_is_directed)
  {
    possible_edges /= 2.0;
  }
  if (_correct_self_loops)
  {
    possible_edges += n;
  }
  return possible_edges;
}

vector<size_t> const& Graph::get_neighbour_edges(size_t v, igraph_neimode_t mode)
{
  const igraph_vector_int_t* incident_edges;
  if (!_is_directed || mode == IGRAPH_ALL)
  {
    // igraph ignores mode for undirected graphs
    if (_current_node_cache_neigh_edges_all != v)
    {
      _current_node_cache_neigh_edges_all = v;
      incident_edges = igraph_lazy_inclist_get(&_inclist_all, v);
      _cached_neigh_edges_all.assign(
          igraph_vector_int_get_ptr(incident_edges, 0),
          igraph_vector_int_get_ptr(incident_edges, static_cast<igraph_int_t>(degree(v, IGRAPH_ALL))));
    }
    return _cached_neigh_edges_all;
  }

  const auto deg = static_cast<igraph_int_t>(degree(v, mode));
  switch (mode)
  {
    case IGRAPH_IN:
    {
      if (_current_node_cache_neigh_edges_from != v)
      {
        _current_node_cache_neigh_edges_from = v;
        incident_edges = igraph_lazy_inclist_get(&_inclist_in, v);
        _cached_neigh_edges_from.assign(igraph_vector_int_get_ptr(incident_edges, 0),
                                        igraph_vector_int_get_ptr(incident_edges, deg));
      }
      return _cached_neigh_edges_from;
    }
    case IGRAPH_OUT:
    {
      if (_current_node_cache_neigh_edges_to != v)
      {
        _current_node_cache_neigh_edges_to = v;
        incident_edges = igraph_lazy_inclist_get(&_inclist_out, v);
        _cached_neigh_edges_to.assign(igraph_vector_int_get_ptr(incident_edges, 0),
                                      igraph_vector_int_get_ptr(incident_edges, deg));
      }
      return _cached_neigh_edges_to;
    }
    default:
    {
      throw Exception("Incorrect model for getting neighbour edges.");
    }
  }
}

vector<size_t> const& Graph::get_neighbours(size_t v, igraph_neimode_t mode)
{
  const igraph_vector_int_t* neighbours;
  if (!_is_directed || mode == IGRAPH_ALL)
  {
    if (_current_node_cache_neigh_all != v)
    {
      _current_node_cache_neigh_all = v;
      neighbours = igraph_lazy_adjlist_get(&_adjlist_all, v);
      _cached_neighs_all.assign(
          igraph_vector_int_get_ptr(neighbours, 0),
          igraph_vector_int_get_ptr(neighbours, static_cast<igraph_int_t>(degree(v, IGRAPH_ALL))));
    }
#ifdef DEBUG
    cerr << "Returning " << _cached_neighs_all.size() << " incoming neighbours\n";
#endif
    return _cached_neighs_all;
  }

  const auto deg = static_cast<igraph_int_t>(degree(v, mode));
  switch (mode)
  {
    case IGRAPH_IN:
      if (_current_node_cache_neigh_from != v)
      {
        _current_node_cache_neigh_from = v;
        neighbours = igraph_lazy_adjlist_get(&_adjlist_in, v);
        _cached_neighs_from.assign(igraph_vector_int_get_ptr(neighbours, 0),
                                   igraph_vector_int_get_ptr(neighbours, deg));
      }
#ifdef DEBUG
      cerr << "Returning " << _cached_neighs_from.size() << " incoming neighbours\n";
#endif
      return _cached_neighs_from;
    case IGRAPH_OUT:
      if (_current_node_cache_neigh_to != v)
      {
        _current_node_cache_neigh_to = v;
        neighbours = igraph_lazy_adjlist_get(&_adjlist_out, v);
        _cached_neighs_to.assign(igraph_vector_int_get_ptr(neighbours, 0), igraph_vector_int_get_ptr(neighbours, deg));
      }
#ifdef DEBUG
      cerr << "Returning " << _cached_neighs_to.size() << " incoming neighbours\n";
#endif
      return _cached_neighs_to;
    default:
    {
      throw Exception("Invalid mode for getting neighbours.");
    }
  }
}

/********************************************************************************
 * This should return a random neighbour in O(1)
 ********************************************************************************/
size_t Graph::get_random_neighbour(size_t v, igraph_neimode_t mode, igraph_rng_t* rng) const
{
  if (degree(v, mode) <= 0)
  {
    throw Exception("Cannot select a random neighbour for an isolated node.");
  }

  if (_is_directed && mode != IGRAPH_ALL)
  {
    if (mode == IGRAPH_IN)
    {
      // Get indices of where neighbours are
      const auto cum_degree_this_node = static_cast<size_t>(VECTOR(_graph->is)[v]);
      const auto cum_degree_next_node = static_cast<size_t>(VECTOR(_graph->is)[v + 1]);
      // Get a random index from them
      const size_t rand_neigh_idx = get_random_int(cum_degree_this_node, cum_degree_next_node - 1, rng);
#ifdef DEBUG
      cerr << "Degree: " << degree(node, mode) << " diff in cumulative: " << cum_degree_next_node - cum_degree_this_node
           << '\n';
#endif
      // Return the neighbour at that index
      return static_cast<size_t>(VECTOR(_graph->from)[static_cast<size_t>(VECTOR(_graph->ii)[rand_neigh_idx])]);
    }

    // mode == IGRAPH_OUT
    // Get indices of where neighbours are
    const auto cum_degree_this_node = static_cast<size_t>(VECTOR(_graph->os)[v]);
    const auto cum_degree_next_node = static_cast<size_t>(VECTOR(_graph->os)[v + 1]);
    // Get a random index from them
    const size_t rand_neigh_idx = get_random_int(cum_degree_this_node, cum_degree_next_node - 1, rng);
    // Return the neighbour at that index
#ifdef DEBUG
    cerr << "Degree: " << degree(node, mode) << " diff in cumulative: " << cum_degree_next_node - cum_degree_this_node
         << '\n';
#endif
    return static_cast<size_t>(VECTOR(_graph->to)[static_cast<size_t>(VECTOR(_graph->oi)[rand_neigh_idx])]);
  }

  // mode == IGRAPH_ALL
  // both in- and out- neighbors in a directed graph.
  const auto cum_outdegree_this_node = static_cast<size_t>(VECTOR(_graph->os)[v]);
  const auto cum_outdegree_next_node = static_cast<size_t>(VECTOR(_graph->os)[v + 1]);
  const size_t total_outdegree = cum_outdegree_next_node - cum_outdegree_this_node;

  const auto cum_indegree_this_node = static_cast<size_t>(VECTOR(_graph->is)[v]);
  const auto cum_indegree_next_node = static_cast<size_t>(VECTOR(_graph->is)[v + 1]);
  const size_t total_indegree = cum_indegree_next_node - cum_indegree_this_node;

  const size_t rand_idx = get_random_int(0, total_outdegree + total_indegree - 1, rng);

#ifdef DEBUG
  cerr << "Degree: " << degree(node, mode) << " diff in cumulative: " << total_outdegree + total_indegree << '\n';
#endif
  // From among in or out neighbours?
  if (rand_idx < total_outdegree)
  { // From among outgoing neighbours
    const size_t rand_neigh_idx = cum_outdegree_this_node + rand_idx;
    return static_cast<size_t>(VECTOR(_graph->to)[static_cast<size_t>(VECTOR(_graph->oi)[rand_neigh_idx])]);
  }
  // From among incoming neighbours
  const size_t rand_neigh_idx = cum_indegree_this_node + rand_idx - total_outdegree;
  return static_cast<size_t>(VECTOR(_graph->from)[static_cast<size_t>(VECTOR(_graph->ii)[rand_neigh_idx])]);
}

/****************************************************************************
  Creates a graph with communities as node and links as weights between
  communities.

  The weight of the edges in the new graph is simply the sum of the weight
  of the edges between the communities. The self weight of a node (i.e. the
  weight of its self loop) is the internal weight of a community. The size
  of a node in the new graph is simply the size of the community in the old
  graph.
*****************************************************************************/
Graph* Graph::collapse_graph(MutableVertexPartition* partition)
{
#ifdef DEBUG
  cerr << "Graph* Graph::collapse_graph(vector<size_t> membership)\n";
  cerr << "Current graph has " << this->vcount() << " nodes and " << this->ecount() << " edges.\n";
  cerr << "Collapsing to graph with " << partition->n_communities() << " nodes.\n";
#endif

  const size_t n_collapsed = partition->n_communities();
  const vector<vector<size_t>> community_memberships = partition->get_communities();

  vector<double> collapsed_weights;

  vector<double> edge_weight_to_community(n_collapsed, 0.0);
  vector<bool> neighbour_comm_added(n_collapsed, 0);

  // collapsed edges for new graph
  igraph_vector_int_t edges;
  igraph_vector_int_init(&edges, 0);

  vector<size_t> neighbour_communities;
  neighbour_communities.reserve(n_collapsed);
  if (_is_directed)
  {
    for (size_t v_comm = 0; v_comm < n_collapsed; ++v_comm)
    {
      for (const size_t v : community_memberships[v_comm])
      {
        for (const size_t e : get_neighbour_edges(v, IGRAPH_OUT))
        {
          size_t from;
          size_t to;
          edge(e, from, to);

          const size_t u_comm = partition->membership(to);
          double w = edge_weight(e);

          if (neighbour_comm_added[u_comm] == 0)
          {
            neighbour_comm_added[u_comm] = 1;
            neighbour_communities.push_back(u_comm);
          }
          edge_weight_to_community[u_comm] += w;
        }
      }

      for (const size_t u_comm : neighbour_communities)
      {
        igraph_vector_int_push_back(&edges, static_cast<igraph_int_t>(v_comm));
        igraph_vector_int_push_back(&edges, static_cast<igraph_int_t>(u_comm));
        collapsed_weights.push_back(edge_weight_to_community[u_comm]);

        // reset edge_weight_to_community to all 0.0 and neighbour_comm_added to all false
        edge_weight_to_community[u_comm] = 0.0;
        neighbour_comm_added[u_comm] = 0;
      }
      neighbour_communities.clear();
    }
  }
  else
  {
    for (size_t v_comm = 0; v_comm < n_collapsed; ++v_comm)
    {
      for (const size_t v : community_memberships[v_comm])
      {
        for (const size_t e : get_neighbour_edges(v, IGRAPH_OUT))
        {
          size_t from;
          size_t to;
          edge(e, from, to);

          if (from != v)
          {
            // need to skip because IGRAPH_OUT is ignored for undirected graphs
            continue;
          }

          const size_t u_comm = partition->membership(to);
          double w = edge_weight(e);

          // Self loops appear twice here if the graph is undirected, so divide by 2.0 in that case.
          if (from == to)
          {
            w /= 2.0;
          }

          if (neighbour_comm_added[u_comm] == 0)
          {
            neighbour_comm_added[u_comm] = 1;
            neighbour_communities.push_back(u_comm);
          }
          edge_weight_to_community[u_comm] += w;
        }
      }

      for (const size_t u_comm : neighbour_communities)
      {
        igraph_vector_int_push_back(&edges, static_cast<igraph_int_t>(v_comm));
        igraph_vector_int_push_back(&edges, static_cast<igraph_int_t>(u_comm));
        collapsed_weights.push_back(edge_weight_to_community[u_comm]);

        // reset edge_weight_to_community to all 0.0 and neighbour_comm_added to all false
        edge_weight_to_community[u_comm] = 0.0;
        neighbour_comm_added[u_comm] = 0;
      }
      neighbour_communities.clear();
    }
  }

  // Create graph based on edges
  auto* graph = new igraph_t;
  igraph_create(graph, &edges, static_cast<igraph_int_t>(n_collapsed), _is_directed);
  igraph_vector_int_destroy(&edges);
  vector<double> csizes = partition->csize();

  auto* G = new Graph(graph, std::move(collapsed_weights), std::move(csizes), _correct_self_loops);
  G->_owns_graph = true;
#ifdef DEBUG
  cerr << "exit Graph::collapse_graph(vector<size_t> membership)\n\n";
#endif
  return G;
}

void Graph::init_inclist_adjlist()
{
  igraph_lazy_inclist_init(_graph, &_inclist_in, IGRAPH_IN, IGRAPH_LOOPS_TWICE);
  igraph_lazy_inclist_init(_graph, &_inclist_out, IGRAPH_OUT, IGRAPH_LOOPS_TWICE);
  igraph_lazy_inclist_init(_graph, &_inclist_all, IGRAPH_ALL, IGRAPH_LOOPS_TWICE);

  igraph_lazy_adjlist_init(
      _graph, &_adjlist_in, IGRAPH_IN, IGRAPH_LOOPS_TWICE, static_cast<igraph_bool_t>(IGRAPH_MULTIPLE));
  igraph_lazy_adjlist_init(
      _graph, &_adjlist_out, IGRAPH_OUT, IGRAPH_LOOPS_TWICE, static_cast<igraph_bool_t>(IGRAPH_MULTIPLE));
  igraph_lazy_adjlist_init(
      _graph, &_adjlist_all, IGRAPH_ALL, IGRAPH_LOOPS_TWICE, static_cast<igraph_bool_t>(IGRAPH_MULTIPLE));
}

void Graph::destroy_inclist_adjlist()
{
  igraph_lazy_inclist_destroy(&_inclist_in);
  igraph_lazy_inclist_destroy(&_inclist_out);
  igraph_lazy_inclist_destroy(&_inclist_all);

  igraph_lazy_adjlist_destroy(&_adjlist_in);
  igraph_lazy_adjlist_destroy(&_adjlist_out);
  igraph_lazy_adjlist_destroy(&_adjlist_all);
}

void Graph::nullify_inclist_adjlist()
{
  _inclist_in.length = 0;
  _inclist_in.incs = nullptr;
  _inclist_out.length = 0;
  _inclist_out.incs = nullptr;
  _inclist_all.length = 0;
  _inclist_all.incs = nullptr;

  _adjlist_in.length = 0;
  _adjlist_in.adjs = nullptr;
  _adjlist_out.length = 0;
  _adjlist_out.adjs = nullptr;
  _adjlist_all.length = 0;
  _adjlist_all.adjs = nullptr;
}

void Graph::set_self_weights()
{
  const igraph_int_t n = igraph_vcount(_graph);

  // Set default self_weights of the total weight of any possible self-loops
  _node_self_weights.assign(n, 0.0);
  for (igraph_int_t v = 0; v < n; ++v)
  {
    // There should be only one self loop
    igraph_integer_t eid;
    // Get edge id for self loop
    igraph_get_eid(_graph, &eid, v, v, _is_directed, false);
    if (eid >= 0)
    {
      _node_self_weights[v] = _edge_weights[eid];
#ifdef DEBUG
      cerr << "\tSelf weight node " << v << ": " << self_weight << '\n';
#endif
    }
  }
}

void Graph::init_admin()
{
  const auto n = static_cast<size_t>(igraph_vcount(_graph));
  const auto m = static_cast<size_t>(igraph_ecount(_graph));
  _is_directed = static_cast<bool>(igraph_is_directed(_graph));

  _strength_in.assign(n, 0.0);

  _degree_in.assign(n, 0.0);

  const double normalise = _correct_self_loops ? _total_size * _total_size : _total_size * (_total_size - 1);

  // Determine total weight in the graph.
  if (_is_directed)
  {
    _strength_out.assign(n, 0);
    _degree_out.assign(n, 0);
    _degree_all.assign(n, 0);

    for (size_t e = 0; e < m; ++e)
    {
      const double w = _edge_weights[e];
      _total_weight += w;

      const size_t from = IGRAPH_FROM(_graph, e);
      const size_t to = IGRAPH_TO(_graph, e);

      _strength_in[to] += w;
      _strength_out[from] += w;

      ++_degree_in[to];
      ++_degree_out[from];
    }
    for (size_t v = 0; v < n; ++v)
    {
      _degree_all[v] = _degree_in[v] + _degree_out[v];
    }
    _density = _total_weight / normalise;
  }
  else
  {
    for (size_t e = 0; e < m; ++e)
    {
      const double w = _edge_weights[e];
      _total_weight += w;

      const size_t from = IGRAPH_FROM(_graph, e);
      const size_t to = IGRAPH_TO(_graph, e);

      // we only compute strength_in and degree_in for undirected graphs
      _strength_in[to] += w;
      _strength_in[from] += w;

      // recall that igraph ignores the mode for undirected graphs
      ++_degree_in[to];
      ++_degree_in[from];
    }
    _density = 2 * _total_weight / normalise;
  }

  _total_size = accumulate(_node_sizes.begin(), _node_sizes.end(), 0.0);

  _current_node_cache_neigh_edges_from = n + 1;
  _current_node_cache_neigh_edges_to = n + 1;
  _current_node_cache_neigh_edges_all = n + 1;

  _current_node_cache_neigh_from = n + 1;
  _current_node_cache_neigh_to = n + 1;
  _current_node_cache_neigh_all = n + 1;
}