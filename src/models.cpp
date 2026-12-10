#include "models.hpp"

igraph_error_t build_er(igraph_t *graph, igraph_int_t n, igraph_int_t m) {
  return igraph_erdos_renyi_game_gnm(graph, n, m, false, IGRAPH_SIMPLE_SW,
                                     false);
}

igraph_error_t build_ws(igraph_t *graph, igraph_int_t n, igraph_int_t m) {
  return igraph_watts_strogatz_game(graph, 1, n, m / n, 0.1, IGRAPH_SIMPLE_SW);
}

igraph_error_t build_ba(igraph_t *graph, igraph_int_t n, igraph_int_t m) {
  return igraph_barabasi_game(graph, n, 1.0, m / n, nullptr, false, 1.0, false,
                              IGRAPH_BARABASI_PSUMTREE, nullptr);
}
