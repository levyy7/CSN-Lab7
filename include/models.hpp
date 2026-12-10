#pragma once

#include <igraph.h>

igraph_error_t build_er(igraph_t *graph, igraph_int_t n, igraph_int_t m);
igraph_error_t build_ws(igraph_t *graph, igraph_int_t n, igraph_int_t m);
igraph_error_t build_ba(igraph_t *graph, igraph_int_t n, igraph_int_t m);
