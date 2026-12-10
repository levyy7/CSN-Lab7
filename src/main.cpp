#include <CLI/CLI.hpp>
#include <igraph.h>

#include <cstdio>
#include <string>

#include "models.hpp"

int main(int argc, char **argv) {
  CLI::App app{"Epidemic spreading on networks"};

  std::string model;
  igraph_int_t N = 1000;
  igraph_int_t M = 3000;
  double p0 = 0.0;
  double gamma = 0.0;
  double beta = 0.0;

  app.add_option("--model", model, "Network model: er, ws or ba")
      ->required()
      ->check(CLI::IsMember({"er", "ws", "ba"}));
  app.add_option("-N", N, "Network size (number of nodes)")
      ->default_val(1000)
      ->check(CLI::Range(10, 1000000));
  app.add_option("-M", M, "Number of edges in the network")
      ->default_val(3000)
      ->check(CLI::PositiveNumber);
  app.add_option("--p0", p0, "Fraction of initially infected nodes, in [0, 1]")
      ->check(CLI::Range(0.0, 1.0));
  app.add_option("--gamma", gamma,
                 "Probability of a node recovering, in [0, 1]")
      ->check(CLI::Range(0.0, 1.0));
  app.add_option("--beta", beta,
                 "Probability of a node infecting a neighbour, in [0, 1]")
      ->check(CLI::Range(0.0, 1.0));

  CLI11_PARSE(app, argc, argv);

  if (M < N || M > N * (N - 1) / 2) {
    std::fprintf(stderr, "-M must be between N (%lld) and N*(N-1)/2 (%lld)\n",
                 static_cast<long long>(N),
                 static_cast<long long>(N * (N - 1) / 2));
    return 1;
  }

  igraph_setup();

  igraph_t graph;
  igraph_error_t err;
  if (model == "er") {
    err = build_er(&graph, N, M);
  } else if (model == "ws") {
    err = build_ws(&graph, N, M);
  } else {
    err = build_ba(&graph, N, M);
  }
  if (err != IGRAPH_SUCCESS) {
    std::fprintf(stderr, "Failed to generate network '%s'\n", model.c_str());
    return 1;
  }

  igraph_real_t mean_degree = 0.0;
  igraph_int_t max_degree = 0;
  igraph_mean_degree(&graph, &mean_degree, false);
  igraph_maxdegree(&graph, &max_degree, igraph_vss_all(), IGRAPH_ALL,
                   IGRAPH_NO_LOOPS);

  std::printf("Model:       %s\n", model.c_str());
  std::printf("Nodes:       %lld\n",
              static_cast<long long>(igraph_vcount(&graph)));
  std::printf("Edges:       %lld\n",
              static_cast<long long>(igraph_ecount(&graph)));
  std::printf("Mean degree: %.3f\n", static_cast<double>(mean_degree));
  std::printf("Max degree:  %lld\n", static_cast<long long>(max_degree));
  std::printf("\nNot implemented yet: epidemic simulation. --p0, --gamma and "
              "--beta are parsed but unused.\n");

  igraph_destroy(&graph);
  return 0;
}
