#include <CLI/CLI.hpp>
#include <igraph.h>

#include <cstdio>
#include <fstream>
#include <string>
#include <vector>

#include "models.hpp"
#include "simulation.hpp"

namespace {

igraph_error_t build_network(const std::string &model, igraph_int_t n,
                             igraph_int_t m, igraph_t *graph) {
  if (model == "er") {
    return build_er(graph, n, m);
  }
  if (model == "ws") {
    return build_ws(graph, n, m);
  }
  return build_ba(graph, n, m);
}

}  // namespace

int main(int argc, char **argv) {
  CLI::App app{"SIS epidemic spreading on random networks"};

  std::vector<std::string> models;
  igraph_int_t N = 1000;
  igraph_int_t M = 3000;
  double p0 = 0.0;
  double gamma = 0.0;
  double beta = 0.0;
  int runs = 10;
  int steps = 1000;
  int seed = 42;
  std::string out = "sis";

  app.add_option("--model", models, "Network models to simulate: er ws ba")
      ->required()
      ->check(CLI::IsMember({"er", "ws", "ba"}));
  app.add_option("-N", N, "Network size (number of nodes)")
      ->default_val(1000)
      ->check(CLI::Range(10, 1000000));
  app.add_option("-M", M, "Number of edges in the network")
      ->default_val(3000)
      ->check(CLI::PositiveNumber);
  app.add_option("--p0", p0, "Fraction of initially infected nodes, in [0, 1]")
      ->required()
      ->check(CLI::Range(0.0, 1.0));
  app.add_option("--gamma", gamma,
                 "Probability of an infected node recovering per step, in "
                 "[0, 1]")
      ->required()
      ->check(CLI::Range(0.0, 1.0));
  app.add_option("--beta", beta,
                 "Probability of an infected node infecting a neighbour per "
                 "step, in [0, 1]")
      ->required()
      ->check(CLI::Range(0.0, 1.0));
  app.add_option("-R,--runs", runs,
                 "Independent runs (one network each) per model")
      ->default_val(10)
      ->check(CLI::PositiveNumber);
  app.add_option("--steps", steps, "Number of time steps per run")
      ->default_val(1000)
      ->check(CLI::PositiveNumber);
  app.add_option("--seed", seed, "Random seed")->default_val(42);
  app.add_option("-o,--out", out,
                 "Output prefix: writes <out>_series.csv and <out>_summary.csv")
      ->default_val("sis");

  CLI11_PARSE(app, argc, argv);

  if (M < N || M > N * (N - 1) / 2) {
    std::fprintf(stderr, "-M must be between N (%lld) and N*(N-1)/2 (%lld)\n",
                 static_cast<long long>(N),
                 static_cast<long long>(N * (N - 1) / 2));
    return 1;
  }

  std::ofstream series_file(out + "_series.csv");
  std::ofstream summary_file(out + "_summary.csv");
  if (!series_file || !summary_file) {
    std::fprintf(stderr, "Cannot open output files with prefix '%s'\n",
                 out.c_str());
    return 1;
  }
  write_series_header(series_file);
  write_summary_header(summary_file);

  igraph_setup();
  igraph_rng_seed(igraph_rng_default(), static_cast<igraph_uint_t>(seed));

  const SisParams params{p0, beta, gamma, steps};

  std::printf("%-4s %5s %8s %15s %11s %9s\n", "model", "runs", "lambda1",
              "threshold_ratio", "prevalence", "extinct");

  for (const std::string &model : models) {
    double sum_lambda1 = 0.0;
    double sum_ratio = 0.0;
    double sum_prevalence = 0.0;
    int extinct_runs = 0;

    for (int run = 0; run < runs; run++) {
      igraph_t graph;
      if (build_network(model, N, M, &graph) != IGRAPH_SUCCESS) {
        std::fprintf(stderr, "Failed to generate network '%s'\n", model.c_str());
        return 1;
      }

      double lambda1 = 0.0;
      if (leading_eigenvalue(&graph, &lambda1) != IGRAPH_SUCCESS) {
        std::fprintf(stderr, "Failed to compute eigenvalue of '%s'\n",
                     model.c_str());
        igraph_destroy(&graph);
        return 1;
      }

      std::vector<SisCounts> series;
      if (run_sis(&graph, params, &series) != IGRAPH_SUCCESS) {
        std::fprintf(stderr, "Failed to simulate '%s'\n", model.c_str());
        igraph_destroy(&graph);
        return 1;
      }

      const RunInfo info{model, N, M, params, run};
      const SisSummary summary = summarize(series, N, lambda1, params);
      write_series(series_file, info, series);
      write_summary(summary_file, info, summary);

      sum_lambda1 += summary.lambda1;
      sum_ratio += summary.threshold_ratio;
      sum_prevalence += summary.prevalence;
      extinct_runs += summary.extinct ? 1 : 0;

      igraph_destroy(&graph);
    }

    std::printf("%-4s %5d %8.3f %15.3f %11.4f %9.2f\n", model.c_str(), runs,
                sum_lambda1 / runs, sum_ratio / runs, sum_prevalence / runs,
                static_cast<double>(extinct_runs) / runs);
  }

  std::printf("\nWritten: %s_series.csv, %s_summary.csv\n", out.c_str(),
              out.c_str());
  std::printf("threshold_ratio = lambda1 * T, T = beta / (beta + gamma - beta*gamma); "
              "the SIS threshold is at threshold_ratio = 1.\n");
  return 0;
}
