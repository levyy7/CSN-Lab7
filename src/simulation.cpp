#include "simulation.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>

namespace {

enum class State : unsigned char { Susceptible, Infected };

std::string run_prefix(const RunInfo &info) {
  std::ostringstream os;
  os << info.model << ',' << info.n << ',' << info.m << ',' << info.params.p0
     << ',' << info.params.beta << ',' << info.params.gamma << ',' << info.run;
  return os.str();
}

} // namespace

igraph_error_t leading_eigenvalue(const igraph_t *graph, double *lambda1) {
  igraph_arpack_options_t options;
  igraph_arpack_options_init(&options);

  igraph_eigen_which_t which = {};
  which.pos = IGRAPH_EIGEN_LA;
  which.howmany = 1;

  igraph_vector_t values;
  IGRAPH_CHECK(igraph_vector_init(&values, 0));

  const igraph_error_t err =
      igraph_eigen_adjacency(graph, IGRAPH_EIGEN_ARPACK, &which, &options,
                             nullptr, &values, nullptr, nullptr, nullptr);
  if (err == IGRAPH_SUCCESS) {
    *lambda1 = VECTOR(values)[0];
  }

  igraph_vector_destroy(&values);
  return err;
}

igraph_error_t run_sis(const igraph_t *graph, const SisParams &params,
                       std::vector<SisCounts> *series) {
  const igraph_int_t n = igraph_vcount(graph);

  igraph_adjlist_t adj;
  IGRAPH_CHECK(igraph_adjlist_init(graph, &adj, IGRAPH_ALL, IGRAPH_NO_LOOPS,
                                   IGRAPH_NO_MULTIPLE));

  std::vector<State> state(n, State::Susceptible);
  const igraph_int_t n_init = std::min<igraph_int_t>(
      n, static_cast<igraph_int_t>(std::lround(params.p0 * n)));
  igraph_int_t seeded = 0;
  while (seeded < n_init) {
    const igraph_int_t u = RNG_INTEGER(0, n - 1);
    if (state[u] == State::Susceptible) {
      state[u] = State::Infected;
      seeded++;
    }
  }

  series->clear();
  series->reserve(params.steps + 1);
  series->push_back({0, n - n_init, n_init});

  // Every decision of step t reads `state` (time t-1) and writes `next`
  // (time t), so the updates happen in parallel.
  std::vector<State> next(n);
  for (int t = 1; t <= params.steps; t++) {
    next = state;
    for (igraph_int_t u = 0; u < n; u++) {
      if (state[u] != State::Infected) {
        continue;
      }
      const igraph_vector_int_t *neis = igraph_adjlist_get(&adj, u);
      const igraph_int_t degree = igraph_vector_int_size(neis);
      for (igraph_int_t k = 0; k < degree; k++) {
        const igraph_int_t v = VECTOR(*neis)[k];
        if (state[v] == State::Susceptible && RNG_UNIF01() < params.beta) {
          next[v] = State::Infected;
        }
      }
      if (RNG_UNIF01() < params.gamma) {
        next[u] = State::Susceptible;
      }
    }
    state.swap(next);

    igraph_int_t infected = 0;
    for (const State st : state) {
      if (st == State::Infected) {
        infected++;
      }
    }
    series->push_back({t, n - infected, infected});
  }

  igraph_adjlist_destroy(&adj);
  return IGRAPH_SUCCESS;
}

SisSummary summarize(const std::vector<SisCounts> &series, igraph_int_t n,
                     double lambda1, const SisParams &params) {
  SisSummary summary{};
  summary.lambda1 = lambda1;

  const double denom = params.beta + params.gamma - params.beta * params.gamma;
  summary.transmissibility = denom > 0.0 ? params.beta / denom : 0.0;
  summary.threshold_ratio = lambda1 * summary.transmissibility;

  const int window_start = params.steps / 2;
  double infected_sum = 0.0;
  int window_size = 0;
  for (const SisCounts &c : series) {
    if (c.t >= window_start) {
      infected_sum += static_cast<double>(c.i);
      window_size++;
    }
  }
  summary.prevalence = infected_sum / (static_cast<double>(window_size) *
                                       static_cast<double>(n));

  summary.extinct = series.back().i == 0;
  return summary;
}

void write_series_header(std::ostream &out) {
  out << "model,N,M,p0,beta,gamma,run,t,S,I\n";
}

void write_series(std::ostream &out, const RunInfo &info,
                  const std::vector<SisCounts> &series) {
  const std::string prefix = run_prefix(info);
  for (const SisCounts &c : series) {
    out << prefix << ',' << c.t << ',' << c.s << ',' << c.i << '\n';
  }
}

void write_summary_header(std::ostream &out) {
  out << "model,N,M,p0,beta,gamma,run,lambda1,transmissibility,"
         "threshold_ratio,prevalence,extinct\n";
}

void write_summary(std::ostream &out, const RunInfo &info,
                   const SisSummary &summary) {
  out << run_prefix(info) << ',' << summary.lambda1 << ','
      << summary.transmissibility << ',' << summary.threshold_ratio << ','
      << summary.prevalence << ',' << (summary.extinct ? 1 : 0) << '\n';
}
