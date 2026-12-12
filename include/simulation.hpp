#pragma once

#include <igraph.h>

#include <ostream>
#include <string>
#include <vector>

struct SisParams {
  double p0;
  double beta;
  double gamma;
  int steps;
};

struct SisCounts {
  int t;
  igraph_int_t s;
  igraph_int_t i;
};

struct SisSummary {
  double lambda1;
  double transmissibility;
  double threshold_ratio;
  double prevalence;
  bool extinct;
};

struct RunInfo {
  std::string model;
  igraph_int_t n;
  igraph_int_t m;
  SisParams params;
  int run;
};

igraph_error_t leading_eigenvalue(const igraph_t *graph, double *lambda1);

igraph_error_t run_sis(const igraph_t *graph, const SisParams &params,
                       std::vector<SisCounts> *series);

SisSummary summarize(const std::vector<SisCounts> &series, igraph_int_t n,
                     double lambda1, const SisParams &params);

void write_series_header(std::ostream &out);
void write_series(std::ostream &out, const RunInfo &info,
                  const std::vector<SisCounts> &series);

void write_summary_header(std::ostream &out);
void write_summary(std::ostream &out, const RunInfo &info,
                   const SisSummary &summary);
