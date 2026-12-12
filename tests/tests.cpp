#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <igraph.h>

#include <vector>

#include "models.hpp"
#include "simulation.hpp"

namespace {

struct IgraphSetup {
  IgraphSetup() {
    igraph_setup();
    igraph_rng_seed(igraph_rng_default(), 12345);
  }
} const igraph_setup_once;

} // namespace

TEST_CASE("network models produce the requested number of edges") {
  const igraph_int_t n = 1000;
  const igraph_int_t m = 3000;

  SECTION("er gives exactly M edges") {
    igraph_t g;
    REQUIRE(build_er(&g, n, m) == IGRAPH_SUCCESS);
    CHECK(igraph_vcount(&g) == n);
    CHECK(igraph_ecount(&g) == m);
    igraph_destroy(&g);
  }

  SECTION("ws gives exactly M edges when M is a multiple of N") {
    igraph_t g;
    REQUIRE(build_ws(&g, n, m) == IGRAPH_SUCCESS);
    CHECK(igraph_ecount(&g) == m);
    igraph_destroy(&g);
  }

  SECTION("ba gives M edges up to the first few nodes lacking neighbours") {
    igraph_t g;
    REQUIRE(build_ba(&g, n, m) == IGRAPH_SUCCESS);
    CHECK(igraph_ecount(&g) <= m);
    CHECK(igraph_ecount(&g) >= m * 99 / 100);
    igraph_destroy(&g);
  }
}

TEST_CASE("leading eigenvalue matches known graphs") {
  igraph_t g;

  SECTION("complete graph K5 has lambda1 = n - 1 = 4") {
    REQUIRE(igraph_full(&g, 5, false, false) == IGRAPH_SUCCESS);
    double lambda1 = 0.0;
    REQUIRE(leading_eigenvalue(&g, &lambda1) == IGRAPH_SUCCESS);
    CHECK_THAT(lambda1, Catch::Matchers::WithinAbs(4.0, 1e-6));
    igraph_destroy(&g);
  }

  SECTION("cycle C6 is 2-regular, so lambda1 = 2") {
    REQUIRE(igraph_ring(&g, 6, false, false, true) == IGRAPH_SUCCESS);
    double lambda1 = 0.0;
    REQUIRE(leading_eigenvalue(&g, &lambda1) == IGRAPH_SUCCESS);
    CHECK_THAT(lambda1, Catch::Matchers::WithinAbs(2.0, 1e-6));
    igraph_destroy(&g);
  }
}

TEST_CASE("SIS on K4 with beta = gamma = 1 follows the hand-computed "
          "parallel update") {
  igraph_t g;
  REQUIRE(igraph_full(&g, 4, false, false) == IGRAPH_SUCCESS);

  const SisParams params{0.25, 1.0, 1.0, 3};
  std::vector<SisCounts> series;
  REQUIRE(run_sis(&g, params, &series) == IGRAPH_SUCCESS);
  igraph_destroy(&g);

  REQUIRE(series.size() == 4);
  CHECK(series[0].i == 1);
  CHECK(series[1].i == 3);
  CHECK(series[2].i == 1);
  CHECK(series[3].i == 3);
  for (const SisCounts &c : series) {
    CHECK(c.s + c.i == 4);
  }
}

TEST_CASE("SIS dies out without seeds or without transmission") {
  igraph_t g;
  REQUIRE(build_er(&g, 500, 1500) == IGRAPH_SUCCESS);

  SECTION("p0 = 0 never infects anyone") {
    const SisParams params{0.0, 0.5, 0.5, 100};
    std::vector<SisCounts> series;
    REQUIRE(run_sis(&g, params, &series) == IGRAPH_SUCCESS);
    for (const SisCounts &c : series) {
      CHECK(c.i == 0);
    }
  }

  SECTION("gamma = 1 with beta = 0 clears the infection in one step") {
    const SisParams params{0.5, 0.0, 1.0, 100};
    std::vector<SisCounts> series;
    REQUIRE(run_sis(&g, params, &series) == IGRAPH_SUCCESS);
    REQUIRE(series.size() == 101);
    CHECK(series[0].i == 250);
    CHECK(series[1].i == 0);
    CHECK(series.back().i == 0);
  }

  igraph_destroy(&g);
}

TEST_CASE("SIS keeps the node count fixed and runs for the requested steps") {
  igraph_t g;
  REQUIRE(build_ba(&g, 500, 1500) == IGRAPH_SUCCESS);

  const SisParams params{0.05, 0.1, 0.2, 200};
  std::vector<SisCounts> series;
  REQUIRE(run_sis(&g, params, &series) == IGRAPH_SUCCESS);
  igraph_destroy(&g);

  REQUIRE(series.size() == 201);
  for (size_t k = 0; k < series.size(); k++) {
    CHECK(series[k].t == static_cast<int>(k));
    CHECK(series[k].s + series[k].i == 500);
  }
}

TEST_CASE("summary metrics are computed from a run") {
  const SisParams params{0.1, 0.05, 0.2, 4};
  const std::vector<SisCounts> series = {
      {0, 8, 2}, {1, 6, 4}, {2, 4, 6}, {3, 4, 6}, {4, 4, 6},
  };

  const SisSummary s = summarize(series, 10, 4.0, params);

  CHECK_THAT(s.transmissibility, Catch::Matchers::WithinAbs(0.05 / 0.24, 1e-9));
  CHECK_THAT(s.threshold_ratio,
             Catch::Matchers::WithinAbs(4.0 * 0.05 / 0.24, 1e-9));
  CHECK_THAT(s.prevalence, Catch::Matchers::WithinAbs(0.6, 1e-9));
  CHECK_FALSE(s.extinct);
}
