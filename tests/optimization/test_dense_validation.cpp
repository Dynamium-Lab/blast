// Built twice by tests/CMakeLists.txt: as test_dense_validation (default, BLAST_SKIP_DENSE_VALIDATION == 0)
// and as test_skip_dense_validation (BLAST_SKIP_DENSE_VALIDATION=1). The same checks run in both builds;
// only the dense-validation fields of Result differ.
#define CATCH_CONFIG_MAIN
#include <blast>
#include <catch2/catch.hpp>

#include "test_helper.hpp"

using namespace blast;
using Catch::Matchers::WithinAbs;

#ifndef BLAST_SKIP_DENSE_VALIDATION
#error "<blast> must define BLAST_SKIP_DENSE_VALIDATION"
#endif

static_assert(BLAST_SKIP_DENSE_VALIDATION == 0 || BLAST_SKIP_DENSE_VALIDATION == 1,
              "BLAST_SKIP_DENSE_VALIDATION must be 0 or 1");

namespace {

Task make_UR5e_task() {
  Array start = {1.94822, 0.473555, -0.0255247, -0.448375, 0.370356, -3.12883};
  Array end   = {2.5825, 0.0700, -0.3892, 0.3196, 0.9927, -3.17328};
  return Task::stop_to_stop(start, end);
}

// Checks that hold whether or not dense validation ran: a successful result carries a trajectory sampled
// every output_steps_ms, whose duration is a whole number of steps and matches result.x.
void check_successful_result(const Result& result, const Optimization& opt, u32 output_steps_ms) {
  REQUIRE(result.success);
  CHECK_FALSE(result.success_false);
  CHECK(result.num_tries >= 1);

  const Trajectory& traj = result.trajectory;
  REQUIRE(traj.t.size >= 2);

  const real step = (real) output_steps_ms * (real) 1e-3;
  const real T    = traj.t.back();

  CHECK_THAT(traj.t[0], WithinAbs(0, test::abs_tol));
  CHECK_THAT(traj.t[1] - traj.t[0], WithinAbs(step, (real) 1e-6));
  CHECK_THAT(T, WithinAbs(result.x.back(), test::abs_tol));
  CHECK_THAT(T, WithinAbs((real) (traj.t.size - 1) * step, (real) 1e-6));

  // Stop to stop: the trajectory starts and ends at the task's positions, at rest. opt.task holds the
  // positions the solver used (angles unwrapped by initialize_optimization).
  const u32 last = traj.t.size - 1;
  for (i32 j = 0; j < (i32) traj.pos.rows; j++) {
    CHECK_THAT(traj.pos(j, 0), WithinAbs(opt.task(j, 0), test::approx_tol));
    CHECK_THAT(traj.pos(j, last), WithinAbs(opt.task(j, 3), test::approx_tol));
    CHECK_THAT(traj.vel(j, 0), WithinAbs(0, test::approx_tol));
    CHECK_THAT(traj.vel(j, last), WithinAbs(0, test::approx_tol));
  }
}

} // namespace

TEST_CASE("dense validation: successful result for each method", "[Optimization][DenseValidation]") {
  // The point-based methods share one validation block, so baseline stands for them.
  const auto method          = GENERATE(OptimizationMethod::with_segments, OptimizationMethod::baseline);
  const u32  output_steps_ms = GENERATE(1u, 4u);
  CAPTURE((int) method, output_steps_ms);

  Manipulator  robot = make_UR5e();
  Task         task  = make_UR5e_task();
  Optimization opt(robot, task); // pva + tool_speed constraints by default
  opt.method = method;

  Result result = optimize(&opt, output_steps_ms);
  check_successful_result(result, opt, output_steps_ms);

#if BLAST_SKIP_DENSE_VALIDATION
  // The dense pass never ran: its fields keep their defaults.
  CHECK(result.max_constraint_more_points_value == 0);
  CHECK(result.max_constraint_more_points_idx == 0);
#else
  // The dense pass ran on the true limits and found every constraint satisfied.
  CHECK(result.max_constraint_more_points_value < 0);
#endif
}
