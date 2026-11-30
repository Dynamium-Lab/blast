#pragma once

#include <blast>
#include <cstring>
#include <functional>

// A float build cannot use external NLopt (its C API is double-only); it requires
// the in-house SQP solver. Mirror the CMake FATAL_ERROR for header-only consumers
// who set the macros directly instead of going through Blast's CMake options.
#if !BLAST_USE_DOUBLES && !defined(BLAST_USE_NATIVE_SQP)
#error "Blast float build (BLAST_USE_DOUBLES=0) requires BLAST_USE_NATIVE_SQP: external NLopt is double-only."
#endif

namespace blast {
struct Optimization;
struct Objective;
struct ConstraintSelection;
struct Guess;

/**
 * @brief A custom constraint evaluated once per trajectory.
 *
 * Called with the problem and the decision vector x (free control points, then the duration
 * x->back()). Returns the constraint values, each satisfied when <= 0; the size must match the
 * count given to ConstraintSelection::add_global_constraint. opt->bspline.traj holds the
 * trajectory at x whenever the function is called, including the perturbed x of the finite
 * differences, so it need not recompute it (recomputing is harmless). Gradients are taken by
 * forward finite differences.
 */
using GlobalConstraintFunction = Array (*)(Optimization* opt, Array* x);

/**
 * @brief A custom constraint evaluated at every B-spline sample.
 *
 * Called with the problem, the decision vector x, the manipulator state at the sample and the
 * sample index. The state holds the forward kinematics, the collision model and the joint efforts
 * of the sample; its joint positions, velocities, accelerations and time are
 * opt->bspline.traj.pos/vel/acc.col(point) and opt->bspline.traj.t[point]. Returns the constraint
 * values, each satisfied when <= 0; the size must match the count given to
 * ConstraintSelection::add_point_constraint. The function must not recompute the trajectory.
 * The point-based methods (baseline, with_analytical_pva, with_analytical_dynamics) keep every
 * sample; the segment-based methods (with_segments, broadphase, double_broadphase) keep the worst
 * sample of each segment, value by value (done internally). Gradients are taken by forward finite
 * differences.
 */
using PointConstraintFunction = Array (*)(Optimization* opt, Array* x, ManipulatorTempData* state, u32 point);

using ConstraintFunction = GlobalConstraintFunction; // deprecated name of GlobalConstraintFunction
using ObjectiveFunction  = real (*)(Optimization*, Array*);

/**
 * @brief A custom objective with an analytical gradient.
 *
 * Returns the objective value at x. When grad is not null, also writes the gradient df/dx into it
 * (x->size values, already zeroed). Called with grad set once per solver gradient evaluation,
 * instead of the x_len + 1 evaluations a finite-difference ObjectiveFunction costs.
 */
using ObjectiveGradientFunction = real (*)(Optimization* opt, Array* x, Array* grad);

struct Objective {
  real time_weight = 1;
  // real energy_weight = 0; // not supported atm
  // real jerk_weight = 0; // not supported atm
  // real obstacle_avoidance_weight = 0; // not supported atm

  // Setup function to return the NLopt-compatible objective function
  std::vector<real>              k_extra_objectives{};
  std::vector<ObjectiveFunction> extra_objectives{}; // gradient by forward finite differences

  std::vector<real>                      k_extra_objectives_with_gradient{};
  std::vector<ObjectiveGradientFunction> extra_objectives_with_gradient{}; // analytical gradient

  /** @brief Adds k * function(x) to the cost; its gradient is taken by forward finite differences. */
  inline void add_custom_objective(ObjectiveFunction function, real k);
  /** @brief Adds k * function(x) to the cost, with the analytical gradient the function provides. */
  inline void add_custom_objective_with_gradient(ObjectiveGradientFunction function, real k);
};

struct Guess {
  enum GuessType : u32 {
    custom,
    random,
    shotgun,
    straight_line,
    from_list
  };

  GuessType type           = random;
  real      parameter      = 0;
  u32       n_random_shots = 100;
  Array     initial_x;
  Matrix    candidates;

  Guess() = default;

  // Constructor for Guess::custom, initializing initial_x
  explicit Guess(Array x_0) :
      type(Guess::custom),
      initial_x(std::move(x_0)) {
  }

  // Constructor for Guess::from_list, initializing candidates
  explicit Guess(Matrix m) :
      type(Guess::from_list),
      candidates(std::move(m)) {
  }

  // Constructor for Guess::shotgun, initializing n_random_shots
  explicit Guess(u32 shots) :
      type(Guess::shotgun),
      n_random_shots(shots) {
  }
};

enum ConstraintType : unsigned {
  position     = 1 << 0,
  velocity     = 1 << 1,
  acceleration = 1 << 2,
  collision    = 1 << 3,
};

enum class OptimizationMethod : u32 {
  with_segments,            // segment-based constraints (default)
  baseline,                 // point-based constraints, finite-difference gradients
  with_analytical_pva,      // point-based, analytical gradients for position/velocity/acceleration
  with_analytical_dynamics, // point-based, analytical gradients for PVA + torque dynamics
  broadphase,
  double_broadphase,
};

struct ConstraintSelection {
  bool position            = false;
  bool velocity            = false;
  bool acceleration        = false;
  bool torque              = false;
  bool jerk                = false; // not supported atm
  bool tool_speed          = false;
  bool self_collisions     = false;
  bool external_collisions = false;

  int n_collision_constraints   = 5; // todo: remove because of new paradigm
  int n_collision_skip          = 2; // todo: remove because of new paradigm
  int n_constraints             = 0;
  int n_constraints_per_segment = 0;

  bool               collect_x_each_iteration = false; // set to true to record optimization vector for all iterations
  std::vector<Array> x_list;

  std::vector<GlobalConstraintFunction> global_constraints   = {};
  std::vector<u32>                      n_global_constraints = {}; // values returned by each global constraint
  std::vector<PointConstraintFunction>  point_constraints    = {};
  std::vector<u32>                      n_point_constraints  = {}; // values returned by each point constraint, per sample

  /** @brief Adds a constraint evaluated once per trajectory, returning n_con values (see GlobalConstraintFunction). */
  void add_global_constraint(GlobalConstraintFunction constraint, int n_con);
  /** @brief Adds a constraint evaluated at every sample, returning n_con values per sample (see PointConstraintFunction). */
  void add_point_constraint(PointConstraintFunction constraint, int n_con);
  /** @brief Deprecated: same as add_global_constraint. */
  void add_constraint(GlobalConstraintFunction constraint, int n_con);

  /** @brief Values returned by all global constraints together. */
  u32 n_global_constraint_values() const;
  /** @brief Values returned by all point constraints together, for one sample. */
  u32 n_point_constraint_values() const;
};

struct Optimization {
  OptimizationMethod  method = OptimizationMethod::with_segments;
  Manipulator         manip;
  Bspline             bspline;
  Guess               guess;
  ConstraintSelection constraints;
  Objective           objective;
  Matrix              task;
  World               world;
  real                trajectory_start_time = 0;
  real                success_tolerance     = (real) 0.01; // dimensionless constraint violation threshold; tightening ensures
                                                           // this on the tightened limits implies zero violation on the true limits
                                                           // (except a position side widened past a pinned start/goal, at every
                                                           // sample of the trajectory, where the validation on the true limits decides)
  bool tighten_for_tolerance = true;                       // false skips the tightening (ablation only: an accepted
                                                           // solve may then violate the real limits by up to success_tolerance)
  real collision_buffer = (real) 0.001;                    // metres, between any two objects during the solve (each grows
                                                           // by half). success_tolerance may consume it, never more, so an
                                                           // accepted solve has no contact. Must be > 0 (else 1e-3). The default
                                                           // suits tight scenes; smaller values cost convergence

  real min_duration               = (real) 0.01;           // bounds on the trajectory duration T (seconds), the
  real max_duration               = 30;                    // last decision variable (see decision_bounds)
  real control_point_bound_margin = 0;                     // control points may leave the position limits by this fraction
                                                           // of each joint's range; raise it (e.g. 0.05) for tasks that must
                                                           // run close to a limit. See docs/guides/constraints.md
  bool bound_control_points = true;                        // false: duration bounds only. Set false for continuous-rotation
                                                           // joints, or when the task needs motion the box prevents
  int  max_tries = 1;                                      // Maximum number of tries in the optimization loop.
  int  max_eval  = 1000;                                   // Maximum number of function evaluations for a single NLopt call.
  real max_time  = 30;                                     // Maximum time (seconds) for a single NLopt call.

  // --- derived, do not set ---
  real collision_scale         = 1; // success_tolerance / collision_buffer while tightened, 1 otherwise
  real custom_constraint_shift = 0; // success_tolerance while tightened, 0 otherwise: added to every custom constraint value
  // True while tightened. Then a position bound the pinned start/goal lies on or outside is widened
  // past it (solver_position_min/max), and the first/last segment's collision constraints target the clearance the pinned
  // start [0] / goal [1] configuration achieves, so a pinned configuration at or near a limit does not create a
  // violated zero-gradient constraint. Clearances are measured against the planning geometry (distance +
  // collision_buffer). See tighten_for_success_tolerance, solver_position_min, ext_collision_constraint_params.
  bool                                          pinned_tightening_active = false;
  std::array<std::array<real, MAX_CAPSULES>, 2> pinned_col_clearance{};
  std::array<real, 2>                           pinned_self_clearance{};
  std::array<real, MAX_JOINTS>                  pinned_position_min{};                          // while pinned_tightening_active, the position bounds the solver
  std::array<real, MAX_JOINTS>                  pinned_position_max{};                          // enforces (read them through solver_position_min/max)

  std::array<BoundingVolumeHierarchy<AABBPair>, MAX_CAPSULES> time_bounding_volume_hierarchies; // should be std::array<> ? Never changes size

  void* custom_data;

  Array lower_bounds; // solver bounds of the last solve, filled by decision_bounds
  Array upper_bounds;

  Optimization() = delete;

  Optimization(const Manipulator& new_manip, const Task& new_task);

  Optimization(const Manipulator& new_manip, const Task& new_task, const Bspline& new_bspline);

  int x_len() const;

  void set_manip(Manipulator new_manip);
  void set_bspline(Bspline new_bspline);
  void set_guess(Guess new_guess);
  void set_constraints(ConstraintSelection new_constraints);
  void set_objective(Objective new_objective);
  void set_task(const Task& new_task);
  void set_world(World new_world);
};

inline void constraints_and_gradients_with_segments(const Array& x, Optimization& opt, Array& constraints,
                                                    Matrix& grad);
inline void constraints_and_gradients_with_broadphase(const Array& x, Optimization& opt, Array& constraints,
                                                      Matrix& grad);
inline void constraints_and_gradients_with_double_broadphase(const Array& x, Optimization& opt, Array& constraints,
                                                             Matrix& grad);
// inline void compute_constraints_with_segments(const Array& x, Optimization& opt, Array& constraints);
inline void nlopt_constraints_with_segments(unsigned m, real* result, unsigned x_len, const real* x, real* grad,
                                            void* f_data);
inline void nlopt_constraints_with_broadphase(unsigned m, real* result, unsigned x_len, const real* x, real* grad,
                                              void* f_data);
inline void nlopt_constraints_with_double_broadphase(unsigned m, real* result, unsigned x_len, const real* x, real* grad,
                                                     void* f_data);

inline void compute_constraints(real* result, Array& x, Optimization* opt);
inline void nlopt_constraints(unsigned m, real* result, unsigned x_len, const real* x, real* grad,
                              void* f_data);
inline real compute_objective(Array& current_x, Optimization* opt);
inline bool validate_task(Optimization* opt);

// Defined in optimization/optimization.hpp, used by optimization/constraints.hpp.
inline blast_fn real solver_position_min(const Optimization& opt, int joint);
inline blast_fn real solver_position_max(const Optimization& opt, int joint);

inline void nlopt_constraints_with_analytical_pva(unsigned m, real* result, unsigned xlen, const real* x, real* grad, void* f_data);
inline void nlopt_constraints_with_analytical_dynamics(unsigned m, real* result, unsigned xlen, const real* x, real* grad, void* f_data);


// inline real   bound_constraint(const real& value, const real& value_min, const real& value_max);
// inline Matrix get_J_tool(const Optimization* opt);
} // namespace blast

#include "optimization/constraints.hpp"
#include "optimization/initial_guess.hpp"
#include "optimization/objective.hpp"
#include "optimization/optimization.hpp"
