# Constraints

Constraints are toggled through the `ConstraintSelection` member of an `Optimization`
(`opt.constraints`). Only the enabled constraints are evaluated by the solver.

```cpp
Optimization opt(robot, task);

opt.constraints.position            = true;
opt.constraints.velocity            = true;
opt.constraints.acceleration        = true;
opt.constraints.torque              = true;
opt.constraints.tool_speed          = true;
opt.constraints.self_collisions     = true;
opt.constraints.external_collisions = true;  // requires opt.world to be set
```

| Constraint            | Meaning                                                 | Source of limits      |
|-----------------------|---------------------------------------------------------|-----------------------|
| `position`            | Joint angles stay within `[position_min, position_max]` | `ManipulatorLimits`   |
| `velocity`            | Joint velocities stay within `velocity_max`             | `ManipulatorLimits`   |
| `acceleration`        | Joint accelerations stay within `acceleration_max`      | `ManipulatorLimits`   |
| `torque`              | Joint torques stay within `torque_max`                  | `ManipulatorLimits`   |
| `tool_speed`          | The tool absolute speed stays within `tool_speed_max`   | `ManipulatorLimits`   |
| `self_collisions`     | Robot capsules do not collide with each other           | `ManipulatorCapsules` |
| `external_collisions` | Robot capsules do not collide with `World` obstacles    | `World`               |

## Constraint sampling: `OptimizationMethod`

How densely constraints are evaluated along the trajectory, and how collisions are searched,
is set by `opt.method` before calling `optimize`:

```cpp
// Default: one constraint per B-spline segment (fast, good for most problems).
opt.method = OptimizationMethod::with_segments;

// Point-based with finite-difference gradients (reference baseline).
opt.method = OptimizationMethod::baseline;

// Point-based with analytical gradients for position/velocity/acceleration.
opt.method = OptimizationMethod::with_analytical_pva;

// As above, plus analytical torque-dynamics gradients.
opt.method = OptimizationMethod::with_analytical_dynamics;

// Segment-based, with a bounding volume hierarchy over the obstacles (many obstacles).
opt.method = OptimizationMethod::broadphase;

// As broadphase, plus a hierarchy over each capsule's samples within a segment.
opt.method = OptimizationMethod::double_broadphase;

Result r = optimize(&opt);
```

The two broadphase methods read a hierarchy over the static obstacles that the caller
builds once, after setting the world (dynamic obstacles are handled internally):

```cpp
opt.world = world;
create_static_bounding_volume_hierarchy(opt.world, opt.world.static_bounding_volume_hierarchy);
```

They give the same constraints and gradients as `with_segments`, and follow the same
tightening and success rules below.

## Feasibility: `success_tolerance` and `collision_buffer`

`success_tolerance` sets the relative constraint-violation threshold below which a
solution is considered feasible:

```cpp
opt.success_tolerance = 0.01;  // 1% relative violation
opt.max_eval          = 5000;  // cap on function evaluations
```

It is the only feasibility bar: the solver's own constraint tolerance, the margin the
limits are tightened by during the solve, and the post-solve accept gate. The limits are
tightened by exactly this amount, and the output trajectory is validated on the true limits,
so **a solve reported successful satisfies the original, untightened limits** -- the
tolerance buys the solver an early exit, not a violation you have to check for afterwards.

`success_tolerance` is dimensionless (a fraction of a limit), so it cannot express a
collision distance. `collision_buffer` is its counterpart in metres:

```cpp
opt.collision_buffer = 0.001;  // default: 1 mm
```

Capsules and obstacles are each grown by `collision_buffer / 2` during the solve, so a
pairwise check carries exactly `collision_buffer`, and the collision constraint is rescaled so
`success_tolerance` lands on it. An accepted solve is therefore strictly clear of the
true geometry. `collision_buffer` is the slack the solver may consume, not clearance left over:
a 1 mm `collision_buffer` guarantees no penetration, not 1 mm of remaining gap. Larger values
perturb the geometry more during the solve and can make tightly constrained problems
harder to solve. It must be positive and should stay small for tight environments: the
default `1e-3` works well, while smaller values steepen the collision gradients
(`collision_scale = success_tolerance / collision_buffer`) and cost convergence. A value of
`0` or less is replaced by the default `1e-3`, with a printed notice.

Two exceptions keep the tightening from making a task impossible. The start and goal of a
stop-to-stop task are fixed, so constraints there cannot be improved by the solver:

- **Position** limits are tightened like the others. If the start or goal of a joint lies
  outside the tightened bound, that bound is moved out for the whole trajectory, to halfway
  between the endpoint and the true limit, so the fixed endpoint is strictly inside it. Only
  that side moves, and the constraint keeps its slope. The other side still reaches
  `success_tolerance` exactly at its true limit; on the widened side the solver may accept a
  position slightly past the true limit (by less than the tightening), and the check below then
  reports the solve as failed. An endpoint at, past, or within rounding of the true limit is not
  moved: there is no room left to widen into, and no trajectory from an endpoint at the limit can
  pass the check below.
- **Collisions** next to the start or goal (the first and last segment) aim for at most the
  clearance that endpoint itself has, instead of the full `collision_buffer`. A start that
  clears an obstacle by less than `collision_buffer` is still accepted; every other part of the
  trajectory keeps the full `collision_buffer`.

A solve is reported as a success only if the output trajectory (every `output_steps_ms`,
1 ms by default) also meets the true, untightened limits and has no contact with the true
geometry. The solver only sees its constraint points; this check also covers the trajectory
between them.

### Skipping the dense check

The dense check evaluates every constraint at every output sample after each solve, so its cost
grows with the trajectory's duration. Define `BLAST_SKIP_DENSE_VALIDATION` to `1` to compile it
out:

```cmake
target_compile_definitions(my_app PRIVATE BLAST_SKIP_DENSE_VALIDATION=1)
```

or `-DBLAST_SKIP_DENSE_VALIDATION=1` on the compiler command line, or
`#define BLAST_SKIP_DENSE_VALIDATION 1` before the first `#include <blast>`. It defaults to `0`
(check enabled). It is a preprocessor macro, not a CMake option, and the `blast` target does not
propagate it.

With the check skipped:

- `result.success` rests on the solver's own constraint points alone, evaluated against the
  tightened limits. The trajectory between those points, and the true limits, are not checked,
  so a successful result can violate a limit or touch an obstacle between constraint points.
- `result.success_false` is always `false`, and `max_constraint_more_points_value` and
  `max_constraint_more_points_idx` stay `0`.
- `result.trajectory` is unchanged: sampled every `output_steps_ms`, with the duration rounded
  up to a whole number of steps.

Skip the check only when something downstream validates the trajectory, or when the constraint
points are dense enough for your margins (raise `n_eval_points`, keep `collision_buffer` and
`success_tolerance` conservative).

Like `BLAST_MAX_JOINTS`, define it identically in every translation unit that includes Blast:
the optimizer is inline, and two definitions of it in one program are an ODR violation. The
Python bindings are always built with the check enabled.

Velocity, acceleration, torque, and tool speed do not need this exception: a stop-to-stop task
starts and ends at rest, so the endpoint values for those constraints are zero, well within any
tightened limit.

`opt.tighten_for_tolerance = false` disables the tightening entirely. It exists to
isolate its effect when measuring; with it off, an accepted solve may violate the real
limits by up to `success_tolerance`.

## Decision bounds: duration and control points

The solver's variables are the free B-spline control points and the duration `T`. Each has
a box the solver cannot leave, enforced exactly at every step:

```cpp
opt.min_duration = 0.01;               // T in [min_duration, max_duration], seconds
opt.max_duration = 30.0;
opt.control_point_bound_margin = 0.0;  // widen control-point box by this fraction of each joint's range
opt.bound_control_points = true;       // false: duration bounds only, no control-point box
```

With the control points inside the position limits, the whole trajectory is inside them
too (a B-spline stays within the hull of its control points).

The bounds are on by default. Set `bound_control_points = false` to keep only the duration bounds.

**Tasks close to a joint limit**: because the convex-hull property is conservative, control
points capped at the limit produce a trajectory that stays strictly inside it. Raise
`control_point_bound_margin` (e.g. `0.05`) to give the free control points room to create
a smooth curve through a near-limit region.

**Joints without position limits**: the control-point box falls back to `[-2π, 2π]`, which
covers all non-screwing stop-to-stop tasks. Set `bound_control_points = false` to remove
the box entirely, for example for continuous-rotation joints.

An initial guess outside the box is clamped into it.

See the [API reference](../api/cpp/index.md) for the full `ConstraintSelection` and
`OptimizationMethod` definitions.
