#define CATCH_CONFIG_MAIN
#include "catch2/catch.hpp"

#include <algorithm>
#include <blast>
#include <cmath>
#include <random>
#include <vector>

using namespace blast;

TEST_CASE("bound_constraint - center is fully satisfied (-1)", "[Optimization][Constraints]") {
  CHECK(bound_constraint(0.0, -1.0, 1.0) == Approx(-1.0));
  CHECK(bound_constraint(5.0, 0.0, 10.0) == Approx(-1.0));
}

TEST_CASE("bound_constraint - at boundary is zero", "[Optimization][Constraints]") {
  CHECK(bound_constraint(1.0, -1.0, 1.0) == Approx(0.0));
  CHECK(bound_constraint(-1.0, -1.0, 1.0) == Approx(0.0));
  CHECK(bound_constraint(10.0, 0.0, 10.0) == Approx(0.0));
}

TEST_CASE("bound_constraint - beyond boundary is positive (violated)", "[Optimization][Constraints]") {
  CHECK(bound_constraint(2.0, -1.0, 1.0) > 0);
  CHECK(bound_constraint(-2.0, -1.0, 1.0) > 0);
}

TEST_CASE("abs_constraint - zero is fully satisfied (-1)", "[Optimization][Constraints]") {
  CHECK(abs_constraint(0.0, 1.0) == Approx(-1.0));
  CHECK(abs_constraint(0.0, 5.0) == Approx(-1.0));
}

TEST_CASE("abs_constraint - at max is zero (at limit)", "[Optimization][Constraints]") {
  CHECK(abs_constraint(1.0, 1.0) == Approx(0.0));
  CHECK(abs_constraint(-1.0, 1.0) == Approx(0.0));
}

TEST_CASE("abs_constraint - beyond max is positive (violated)", "[Optimization][Constraints]") {
  CHECK(abs_constraint(2.0, 1.0) > 0);
  CHECK(abs_constraint(-2.0, 1.0) > 0);
}

TEST_CASE("abs_constraint_analytical<true> - value matches abs_constraint, gradient has correct sign", "[Optimization][Constraints]") {
  {
    auto [c, g] = abs_constraint_analytical<true>(2.0, 4.0);
    CHECK(c == Approx(abs_constraint(2.0, 4.0)));
    CHECK(g == Approx(1.0 / 4.0));
  }
  {
    auto [c, g] = abs_constraint_analytical<true>(-2.0, 4.0);
    CHECK(c == Approx(abs_constraint(-2.0, 4.0)));
    CHECK(g == Approx(-1.0 / 4.0));
  }
}

TEST_CASE("abs_constraint_analytical<false> - gradient is zero", "[Optimization][Constraints]") {
  auto [c, g] = abs_constraint_analytical<false>(2.0, 4.0);
  CHECK(c == Approx(abs_constraint(2.0, 4.0)));
  CHECK(g == 0);
}

TEST_CASE("bound_constraint_analytical<true> - value matches bound_constraint, gradient correct sign", "[Optimization][Constraints]") {
  {
    // value > center: gradient should be +2/range
    auto [c, g] = bound_constraint_analytical<true>(0.5, -1.0, 1.0);
    CHECK(c == Approx(bound_constraint(0.5, -1.0, 1.0)));
    CHECK(g == Approx(2.0 / 2.0));
  }
  {
    // value < center: gradient should be -2/range
    auto [c, g] = bound_constraint_analytical<true>(-0.5, -1.0, 1.0);
    CHECK(c == Approx(bound_constraint(-0.5, -1.0, 1.0)));
    CHECK(g == Approx(-2.0 / 2.0));
  }
}

TEST_CASE("bound_constraint_analytical<false> - gradient is zero", "[Optimization][Constraints]") {
  auto [c, g] = bound_constraint_analytical<false>(0.5, -1.0, 1.0);
  CHECK(c == Approx(bound_constraint(0.5, -1.0, 1.0)));
  CHECK(g == 0);
}

TEST_CASE("abs_constraint(p - center, half_range) == bound_constraint(p, pmin, pmax)", "[Optimization][Constraints]") {
  auto check_equiv = [](real p, real pmin, real pmax) {
    const real center     = (pmax + pmin) / 2;
    const real half_range = (pmax - pmin) / 2;
    CHECK(abs_constraint(p - center, half_range) == Approx(bound_constraint(p, pmin, pmax)));
  };
  check_equiv(0.0, -1.0, 1.0);  // center, symmetric bounds
  check_equiv(0.5, -1.0, 1.0);  // positive offset, symmetric bounds
  check_equiv(-0.5, -1.0, 1.0); // negative offset, symmetric bounds
  check_equiv(1.0, -1.0, 1.0);  // at boundary
  check_equiv(3.0, 1.0, 5.0);   // center, asymmetric bounds
  check_equiv(1.5, 1.0, 5.0);   // inside, asymmetric bounds
  check_equiv(5.0, 1.0, 5.0);   // at boundary, asymmetric bounds
  check_equiv(0.0, -2.0, 1.0);  // offset center
}

TEST_CASE("bound_constraint_analytical - INF limits return -1 (unconstrained)", "[Optimization][Constraints]") {
  {
    auto [c, g] = bound_constraint_analytical<true>(100.0, -INF_REAL, 1.0);
    CHECK(c == Approx(-1.0));
    CHECK(g == 0);
  }
  {
    auto [c, g] = bound_constraint_analytical<true>(100.0, -1.0, INF_REAL);
    CHECK(c == Approx(-1.0));
    CHECK(g == 0);
  }
}

// ------------------------------------------------------------------------------------------------
// Tool and payload collisions in constraints_and_gradients_with_segments

// Collision models of the tool and the payload against the world, in constraints_and_gradients_with_segments.
// Each tool and payload collision object adds one external-collision row per segment, after the capsule rows:
// [capsules..., tool objects..., payload objects...], with the sign and scale of the capsule rows. An object is
// given in the tool (payload) frame that forward_kinematics reports in tool_position/tool_rotation
// (payload_position/payload_rotation). The references below are computed independently of compute_collision_model
// and test_collisions_at_point, from world spheres only, so that every distance has a closed form.
#if BLAST_USE_DOUBLES
constexpr real value_tolerance             = 1e-6;
constexpr real finite_difference_step      = 1e-6;
constexpr real finite_difference_tolerance = 1e-3;
#else
constexpr real value_tolerance             = (real) 1e-3;
constexpr real finite_difference_step      = (real) 1e-3;
constexpr real finite_difference_tolerance = (real) 1e-1;
#endif

// ------------------------------------------------------------------------------------------------
// Problem setup

static const Mat3 rotation_z_90 = {0, 1, 0, -1, 0, 0, 0, 0, 1};
static const Mat3 rotation_x_90 = {1, 0, 0, 0, 0, 1, 0, -1, 0};

static Array gen3_start() {
  return get_gen3_home();
}

static Array gen3_goal() {
  return wrap2pi(deg2rad(Array({60, 40, 150, -100, 30, 70, 60})));
}

static World sphere_world() {
  World world;
  world.add_sphere(Vec3{(real) 0.45, (real) 0.15, (real) 0.45}, (real) 0.10);
  world.add_sphere(Vec3{(real) 0.20, (real) 0.35, (real) 0.30}, (real) 0.08);
  world.add_sphere(Vec3{(real) 0.30, -(real) 0.30, (real) 0.60}, (real) 0.09);
  world.add_sphere(Vec3{(real) 0.05, (real) 0.10, (real) 1.05}, (real) 0.10);
  return world;
}

static CollisionObject make_object(const Sphere& sphere) {
  CollisionObject object;
  object.emplace<Sphere>();
  object.sphere = sphere;
  return object;
}

static CollisionObject make_object(const Capsule& capsule) {
  CollisionObject object;
  object.emplace<Capsule>();
  object.capsule = capsule;
  return object;
}

static CollisionObject make_object(const Box& box) {
  CollisionObject object;
  object.emplace<Box>();
  object.box = box;
  return object;
}

static CollisionObject make_object(const PointCloud& point_cloud) {
  CollisionObject object;
  object.emplace<PointCloud>();
  object.point_cloud = point_cloud;
  return object;
}

// Objects in the tool frame, off its origin and asymmetric so that a missing or doubled rotation shows.
static Sphere tool_sphere() {
  return {Vec3{(real) 0.02, -(real) 0.01, (real) 0.08}, (real) 0.05};
}

static Capsule tool_capsule() {
  return {Vec3{(real) 0.01, -(real) 0.04, (real) 0.05}, Vec3{(real) 0.03, (real) 0.06, (real) 0.10}, (real) 0.03};
}

static Box tool_box() {
  return {Vec3{(real) 0.01, (real) 0.02, (real) 0.07}, Vec3{(real) 0.04, (real) 0.02, (real) 0.03}, rotation_z_90};
}

// The 8 corners of tool_box(): its convex hull is the box.
static PointCloud tool_box_corners() {
  const Box  box = tool_box();
  PointCloud point_cloud;
  point_cloud.position = {0, 0, 0};
  for (int sx = -1; sx <= 1; sx += 2)
    for (int sy = -1; sy <= 1; sy += 2)
      for (int sz = -1; sz <= 1; sz += 2)
        point_cloud.points.push_back(box.center + box.rotation * Vec3{(real) sx * box.extents.x, (real) sy * box.extents.y, (real) sz * box.extents.z});
  return point_cloud;
}

static Tool make_tool(const std::vector<CollisionObject>& collision_model) {
  Tool tool;
  tool.position        = {(real) 0.01, -(real) 0.02, (real) 0.12};
  tool.rotation        = rotation_z_90 * rotation_x_90;
  tool.collision_model = collision_model;
  return tool;
}

// The tool at the last joint frame, so that the payload frame is the same whether it is read from the tool or
// from the last joint.
static Tool make_flange_tool(const std::vector<CollisionObject>& collision_model) {
  Tool tool;
  tool.collision_model = collision_model;
  return tool;
}

static Payload make_payload(const std::vector<CollisionObject>& collision_model) {
  Payload payload;
  payload.position        = {-(real) 0.02, (real) 0.03, (real) 0.20};
  payload.rotation        = rotation_x_90;
  payload.collision_model = collision_model;
  return payload;
}

// External collisions only, so each segment holds only the collision rows.
static Optimization make_optimization(const Manipulator& manip, const Array& start = gen3_start(), const Array& goal = gen3_goal(),
                                      OptimizationMethod method = OptimizationMethod::with_segments) {
  Optimization opt(manip, Task::stop_to_stop(start, goal));
  opt.method         = method;
  opt.world          = sphere_world();
  auto& selection    = opt.constraints;
  selection.position = selection.velocity = selection.acceleration = selection.torque = selection.tool_speed = selection.self_collisions = false;
  selection.external_collisions                                                                                                          = true;
  initialize_optimization_with_segments(&opt);
  n_con_with_segments(&opt);
  return opt;
}

static Array noisy_guess(Optimization& opt, int trial) {
  std::mt19937                   random_engine(11 + trial);
  std::normal_distribution<real> noise(0, (real) 0.2);
  Array                          x = guess_straight_line(&opt);
  x.back()                         = 1 + (real) 0.3 * (real) trial;
  for (u32 variable = 0; variable + 1 < x.size; variable++)
    x[variable] += noise(random_engine);
  return x;
}

// The three methods with segment-structured constraints (one row per capsule, tool object and payload object per
// segment) and their constraint functions.
static const std::vector<OptimizationMethod> segment_methods = {OptimizationMethod::with_segments, OptimizationMethod::broadphase, OptimizationMethod::double_broadphase};

static const char* method_name(OptimizationMethod method) {
  switch (method) {
    case OptimizationMethod::with_segments:
      return "with_segments";
    case OptimizationMethod::broadphase:
      return "broadphase";
    case OptimizationMethod::double_broadphase:
      return "double_broadphase";
    case OptimizationMethod::baseline:
      return "baseline";
    case OptimizationMethod::with_analytical_pva:
      return "with_analytical_pva";
    default:
      return "with_analytical_dynamics";
  }
}

static void segment_constraints_and_gradients(const Array& x, Optimization& opt, Array& constraints, Matrix& gradient) {
  switch (opt.method) {
    case OptimizationMethod::broadphase:
      constraints_and_gradients_with_broadphase(x, opt, constraints, gradient);
      break;
    case OptimizationMethod::double_broadphase:
      constraints_and_gradients_with_double_broadphase(x, opt, constraints, gradient);
      break;
    default:
      constraints_and_gradients_with_segments(x, opt, constraints, gradient);
      break;
  }
}

// ------------------------------------------------------------------------------------------------
// Independent references

struct Frame {
  Vec3 position;
  Mat3 rotation;
};

static Vec3 to_world(const Frame& frame, const Vec3& point) {
  return frame.position + frame.rotation * point;
}

// Signed distance from a sphere to an oriented box, negative inside, in the box frame.
static real distance_to_box(const Sphere& sphere, const Vec3& box_center, const Mat3& box_rotation, const Vec3& extents) {
  const Vec3 local   = transpose(box_rotation) * (sphere.center - box_center);
  const Vec3 clamped = {std::clamp(local.x, -extents.x, extents.x), std::clamp(local.y, -extents.y, extents.y), std::clamp(local.z, -extents.z, extents.z)};
  const real inside  = std::max({std::abs(local.x) - extents.x, std::abs(local.y) - extents.y, std::abs(local.z) - extents.z});
  return (inside > 0 ? norm(local - clamped) : inside) - sphere.radius;
}

// Signed distance from a world sphere to a collision object given in `frame`.
static real distance_in_frame(const CollisionObject& object, const Frame& frame, const Sphere& obstacle) {
  switch (object.type) {
    case CollisionObjectType::sphere:
      return norm(to_world(frame, object.sphere.center) - obstacle.center) - object.sphere.radius - obstacle.radius;
    case CollisionObjectType::capsule: {
      const Capsule capsule = {to_world(frame, object.capsule.p1), to_world(frame, object.capsule.p2), object.capsule.radius};
      return distance(capsule, obstacle);
    }
    case CollisionObjectType::box:
      return distance_to_box(obstacle, to_world(frame, object.box.center), frame.rotation * object.box.rotation, object.box.extents);
    case CollisionObjectType::point_cloud: { // only the corners of tool_box() are used here
      const Box box = tool_box();
      return distance_to_box(obstacle, to_world(frame, box.center), frame.rotation * box.rotation, box.extents);
    }
    default:
      FAIL("unexpected collision object type");
      return 0;
  }
}

static real distance_to_world(const CollisionObject& object, const Frame& frame, const World& world) {
  real distance_min = INF_REAL;
  for (const auto& obstacle: world.spheres)
    distance_min = std::min(distance_min, distance_in_frame(object, frame, obstacle));
  return distance_min;
}

// Expected tool and payload rows of every segment, [tool objects..., payload objects...] per segment: the worst
// (largest) -(distance + shift) * scale over the samples of the segment, with the parameters of the segment and
// object. While tightened, a point cloud (which does not grow) is collision_buffer / 2 closer. Reads the samples of
// the last call to constraints_and_gradients_with_segments.
static std::vector<real> expected_attachment_rows(Optimization& opt) {
  const int   n_segments           = (int) opt.bspline.n_ctrl - (int) opt.bspline.degree;
  const int   n_points_per_segment = (int) opt.bspline.n_points / n_segments;
  const auto& manip                = opt.manip;
  const int   n_tool               = manip.has_tool ? (int) manip.tool.collision_model.size() : 0;
  const int   n_payload            = manip.has_payload ? (int) manip.payload.collision_model.size() : 0;

  std::vector<real>   rows((size_t) (n_segments * (n_tool + n_payload)), -INF_REAL);
  ManipulatorTempData manip_data;
  for (int segment = 0; segment < n_segments; segment++) {
    for (int point_in_segment = 0; point_in_segment < n_points_per_segment; point_in_segment++) {
      const Array p = opt.bspline.traj.pos.col(segment * n_points_per_segment + point_in_segment);
      forward_kinematics(manip, manip_data, p);
      const Frame tool_frame    = {manip_data.tool_position, manip_data.tool_rotation};
      const Frame payload_frame = {manip_data.payload_position, manip_data.payload_rotation};
      for (int k = 0; k < n_tool + n_payload; k++) {
        const auto& object   = k < n_tool ? manip.tool.collision_model[k] : manip.payload.collision_model[k - n_tool];
        real        distance = distance_to_world(object, k < n_tool ? tool_frame : payload_frame, opt.world);
        if (opt.pinned_tightening_active && object.type == CollisionObjectType::point_cloud)
          distance -= opt.collision_buffer / 2;
        const auto params = ext_collision_constraint_params(opt, segment, n_segments, manip._n_caps + k);
        real&      row    = rows[(size_t) (segment * (n_tool + n_payload) + k)];
        row               = std::max(row, -(distance + params.shift) * params.scale);
      }
    }
  }
  return rows;
}

// Runs the segment method of `opt` (opt.method) and checks every row against the capsule rows of `capsules_only` (the same problem
// without tool or payload) and against expected_attachment_rows().
static void check_rows(Optimization& opt, Optimization& capsules_only) {
  const int n_segments = (int) opt.bspline.n_ctrl - (int) opt.bspline.degree;
  const int n_capsules = opt.manip._n_caps;
  const int n_attached = (opt.manip.has_tool ? (int) opt.manip.tool.collision_model.size() : 0) +
                         (opt.manip.has_payload ? (int) opt.manip.payload.collision_model.size() : 0);
  REQUIRE(opt.constraints.n_constraints_per_segment == n_capsules + n_attached);
  REQUIRE(capsules_only.constraints.n_constraints_per_segment == n_capsules);

  for (int trial = 0; trial < 3; trial++) {
    const Array x = noisy_guess(opt, trial);
    Array       constraints(opt.constraints.n_constraints);
    Array       capsule_constraints(capsules_only.constraints.n_constraints);
    Matrix      no_gradient;
    segment_constraints_and_gradients(x, capsules_only, capsule_constraints, no_gradient);
    segment_constraints_and_gradients(x, opt, constraints, no_gradient);
    const auto expected = expected_attachment_rows(opt);

    for (int segment = 0; segment < n_segments; segment++) {
      const int first_row = segment * opt.constraints.n_constraints_per_segment;
      for (int capsule = 0; capsule < n_capsules; capsule++) {
        INFO("trial " << trial << ", segment " << segment << ", capsule " << capsule);
        CHECK(is_close(constraints[first_row + capsule], capsule_constraints[segment * n_capsules + capsule], value_tolerance));
      }
      for (int k = 0; k < n_attached; k++) {
        INFO("trial " << trial << ", segment " << segment << ", tool/payload object " << k);
        CHECK(constraints[first_row + n_capsules + k] == Approx(expected[(size_t) (segment * n_attached + k)]).margin(value_tolerance));
      }
    }
  }
}

// ------------------------------------------------------------------------------------------------
// Constraint count

TEST_CASE("n_con_with_segments counts one external-collision row per tool and payload object", "[Optimization][Constraints]") {
  Manipulator manip = make_Kinova_Gen3();
  manip.set_tool(make_tool({make_object(tool_sphere()), make_object(tool_box())}));
  manip.set_payload(make_payload({make_object(tool_capsule())}));
  const int n_capsules = manip._n_caps;

  SECTION("external collisions only") {
    Optimization opt        = make_optimization(manip);
    const int    n_segments = (int) opt.bspline.n_ctrl - (int) opt.bspline.degree;
    CHECK(opt.constraints.n_constraints_per_segment == n_capsules + 2 + 1);
    CHECK(opt.constraints.n_constraints == n_segments * (n_capsules + 2 + 1));
  }

  SECTION("no rows when external collisions are off") {
    Optimization opt(manip, Task::stop_to_stop(gen3_start(), gen3_goal()));
    opt.constraints.external_collisions = false;
    opt.constraints.position            = true;
    initialize_optimization_with_segments(&opt);
    n_con_with_segments(&opt);
    CHECK(opt.constraints.n_constraints_per_segment == (int) manip.n_joints);
  }

  SECTION("a tool without collision objects adds no row") {
    Manipulator bare = make_Kinova_Gen3();
    bare.set_tool(make_tool({}));
    Optimization opt = make_optimization(bare);
    CHECK(opt.constraints.n_constraints_per_segment == n_capsules);
  }
}

// ------------------------------------------------------------------------------------------------
// Collision model placement (what with_segments reads at every sample)

TEST_CASE("compute_collision_model places the tool objects in the tool frame", "[Optimization][Constraints]") {
  Manipulator         manip = make_Kinova_Gen3();
  ManipulatorTempData manip_data;
  const Array         p = gen3_goal();

  SECTION("sphere") {
    manip.set_tool(make_tool({make_object(tool_sphere())}));
    forward_kinematics(manip, manip_data, p);
    compute_collision_model(manip, manip_data);
    const Frame frame = {manip_data.tool_position, manip_data.tool_rotation};
    REQUIRE(manip_data.tool_collision_model.size() == 1);
    const auto& placed = manip_data.tool_collision_model[0];
    REQUIRE(placed.type == CollisionObjectType::sphere);
    CHECK(is_close(placed.sphere.center, to_world(frame, tool_sphere().center), value_tolerance));
    CHECK(placed.sphere.radius == Approx(tool_sphere().radius));
  }

  SECTION("capsule") {
    manip.set_tool(make_tool({make_object(tool_capsule())}));
    forward_kinematics(manip, manip_data, p);
    compute_collision_model(manip, manip_data);
    const Frame frame = {manip_data.tool_position, manip_data.tool_rotation};
    REQUIRE(manip_data.tool_collision_model.size() == 1);
    const auto& placed = manip_data.tool_collision_model[0];
    REQUIRE(placed.type == CollisionObjectType::capsule);
    CHECK(is_close(placed.capsule.p1, to_world(frame, tool_capsule().p1), value_tolerance));
    CHECK(is_close(placed.capsule.p2, to_world(frame, tool_capsule().p2), value_tolerance));
    CHECK(placed.capsule.radius == Approx(tool_capsule().radius));
  }

  SECTION("box") {
    manip.set_tool(make_tool({make_object(tool_box())}));
    forward_kinematics(manip, manip_data, p);
    compute_collision_model(manip, manip_data);
    const Frame frame = {manip_data.tool_position, manip_data.tool_rotation};
    REQUIRE(manip_data.tool_collision_model.size() == 1);
    const auto& placed = manip_data.tool_collision_model[0];
    REQUIRE(placed.type == CollisionObjectType::box);
    CHECK(is_close(placed.box.center, to_world(frame, tool_box().center), value_tolerance));
    CHECK(is_close(placed.box.extents, tool_box().extents, value_tolerance));
    const Mat3 expected_rotation = frame.rotation * tool_box().rotation;
    for (int column = 0; column < 3; column++)
      CHECK(is_close(placed.box.rotation.col_copy(column), expected_rotation.col_copy(column), value_tolerance));
  }

  SECTION("point cloud") {
    manip.set_tool(make_tool({make_object(tool_box_corners())}));
    forward_kinematics(manip, manip_data, p);
    compute_collision_model(manip, manip_data);
    const Frame frame = {manip_data.tool_position, manip_data.tool_rotation};
    REQUIRE(manip_data.tool_collision_model.size() == 1);
    const auto& placed = manip_data.tool_collision_model[0];
    REQUIRE(placed.type == CollisionObjectType::point_cloud);
    const auto local = tool_box_corners();
    REQUIRE(placed.point_cloud.points.size() == local.points.size());
    // world frame: either the points are moved, or the cloud carries the pose; check the points it stands for
    const Frame cloud_frame = {placed.point_cloud.position, placed.point_cloud.rotation};
    for (size_t i = 0; i < local.points.size(); i++)
      CHECK(is_close(to_world(cloud_frame, placed.point_cloud.points[i]), to_world(frame, local.points[i]), value_tolerance));
  }
}

TEST_CASE("compute_collision_model keeps the pose of a point cloud inside the tool and payload frames", "[Optimization][Constraints]") {
  PointCloud posed  = tool_box_corners();
  posed.position    = {(real) 0.03, -(real) 0.02, (real) 0.10};
  posed.rotation    = rotation_x_90;
  Manipulator manip = make_Kinova_Gen3();
  manip.set_tool(make_flange_tool({make_object(posed)}));
  manip.set_payload(make_payload({make_object(posed)}));
  ManipulatorTempData manip_data;
  forward_kinematics(manip, manip_data, gen3_goal());
  compute_collision_model(manip, manip_data);

  const auto check = [&](const CollisionObject& placed, const Frame& frame) {
    REQUIRE(placed.type == CollisionObjectType::point_cloud);
    REQUIRE(placed.point_cloud.points.size() == posed.points.size());
    const Frame cloud_in_frame = {posed.position, posed.rotation};
    for (size_t i = 0; i < posed.points.size(); i++)
      CHECK(is_close(placed.point_cloud.points[i], to_world(frame, to_world(cloud_in_frame, posed.points[i])), value_tolerance));
  };
  check(manip_data.tool_collision_model[0], {manip_data.tool_position, manip_data.tool_rotation});
  check(manip_data.payload_collision_model[0], {manip_data.payload_position, manip_data.payload_rotation});
}

TEST_CASE("distance(Capsule, PointCloud) is the signed distance: the capsule radius is taken off", "[World][Distance]") {
  PointCloud cloud;
  cloud.position        = {0, 0, 0};
  cloud.points          = {Vec3{1, 0, 0}, Vec3{1, 1, 0}, Vec3{1, 0, 1}, Vec3{1, 1, 1}};
  const Capsule capsule = {Vec3{0, 0, 0}, Vec3{0, 1, 1}, (real) 0.25};
  CHECK(distance(capsule, cloud) == Approx(0.75).margin(value_tolerance)); // 1 from the face, minus the radius
  CHECK(distance(capsule, cloud) == Approx(distance(capsule, cloud.points)).margin(value_tolerance));
  const Capsule overlapping = {Vec3{(real) 0.5, (real) 0.2, (real) 0.2}, Vec3{(real) 1.5, (real) 0.2, (real) 0.2}, (real) 0.25};
  CHECK(distance(overlapping, cloud) < 0);
}

TEST_CASE("compute_collision_model places the payload objects in payload_collision_model in the payload frame", "[Optimization][Constraints]") {
  Manipulator manip = make_Kinova_Gen3();
  manip.set_tool(make_flange_tool({make_object(tool_sphere())}));
  manip.set_payload(make_payload({make_object(tool_capsule()), make_object(tool_box())}));
  ManipulatorTempData manip_data;
  forward_kinematics(manip, manip_data, gen3_goal());
  compute_collision_model(manip, manip_data);
  const Frame tool_frame    = {manip_data.tool_position, manip_data.tool_rotation};
  const Frame payload_frame = {manip_data.payload_position, manip_data.payload_rotation};

  // the tool model is left as it is
  REQUIRE(manip_data.tool_collision_model.size() == 1);
  REQUIRE(manip_data.tool_collision_model[0].type == CollisionObjectType::sphere);
  CHECK(is_close(manip_data.tool_collision_model[0].sphere.center, to_world(tool_frame, tool_sphere().center), value_tolerance));

  REQUIRE(manip_data.payload_collision_model.size() == 2);
  REQUIRE(manip_data.payload_collision_model[0].type == CollisionObjectType::capsule);
  REQUIRE(manip_data.payload_collision_model[1].type == CollisionObjectType::box);
  CHECK(is_close(manip_data.payload_collision_model[0].capsule.p1, to_world(payload_frame, tool_capsule().p1), value_tolerance));
  CHECK(is_close(manip_data.payload_collision_model[0].capsule.p2, to_world(payload_frame, tool_capsule().p2), value_tolerance));
  CHECK(is_close(manip_data.payload_collision_model[1].box.center, to_world(payload_frame, tool_box().center), value_tolerance));
}

// ------------------------------------------------------------------------------------------------
// Constraint values

TEST_CASE("with_segments: a tool object's row is its worst distance to the world over the segment", "[Optimization][Constraints]") {
  Optimization capsules_only = make_optimization(make_Kinova_Gen3());
  Manipulator  manip         = make_Kinova_Gen3();

  SECTION("sphere") {
    manip.set_tool(make_tool({make_object(tool_sphere())}));
  }
  SECTION("capsule") {
    manip.set_tool(make_tool({make_object(tool_capsule())}));
  }
  SECTION("box") {
    manip.set_tool(make_tool({make_object(tool_box())}));
  }
  SECTION("point cloud") {
    manip.set_tool(make_tool({make_object(tool_box_corners())}));
  }
  SECTION("several objects of different types") {
    manip.set_tool(make_tool({make_object(tool_sphere()), make_object(tool_capsule()), make_object(tool_box())}));
  }

  Optimization opt = make_optimization(manip);
  check_rows(opt, capsules_only);
}

TEST_CASE("with_segments: payload rows follow the tool rows", "[Optimization][Constraints]") {
  Optimization capsules_only = make_optimization(make_Kinova_Gen3());
  Manipulator  manip         = make_Kinova_Gen3();

  SECTION("payload only") {
    manip.set_payload(make_payload({make_object(tool_sphere()), make_object(tool_box())}));
  }
  SECTION("tool and payload") {
    manip.set_tool(make_flange_tool({make_object(tool_sphere())}));
    manip.set_payload(make_payload({make_object(tool_capsule()), make_object(tool_box())}));
  }

  Optimization opt = make_optimization(manip);
  check_rows(opt, capsules_only);
}

TEST_CASE("with_segments: a tool object inside an obstacle gives a positive constraint", "[Optimization][Constraints]") {
  // An obstacle centred on the tool sphere at the start pose: the start sample is the deepest one of the first segment.
  Manipulator manip = make_Kinova_Gen3();
  manip.set_tool(make_tool({make_object(tool_sphere())}));
  ManipulatorTempData manip_data;
  forward_kinematics(manip, manip_data, gen3_start());
  const Vec3 tool_sphere_world = to_world({manip_data.tool_position, manip_data.tool_rotation}, tool_sphere().center);

  Optimization opt = make_optimization(manip);
  opt.world        = World();
  opt.world.add_sphere(tool_sphere_world, (real) 0.02);

  const Array x = guess_straight_line(&opt);
  Array       constraints(opt.constraints.n_constraints);
  Matrix      no_gradient;
  constraints_and_gradients_with_segments(x, opt, constraints, no_gradient);

  const int tool_row = manip._n_caps; // first segment, first object after the capsules
  REQUIRE(opt.constraints.n_constraints_per_segment > tool_row);
  CHECK(constraints[tool_row] == Approx((tool_sphere().radius + (real) 0.02) * opt.collision_scale).margin(value_tolerance));
}

// ------------------------------------------------------------------------------------------------
// Gradients

// Gradient columns of the tool and payload rows of `opt` against central finite differences of its rows.
static void check_attachment_gradients(Optimization& opt) {
  const u32 n_variables = opt.bspline.x_len(opt.task), n_constraints = opt.constraints.n_constraints;
  const int n_capsules  = opt.manip._n_caps;
  const int per_segment = opt.constraints.n_constraints_per_segment;
  int       mismatched = 0, checked = 0;
  for (int trial = 0; trial < 5; trial++) {
    const Array x = noisy_guess(opt, trial);
    Array       constraints(n_constraints);
    Matrix      gradient(n_variables, n_constraints);
    for (u32 entry = 0; entry < n_variables * n_constraints; entry++)
      gradient.data[entry] = 0;
    segment_constraints_and_gradients(x, opt, constraints, gradient);
    for (u32 variable = 0; variable + 1 < n_variables; variable++) { // control points; the duration column has no static collision term
      Array x_plus  = x;
      Array x_minus = x;
      x_plus[variable] += finite_difference_step;
      x_minus[variable] -= finite_difference_step;
      Array  constraints_plus(n_constraints), constraints_minus(n_constraints);
      Matrix no_gradient;
      segment_constraints_and_gradients(x_plus, opt, constraints_plus, no_gradient);
      segment_constraints_and_gradients(x_minus, opt, constraints_minus, no_gradient);
      for (u32 row = 0; row < n_constraints; row++) {
        if ((int) row % per_segment < n_capsules)
          continue; // capsule rows: test_collision_gradient_capsule and test_gradients_with_segments
        const real finite_difference = (constraints_plus[row] - constraints_minus[row]) / (2 * finite_difference_step);
        // Rows are a max over samples: where the argmax switches inside the step the finite
        // difference mixes two pieces, so allow a few, but a systematic error shows up in hundreds.
        mismatched += std::abs(gradient(variable, row) - finite_difference) > finite_difference_tolerance * (std::abs(finite_difference) + finite_difference_tolerance);
        checked++;
      }
    }
  }
  INFO("tool/payload rows, mismatching entries: " << mismatched << "/" << checked);
  CHECK(checked > 0);
  CHECK(mismatched <= checked / 500);
}

TEST_CASE("with_segments: tool and payload collision gradients match finite differences", "[Optimization][Constraints]") {
  Manipulator manip = make_Kinova_Gen3();
  manip.set_tool(make_flange_tool({make_object(tool_sphere()), make_object(tool_capsule())}));
  manip.set_payload(make_payload({make_object(tool_box())}));
  Optimization opt = make_optimization(manip);
  check_attachment_gradients(opt);
}

TEST_CASE("with_segments: a robot with MAX_CAPSULES capsules takes tool and payload objects", "[Optimization][Constraints]") {
  // The UR5e fills MAX_CAPSULES with its capsules: the tool and payload rows must not depend on that capacity.
  const Array ur5e_start = {1.94822, 0.473555, -0.0255247, -0.448375, 0.370356, -3.12883};
  const Array ur5e_goal  = {-0.5825, -1.0700, 1.3892, -1.3196, 0.9927, 1.14};
  REQUIRE(make_UR5e()._n_caps == MAX_CAPSULES);

  Manipulator manip = make_UR5e();
  manip.set_tool(make_flange_tool({make_object(tool_sphere()), make_object(tool_capsule())}));
  manip.set_payload(make_payload({make_object(tool_box())}));
  Optimization opt           = make_optimization(manip, ur5e_start, ur5e_goal);
  Optimization capsules_only = make_optimization(make_UR5e(), ur5e_start, ur5e_goal);
  check_rows(opt, capsules_only);
}

// ------------------------------------------------------------------------------------------------
// The broadphase methods: the same rows, in the same order, as with_segments

TEST_CASE("broadphase methods: n_con_with_segments counts one row per tool and payload object", "[Optimization][Constraints]") {
  Manipulator manip = make_Kinova_Gen3();
  manip.set_tool(make_tool({make_object(tool_sphere()), make_object(tool_box())}));
  manip.set_payload(make_payload({make_object(tool_capsule())}));
  for (const auto method: segment_methods) {
    INFO(method_name(method));
    Optimization opt = make_optimization(manip, gen3_start(), gen3_goal(), method);
    CHECK(opt.constraints.n_constraints_per_segment == manip._n_caps + 2 + 1);
  }
}

TEST_CASE("broadphase methods: a tool object's row is its worst distance to the world over the segment", "[Optimization][Constraints]") {
  Manipulator manip = make_Kinova_Gen3();
  SECTION("sphere") {
    manip.set_tool(make_tool({make_object(tool_sphere())}));
  }
  SECTION("capsule and box") {
    manip.set_tool(make_tool({make_object(tool_capsule()), make_object(tool_box())}));
  }
  SECTION("point cloud") {
    manip.set_tool(make_tool({make_object(tool_box_corners())}));
  }
  SECTION("tool and payload") {
    manip.set_tool(make_flange_tool({make_object(tool_sphere()), make_object(tool_box_corners())}));
    manip.set_payload(make_payload({make_object(tool_capsule()), make_object(tool_box())}));
  }
  for (const auto method: {OptimizationMethod::broadphase, OptimizationMethod::double_broadphase}) {
    INFO(method_name(method));
    Optimization capsules_only = make_optimization(make_Kinova_Gen3(), gen3_start(), gen3_goal(), method);
    Optimization opt           = make_optimization(manip, gen3_start(), gen3_goal(), method);
    check_rows(opt, capsules_only);
  }
}

TEST_CASE("broadphase methods: the rows agree with with_segments", "[Optimization][Constraints]") {
  Manipulator manip = make_Kinova_Gen3();
  manip.set_tool(make_tool({make_object(tool_sphere()), make_object(tool_box())}));
  manip.set_payload(make_payload({make_object(tool_capsule())}));
  Optimization reference = make_optimization(manip);
  for (const auto method: {OptimizationMethod::broadphase, OptimizationMethod::double_broadphase}) {
    INFO(method_name(method));
    Optimization opt = make_optimization(manip, gen3_start(), gen3_goal(), method);
    REQUIRE(opt.constraints.n_constraints == reference.constraints.n_constraints);
    const int per_segment = opt.constraints.n_constraints_per_segment;
    for (int trial = 0; trial < 3; trial++) {
      const Array x = noisy_guess(reference, trial);
      Array       expected(reference.constraints.n_constraints), actual(opt.constraints.n_constraints);
      Matrix      no_gradient;
      segment_constraints_and_gradients(x, reference, expected, no_gradient);
      segment_constraints_and_gradients(x, opt, actual, no_gradient);
      for (u32 row = 0; row < actual.size; row++) {
        if ((int) row % per_segment < manip._n_caps)
          continue; // capsule rows differ by the broadphase tolerance, not by this change
        INFO("trial " << trial << ", row " << row);
        CHECK(actual[row] == Approx(expected[row]).margin(value_tolerance));
      }
    }
  }
}

TEST_CASE("broadphase methods: tool and payload collision gradients match finite differences", "[Optimization][Constraints]") {
  Manipulator manip = make_Kinova_Gen3();
  manip.set_tool(make_flange_tool({make_object(tool_sphere()), make_object(tool_capsule())}));
  manip.set_payload(make_payload({make_object(tool_box())}));
  for (const auto method: {OptimizationMethod::broadphase, OptimizationMethod::double_broadphase}) {
    INFO(method_name(method));
    Optimization opt = make_optimization(manip, gen3_start(), gen3_goal(), method);
    check_attachment_gradients(opt);
  }
}

TEST_CASE("broadphase methods: tightened rows of the tool and payload, point clouds included", "[Optimization][Constraints]") {
  Manipulator manip = make_Kinova_Gen3();
  manip.set_tool(make_flange_tool({make_object(tool_sphere()), make_object(tool_box_corners())}));
  manip.set_payload(make_payload({make_object(tool_box())}));
  for (const auto method: {OptimizationMethod::broadphase, OptimizationMethod::double_broadphase}) {
    INFO(method_name(method));
    Optimization opt           = make_optimization(manip, gen3_start(), gen3_goal(), method);
    Optimization capsules_only = make_optimization(make_Kinova_Gen3(), gen3_start(), gen3_goal(), method);
    const auto   snapshot      = tighten_for_success_tolerance(&opt);
    const auto   snapshot_caps = tighten_for_success_tolerance(&capsules_only);
    REQUIRE(opt.pinned_tightening_active);
    check_rows(opt, capsules_only);
    restore_from_tolerance(&opt, snapshot);
    restore_from_tolerance(&capsules_only, snapshot_caps);
  }
}

TEST_CASE("tighten_for_success_tolerance grows the tool and payload objects and measures their pinned clearance", "[Optimization][Constraints]") {
  Manipulator manip = make_Kinova_Gen3();
  manip.set_tool(make_tool({make_object(tool_sphere()), make_object(tool_box())}));
  manip.set_payload(make_payload({make_object(tool_capsule()), make_object(tool_box_corners())}));
  Optimization opt = make_optimization(manip);
  REQUIRE(opt.tighten_for_tolerance);
  const real half_buffer = opt.collision_buffer / 2;
  const int  n_objects   = n_external_collision_objects(opt.manip);

  const auto snapshot = tighten_for_success_tolerance(&opt);
  CHECK(opt.pinned_tightening_active);
  CHECK(opt.manip.tool.collision_model[0].sphere.radius == Approx(tool_sphere().radius + half_buffer));
  CHECK(is_close(opt.manip.tool.collision_model[1].box.extents, tool_box().extents + Vec3(half_buffer, half_buffer, half_buffer), value_tolerance));
  CHECK(opt.manip.payload.collision_model[0].capsule.radius == Approx(tool_capsule().radius + half_buffer));
  for (const auto& clearances: opt.pinned_col_clearance) {
    REQUIRE((int) clearances.size() == n_objects);
    for (const real clearance: clearances) {
      CHECK(clearance > 0);
      CHECK(clearance <= opt.collision_buffer);
    }
  }

  // every row's parameters are defined in the endpoint segments, the ones that read the pinned clearances
  const int n_segments = (int) opt.bspline.n_ctrl - (int) opt.bspline.degree;
  for (const int segment: {0, n_segments - 1})
    for (int object_id = 0; object_id < n_objects; object_id++) {
      const auto params = ext_collision_constraint_params(opt, segment, n_segments, object_id);
      CHECK(std::isfinite(params.shift));
      CHECK(std::isfinite(params.scale));
      CHECK(params.scale > 0);
    }

  restore_from_tolerance(&opt, snapshot);
  CHECK(opt.manip.tool.collision_model[0].sphere.radius == Approx(tool_sphere().radius));
  CHECK(is_close(opt.manip.tool.collision_model[1].box.extents, tool_box().extents, value_tolerance));
  CHECK(opt.manip.payload.collision_model[0].capsule.radius == Approx(tool_capsule().radius));
}

TEST_CASE("with_segments: self-collisions with a tool attached", "[Optimization][Constraints]") {
  // Without per-capsule tool flags, the self-collision row is that of the bare robot.
  Manipulator manip = make_Kinova_Gen3();
  manip.set_tool(make_tool({make_object(tool_sphere()), make_object(tool_box_corners())}));
  ManipulatorTempData with_tool, bare;
  forward_kinematics(manip, with_tool, gen3_goal());
  compute_collision_model(manip, with_tool);
  forward_kinematics(make_Kinova_Gen3(), bare, gen3_goal());
  compute_collision_model(make_Kinova_Gen3(), bare);
  CHECK(is_close(get_internal_collisions(manip, with_tool), get_internal_collisions(make_Kinova_Gen3(), bare)));

  // With them, one more distance per flagged capsule and tool object.
  Array collision_tool(manip._n_caps, 0);
  collision_tool[0] = 1;
  manip.set_tool(manip.tool, collision_tool);
  REQUIRE(manip._collision_tool.size == (u32) manip._n_caps);
  forward_kinematics(manip, with_tool, gen3_goal());
  compute_collision_model(manip, with_tool);
  const auto distances = get_internal_collisions(manip, with_tool);
  REQUIRE(distances.size == (u32) manip._n_internal_collisions + 2);
  CHECK(distances[manip._n_internal_collisions] == Approx(distance(with_tool.capsule_list[0], with_tool.tool_collision_model[0].sphere)));
}

TEST_CASE("set_tool and set_payload set the capsules checked against them, remove_tool and remove_payload clear them", "[Optimization][Constraints]") {
  Manipulator manip = make_Kinova_Gen3();
  Array       flags(manip._n_caps, 0);
  flags[manip._n_caps - 1] = 1;

  manip.set_tool(make_tool({make_object(tool_sphere())}), flags);
  manip.set_payload(make_payload({make_object(tool_box())}), flags);
  CHECK(is_close(manip._collision_tool, flags));
  CHECK(is_close(manip._collision_payload, flags));

  manip.set_tool(make_tool({make_object(tool_sphere())})); // no flags: no capsule checked
  CHECK(manip._collision_tool.size == 0);

  manip.remove_tool();
  manip.remove_payload();
  CHECK(manip._collision_tool.size == 0);
  CHECK(manip._collision_payload.size == 0);
}

TEST_CASE("with_segments: tightened rows of the tool and payload, point clouds included", "[Optimization][Constraints]") {
  // Under tighten_for_success_tolerance, the endpoint segments read the pinned clearances, and a point cloud
  // takes collision_buffer / 2 off its distances since it cannot grow.
  Manipulator manip = make_Kinova_Gen3();
  SECTION("point cloud") {
    manip.set_tool(make_tool({make_object(tool_box_corners())}));
  }
  SECTION("point cloud and growing objects") {
    manip.set_tool(make_flange_tool({make_object(tool_sphere()), make_object(tool_box_corners())}));
    manip.set_payload(make_payload({make_object(tool_box())}));
  }
  Optimization opt           = make_optimization(manip);
  Optimization capsules_only = make_optimization(make_Kinova_Gen3());
  const auto   snapshot      = tighten_for_success_tolerance(&opt);
  const auto   snapshot_caps = tighten_for_success_tolerance(&capsules_only);
  REQUIRE(opt.pinned_tightening_active);
  check_rows(opt, capsules_only);
  restore_from_tolerance(&opt, snapshot);
  restore_from_tolerance(&capsules_only, snapshot_caps);
}

TEST_CASE("max_attachment_collision: the worst tool or payload collision along the trajectory", "[Optimization][Constraints]") {
  Manipulator manip = make_Kinova_Gen3();
  manip.set_tool(make_tool({make_object(tool_sphere())}));
  ManipulatorTempData manip_data;
  forward_kinematics(manip, manip_data, gen3_start());
  const Vec3 tool_sphere_start = to_world({manip_data.tool_position, manip_data.tool_rotation}, tool_sphere().center);

  Optimization opt = make_optimization(manip);
  const Array  x   = guess_straight_line(&opt);
  opt.bspline.compute_trajectory(x, opt.task);

  SECTION("an obstacle on the tool at the start") {
    opt.world = World();
    opt.world.add_sphere(tool_sphere_start, (real) 0.02);
    CHECK(max_attachment_collision(opt) == Approx(tool_sphere().radius + (real) 0.02).margin(value_tolerance));
  }
  SECTION("an obstacle far away") {
    opt.world = World();
    opt.world.add_sphere(Vec3{(real) 5, (real) 5, (real) 5}, (real) 0.1);
    CHECK(max_attachment_collision(opt) < 0);
  }
  SECTION("no tool or payload object") {
    opt.manip.remove_tool();
    CHECK(max_attachment_collision(opt) == -INF_REAL);
  }
}

TEST_CASE("validate_task rejects a tool or payload in collision at the start or the goal", "[Optimization][Constraints]") {
  // A long payload, so that its far end is clear of the arm's capsules.
  Manipulator manip   = make_Kinova_Gen3();
  Payload     payload = make_payload({make_object(tool_sphere())});
  payload.position    = {(real) 0.3, (real) 0.3, (real) 0.5};
  manip.set_payload(payload);
  Optimization opt = make_optimization(manip);

  ManipulatorTempData manip_data;
  opt.world = World();
  opt.world.add_sphere(Vec3{(real) 5, (real) 5, (real) 5}, (real) 0.1);
  CHECK(validate_task(&opt));

  for (const auto& endpoint: {gen3_start(), gen3_goal()}) {
    forward_kinematics(opt.manip, manip_data, endpoint);
    const Vec3 payload_sphere = to_world({manip_data.payload_position, manip_data.payload_rotation}, tool_sphere().center);
    opt.world                 = World();
    opt.world.add_sphere(payload_sphere, (real) 0.02);
    CHECK_FALSE(validate_task(&opt));

    Optimization bare = make_optimization(make_Kinova_Gen3()); // the capsules alone are clear of that obstacle
    bare.world        = opt.world;
    CHECK(validate_task(&bare));
  }
}

// ------------------------------------------------------------------------------------------------
// The point-based methods: baseline, with_analytical_pva, with_analytical_dynamics

// All constraints on: the analytical gradients lay their rows out for the full set. Each point holds
// [position, velocity, acceleration, torque, tool speed, self-collision, capsules, tool objects, payload objects].
static Optimization make_point_optimization(const Manipulator& manip, OptimizationMethod method) {
  Optimization opt(manip, Task::stop_to_stop(gen3_start(), gen3_goal()));
  opt.method         = method;
  opt.world          = sphere_world();
  auto& selection    = opt.constraints;
  selection.position = selection.velocity = selection.acceleration = selection.torque = selection.tool_speed = selection.self_collisions = selection.external_collisions = true;
  initialize_optimization(&opt);
  n_con(&opt);
  return opt;
}

static const std::vector<OptimizationMethod> point_methods = {OptimizationMethod::baseline, OptimizationMethod::with_analytical_pva, OptimizationMethod::with_analytical_dynamics};

// Constraints (and gradients, row-major [constraint][variable], if `gradient` is given) of the method of `opt`.
static void point_constraints_and_gradients(const Array& x, Optimization& opt, Array& constraints, Array* gradient) {
  const unsigned m = opt.constraints.n_constraints, x_len = x.size;
  real*          grad = gradient ? gradient->data : nullptr;
  switch (opt.method) {
    case OptimizationMethod::with_analytical_pva:
      nlopt_constraints_with_analytical_pva(m, constraints.data, x_len, x.data, grad, &opt);
      break;
    case OptimizationMethod::with_analytical_dynamics:
      nlopt_constraints_with_analytical_dynamics(m, constraints.data, x_len, x.data, grad, &opt);
      break;
    default:
      nlopt_constraints(m, constraints.data, x_len, x.data, grad, &opt);
      break;
  }
}

TEST_CASE("point-based methods: n_con counts one external-collision row per tool and payload object", "[Optimization][Constraints]") {
  Manipulator manip = make_Kinova_Gen3();
  manip.set_tool(make_tool({make_object(tool_sphere()), make_object(tool_box())}));
  manip.set_payload(make_payload({make_object(tool_capsule())}));
  Optimization bare = make_point_optimization(make_Kinova_Gen3(), OptimizationMethod::baseline);
  Optimization opt  = make_point_optimization(manip, OptimizationMethod::baseline);
  CHECK(opt.constraints.n_constraints == bare.constraints.n_constraints + opt.bspline.n_points * 3);
  // the per-point count that with_analytical_pva divides out for the points a control point touches
  const u32 x_idx = 3;
  CHECK(ncon_per_point_with_analytical_pva(&opt, x_idx) / (opt.bspline.upper_bounds[x_idx] + 1 - opt.bspline.lower_bounds[x_idx]) == opt.constraints.n_constraints / opt.bspline.n_points);
}

TEST_CASE("point-based methods: a tool or payload object's row is its distance to the world at each point", "[Optimization][Constraints]") {
  Manipulator manip = make_Kinova_Gen3();
  SECTION("tool objects of every type") {
    manip.set_tool(make_tool({make_object(tool_sphere()), make_object(tool_capsule()), make_object(tool_box()), make_object(tool_box_corners())}));
  }
  SECTION("payload objects") {
    manip.set_payload(make_payload({make_object(tool_sphere()), make_object(tool_box())}));
  }
  SECTION("tool and payload") {
    manip.set_tool(make_flange_tool({make_object(tool_sphere())}));
    manip.set_payload(make_payload({make_object(tool_capsule()), make_object(tool_box())}));
  }
  for (const auto method: point_methods) {
    INFO(method_name(method));
    Optimization opt            = make_point_optimization(manip, method);
    Optimization capsules_only  = make_point_optimization(make_Kinova_Gen3(), method);
    const int    n_points       = (int) opt.bspline.n_points;
    const int    n_capsules     = manip._n_caps;
    const int    n_tool         = manip.has_tool ? (int) manip.tool.collision_model.size() : 0;
    const int    n_attached     = n_external_collision_objects(manip) - n_capsules;
    const int    per_point      = (int) opt.constraints.n_constraints / n_points;
    const int    bare_per_point = (int) capsules_only.constraints.n_constraints / n_points;
    REQUIRE(per_point == bare_per_point + n_attached);

    for (int trial = 0; trial < 2; trial++) {
      const Array x = noisy_guess(opt, trial);
      Array       constraints(opt.constraints.n_constraints), capsule_constraints(capsules_only.constraints.n_constraints);
      point_constraints_and_gradients(x, capsules_only, capsule_constraints, nullptr);
      point_constraints_and_gradients(x, opt, constraints, nullptr); // leaves its trajectory in opt.bspline.traj

      ManipulatorTempData manip_data;
      for (int point = 0; point < n_points; point++) {
        forward_kinematics(manip, manip_data, opt.bspline.traj.pos.col(point));
        const Frame tool_frame    = {manip_data.tool_position, manip_data.tool_rotation};
        const Frame payload_frame = {manip_data.payload_position, manip_data.payload_rotation};
        const int   first_row     = point * per_point;
        // the self-collision and capsule rows are those of the bare robot (the tool moves the tool center, so the
        // tool-speed row differs)
        for (int k = 4 * (int) manip.n_joints + 1; k < bare_per_point; k++) {
          INFO("trial " << trial << ", point " << point << ", row " << k);
          CHECK(constraints[first_row + k] == Approx(capsule_constraints[point * bare_per_point + k]).margin(value_tolerance));
        }
        for (int k = 0; k < n_attached; k++) {
          const auto& object   = k < n_tool ? manip.tool.collision_model[k] : manip.payload.collision_model[k - n_tool];
          const real  distance = distance_to_world(object, k < n_tool ? tool_frame : payload_frame, opt.world);
          const real  expected = ext_collision_constraint_at_point(opt, (u32) point, n_capsules + k, distance);
          INFO("trial " << trial << ", point " << point << ", tool/payload object " << k);
          CHECK(constraints[first_row + bare_per_point + k] == Approx(expected).margin(value_tolerance));
        }
      }
    }
  }
}

TEST_CASE("point-based methods: tool and payload collision gradients match finite differences", "[Optimization][Constraints]") {
  Manipulator manip = make_Kinova_Gen3();
  manip.set_tool(make_flange_tool({make_object(tool_sphere()), make_object(tool_capsule())}));
  manip.set_payload(make_payload({make_object(tool_box())}));
  for (const auto method: point_methods) {
    INFO(method_name(method));
    Optimization opt            = make_point_optimization(manip, method);
    Optimization capsules_only  = make_point_optimization(make_Kinova_Gen3(), method);
    const int    n_points       = (int) opt.bspline.n_points;
    const int    n_attached     = n_external_collision_objects(manip) - manip._n_caps;
    const int    per_point      = (int) opt.constraints.n_constraints / n_points;
    const int    bare_per_point = (int) capsules_only.constraints.n_constraints / n_points;
    const u32    n_variables = opt.bspline.x_len(opt.task), n_constraints = opt.constraints.n_constraints;

    int mismatched = 0, checked = 0;
    for (int trial = 0; trial < 2; trial++) {
      const Array x = noisy_guess(opt, trial);
      Array       constraints(n_constraints), gradient(n_constraints * n_variables);
      point_constraints_and_gradients(x, opt, constraints, &gradient);
      for (u32 variable = 0; variable < n_variables; variable++) { // including the duration: static obstacles, so a zero column
        Array x_plus = x, x_minus = x;
        x_plus[variable] += finite_difference_step;
        x_minus[variable] -= finite_difference_step;
        Array constraints_plus(n_constraints), constraints_minus(n_constraints);
        point_constraints_and_gradients(x_plus, opt, constraints_plus, nullptr);
        point_constraints_and_gradients(x_minus, opt, constraints_minus, nullptr);
        for (int point = 0; point < n_points; point++)
          for (int k = 0; k < n_attached; k++) {
            const u32  row               = (u32) (point * per_point + bare_per_point + k);
            const real finite_difference = (constraints_plus[row] - constraints_minus[row]) / (2 * finite_difference_step);
            mismatched += std::abs(gradient[row * n_variables + variable] - finite_difference) > finite_difference_tolerance * (std::abs(finite_difference) + finite_difference_tolerance);
            checked++;
          }
      }
    }
    INFO("tool/payload rows, mismatching entries: " << mismatched << "/" << checked);
    CHECK(checked > 0);
    CHECK(mismatched <= checked / 500);
  }
}

TEST_CASE("point-based methods: tightened rows of the tool and payload, point clouds included", "[Optimization][Constraints]") {
  Manipulator manip = make_Kinova_Gen3();
  manip.set_tool(make_flange_tool({make_object(tool_sphere()), make_object(tool_box_corners())}));
  manip.set_payload(make_payload({make_object(tool_box())}));
  for (const auto method: point_methods) {
    INFO(method_name(method));
    Optimization opt      = make_point_optimization(manip, method);
    const auto   snapshot = tighten_for_success_tolerance(&opt);
    REQUIRE(opt.pinned_tightening_active);
    const int n_points  = (int) opt.bspline.n_points;
    const int n_caps    = manip._n_caps;
    const int n_tool    = (int) manip.tool.collision_model.size();
    const int n_att     = n_external_collision_objects(manip) - n_caps;
    const int per_point = (int) opt.constraints.n_constraints / n_points;

    const Array x = noisy_guess(opt, 0);
    Array       constraints(opt.constraints.n_constraints);
    point_constraints_and_gradients(x, opt, constraints, nullptr);
    ManipulatorTempData manip_data;
    for (int point = 0; point < n_points; point++) {
      forward_kinematics(opt.manip, manip_data, opt.bspline.traj.pos.col(point));
      const Frame tool_frame    = {manip_data.tool_position, manip_data.tool_rotation};
      const Frame payload_frame = {manip_data.payload_position, manip_data.payload_rotation};
      for (int k = 0; k < n_att; k++) {
        const auto& object   = k < n_tool ? opt.manip.tool.collision_model[k] : opt.manip.payload.collision_model[k - n_tool];
        real        distance = distance_to_world(object, k < n_tool ? tool_frame : payload_frame, opt.world);
        if (object.type == CollisionObjectType::point_cloud)
          distance -= opt.collision_buffer / 2; // cannot grow, so its distances shrink instead
        INFO("point " << point << ", tool/payload object " << k);
        CHECK(constraints[point * per_point + per_point - n_att + k] == Approx(ext_collision_constraint_at_point(opt, (u32) point, n_caps + k, distance)).margin(value_tolerance));
      }
    }
    restore_from_tolerance(&opt, snapshot);
  }
}
