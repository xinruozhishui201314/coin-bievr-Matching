// SPDX-License-Identifier: BSD-3-Clause
//
// Cylinder (pole / trunk / pipe) extraction from a LiDAR cloud.
//
// Why cylinders?
//   A point-to-plane model represents every surface by a *local tangent plane*.
//   A pole or a tree trunk is the one common man-made/natural object where that
//   approximation is systematically wrong in a way that matters: the patch of a
//   pole strip is tilted by half the arc it covers, so its residual is offset
//   from the true surface by roughly the radius (5-20 cm for a pole/trunk), and
//   the patch carries no constraint at all in the *tangential* direction. A
//   cylinder model gives an unbiased surface residual (||perp(p - c)|| - r) and
//   a radial Jacobian, which is a direction no plane of that strip can express.
//   Poles are also the main vertical reference in a park, a car park or a street,
//   i.e. exactly the scenes where the ground is one big plane and the facades are
//   far apart.
//
// How the extraction works (and why not per-voxel PCA):
//   A 0.2-0.5 m patch of a 10-20 cm pole is *planar* (its two tangential
//   eigenvalues are both large, the normal one is small), so a "thin voxel" test
//   seeds on walls, not on poles - measured: 0 candidates on every test scene.
//   What is actually distinctive about a pole is that its points share one
//   *vertical column*: the (x, y) footprint stays inside a disc of a few
//   decimetres over a height of metres, while a wall, the ground or a crown does
//   not. The extractor therefore
//     1. slices the cloud into slabs perpendicular to a stacking axis (z by
//        default; x/y optionally, for horizontal pipes),
//     2. clusters each slab in the perpendicular plane and *rejects* any cluster
//        whose footprint is wider than `max_footprint` (walls, ground rings,
//        crowns, cars),
//     3. links the clusters of consecutive slabs whose centroids stay within
//        `link_shift` (vertical region growing, with `max_gap_slabs` to bridge
//        the sparse slabs of a distant pole),
//     4. fits a 3-D axis line to the per-slab centroids and a circle (Kasa
//        algebraic fit + Gauss-Newton on the geometric distance, as in MULO's
//        minimal cylinder parameterisation) to all points of the group,
//     5. gates the model on radius, length, radial RMS, angular coverage and
//        inlier ratio, so that a wall corner or a car side cannot pass.
//   Steps 1-3 are the "voxel + region growing + adaptive radius" pipeline of the
//   pole-extraction literature (IEEE 8477110, ISPRS J. 2021); steps 4-5 are the
//   model refinement of the SLAM-side papers (MULO, JIRS 2024: cylinder landmarks
//   are extracted from the *local map*, not from a single scan, because one scan
//   does not resolve a circle - which is why the pipeline extracts from the
//   target map cloud, see bievr_pipeline.h).
//
// Limitations, stated up front (measured, see docs/REVIEW.md):
//   * a pole hidden behind a wall, or one whose visible arc is < ~100 deg, is
//     rejected (we prefer misses to wrong models: a wrong cylinder is a wrong
//     constraint, a missing one only costs the correspondence);
//   * a *tapered* pole or a leaning trunk is modelled by a straight cylinder,
//     so its radial RMS grows with the taper/lean;
//   * foliage, hedges and grass never pass (they have no column).

#ifndef PCL_BIEVR_BIEVR_CYLINDER_H_
#define PCL_BIEVR_BIEVR_CYLINDER_H_

#include <vector>

#include "pcl_bievr/bievr_common.h"

namespace bievr {

/// A validated cylinder: the set of points within `radius +- tol` of the surface
/// of the infinite cylinder (center + axis, radius), for the axial range
/// [t_min, t_max] *relative to `center`* that was actually observed.
struct Cylinder {
  Vector3d center = Vector3d::Zero();  ///< a point on the axis (the axial midpoint)
  Vector3d axis = Vector3d::UnitZ();   ///< unit axis direction
  double radius = 0.0;                 ///< [m]
  double t_min = 0.0;                  ///< observed axial span, relative to center [m]
  double t_max = 0.0;
  int num_points = 0;                  ///< inliers used by the fit
  double rms = 0.0;                    ///< radial RMS of the inliers [m]
  double coverage_deg = 0.0;           ///< observed arc around the axis [deg]
  double score = 0.0;                  ///< ranking score (inliers x coverage / rms)

  /// Signed distance of `p` along the axis, relative to `center`.
  double axial(const Vector3d& p) const { return axis.dot(p - center); }
  /// Distance of `p` from the axis (not from the surface).
  double radial(const Vector3d& p) const {
    const Vector3d d = p - center;
    return (d - axis.dot(d) * axis).norm();
  }
};

struct CylinderConfig {
  /// Slab thickness along the stacking axis [m]. Thicker slabs bridge sparse
  /// scans but mix heights of a leaning pole.
  double slab_thickness = 0.5;
  /// Cell size of the 2-D clustering grid inside a slab [m].
  double cell_size = 0.25;
  /// A slab cluster wider than this (in the plane perpendicular to the stacking
  /// axis) is a wall/ground/crown candidate and is discarded [m].
  double max_footprint = 2.0;
  /// Two clusters of consecutive slabs belong to the same object while their
  /// (perpendicular-plane) centroids stay within this distance [m].
  double link_shift = 0.35;
  /// Empty slabs tolerated inside a run (a distant pole is sampled by only a few
  /// slabs). A run may skip at most this many slab indices.
  int max_gap_slabs = 2;
  /// Minimum points in a slab cluster to take part in the run.
  int min_slab_points = 6;
  /// Minimum points of a fitted cylinder.
  int min_points = 40;
  /// Radius gates [m].
  double min_radius = 0.03;
  double max_radius = 0.75;
  /// Minimum observed axial extent [m].
  double min_length = 0.5;
  /// Maximum radial RMS of the inliers [m].
  double max_rms = 0.03;
  /// Minimum observed angular coverage [deg]: a pole seen from one side covers
  /// ~180 deg, a wall strip covers a few degrees.
  double min_coverage_deg = 100.0;
  /// Minimum fraction of the group's points that must be inliers of the model.
  double min_inlier_ratio = 0.6;
  /// Maximum angle between the fitted axis and the stacking axis [deg].
  double max_tilt_deg = 40.0;
  /// Two models of the same axis within this radial distance are duplicates [m].
  double duplicate_radius = 0.35;
  /// Also run the pass along x and y, which finds *horizontal* pipes (industrial
  /// plants, tunnels, car parks). Costs 3x the extraction time.
  bool horizontal_pipes = false;
};

/// Association of a *source* cloud to its own cylinders, and of those cylinders to
/// the target's. This is what makes the residual independent of the absolute
/// radius, which the extraction systematically underestimates by ~5 % (a
/// one-sided arc plus range noise moves the fitted curvature inward, measured
/// -5.4 mm on a 12-20 cm pole).
///
/// Instead of pushing a source point onto the *target* cylinder's surface
/// (rho_t = r_t, so a 5 % small r_t biases the pose by 5 % of the radius), the
/// point keeps its *own* relative position on its *own* cylinder:
///
///   rho_t(T p) = (r_t / r_s) * rho_s(p)
///
/// The ratio r_t / r_s is ~1 for two fits of the same pole, so a common radial
/// bias cancels exactly - the term becomes scale free in the radius, and only
/// the *axis line* (a direction + an offset, no radius at all) has to be matched.
struct SourceCylinderBinding {
  std::vector<int> cylinder_of_point;   ///< per source point: index into the source cylinders, -1 = none
  std::vector<double> radial_distance;  ///< per source point: distance to its own axis [m]
  std::vector<int> target_of_cylinder;  ///< per source cylinder: index into the target cylinders, -1 = no match
};

struct CylinderBindingConfig {
  /// A source point belongs to a source cylinder within this radial gate [m].
  double gate = 0.15;
  /// Axial margin: points up to this far beyond [t_min, t_max] still count [m].
  double axial_margin = 0.2;
  /// Two cylinders are the same object only if their axes are within this angle
  /// [deg]. A leaning trunk seen from two viewpoints moves more than this.
  double max_axis_angle_deg = 15.0;
  /// ... and their axis *lines* closer than this [m].
  double max_line_distance = 0.4;
  /// ... and their radii within this factor (generous: the two fits see
  /// different arcs, and the ratio is applied to each point individually).
  double min_radius_ratio = 0.7;
  double max_radius_ratio = 1.4;
};

/// Binds `source` (the cloud the solver will use, in the source frame) to
/// `source_cylinders` (in the same frame) and associates every source cylinder
/// with the target cylinder that best explains it at pose `T` (source -> target).
SourceCylinderBinding bindSourceCylinders(const Matrix3X& source,
                                          const std::vector<Cylinder>& source_cylinders,
                                          const std::vector<Cylinder>& target_cylinders,
                                          const Isometry3d& T, const CylinderBindingConfig& config);

/// Extracts validated cylinders from a cloud. Deterministic; O(n) in the number
/// of points for fixed slab thickness / cell size.
std::vector<Cylinder> extractCylinders(const Matrix3X& points, const CylinderConfig& config);

}  // namespace bievr

#endif  // PCL_BIEVR_BIEVR_CYLINDER_H_
