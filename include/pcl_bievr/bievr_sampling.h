// SPDX-License-Identifier: BSD-3-Clause
//
// Masked bilinear sampling of a voxel image, with the exact analytic gradient of
// the *masked normalised* interpolant.
//
// COIN-BIEVR samples the bump and intensity images with a masked bilinear
// interpolant but obtains the image gradient from a finite difference of two
// separately interpolated values (ls_optimizer.h, `sampleValueAndGradient`).
// That gradient is not the derivative of the interpolant that the residual
// actually uses whenever pixels of the 2x2 (or 4x2) stencil are invalid, i.e. at
// the border of the observed part of a voxel. The functions below differentiate
// the same rational interpolant that produces the value, so the assembled
// normal equations are the true Gauss-Newton approximation and the Jacobian
// matches its finite-difference reference everywhere (verified in
// test/test_math.cpp).

#ifndef PCL_BIEVR_BIEVR_SAMPLING_H_
#define PCL_BIEVR_BIEVR_SAMPLING_H_

#include <cmath>

#include <Eigen/Core>

namespace bievr {

/// Bilinear sample of `img` at continuous pixel coordinates (x, y), using `mask`
/// (> 0 = observed) to exclude unobserved pixels from the interpolation.
/// Returns false if the 2x2 stencil is out of bounds or contains no valid pixel.
inline bool sampleMaskedBilinear(const Eigen::MatrixXf& img, const Eigen::MatrixXf& mask,
                                 double x, double y, double& value) {
  if (img.size() == 0 || img.rows() != mask.rows() || img.cols() != mask.cols()) return false;
  const int x0 = static_cast<int>(std::floor(x));
  const int y0 = static_cast<int>(std::floor(y));
  const int x1 = x0 + 1;
  const int y1 = y0 + 1;
  if (x0 < 0 || y0 < 0 || x1 > img.cols() - 1 || y1 > img.rows() - 1) return false;

  const double dx = x - x0;
  const double dy = y - y0;
  const double dx1 = 1.0 - dx;
  const double dy1 = 1.0 - dy;

  const double v00 = (mask(y0, x0) > 0.0f) ? 1.0 : 0.0;
  const double v01 = (mask(y0, x1) > 0.0f) ? 1.0 : 0.0;
  const double v10 = (mask(y1, x0) > 0.0f) ? 1.0 : 0.0;
  const double v11 = (mask(y1, x1) > 0.0f) ? 1.0 : 0.0;

  const double w0 = dx1 * dy1 * v00;
  const double w1 = dx * dy1 * v01;
  const double w2 = dx1 * dy * v10;
  const double w3 = dx * dy * v11;
  const double wsum = w0 + w1 + w2 + w3;
  if (!(wsum > 0.0)) return false;

  value = (w0 * img(y0, x0) + w1 * img(y0, x1) + w2 * img(y1, x0) + w3 * img(y1, x1)) / wsum;
  return true;
}

/// Value plus the exact gradient (per pixel) of the masked normalised bilinear
/// interpolant. `dvdx`/`dvdy` are in image-value units per pixel; multiply by
/// 1/pixel_size to obtain the derivative with respect to metres in the voxel
/// plane.
inline bool sampleMaskedBilinearWithGradient(const Eigen::MatrixXf& img, const Eigen::MatrixXf& mask,
                                             double x, double y, double& value, double& dvdx,
                                             double& dvdy) {
  dvdx = 0.0;
  dvdy = 0.0;
  if (img.size() == 0 || img.rows() != mask.rows() || img.cols() != mask.cols()) return false;
  const int x0 = static_cast<int>(std::floor(x));
  const int y0 = static_cast<int>(std::floor(y));
  const int x1 = x0 + 1;
  const int y1 = y0 + 1;
  if (x0 < 0 || y0 < 0 || x1 > img.cols() - 1 || y1 > img.rows() - 1) return false;

  const double dx = x - x0;
  const double dy = y - y0;
  const double dx1 = 1.0 - dx;
  const double dy1 = 1.0 - dy;

  const double v00 = (mask(y0, x0) > 0.0f) ? 1.0 : 0.0;
  const double v01 = (mask(y0, x1) > 0.0f) ? 1.0 : 0.0;
  const double v10 = (mask(y1, x0) > 0.0f) ? 1.0 : 0.0;
  const double v11 = (mask(y1, x1) > 0.0f) ? 1.0 : 0.0;

  const double m00 = img(y0, x0);
  const double m01 = img(y0, x1);
  const double m10 = img(y1, x0);
  const double m11 = img(y1, x1);

  const double w0 = dx1 * dy1 * v00;
  const double w1 = dx * dy1 * v01;
  const double w2 = dx1 * dy * v10;
  const double w3 = dx * dy * v11;
  const double wsum = w0 + w1 + w2 + w3;
  if (!(wsum > 0.0)) return false;

  const double num = w0 * m00 + w1 * m01 + w2 * m10 + w3 * m11;
  value = num / wsum;

  // d(w_k)/dx and d(w_k)/dy for the four corners.
  const double dw0_dx = -dy1 * v00;
  const double dw1_dx = dy1 * v01;
  const double dw2_dx = -dy * v10;
  const double dw3_dx = dy * v11;
  const double dw0_dy = -dx1 * v00;
  const double dw1_dy = -dx * v01;
  const double dw2_dy = dx1 * v10;
  const double dw3_dy = dx * v11;

  const double dsum_dx = dw0_dx + dw1_dx + dw2_dx + dw3_dx;
  const double dnum_dx = dw0_dx * m00 + dw1_dx * m01 + dw2_dx * m10 + dw3_dx * m11;
  const double dsum_dy = dw0_dy + dw1_dy + dw2_dy + dw3_dy;
  const double dnum_dy = dw0_dy * m00 + dw1_dy * m01 + dw2_dy * m10 + dw3_dy * m11;

  const double inv_sum2 = 1.0 / (wsum * wsum);
  dvdx = (dnum_dx * wsum - num * dsum_dx) * inv_sum2;
  dvdy = (dnum_dy * wsum - num * dsum_dy) * inv_sum2;
  return true;
}

}  // namespace bievr

#endif  // PCL_BIEVR_BIEVR_SAMPLING_H_
