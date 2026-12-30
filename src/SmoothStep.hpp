#pragma once

// The step functions that the implicit local parameters blend with
// (SimpleDomain::ParameterOptions: line_blend_order, parabola_blend_order,
// cut_fade_order).

#include <array>
#include <algorithm>
#include <cmath>

namespace libcdgbs {

/// The orders a blend can have: 1 to this.
inline constexpr int kMaxBlendOrder = 6;

/// An order as it is taken: brought into 1 ... kMaxBlendOrder.
inline int blendOrder(int order) { return std::clamp(order, 1, kMaxBlendOrder); }

/// The step of smoothness order k at t in [0, 1]: the polynomial of degree
/// 2k + 1 that is 0 at 0 and 1 at 1 with its first k derivatives 0 at both,
///
///     S_k(t) = t^(k+1) * sum over j = 0..k of (-1)^j C(k+j, j) C(2k+1, k-j) t^j
///
/// S_1 = 3 t^2 - 2 t^3, S_2 = 10 t^3 - 15 t^4 + 6 t^5,
/// S_3 = 35 t^4 - 84 t^5 + 70 t^6 - 20 t^7, ... A blend of two functions
/// with S_k is as smooth as they are inside and k times continuously
/// differentiable where it starts and ends. `order` is taken as blendOrder
/// gives it. For any scalar with the arithmetic of a number and pow(t, int).
template <class T>
T smoothStep(const T& t, int order) {
  using std::pow;
  const int k = blendOrder(order);
  // (The two that were there before the order could be chosen, as they were written.)
  if (k == 1) { return t * t * (3 - 2 * t); }
  if (k == 2) { return 6 * pow(t, 5) - 15 * pow(t, 4) + 10 * pow(t, 3); }
  // The upper half by the symmetry S(t) = 1 - S(1 - t): the sum below, of
  // large terms of both signs, is exact to rounding near 0 and would not be
  // near 1, where the step is as flat.
  if (t > 0.5) { return 1 - smoothStep<T>(T(1 - t), order); }
  // C(n, m), exact in a double for these sizes.
  const auto binomial = [](int n, int m) {
    double c = 1.0;
    for (int i = 1; i <= m; ++i) { c = c * double(n - m + i) / double(i); }
    return c;
  };
  // Horner, from the highest coefficient down.
  T sum = T(0.0);
  for (int j = k; j >= 0; --j) {
    const double c = (j % 2 == 0 ? 1.0 : -1.0) * binomial(k + j, j) * binomial(2 * k + 1, k - j);
    sum = sum * t + c;
  }
  return pow(t, k + 1) * sum;
}

/// The integral of the step of order k from 0 to t in [0, 1],
///
///     I_k(t) = t^(k+2) * sum over j = 0..k of (-1)^j C(k+j, j) C(2k+1, k-j) t^j / (k + 2 + j),
///
/// I_k(1) = 1/2 for every order, by the symmetry of the step. t - I_k(t)
/// leaves 0 with the slope 1 and arrives at 1 level, with the k derivatives
/// after the first 0 at both. `order` as for smoothStep.
template <class T>
T smoothStepIntegral(const T& t, int order) {
  using std::pow;
  const int k = blendOrder(order);
  // The upper half by S(t) = 1 - S(1 - t), for the reason given in smoothStep.
  if (t > 0.5) { return t - 0.5 + smoothStepIntegral<T>(T(1 - t), order); }
  const auto binomial = [](int n, int m) {
    double c = 1.0;
    for (int i = 1; i <= m; ++i) { c = c * double(n - m + i) / double(i); }
    return c;
  };
  T sum = T(0.0);
  for (int j = k; j >= 0; --j) {
    const double c = (j % 2 == 0 ? 1.0 : -1.0) * binomial(k + j, j) * binomial(2 * k + 1, k - j) / double(k + 2 + j);
    sum = sum * t + c;
  }
  return pow(t, k + 2) * sum;
}

/// The step with its first and second derivatives: S_k(t), S_k'(t), S_k''(t).
template <class T>
std::array<T, 3> smoothStepDerivatives(const T& t, int order) {
  using std::pow;
  const int k = blendOrder(order);
  // (The upper half by the symmetry, as the step itself.)
  if (t > 0.5) {
    const std::array<T, 3> mirrored = smoothStepDerivatives<T>(T(1 - t), order);
    return {T(1 - mirrored[0]), mirrored[1], T(-mirrored[2])};
  }
  const auto binomial = [](int n, int m) {
    double c = 1.0;
    for (int i = 1; i <= m; ++i) { c = c * double(n - m + i) / double(i); }
    return c;
  };
  // Term j of the step is c_j t^(k + 1 + j): its derivatives, by Horner.
  T first = T(0.0), second = T(0.0);
  for (int j = k; j >= 0; --j) {
    const double c = (j % 2 == 0 ? 1.0 : -1.0) * binomial(k + j, j) * binomial(2 * k + 1, k - j);
    first = first * t + c * double(k + 1 + j);
    second = second * t + c * double((k + 1 + j) * (k + j));
  }
  return {smoothStep<T>(t, order), T(pow(t, k) * first), T(pow(t, k - 1) * second)};
}

} // namespace libcdgbs
