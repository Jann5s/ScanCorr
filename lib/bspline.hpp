#pragma once
/*
 B-spline image interpolation of degree 2 to 9, for ScanCorr.

 The method is that of
     P. Thevenaz, T. Blu, M. Unser, "Interpolation Revisited," IEEE
     Transactions on Medical Imaging, vol. 19, no. 7, pp. 739-758, July 2000,
 see also
     M. Unser, A. Aldroubi, M. Eden, "B-spline signal processing: Part I -
     Theory," and "Part II - Efficient design and applications," IEEE
     Transactions on Signal Processing, vol. 41, no. 2, pp. 821-848, 1993.
 This file is an independent implementation written from these papers.

 An image f is represented as a sum of B-splines of degree d centered on
 the pixels,
     f(x, y) = sum_i sum_j c[i, j] beta_d(y - i) beta_d(x - j).
 Interpolation takes two steps:

 1. bspline_prefilter: compute the coefficients c such that f passes through
    the pixel values. This is a recursive filter applied along each column
    and each row. For each pole z of the filter (tabulated below), along a
    line s[0 .. N-1] already multiplied by the gain (1 - z)(1 - 1/z):
        c[0]   = sum_k z^k s[k]                        (causal start)
        c[k]   = s[k] + z c[k-1],       k = 1 .. N-1   (causal)
        c[N-1] = z / (z^2 - 1) (z c[N-2] + c[N-1])     (anti-causal start)
        c[k]   = z (c[k+1] - c[k]),     k = N-2 .. 0   (anti-causal)
    where the line is continued beyond its ends as its mirror image
    (s[-k] = s[k]), which defines the sum of the causal start.

 2. bspline_interpolate: evaluate the sum above at a point (x, y), using the
    (d + 1) x (d + 1) coefficients around it. The weights beta_d(. - k) are
    obtained with the Cox-de Boor recursion for uniform knots.

 Images are stored as in Matlab: n rows, m columns, pixel (i, j) at
 c[i + n * j], and coordinates start at zero: x along the columns (j), y
 along the rows (i).

 Copyright (C) Jan Neggers
 This file is part of ScanCorr, which is free software: you can redistribute
 it and/or modify it under the terms of the GNU Lesser General Public
 License as published by the Free Software Foundation, version 3.
*/

#include <cmath>
#include <vector>

const int bspline_degree_min = 2;
const int bspline_degree_max = 9;

// The poles of the prefilter, per degree: the roots inside the unit circle
// of the polynomial with the B-spline sampled at the integers as
// coefficients. Computed with dev/bspline_poles.m
inline int bspline_poles(const int degree, const double *&poles) {
  static const double z2[] = { -0.1715728752538099 };
  static const double z3[] = { -0.2679491924311227 };
  static const double z4[] = { -0.36134122590022016, -0.013725429297339121 };
  static const double z5[] = { -0.4305753470999738, -0.043096288203264652 };
  static const double z6[] = { -0.48829458930304476, -0.081679271076237514, -0.0014141518083258177 };
  static const double z7[] = { -0.53528043079643817, -0.12255461519232669, -0.0091486948096082769 };
  static const double z8[] = { -0.57468690924876542, -0.16303526929728093, -0.02363229469484485, -0.00015382131064169092 };
  static const double z9[] = { -0.60799738916862578, -0.20175052019315323, -0.043222608540481752, -0.0021213069031808182 };
  switch (degree) {
    case 2: poles = z2; return 1;
    case 3: poles = z3; return 1;
    case 4: poles = z4; return 2;
    case 5: poles = z5; return 2;
    case 6: poles = z6; return 3;
    case 7: poles = z7; return 3;
    case 8: poles = z8; return 4;
    case 9: poles = z9; return 4;
    default: poles = nullptr; return -1;
  }
}

// Filter one line of N samples in place, for all poles of the degree.
// tol: the relative precision of the causal start, which sets where its sum
// is truncated on long lines.
inline void bspline_prefilter_line(double *c, const int N, const double *poles, const int Npoles, const double tol) {
  if (N < 2) {
    return; // one sample is its own coefficient
  }

  // the overall gain
  double gain = 1.0;
  for (int p = 0; p < Npoles; p++) {
    gain *= (1.0 - poles[p]) * (1.0 - 1.0 / poles[p]);
  }
  for (int k = 0; k < N; k++) {
    c[k] *= gain;
  }

  for (int p = 0; p < Npoles; p++) {
    const double z = poles[p];

    // causal start: sum of z^k s[k] over the mirrored line
    int horizon = N;
    if (tol > 0.0) {
      horizon = int(std::ceil(std::log(tol) / std::log(std::fabs(z))));
    }
    double sum;
    if (horizon < N) {
      // the terms beyond the horizon are negligible
      double zk = z;
      sum = c[0];
      for (int k = 1; k < horizon; k++) {
        sum += zk * c[k];
        zk *= z;
      }
    } else {
      // the whole line and its mirror image, repeated with period 2N - 2
      const double iz = 1.0 / z;
      double zk = z;
      double z2k = std::pow(z, double(N - 1));
      sum = c[0] + z2k * c[N - 1];
      z2k *= z2k * iz;
      for (int k = 1; k <= N - 2; k++) {
        sum += (zk + z2k) * c[k];
        zk *= z;
        z2k *= iz;
      }
      sum /= (1.0 - zk * zk);
    }
    c[0] = sum;

    // causal recursion
    for (int k = 1; k < N; k++) {
      c[k] += z * c[k - 1];
    }

    // anti-causal start and recursion
    c[N - 1] = (z / (z * z - 1.0)) * (z * c[N - 2] + c[N - 1]);
    for (int k = N - 2; k >= 0; k--) {
      c[k] = z * (c[k + 1] - c[k]);
    }
  }
}

// Convert the n x m image c (pixel values) to B-spline coefficients, in
// place. Returns 0 on success, 1 for an unsupported degree.
inline int bspline_prefilter(float *c, const int n, const int m, const int degree, const double tol) {
  const double *poles;
  const int Npoles = bspline_poles(degree, poles);
  if (Npoles < 0) {
    return 1;
  }

  std::vector<double> line((n > m) ? n : m);

  // along the rows direction (each column is one contiguous line)
  for (int j = 0; j < m; j++) {
    float *col = c + size_t(n) * j;
    for (int i = 0; i < n; i++) {
      line[i] = double(col[i]);
    }
    bspline_prefilter_line(line.data(), n, poles, Npoles, tol);
    for (int i = 0; i < n; i++) {
      col[i] = float(line[i]);
    }
  }

  // along the columns direction
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < m; j++) {
      line[j] = double(c[i + size_t(n) * j]);
    }
    bspline_prefilter_line(line.data(), m, poles, Npoles, tol);
    for (int j = 0; j < m; j++) {
      c[i + size_t(n) * j] = float(line[j]);
    }
  }
  return 0;
}

// The degree + 1 non-zero B-spline weights at the coordinate x, and the
// index of the first coefficient they apply to: f(x) = sum_r w[r] c[first + r]
inline void bspline_weights(double *w, int &first, const double x, const int degree) {
  // Shifted by (degree + 1) / 2 the centered B-splines are those of the
  // integer knots: at s the non-zero ones are those starting at the knots
  // floor(s) - degree .. floor(s). This holds for odd and even degrees.
  const double s = x + 0.5 * double(degree + 1);
  const double J = std::floor(s);
  const double f = s - J;
  first = int(J) - degree;

  // Cox-de Boor recursion on uniform knots, from degree 0 upwards. At
  // degree d the weights w[0 .. d] belong to the knots -d .. 0, relative to
  // the interval that contains the point.
  w[0] = 1.0;
  for (int d = 1; d <= degree; d++) {
    const double id = 1.0 / double(d);
    w[d] = 0.0;
    for (int r = d; r >= 0; r--) {
      // the knot of this weight
      const double i = double(r - d);
      // previous degree: the weights of the knots i and i + 1 are stored at
      // r - 1 and r (the previous degree has one knot less on the left)
      const double left = (r >= 1) ? w[r - 1] : 0.0;
      const double right = (r <= d - 1) ? w[r] : 0.0;
      w[r] = id * ((f - i) * left + (i + double(d) + 1.0 - f) * right);
    }
  }
}

// mirror an index into 0 .. N-1 (the same mirror as the prefilter)
inline int bspline_mirror(int k, const int N) {
  if (N == 1) {
    return 0;
  }
  const int period = 2 * N - 2;
  k = (k < 0) ? -k : k;
  if (k >= period) {
    k = k % period;
  }
  return (k >= N) ? period - k : k;
}

// Interpolate the image, given its B-spline coefficients c (n x m), at the
// point (x, y): x along the columns, y along the rows, starting at zero.
inline double bspline_interpolate(const float *c, const int n, const int m, const double x, const double y, const int degree) {
  double wx[bspline_degree_max + 1];
  double wy[bspline_degree_max + 1];
  int i0, j0;
  bspline_weights(wx, j0, x, degree);
  bspline_weights(wy, i0, y, degree);

  // the rows, mirrored at the edges
  int I[bspline_degree_max + 1];
  for (int r = 0; r <= degree; r++) {
    I[r] = bspline_mirror(i0 + r, n);
  }

  double val = 0.0;
  for (int q = 0; q <= degree; q++) {
    const float *col = c + size_t(n) * bspline_mirror(j0 + q, m);
    double sum = 0.0;
    for (int r = 0; r <= degree; r++) {
      sum += wy[r] * double(col[I[r]]);
    }
    val += wx[q] * sum;
  }
  return val;
}
