//==============================================================================
//
// RooUnfoldBSpline: Cubic B-spline utilities for BRU unfolding.
//
// Translation of V. Blobel's Fortran spline routines:
//   ESPB, ESPF, ESPD, ESPI (splines.f)
//   RSOLRM (runpack.f)
//   BMDEQU (matrix.f)
//
//==============================================================================

#include "RooUnfoldBSpline.h"
#include <cmath>
#include <algorithm>

//______________________________________________________________________________
Int_t RooUnfoldBSpline::Basis (Double_t x, Int_t nkn, Double_t xa, Double_t xb,
                               Double_t s[4])
{
  // Evaluate four nonzero B-spline basis values at x.
  // Returns i0 (0-based index of first nonzero spline).
  Double_t hx = (xb - xa) / (nkn - 3);
  Double_t xi = (x - xa) / hx;
  Int_t i0;
  Double_t v;
  if (xi < 0.0) {
    i0 = 0;
    v = 0.0;
  } else {
    i0 = (Int_t)xi;
    if (i0 > nkn - 4) {
      i0 = nkn - 4;
      v = 1.0;
    } else {
      v = xi - i0;
    }
  }
  Double_t u = 1.0 - v;
  s[0] = u * u * u / 6.0;
  s[1] = (1.0 + 3.0 * (1.0 + u * v) * u) / 6.0;
  s[2] = (1.0 + 3.0 * (1.0 + u * v) * v) / 6.0;
  s[3] = v * v * v / 6.0;
  return i0;
}

//______________________________________________________________________________
Double_t RooUnfoldBSpline::Evaluate (Double_t x, const TVectorD& a,
                                     Int_t nkn, Double_t xa, Double_t xb)
{
  // Evaluate spline function value at x.
  Double_t s[4];
  Int_t i0 = Basis(x, nkn, xa, xb, s);
  return s[0]*a[i0] + s[1]*a[i0+1] + s[2]*a[i0+2] + s[3]*a[i0+3];
}

//______________________________________________________________________________
Double_t RooUnfoldBSpline::Derivative (Double_t x, const TVectorD& a,
                                       Int_t nkn, Double_t xa, Double_t xb,
                                       Int_t nder)
{
  // Evaluate the nder-th derivative of the spline at x.
  Double_t hx = (xb - xa) / (nkn - 3);
  Double_t xi = (x - xa) / hx;
  Int_t i0;
  Double_t v;
  if (xi < 0.0) {
    i0 = 0;
    v = 0.0;
  } else {
    i0 = (Int_t)xi;
    if (i0 > nkn - 4) {
      i0 = nkn - 4;
      v = 1.0;
    } else {
      v = xi - i0;
    }
  }
  Double_t u = 1.0 - v;
  Double_t s[4];

  if (nder == 0) {
    Double_t fac = 1.0 / 6.0;
    s[0] = fac * u*u*u;
    s[1] = fac * (1.0 + 3.0*(1.0 + u*v)*u);
    s[2] = fac * (1.0 + 3.0*(1.0 + u*v)*v);
    s[3] = fac * v*v*v;
  } else if (nder == 1) {
    Double_t fac = 0.5 / hx;
    s[0] = -fac * u*u;
    s[1] = -fac * (1.0 + (2.0*v - u)*u);
    s[2] =  fac * (1.0 + (2.0*u - v)*v);
    s[3] =  fac * v*v;
  } else if (nder == 2) {
    Double_t fac = 1.0 / (hx * hx);
    s[0] =  fac * u;
    s[1] =  fac * (v - 2.0*u);
    s[2] =  fac * (u - 2.0*v);
    s[3] =  fac * v;
  } else if (nder == 3) {
    Double_t fac = 1.0 / (hx * hx * hx);
    s[0] = -fac;
    s[1] =  3.0 * fac;
    s[2] = -3.0 * fac;
    s[3] =  fac;
  } else {
    return 0.0;
  }
  return s[0]*a[i0] + s[1]*a[i0+1] + s[2]*a[i0+2] + s[3]*a[i0+3];
}

//______________________________________________________________________________
Double_t RooUnfoldBSpline::Integrate (Double_t x1, Double_t x2,
                                      const TVectorD& a,
                                      Int_t nkn, Double_t xa, Double_t xb,
                                      TVectorD& weights)
{
  // Integrate spline between x1 and x2.
  // Returns integral value and fills weights vector.
  Double_t hx = (xb - xa) / (nkn - 3);
  static const Double_t BT[4] = {1.0, 12.0, 23.0, 24.0};
  static const Double_t TB[3][3] = {
    {11.0, 11.0, 1.0},
    {22.0, 12.0, 1.0},
    {23.0, 12.0, 1.0}
  };

  TVectorD sw(nkn);
  sw = 0.0;
  weights.ResizeTo(nkn);
  weights = 0.0;

  for (Int_t j_pass = 0; j_pass < 2; j_pass++) {
    Double_t xj = (j_pass == 0) ? x1 : x2;
    Double_t xi = (xj - xa) / hx;
    if (xi < 0.0) continue;

    Int_t i0 = (Int_t)xi;
    Double_t v;
    if (i0 <= nkn - 4) {
      v = xi - i0;
    } else {
      i0 = nkn - 4;
      v = 1.0;
    }
    Double_t u = 1.0 - v;

    Double_t t[4];
    t[0] = 1.0 - u*u*u*u;
    t[1] = 11.0 - (((-3.0*u + 4.0)*u + 6.0)*u + 4.0)*u;
    t[2] = (((-3.0*v + 4.0)*v + 6.0)*v + 4.0)*v;
    t[3] = v*v*v*v;

    if (i0 >= 1) {
      Int_t idx = std::min(i0, 3) - 1;
      t[0] += TB[idx][0];
      t[1] += TB[idx][1];
      t[2] += TB[idx][2];
    }

    for (Int_t i = 0; i < i0 + 4 && i < nkn; i++) {
      Double_t b;
      if (i <= i0 - 1) {
        b = BT[std::min(i, 3)];
      } else {
        b = t[i - i0];
      }

      if (j_pass == 0) {
        sw[i] = -b;
      } else {
        sw[i] += b;
      }
    }
  }

  Double_t total = 0.0;
  for (Int_t i = 0; i < nkn; i++) {
    if (std::abs(sw[i]) > 1.0e-10) {
      total += a[i] * sw[i];
      weights[i] = sw[i] * hx / 24.0;
    }
  }
  return total * hx / 24.0;
}

//______________________________________________________________________________
TMatrixD RooUnfoldBSpline::BuildRegMatrix (Int_t n, Int_t ilf, Int_t irf,
                                           Double_t wln)
{
  // Build symmetric regularization matrix.
  // Penalty = integrated squared second derivative
  //         + wln * integrated squared first derivative.
  static const Double_t CC[6] = {70.0, 40.0, 10.0, 0.0, 30.0, 15.0};
  static const Double_t CB[6] = {74.0, 40.0, 6.0, 12.0, 22.0, -7.0};

  TMatrixD SC(n, n);
  SC = 0.0;

  // Second derivative squared penalty
  for (Int_t i = 0; i < n; i++) {
    Int_t ir = n - i;  // 1-based mirror index
    for (Int_t j = 0; j <= i; j++) {
      Double_t val = 0.0;
      if (i == j) {
        val = 80.0;
        if (ilf != 0 && (i + 1) <= 3) val -= CC[i];
        if (irf != 0 && ir <= 3)       val -= CC[ir - 1];
      } else if (i == j + 1) {
        val = -45.0;
        if (ilf != 0 && (i + 1) <= 3) val += CC[3 + i];
        if (irf != 0 && ir <= 2)       val += CC[3 + ir];
      } else if (i == j + 3) {
        val = 5.0;
      }
      SC(i, j) = val;
      SC(j, i) = val;
    }
  }

  // First derivative squared penalty (scaled by wln)
  Double_t eps = wln;
  Double_t eps1 = 80.0 * eps;
  Double_t eps2 = 15.0 * eps;
  Double_t eps3 = 24.0 * eps;
  Double_t CD[6];
  for (Int_t k = 0; k < 6; k++) CD[k] = eps * CB[k];

  for (Int_t i = 0; i < n; i++) {
    Int_t ir = n - i;
    for (Int_t j = 0; j <= i; j++) {
      Double_t val = 0.0;
      if (i == j) {
        val = eps1;
        if (ilf != 0 && (i + 1) <= 3) val -= CD[i];
        if (irf != 0 && ir <= 3)       val -= CD[ir - 1];
      } else if (i == j + 1) {
        val = -eps2;
        if (ilf != 0 && (i + 1) <= 3) val += CD[3 + i];
        if (irf != 0 && ir <= 2)       val += CD[3 + ir];
      } else if (i == j + 2) {
        val = -eps3;
        if (ilf != 0 && (i + 1) <= 3) val += CD[3];
        if (irf != 0 && i == n - 1)    val += CD[3];
      } else if (i == j + 3) {
        val = -eps;
      }
      SC(i, j) += val;
      if (i != j) SC(j, i) += val;
    }
  }

  return SC;
}

//______________________________________________________________________________
TVectorD RooUnfoldBSpline::BandSolve (TMatrixD& W, Int_t nband, Int_t nrow,
                                      TVectorD& b)
{
  // Band matrix equation solver: W * x = b.
  // W has shape (nband, nrow) in band storage.
  TVectorD diag(nrow);
  for (Int_t i = 0; i < nrow; i++) diag[i] = W(0, i);

  TVectorD x(b);

  // Factorization
  for (Int_t nn = 0; nn < nrow; nn++) {
    if (W(0, nn) + diag[nn] <= diag[nn]) {
      for (Int_t k = 0; k < nband; k++) W(k, nn) = 0.0;
    } else {
      W(0, nn) = 1.0 / W(0, nn);
      Int_t imax = std::min(nband - 1, nrow - nn - 1);
      Int_t jmax = imax;
      for (Int_t i = 1; i <= imax; i++) {
        Double_t ratio = W(i, nn) * W(0, nn);
        for (Int_t j = 0; j < jmax; j++) {
          W(j, nn + i) -= W(j + i, nn) * ratio;
        }
        jmax--;
        W(i, nn) = ratio;
      }
    }
  }

  // Forward substitution
  for (Int_t nn = 0; nn < nrow; nn++) {
    for (Int_t j = 1; j < std::min(nband, nrow - nn); j++) {
      x[j + nn] -= W(j, nn) * x[nn];
    }
  }

  // Backward substitution
  for (Int_t nn = nrow - 1; nn >= 0; nn--) {
    x[nn] *= W(0, nn);
    for (Int_t j = 1; j < std::min(nband, nrow - nn); j++) {
      x[nn] -= W(j, nn) * x[j + nn];
    }
  }

  return x;
}
