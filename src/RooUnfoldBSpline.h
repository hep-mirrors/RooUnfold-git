//=====================================================================-*-C++-*-
//! \class RooUnfoldBSpline
//! \brief Cubic B-spline utilities for the BRU unfolding algorithm.
//!
//! Provides equispaced cubic B-spline basis evaluation, integration,
//! derivative evaluation, and the regularization matrix construction.
//!
//! Based on V. Blobel's spline routines (OPAL TN-361, 1996):
//!   ESPB, ESPF, ESPD, ESPI (splines.f)
//!   RSOLRM (runpack.f)
//!
//! \author Vincent Croft
//==============================================================================

#ifndef ROOUNFOLDBSPLINE_HH
#define ROOUNFOLDBSPLINE_HH

#include "TVectorD.h"
#include "TMatrixD.h"

class RooUnfoldBSpline {
public:

  //! Evaluate four nonzero B-spline basis values at x.
  //! Returns i0, the 0-based index of the first nonzero spline,
  //! and fills s[0..3] with the four basis weights.
  //! Maps to SUBROUTINE ESPB.
  static Int_t Basis (Double_t x, Int_t nkn, Double_t xa, Double_t xb,
                      Double_t s[4]);

  //! Evaluate spline function f(x) = sum_k a[k] * B_k(x).
  //! Maps to FUNCTION ESPF.
  static Double_t Evaluate (Double_t x, const TVectorD& a,
                            Int_t nkn, Double_t xa, Double_t xb);

  //! Evaluate the nder-th derivative of the spline at x.
  //! nder: 0=function, 1=first, 2=second, 3=third derivative.
  //! Maps to FUNCTION ESPD.
  static Double_t Derivative (Double_t x, const TVectorD& a,
                              Int_t nkn, Double_t xa, Double_t xb,
                              Int_t nder);

  //! Integrate the spline between x1 and x2.
  //! Fills weights[0..nkn-1] such that integral = sum(weights[k]*a[k]).
  //! Returns the integral value.
  //! Maps to FUNCTION ESPI.
  static Double_t Integrate (Double_t x1, Double_t x2, const TVectorD& a,
                             Int_t nkn, Double_t xa, Double_t xb,
                             TVectorD& weights);

  //! Build the symmetric regularization matrix for Tikhonov-type penalty.
  //! Penalty = integral of (second derivative)^2 + wln * (first derivative)^2.
  //! ilf/irf: 1 if function nonzero at left/right boundary, 0 if forced zero.
  //! Maps to SUBROUTINE RSOLRM.
  static TMatrixD BuildRegMatrix (Int_t nkn, Int_t ilf, Int_t irf, Double_t wln);

  //! Solve a banded symmetric matrix system W*x = b.
  //! W is stored in band form: W(nband, nrow).
  //! Maps to SUBROUTINE BMDEQU.
  static TVectorD BandSolve (TMatrixD& W, Int_t nband, Int_t nrow, TVectorD& b);

private:
  RooUnfoldBSpline() {}  // utility class, not instantiable
};

#endif
