//==============================================================================
//
// RooUnfoldBru: Blobel's Regularized Unfolding (BRU).
//
// C++ implementation of the RUN algorithm (V. Blobel, OPAL TN-361, 1996).
//
// The algorithm:
//  1. Parameterize the true distribution as a cubic B-spline
//  2. Build a response matrix mapping spline coefficients to measured bins
//  3. Iteratively minimize a Poisson deviance + regularization penalty
//  4. Determine regularization strength automatically via the noise equation
//  5. Use double diagonalization to separate signal from noise eigenmodes
//
//==============================================================================

#include "RooUnfoldBru.h"
#include "RooUnfoldBSpline.h"
#include "RooUnfoldHelpers.h"
#include "RooUnfoldTH1Helpers.h"

#include <iostream>
#include <cmath>
#include <algorithm>
#include <numeric>
#include <type_traits>

#include "TH1.h"
#include "TH2.h"
#include "TVectorD.h"
#include "TMatrixD.h"
#include "TDecompSVD.h"
#include "TMatrixDEigen.h"

using std::cerr;
using std::endl;
using std::cout;

template<class Hist, class Hist2D>
RooUnfoldBruT<Hist,Hist2D>::RooUnfoldBruT()
  : RooUnfoldT<Hist,Hist2D>()
{
  Init();
}

template<class Hist, class Hist2D>
RooUnfoldBruT<Hist,Hist2D>::RooUnfoldBruT (const char* name, const char* title)
  : RooUnfoldT<Hist,Hist2D>(name, title)
{
  Init();
}

template<class Hist, class Hist2D>
RooUnfoldBruT<Hist,Hist2D>::RooUnfoldBruT (const TString& name, const TString& title)
  : RooUnfoldT<Hist,Hist2D>(name, title)
{
  Init();
}

template<class Hist, class Hist2D>
RooUnfoldBruT<Hist,Hist2D>::RooUnfoldBruT (const RooUnfoldBruT<Hist,Hist2D>& rhs)
  : RooUnfoldT<Hist,Hist2D>(rhs)
{
  Init();
  CopyData(rhs);
}

template<class Hist, class Hist2D>
RooUnfoldBruT<Hist,Hist2D>&
RooUnfoldBruT<Hist,Hist2D>::operator= (const RooUnfoldBruT<Hist,Hist2D>& rhs)
{
  if (this != &rhs) {
    RooUnfoldT<Hist,Hist2D>::operator=(rhs);
    CopyData(rhs);
  }
  return *this;
}

template<class Hist, class Hist2D>
RooUnfoldBruT<Hist,Hist2D>::RooUnfoldBruT (const RooUnfoldResponseT<Hist,Hist2D>* res,
                                            const Hist* meas, Int_t nkn,
                                            const char* name, const char* title)
  : RooUnfoldT<Hist,Hist2D>()
{
  Init();
  if (name) this->SetName(name);
  if (title) this->SetTitle(title);
  SetNKnots(nkn);
  // Use a clone that preserves the derived RooUnfoldResponse type
  // (including event data). The base class SetResponse() would slice
  // the object to RooUnfoldResponseT, losing the _events vector.
  if constexpr (std::is_same_v<Hist, TH1>) {
    const auto* rr = dynamic_cast<const RooUnfoldResponse*>(res);
    if (rr) {
      auto* clone = new RooUnfoldResponse(*rr);
      this->SetResponse(clone, true);  // take ownership
    } else {
      this->SetResponse(res);
    }
  } else {
    this->SetResponse(res);
  }
  this->SetMeasured(meas);
}

template<class Hist, class Hist2D>
void RooUnfoldBruT<Hist,Hist2D>::Init()
{
  _nkn = 0;
  _xlow = 0.0;
  _xhig = 0.0;
  _maxIter = 12;
  _forcePositive = true;
  _wlin = 0.0;
  _tau = 0.0;
  _mDim = 0;
  _xdfr = 0.0;
}

template<class Hist, class Hist2D>
void RooUnfoldBruT<Hist,Hist2D>::CopyData (const RooUnfoldBruT<Hist,Hist2D>& rhs)
{
  _nkn = rhs._nkn;
  _xlow = rhs._xlow;
  _xhig = rhs._xhig;
  _maxIter = rhs._maxIter;
  _forcePositive = rhs._forcePositive;
  _wlin = rhs._wlin;
}

template<class Hist, class Hist2D>
void RooUnfoldBruT<Hist,Hist2D>::Reset()
{
  RooUnfoldT<Hist,Hist2D>::Reset();
  Init();
}

template<class Hist, class Hist2D>
void RooUnfoldBruT<Hist,Hist2D>::SetNKnots (Int_t nkn)
{
  _nkn = nkn;
}

template<class Hist, class Hist2D>
void RooUnfoldBruT<Hist,Hist2D>::SetTruthRange (Double_t xlow, Double_t xhig)
{
  _xlow = xlow;
  _xhig = xhig;
}

template<class Hist, class Hist2D>
void RooUnfoldBruT<Hist,Hist2D>::SetMaxIterations (Int_t niter)
{
  _maxIter = niter;
}

template<class Hist, class Hist2D>
void RooUnfoldBruT<Hist,Hist2D>::SetForcePositive (Bool_t force)
{
  _forcePositive = force;
}

template<class Hist, class Hist2D>
void RooUnfoldBruT<Hist,Hist2D>::SetLinearWeight (Double_t wln)
{
  _wlin = wln;
}

template<class Hist, class Hist2D>
void RooUnfoldBruT<Hist,Hist2D>::SetRegParm (Double_t parm)
{
  SetNKnots((Int_t)parm);
}

template<class Hist, class Hist2D>
double RooUnfoldBruT<Hist,Hist2D>::GetRegParm() const
{
  return (double)_nkn;
}

template<class Hist, class Hist2D>
RooUnfolding::Algorithm RooUnfoldBruT<Hist,Hist2D>::GetAlgorithm() const
{
  return RooUnfolding::kBru;
}

template<class Hist, class Hist2D>
void RooUnfoldBruT<Hist,Hist2D>::Print (Option_t* option) const
{
  RooUnfoldT<Hist,Hist2D>::Print(option);
  cout << "BRU: nkn=" << _nkn << " xlow=" << _xlow << " xhig=" << _xhig
       << " tau=" << _tau << " maxIter=" << _maxIter << endl;
}

template<class Hist, class Hist2D>
void RooUnfoldBruT<Hist,Hist2D>::GetSettings() const
{
  this->_cache._minparm = 5;
  this->_cache._maxparm = 50;
  this->_cache._stepsizeparm = 1;
  this->_cache._defaultparm = 20;
}

// =====================================================================
// Build spline response matrix from event-level data
// =====================================================================
template<class Hist, class Hist2D>
void RooUnfoldBruT<Hist,Hist2D>::BuildSplineResponse() const
{
  // Get the concrete RooUnfoldResponse to access events
  if (!this->_res) {
    return;
  }

  // Access event-level data. This only works when the response is a
  // concrete RooUnfoldResponse (TH1/TH2 specialization). The RooFitHist
  // template path will fail here, which is expected — BRU requires
  // histogram-based response with event storage.
  const auto* resBase = this->_res;

  // Check if the response has event data by trying to access it.
  // We need to work around the template system: FillEvent/HasEventData
  // only exist on RooUnfoldResponse, not on the template base class.
  // For TH1/TH2 specialization, we can reinterpret_cast safely since
  // RooUnfoldResponse inherits from RooUnfoldResponseT<TH1,TH2>.
  if constexpr (!std::is_same_v<Hist, TH1>) {
    // BRU only supports TH1/TH2 response objects with event-level data.
    return;
  } else {

  const RooUnfoldResponse* resp =
    dynamic_cast<const RooUnfoldResponse*>(resBase);
  if (!resp || !resp->HasEventData()) {
    cerr << "RooUnfoldBru::BuildSplineResponse: ERROR - "
         << "event-level data required but not available.\n"
         << "Use RooUnfoldResponse::FillEvent() instead of Fill() "
         << "to store raw MC events for BRU unfolding." << endl;
    return;
  }

  const auto& events = resp->GetResponseEvents();

  // Determine truth range from response if not set
  if (_xlow == 0.0 && _xhig == 0.0) {
    const TH1* htru = resp->Htruth();
    _xlow = htru->GetXaxis()->GetXmin();
    _xhig = htru->GetXaxis()->GetXmax();
  }

  // Default NKN: approximately 1 knot per 3 measured bins
  if (_nkn <= 0) {
    _nkn = std::max(8, this->_nm / 3 + 5);
  }

  // Get measured bin edges from the response
  const TH1* hmes = resp->Hmeasured();
  Int_t nbn = hmes->GetNbinsX();
  std::vector<Double_t> measEdges(nbn + 1);
  for (Int_t i = 0; i <= nbn; i++) {
    measEdges[i] = hmes->GetXaxis()->GetBinLowEdge(i + 1);
  }

  // Build response matrix: for each event, evaluate B-spline basis
  // at x_true and accumulate into the measured-bin row.
  _splineResponse.ResizeTo(nbn, _nkn);
  _splineResponse = 0.0;

  for (const auto& evt : events) {
    Double_t x = evt.xt;
    Double_t y = evt.xr;
    Double_t w = evt.w;

    // Find measured bin
    Int_t ll = -1;
    for (Int_t i = 0; i < nbn; i++) {
      if (y >= measEdges[i] && y < measEdges[i + 1]) {
        ll = i;
        break;
      }
    }
    // Handle right edge
    if (ll < 0 && y == measEdges[nbn]) ll = nbn - 1;
    if (ll < 0) continue;  // Outside measured range

    // Evaluate B-spline basis at true x
    Double_t s[4];
    Int_t i0 = RooUnfoldBSpline::Basis(x, _nkn, _xlow, _xhig, s);
    for (Int_t k = 0; k < 4; k++) {
      if (i0 + k >= 0 && i0 + k < _nkn) {
        _splineResponse(ll, i0 + k) += w * s[k];
      }
    }
  }

  // Scale response by luminosity ratio: data / MC_accepted.
  // The spline response maps coefficients to expected MC counts;
  // we need it to predict expected DATA counts instead.
  Double_t dataSum = 0.0;
  for (Int_t i = 0; i < this->_nm; i++) {
    dataSum += this->Vmeasured()[i];
  }
  Double_t mcAccepted = (Double_t)events.size();
  if (mcAccepted > 0.0 && dataSum > 0.0) {
    Double_t lumi = dataSum / mcAccepted;
    _splineResponse *= lumi;
  }

  } // end if constexpr (TH1)
}

// =====================================================================
// Compute objective function, gradient, Hessian
// Maps to SUBROUTINE RUNFUN
// =====================================================================
template<class Hist, class Hist2D>
void RooUnfoldBruT<Hist,Hist2D>::ComputeObjective (
    const TVectorD& x_coeff, Int_t iteration,
    Double_t& fun, TVectorD& grad, TMatrixD& hess,
    Double_t& sf, Double_t& sd) const
{
  Int_t nbn = _data.GetNrows();
  fun = 0.0; sf = 0.0; sd = 0.0;
  grad.ResizeTo(_nkn); grad = 0.0;
  hess.ResizeTo(_nkn, _nkn); hess = 0.0;

  for (Int_t ll = 0; ll < nbn; ll++) {
    Double_t d = _data[ll];
    sd += d;

    // f = background + response * coeffs
    Double_t f = _background[ll];
    for (Int_t k = 0; k < _nkn; k++) {
      f += _splineResponse(ll, k) * x_coeff[k];
    }
    sf += f;

    if (d == 0.0 && f == 0.0) continue;

    if (iteration <= 1 || f < 1.0) {
      // Least-squares (first iteration bootstrap)
      Double_t wt = 1.0 / std::max(1.0, d);
      fun += wt * (f - d) * (f - d);
      for (Int_t k = 0; k < _nkn; k++) {
        Double_t rk = _splineResponse(ll, k);
        grad[k] += wt * (d - f) * rk;
        for (Int_t j = k; j < _nkn; j++) {
          Double_t v = wt * rk * _splineResponse(ll, j);
          hess(k, j) += v;
          if (k != j) hess(j, k) += v;
        }
      }
    } else {
      // Poisson log-likelihood (deviance form)
      if (d == 0.0) {
        fun += 2.0 * f - 1.0;
      } else {
        fun += -2.0 * (d * std::log(f / d) - (f - d));
      }
      for (Int_t k = 0; k < _nkn; k++) {
        Double_t rk = _splineResponse(ll, k);
        grad[k] += (d / f - 1.0) * rk;
        for (Int_t j = k; j < _nkn; j++) {
          Double_t v = d * rk * _splineResponse(ll, j) / (f * f);
          hess(k, j) += v;
          if (k != j) hess(j, k) += v;
        }
      }
    }
  }
}

// =====================================================================
// Double diagonalization
// Maps to SUBROUTINE RSOLRT
// =====================================================================
template<class Hist, class Hist2D>
void RooUnfoldBruT<Hist,Hist2D>::DoubleDiagonalize (
    const TMatrixD& hessian, const TMatrixD& reg,
    const TVectorD& gradient, const TVectorD& x_coeff) const
{
  Int_t n = _nkn;
  Int_t ilf = 1;  // nonzero at left boundary
  Int_t irf = 1;  // nonzero at right boundary

  // Step 1: Eigendecompose Hessian (decreasing order)
  TMatrixD H(hessian);
  TMatrixDEigen heig(H);
  TVectorD eigvals_h = heig.GetEigenValuesRe();
  TMatrixD eigvecs_h = heig.GetEigenVectors();

  // Sort by decreasing eigenvalue
  std::vector<Int_t> idx(n);
  std::iota(idx.begin(), idx.end(), 0);
  std::sort(idx.begin(), idx.end(),
    [&eigvals_h](Int_t a, Int_t b) { return eigvals_h[a] > eigvals_h[b]; });

  TVectorD ev_sorted(n);
  TMatrixD evec_sorted(n, n);
  for (Int_t i = 0; i < n; i++) {
    ev_sorted[i] = eigvals_h[idx[i]];
    for (Int_t j = 0; j < n; j++)
      evec_sorted(j, i) = eigvecs_h(j, idx[i]);
  }

  // Count positive eigenvalues
  Int_t npos = 0;
  for (Int_t i = 0; i < n; i++) {
    if (ev_sorted[i] > 0.0) npos++;
    else break;
  }

  _mDim = std::max(1, npos - 1);

  // Step 2: Rescale eigenvectors by 1/sqrt(eigenvalue)
  TMatrixD Uscaled(n, _mDim);
  for (Int_t j = 0; j < _mDim; j++) {
    if (j < npos && ev_sorted[j] > 0.0) {
      Double_t scale = 1.0 / std::sqrt(ev_sorted[j]);
      for (Int_t i = 0; i < n; i++)
        Uscaled(i, j) = evec_sorted(i, j) * scale;
    } else {
      for (Int_t i = 0; i < n; i++)
        Uscaled(i, j) = 0.0;
    }
  }

  // Step 3: Transform regularization matrix
  TMatrixD UscaledT(TMatrixD::kTransposed, Uscaled);
  TMatrixD C1 = UscaledT * reg * Uscaled;

  // Step 4: Eigendecompose C1 (increasing order)
  TMatrixDEigen ceig(C1);
  TVectorD D = ceig.GetEigenValuesRe();
  TMatrixD U2 = ceig.GetEigenVectors();

  // Sort by increasing eigenvalue
  std::vector<Int_t> cidx(_mDim);
  std::iota(cidx.begin(), cidx.end(), 0);
  std::sort(cidx.begin(), cidx.end(),
    [&D](Int_t a, Int_t b) { return D[a] < D[b]; });

  _eigenvalues.ResizeTo(_mDim);
  TMatrixD U2sorted(_mDim, _mDim);
  for (Int_t i = 0; i < _mDim; i++) {
    _eigenvalues[i] = D[cidx[i]];
    for (Int_t j = 0; j < _mDim; j++)
      U2sorted(j, i) = U2(j, cidx[i]);
  }

  // Insert exact zeros for boundary modes
  if (ilf == 1 && irf == 1) {
    _eigenvalues[0] = 0.0;
    if (_wlin == 0.0 && _mDim > 1)
      _eigenvalues[1] = 0.0;
  }

  // Step 5: Combined transformation U = (Uscaled * U2sorted)^T
  TMatrixD combined = Uscaled * U2sorted;
  _Ucombined.ResizeTo(_mDim, n);
  _Ucombined.Transpose(combined);

  // Step 6: Transform gradient and solution to amplitude space
  _amplitudes.ResizeTo(_mDim);
  TVectorD scv(_mDim);
  for (Int_t i = 0; i < _mDim; i++) {
    scv[i] = 0.0;
    for (Int_t k = 0; k < n; k++)
      scv[i] += _Ucombined(i, k) * gradient[k];
  }

  TVectorD hx = hessian * x_coeff;
  TVectorD a_prev(_mDim);
  for (Int_t i = 0; i < _mDim; i++) {
    a_prev[i] = 0.0;
    for (Int_t k = 0; k < n; k++)
      a_prev[i] += _Ucombined(i, k) * hx[k];
  }
  _amplitudes = a_prev + scv;

  // Step 7: Determine tau by noise equation
  _tau = 0.0;
  for (Int_t j = 2; j < _mDim; j++) {
    if (_eigenvalues[j] > 0.0) {
      Double_t tau_try = 1.0 / _eigenvalues[j];
      Double_t fun = 0.0;
      for (Int_t i = 0; i < _mDim; i++) {
        Double_t td = tau_try * _eigenvalues[i];
        if (0.001 < td && td < 10.0) {
          Double_t wt = 3.0 / (3.0 + td);
          Double_t fb = _amplitudes[i]*_amplitudes[i] * (2.0+td)*td / ((1.0+td)*(1.0+td)) - 1.0;
          fun += wt * fb;
        }
      }
      if (fun < 0.0) {
        _tau = tau_try;
        break;
      }
    }
  }

  // Newton refinement
  if (_tau > 0.0) {
    for (Int_t iter = 0; iter < 10; iter++) {
      Double_t fun = 0.0, dfun = 0.0;
      for (Int_t i = 0; i < _mDim; i++) {
        Double_t td = _tau * _eigenvalues[i];
        if (0.001 < td && td < 10.0) {
          Double_t wt = 3.0 / (3.0 + td);
          Double_t fb = _amplitudes[i]*_amplitudes[i] * (2.0+td)*td / ((1.0+td)*(1.0+td)) - 1.0;
          fun += wt * fb;
          Double_t da = -_eigenvalues[i] * wt / (3.0 + td);
          Double_t db = _amplitudes[i]*_amplitudes[i] * 2.0 * _eigenvalues[i] / ((1.0+td)*(1.0+td)*(1.0+td));
          dfun += wt * db + da * fb;
        }
      }
      if (dfun == 0.0) break;
      Double_t dtau = -fun / dfun;
      _tau += dtau;
      if (std::abs(dtau) <= _tau * 1.0e-5) break;
    }
  }

  // Compute recommended NDF: sum of filter factors
  _xdfr = 0.0;
  for (Int_t i = 0; i < _mDim; i++) {
    _xdfr += 1.0 / (1.0 + _tau * _eigenvalues[i]);
  }
}

// =====================================================================
// Solve regularized system
// Maps to SUBROUTINE RSOLEQ
// =====================================================================
template<class Hist, class Hist2D>
void RooUnfoldBruT<Hist,Hist2D>::SolveRegularized (
    TVectorD& step, Double_t& fmax, Double_t xdf) const
{
  // If a target NDF is given and tau from noise equation is inadequate,
  // recompute tau via Newton iteration so that sum 1/(1+tau*D_i) = xdf.
  // This mirrors Blobel's RSOLEQ fallback for when the noise equation
  // does not find a zero crossing.
  if (xdf > 0.0 && xdf < (Double_t)_mDim) {
    for (Int_t j = 1; j < _mDim - 1; j++) {
      if (_eigenvalues[j] != 0.0) {
        Double_t tau_new = 1.0 / _eigenvalues[j];
        Double_t fs = -xdf;
        for (Int_t i = 0; i < _mDim; i++)
          fs += 1.0 / (1.0 + tau_new * _eigenvalues[i]);
        if (fs > 0.0) {
          for (Int_t nit = 0; nit < 10; nit++) {
            fs = -xdf;
            Double_t fp = 0.0;
            for (Int_t i = 0; i < _mDim; i++) {
              fs += 1.0 / (1.0 + tau_new * _eigenvalues[i]);
              fp += _eigenvalues[i]
                    / ((1.0 + tau_new * _eigenvalues[i])
                       * (1.0 + tau_new * _eigenvalues[i]));
            }
            if (fp == 0.0) break;
            Double_t dtau = fs / fp;
            Double_t delta = (tau_new != 0.0)
                             ? std::abs(dtau / tau_new) : std::abs(dtau);
            tau_new += dtau;
            if (delta < 1.0e-5) break;
          }
          _tau = tau_new;
          break;
        }
      }
    }
  }

  // Build damped amplitudes
  TVectorD A_damped(_mDim);
  for (Int_t i = 0; i < _mDim; i++) {
    A_damped[i] = _amplitudes[i] / (1.0 + _tau * _eigenvalues[i]);
  }

  // Back-transform to coefficient space
  TVectorD g_new(_nkn);
  g_new = 0.0;
  for (Int_t k = 0; k < _nkn; k++) {
    for (Int_t i = 0; i < _mDim; i++) {
      g_new[k] += _Ucombined(i, k) * A_damped[i];
    }
  }

  step = g_new - _coeffs;
  fmax = 5.0;

  // Enforce positivity if requested
  if (_forcePositive) {
    for (Int_t k = 0; k < _nkn; k++) {
      Double_t fn = _coeffs[k];
      Double_t fd = g_new[k] - fn;
      if (fd < 0.0 && fd != 0.0) {
        Double_t fca = -fn / fd;
        if (fca > 0.0) fmax = std::min(fmax, fca);
      }
    }
  }
}

// =====================================================================
// Simple line search
// =====================================================================
template<class Hist, class Hist2D>
void RooUnfoldBruT<Hist,Hist2D>::LineSearch (
    const TVectorD& x_coeff, const TVectorD& step_dir,
    Double_t fmax, TVectorD& x_new) const
{
  TMatrixD reg = RooUnfoldBSpline::BuildRegMatrix(_nkn, 1, 1, _wlin);

  auto eval = [&](Double_t fac) -> Double_t {
    TVectorD x_try = x_coeff + fac * step_dir;
    Double_t f, sf, sd;
    TVectorD g(_nkn);
    TMatrixD h(_nkn, _nkn);
    // Use iteration > 1 for Poisson likelihood
    this->ComputeObjective(x_try, 2, f, g, h, sf, sd);
    TVectorD rx = reg * x_try;
    Double_t xc = x_try * rx;
    return f + 0.5 * _tau * xc;
  };

  // Golden section search in [0, fmax]
  const Double_t gr = 0.618033989;
  Double_t a = 0.0, b = std::min(1.0, fmax);
  Double_t c = b - gr * (b - a);
  Double_t d = a + gr * (b - a);
  Double_t fc = eval(c), fd = eval(d);

  for (Int_t iter = 0; iter < 20; iter++) {
    if (fc < fd) {
      b = d; d = c; fd = fc;
      c = b - gr * (b - a);
      fc = eval(c);
    } else {
      a = c; c = d; fc = fd;
      d = a + gr * (b - a);
      fd = eval(d);
    }
    if (std::abs(b - a) < 1.0e-4) break;
  }

  Double_t best_fac = (fc < fd) ? c : d;
  x_new = x_coeff + best_fac * step_dir;
}

// =====================================================================
// Main unfolding driver
// Maps to SUBROUTINE RUNFIT
// =====================================================================
template<class Hist, class Hist2D>
void RooUnfoldBruT<Hist,Hist2D>::Unfold() const
{
  // Extract measured data
  _data.ResizeTo(this->_nm);
  const TVectorD& vmeas = this->Vmeasured();
  _data = vmeas;

  // Build spline response from event-level MC.
  // Always rebuild: the luminosity scaling depends on the current data
  // (which changes for each toy in RunToys/CalculateBias).
  _splineResponse.ResizeTo(0, 0);
  BuildSplineResponse();
  if (_splineResponse.GetNrows() == 0 || _splineResponse.GetNcols() == 0) {
    return;
  }

  Int_t nbn = _data.GetNrows();
  _background.ResizeTo(nbn);
  _background = 0.0;

  // Initialize coefficients
  _coeffs.ResizeTo(_nkn);
  _coeffs = 0.0;

  std::vector<Double_t> funHistory;
  Bool_t converged = false;
  Double_t test = 1.0, testl = 1.0;
  Double_t ndfa = 0.0;

  for (Int_t it = 1; it <= _maxIter; it++) {
    Double_t fun, sf, sd;
    TVectorD grad(_nkn);
    TMatrixD hess(_nkn, _nkn);
    ComputeObjective(_coeffs, it, fun, grad, hess, sf, sd);

    TMatrixD reg = RooUnfoldBSpline::BuildRegMatrix(_nkn, 1, 1, _wlin);
    DoubleDiagonalize(hess, reg, grad, _coeffs);

    // Compute target NDF from noise equation recommendation.
    // Only update ndfa when the noise equation found a meaningful tau
    // (xdfr < mDim).  Once set, ndfa is preserved across iterations
    // so that solve_regularized can enforce it even when later
    // iterations' noise equation returns tau=0.
    if (it < 6 && _xdfr < (Double_t)_mDim) {
      ndfa = std::floor(_xdfr + 1.0);
    }
    ndfa = std::min(ndfa, 30.0);

    TVectorD step(_nkn);
    Double_t fmax;
    SolveRegularized(step, fmax, ndfa);

    TVectorD rx = reg * _coeffs;
    Double_t xcx = _coeffs * rx;
    Double_t fxt = fun + 0.5 * _tau * xcx;
    funHistory.push_back(fxt);

    if (this->_verbose >= 2) {
      cout << "BRU iteration " << it << ": tau=" << _tau
           << " F=" << fxt << " data=" << sd << " fit=" << sf << endl;
    }

    if (it == 1) {
      // First iteration: use step as initial values.
      // Clamp any negative coefficients to zero rather than collapsing
      // everything to the average (which destroys shape information
      // for steeply falling spectra).
      for (Int_t k = 0; k < _nkn; k++) {
        _coeffs[k] += step[k];
        if (_forcePositive && _coeffs[k] < 0.0)
          _coeffs[k] = 0.0;
      }
      continue;
    }

    // Check convergence
    testl = test;
    test = (funHistory.size() > 1)
      ? std::abs(funHistory.back() - funHistory[funHistory.size()-2])
        / std::max(1.0, std::abs(funHistory.back()))
      : 1.0;

    if (it > 3 && (std::max(test, testl) < 0.02 || test == 0.0)) {
      if (this->_verbose >= 1)
        cout << "BRU: converged at iteration " << it << endl;
      converged = true;
      break;
    }

    // Line search
    TVectorD x_new(_nkn);
    LineSearch(_coeffs, step, fmax, x_new);
    _coeffs = x_new;
  }

  if (!converged && this->_verbose >= 1) {
    cout << "BRU: no convergence after " << _maxIter << " iterations" << endl;
  }

  // Compute filter factors
  _filterFac.ResizeTo(_mDim);
  for (Int_t i = 0; i < _mDim; i++) {
    _filterFac[i] = 1.0 / (1.0 + _tau * _eigenvalues[i]);
  }

  // Convert spline coefficients to bin counts for the base class result.
  // The luminosity-scaled response gives coefficients whose spline integral
  // over [xlow, xhig] is approximately 1 (probability).  We multiply by the
  // total data count to recover event counts.
  Double_t dataSum = 0.0;
  for (Int_t i = 0; i < this->_nm; i++) dataSum += _data[i];

  const Hist* htru = this->_res->Htruth();
  Int_t nt = RooUnfolding::nBins(htru, false);

  this->_cache._rec.ResizeTo(nt);
  for (Int_t j = 0; j < nt; j++) {
    Double_t xl = RooUnfolding::binLowEdge(htru, j + 1, RooUnfolding::X);
    Double_t xr = RooUnfolding::binHighEdge(htru, j + 1, RooUnfolding::X);
    TVectorD w(_nkn);
    this->_cache._rec[j] = dataSum * RooUnfoldBSpline::Integrate(xl, xr, _coeffs,
                                                                  _nkn, _xlow, _xhig, w);
  }

  this->_cache._unfolded = true;
}

// =====================================================================
// Covariance matrix
// =====================================================================
template<class Hist, class Hist2D>
void RooUnfoldBruT<Hist,Hist2D>::GetCov() const
{
  // Compute spline covariance: U^T diag(1/(1+tau*D)^2) U
  _covSpline.ResizeTo(_nkn, _nkn);
  _covSpline = 0.0;

  for (Int_t i = 0; i < _mDim; i++) {
    Double_t vi = 1.0 / ((1.0 + _tau * _eigenvalues[i]) * (1.0 + _tau * _eigenvalues[i]));
    for (Int_t k = 0; k < _nkn; k++) {
      for (Int_t j = k; j < _nkn; j++) {
        Double_t v = vi * _Ucombined(i, k) * _Ucombined(i, j);
        _covSpline(k, j) += v;
        if (k != j) _covSpline(j, k) += v;
      }
    }
  }

  // Propagate to bin-space covariance via integration weights.
  // rec[j] = dataSum * sum_k T[j,k] * coeffs[k],
  // so cov = dataSum^2 * T * covSpline * T^T.
  Double_t dataSum = 0.0;
  for (Int_t i = 0; i < this->_nm; i++) dataSum += this->Vmeasured()[i];

  const Hist* htru = this->_res->Htruth();
  Int_t nt = RooUnfolding::nBins(htru, false);

  // Build integration weight matrix T: T[j,k] = weight of spline coeff k for bin j
  TMatrixD T(nt, _nkn);
  T = 0.0;
  for (Int_t j = 0; j < nt; j++) {
    Double_t xl = RooUnfolding::binLowEdge(htru, j + 1, RooUnfolding::X);
    Double_t xr = RooUnfolding::binHighEdge(htru, j + 1, RooUnfolding::X);
    TVectorD ones(_nkn);
    for (Int_t k = 0; k < _nkn; k++) ones[k] = 1.0;
    TVectorD w(_nkn);
    RooUnfoldBSpline::Integrate(xl, xr, ones, _nkn, _xlow, _xhig, w);
    for (Int_t k = 0; k < _nkn; k++) T(j, k) = w[k];
  }

  // Bin covariance = dataSum^2 * T * covSpline * T^T
  TMatrixD TT(TMatrixD::kTransposed, T);
  TMatrixD cov = T * _covSpline * TT;
  cov *= (dataSum * dataSum);
  this->_cache._cov.ResizeTo(nt, nt);
  this->_cache._cov = cov;
  this->_cache._haveCov = true;
}


// Explicit template instantiations
template class RooUnfoldBruT<TH1,TH2>;

#ifndef NOROOFIT
#include "RooUnfoldFitHelpers.h"
template class RooUnfoldBruT<RooUnfolding::RooFitHist,RooUnfolding::RooFitHist>;
#endif

ClassImp (RooUnfoldBru)
