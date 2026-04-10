//=====================================================================-*-C++-*-
//! \class RooUnfoldBruT
//! \brief Blobel's Regularized Unfolding (BRU) with B-spline parameterization.
//!
//! Implements the RUN algorithm (V. Blobel, OPAL TN-361, 1996) within the
//! RooUnfold framework.  Unlike bin-based methods, BRU parameterizes the
//! true distribution as a cubic B-spline and determines the regularization
//! strength automatically via the noise equation.
//!
//! BRU requires event-level MC data (stored via RooUnfoldResponse::FillEvent)
//! to build its spline-based response matrix.  If only a binned response is
//! available, an error is printed.
//!
//! \author Vincent Croft
//==============================================================================

#ifndef ROOUNFOLDBRU_HH
#define ROOUNFOLDBRU_HH

#include "RooUnfold.h"
#include "RooUnfoldResponse.h"
#include "RooUnfoldBSpline.h"

#include "TVectorD.h"
#include "TMatrixD.h"

class TH1;
class TH2;

template<class Hist, class Hist2D>
class RooUnfoldBruT : public RooUnfoldT<Hist,Hist2D> {

public:

  // Standard methods

  RooUnfoldBruT(); // default constructor
  RooUnfoldBruT (const char*    name, const char*    title); // named constructor
  RooUnfoldBruT (const TString& name, const TString& title); // named constructor
  RooUnfoldBruT (const RooUnfoldBruT<Hist,Hist2D>& rhs); // copy constructor
  RooUnfoldBruT& operator= (const RooUnfoldBruT<Hist,Hist2D>& rhs); // assignment operator

  // Special constructors

  RooUnfoldBruT (const RooUnfoldResponseT<Hist,Hist2D>* res, const Hist* meas,
                 Int_t nkn= 0, const char* name= 0, const char* title= 0);

  void SetNKnots (Int_t nkn);
  Int_t GetNKnots () const { return _nkn; }
  void SetTruthRange (Double_t xlow, Double_t xhig);
  void SetMaxIterations (Int_t niter);
  void SetForcePositive (Bool_t force);
  void SetLinearWeight (Double_t wln);

  virtual RooUnfolding::Algorithm GetAlgorithm() const override;
  virtual void  SetRegParm (Double_t parm) override;
  virtual double GetRegParm() const override;
  virtual void Reset() override;
  virtual void Print (Option_t* option= "") const override;

  // Access to BRU-specific results
  const TVectorD& GetSplineCoeffs () const { return _coeffs; }
  const TMatrixD& GetSplineCov () const { return _covSpline; }
  Double_t GetTau () const { return _tau; }
  const TVectorD& GetEigenvalues () const { return _eigenvalues; }
  const TVectorD& GetAmplitudes () const { return _amplitudes; }
  const TVectorD& GetFilterFactors () const { return _filterFac; }

protected:
  void Assign (const RooUnfoldBruT<Hist,Hist2D>& rhs);
  virtual void Unfold() const override;
  virtual void GetCov() const override;
  virtual void GetSettings() const override;

private:
  void Init();
  void CopyData (const RooUnfoldBruT<Hist,Hist2D>& rhs);

  // Internal algorithm steps (maps to Fortran subroutines)
  void BuildSplineResponse () const;
  void ComputeObjective (const TVectorD& x_coeff, Int_t iteration,
                         Double_t& fun, TVectorD& grad, TMatrixD& hess,
                         Double_t& sf, Double_t& sd) const;
  void DoubleDiagonalize (const TMatrixD& hessian, const TMatrixD& reg,
                          const TVectorD& gradient, const TVectorD& x_coeff) const;
  void SolveRegularized (TVectorD& step, Double_t& fmax, Double_t xdf) const;
  void LineSearch (const TVectorD& x_coeff, const TVectorD& step_dir,
                   Double_t fmax, TVectorD& x_new) const;

protected:
  // Configuration
  mutable Int_t _nkn;           // Number of B-spline knots
  mutable Double_t _xlow;       // True variable range lower bound
  mutable Double_t _xhig;       // True variable range upper bound
  mutable Int_t _maxIter;       // Maximum number of iterations
  mutable Bool_t _forcePositive; // Enforce non-negative solution
  mutable Double_t _wlin;       // Relative weight for first-derivative regularization

  // Internal state (set during Unfold)
  mutable TMatrixD _splineResponse;  // Response matrix (nbn x nkn)
  mutable TVectorD _data;            // Measured data vector
  mutable TVectorD _background;      // Background vector
  mutable TVectorD _coeffs;          // Spline coefficients (result)
  mutable TMatrixD _covSpline;       // Covariance of spline coefficients
  mutable Double_t _tau;             // Regularization parameter

  // Double diagonalization results
  mutable TMatrixD _Ucombined;   // (m x nkn) transformation matrix
  mutable TVectorD _eigenvalues; // Curvature eigenvalues
  mutable TVectorD _amplitudes;  // Amplitude spectrum
  mutable TVectorD _filterFac;   // Filter factors 1/(1+tau*D)
  mutable Int_t _mDim;           // Effective dimension
  mutable Double_t _xdfr;        // Recommended NDF from noise equation

public:
  ClassDefOverride (RooUnfoldBruT, 1) // BRU Unfolding
};


//! \class RooUnfoldBru
//! \brief specialization of RooUnfoldBruT for TH1/TH2 objects
typedef RooUnfoldBruT<TH1,TH2> RooUnfoldBru;

#endif
