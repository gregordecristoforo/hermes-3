#pragma once
#ifndef CONDUCTION_PRECON_H
#define CONDUCTION_PRECON_H

#include <bout/field3d.hxx>
#include <bout/invert_pardiv.hxx>
#include <bout/options.hxx>

#include <memory>
#include <string>

/// Preconditioner for parallel heat conduction, used by evolve_pressure and
/// evolve_energy.
///
/// The evolved quantity X (pressure or energy) contains the conduction term
///
///   dX/dt = s Div_par(κ∥ Grad_par T) + ...,    δX = C N δT
///
/// with s = 2/3, C = 1 for pressure and s = 1, C = Cv for energy.
/// Keeping only this term, frozen κ∥ (Picard), the preconditioner solves
/// M δX = v, where v is the vector passed in by the time solver, in one of two forms:
///
///   pressure:     (1 − γ s Div_par(κ∥/(C N) Grad_par)) δX = v
///                 (assumes N slowly varying along the field)
///   temperature:  (C N − γ s Div_par(κ∥ Grad_par)) δT = v,  δX = C N δT
///
/// The inversion uses InvertParDiv, configured in the [pardiv] section.
///
/// # Options (in the species section)
///
///   - precon_form    "pressure" (default) or "temperature"
///   - precon_cache   Reuse the coefficients while the time and gamma don't
///                    change, i.e. within one Newton iteration. Default true
class ConductionPrecon {
public:
  /// @param options            Species options section
  /// @param heat_capacity      C in δX = C N δT
  /// @param conduction_factor  s in dX/dt = s Div_par(κ∥ Grad_par T)
  ConductionPrecon(Options& options, BoutReal heat_capacity,
                   BoutReal conduction_factor);

  /// Replace @p v by the approximate solution δX of M δX = v
  ///
  /// @param state          Hermes state, with "time" and optionally "scale_timederivs"
  /// @param N              Species density
  /// @param kappa_par      Parallel heat conduction coefficient
  /// @param density_floor  Floor applied to N in the coefficients
  /// @param gamma          Factor in front of the Jacobian in (I − γJ)
  void apply(const Options& state, const Field3D& N, const Field3D& kappa_par,
             BoutReal density_floor, BoutReal gamma, Field3D& v);

private:
  enum class Form { pressure, temperature };
  Form form;
  bool cache;
  BoutReal heat_capacity;
  BoutReal conduction_factor;

  std::unique_ptr<InvertParDiv> inv; ///< Created on first use
  bool have_coefs{false};            ///< Coefficients set at least once
  BoutReal last_time{0.0};           ///< Time of the last coefficient update
  BoutReal last_gamma{0.0};          ///< Gamma of the last coefficient update
  Field3D CN;                        ///< C N, for the temperature form
};

#endif // CONDUCTION_PRECON_H
