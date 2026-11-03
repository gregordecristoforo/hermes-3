#include "../include/conduction_precon.hxx"
#include "../include/component.hxx"
#include "../include/hermes_utils.hxx"

#include <bout/boutexception.hxx>

ConductionPrecon::ConductionPrecon(Options& options, BoutReal heat_capacity,
                                   BoutReal conduction_factor)
    : cache(options["precon_cache"]
                .doc("Reuse preconditioner coefficients while time and gamma are "
                     "unchanged?")
                .withDefault<bool>(true)),
      heat_capacity(heat_capacity), conduction_factor(conduction_factor) {
  const auto form_name = options["precon_form"]
                             .doc("Form of the conduction preconditioner: pressure or "
                                  "temperature")
                             .withDefault<std::string>("pressure");
  if (form_name == "pressure") {
    form = Form::pressure;
  } else if (form_name == "temperature") {
    form = Form::temperature;
  } else {
    throw BoutException("precon_form must be 'pressure' or 'temperature', not '{}'",
                        form_name);
  }
  // [pardiv] is only read when the solver first calls the preconditioner,
  // after the check for unused options
  Options::root()["pardiv"].setConditionallyUsed();
}

void ConductionPrecon::apply(const Options& state, const Field3D& N,
                             const Field3D& kappa_par, BoutReal density_floor,
                             BoutReal gamma, Field3D& v) {
  if (!inv) {
    // Initialise parallel inversion class. Type and options are read from [pardiv]
    inv = InvertParDiv::create();
    inv->setCoefA(1.0);
  }

  // Within one linear solve time and gamma are fixed. Re-using the coefficients
  // avoids re-assembling the operator on every application.
  const bool have_time = state.isSet("time");
  const BoutReal time = have_time ? get<BoutReal>(state["time"]) : 0.0;
  const bool update = !(cache and have_coefs and have_time and time == last_time
                        and gamma == last_gamma);

  if (update) {
    const Field3D Nlim = softFloor(N, density_floor);
    Field3D coef = -conduction_factor * gamma * kappa_par;
    if (form == Form::pressure) {
      coef /= heat_capacity * Nlim;
    } else {
      CN = heat_capacity * Nlim;
      inv->setCoefA(CN);
    }

    if (state.isSet("scale_timederivs")) {
      coef *= get<Field3D>(state["scale_timederivs"]);
    }

    inv->setCoefB(coef);
    have_coefs = true;
    last_time = time;
    last_gamma = gamma;
  }

  v.applyBoundary("neumann");
  v = inv->solve(v);
  if (form == Form::temperature) {
    // Solved for δT; δX = C N δT
    v *= CN;
  }
}
