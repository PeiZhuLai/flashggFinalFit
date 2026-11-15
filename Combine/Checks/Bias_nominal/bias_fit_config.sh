#!/bin/bash

# Minimizer options shared by every bias fit.
common_bias_fit_combine_options() {
  cat <<'EOF'
--cminDefaultMinimizerType Minuit2 --cminDefaultMinimizerStrategy 0 --cminDefaultMinimizerTolerance 0.01 --cminPreScan --cminFallbackAlgo Minuit2,0:0.1 --X-rtd MINIMIZER_freezeDisassociatedParams --X-rtd MINIMIZER_multiMin_hideConstants --X-rtd MINIMIZER_multiMin_maskConstraints --X-rtd MINIMIZER_multiMin_maskChannels=2 --freezeParameters MH --rMin -5 --rMax 5
EOF
}

# Default: only the range of r is set, so the background shape parameters keep the ranges stored in the workspace,
# i.e. the ranges of the expected limits and impacts (per mass point, PdfModelBuilder.cc). The bias fit and the limit
# fit then profile the same parameter space at every mass point.
default_bias_fit_combine_options() {
  printf '%s' "$(common_bias_fit_combine_options) --setParameterRanges r=-5,5"
}

# Previous default (until the 2026-11 range consistency fix): every mass point profiled with turn-on 95-125, width
# 0.1-50, smearing 0.05-20 GeV and Bern_step 90-130, whatever the workspace ranges. Kept for side studies only; pass
# it through BIAS_FIT_COMBINE_OPTIONS="$(wide_bias_fit_combine_options)".
wide_bias_fit_combine_options() {
  printf '%s' "$(common_bias_fit_combine_options) --setParameterRanges 'r=-5,5:Exp_turnon_p1=95,125:Exp_turnon_p3=95,125:Exp_turnon_p5=95,125:Exp_width_p1=0.1,50:Exp_width_p3=0.1,50:Exp_width_p5=0.1,50:Exp_sigma_p1=0.05,20:Exp_sigma_p3=0.05,20:Exp_sigma_p5=0.05,20:Pow_turnon_p1=95,125:Pow_turnon_p3=95,125:Pow_turnon_p5=95,125:Pow_width_p1=0.1,50:Pow_width_p3=0.1,50:Pow_width_p5=0.1,50:Pow_sigma_p1=0.05,20:Pow_sigma_p3=0.05,20:Pow_sigma_p5=0.05,20:Lau_turnon_p1=95,125:Lau_turnon_p2=95,125:Lau_turnon_p3=95,125:Lau_turnon_p4=95,125:Lau_width_p1=0.1,50:Lau_width_p2=0.1,50:Lau_width_p3=0.1,50:Lau_width_p4=0.1,50:Lau_sigma_p1=0.05,20:Lau_sigma_p2=0.05,20:Lau_sigma_p3=0.05,20:Lau_sigma_p4=0.05,20:Bern_gsigma=0.05,20:Bern_step=90,130:Bern_stepWidth=0.1,50'"
}

# BIAS_FIT_EXTRA_OPTIONS is appended to whichever set is used (e.g. extra --cminFallbackAlgo, --robustFit 1),
# so a side study can change the minimizer without restating the parameter ranges.
resolve_bias_fit_combine_options() {
  local base
  if [[ -n "${BIAS_FIT_COMBINE_OPTIONS:-}" ]]; then
    base="${BIAS_FIT_COMBINE_OPTIONS}"
  else
    base="$(default_bias_fit_combine_options)"
  fi
  printf '%s' "${base}${BIAS_FIT_EXTRA_OPTIONS:+ ${BIAS_FIT_EXTRA_OPTIONS}}"
}
