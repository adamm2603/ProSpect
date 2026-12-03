HMXB_SED = function(Z, SFR, gamma_HMXB = 2, weights = NULL, wave = NULL) {
  if (length(SFR) != 1L || !is.finite(SFR) || SFR < 0 ||
      length(gamma_HMXB) != 1L || !is.finite(gamma_HMXB)) {
    stop('SFR must be a non-negative scalar and gamma_HMXB must be finite.', call. = FALSE)
  }
  if (length(Z) > 1L && (is.null(weights) || length(weights) != length(Z))) {
    stop('A metallicity vector requires matching formed-mass weights.', call. = FALSE)
  }

  hc_keV_ang = kNIST2010PlanckConstant * .c_to_mps * 1e7 /
    NISTunits::kNIST2010electronVoltJouleRelationship
  if (is.null(wave)) {
    energy = 10^seq(log10(30), log10(0.1), length.out = 1000)
    energy = sort(unique(c(energy, 2)), decreasing = TRUE)
    wave = hc_keV_ang / energy
  } else {
    energy = hc_keV_ang / wave
  }

  if (SFR == 0) {
    return(list(SED = data.frame(wave = wave, lum = rep(0, length(wave))),
                LHMXB = 0, Zrecent = NA_real_))
  }
  if (any(!is.finite(Z)) || any(Z < 0) || length(Z) == 0L ||
      (!is.null(weights) && (length(weights) != length(Z) ||
       any(!is.finite(weights)) || any(weights < 0) || sum(weights) <= 0))) {
    stop('Metallicity and formed-mass weights must be finite and non-negative.', call. = FALSE)
  }
  Zrecent = if (is.null(weights)) Z else sum(Z * weights) / sum(weights)
  LHMXB = SFR * 10^(40.3 - 62 * Zrecent + 569 * Zrecent^2 -
                    1834 * Zrecent^3 + 1968 * Zrecent^4)
  shape = function(E) E^(1 - gamma_HMXB) * exp(-E / 100)
  normalization = stats::integrate(shape, lower = 2, upper = 10)$value
  lum = LHMXB * shape(energy) / normalization * hc_keV_ang / wave^2
  list(SED = data.frame(wave = wave, lum = lum), LHMXB = LHMXB, Zrecent = Zrecent)
}

LMXB_SED = function(age, SMstar, gamma_LMXB = 1.56, weights = NULL, wave = NULL) {
  if (length(SMstar) != 1L || !is.finite(SMstar) || SMstar < 0 ||
      length(gamma_LMXB) != 1L || !is.finite(gamma_LMXB)) {
    stop('SMstar must be a non-negative scalar and gamma_LMXB must be finite.', call. = FALSE)
  }
  hc_keV_ang = kNIST2010PlanckConstant * .c_to_mps * 1e7 /
    NISTunits::kNIST2010electronVoltJouleRelationship
  if (is.null(wave)) {
    energy = 10^seq(log10(30), log10(0.1), length.out = 1000)
    energy = sort(unique(c(energy, 2)), decreasing = TRUE)
    wave = hc_keV_ang / energy
  } else {
    energy = hc_keV_ang / wave
  }

  if (SMstar == 0) {
    return(list(SED = data.frame(wave = wave, lum = rep(0, length(wave))),
                LLMXB = 0, age_Gyr = NA_real_))
  }
  if ((length(age) > 1L && is.null(weights)) ||
      (!is.null(weights) && length(weights) != length(age))) {
    stop('An age vector requires matching formed-mass weights.', call. = FALSE)
  }
  if (length(age) == 0L || any(!is.finite(age)) || any(age < 0) ||
      (!is.null(weights) && (any(!is.finite(weights)) ||
       any(weights < 0) || sum(weights) <= 0))) {
    stop('Ages and formed-mass weights must be finite and non-negative, with positive total weight.', call. = FALSE)
  }
  age_Gyr = (if (is.null(weights)) age else sum(age * weights) / sum(weights)) / 1e9
  if (age_Gyr <= 0) stop('The mean stellar age must be positive.', call. = FALSE)
  log_age = log10(age_Gyr)
  LLMXB = (SMstar / 1e10) * 10^(40.3 - 1.5 * log_age - 0.42 * log_age^2 +
                                   0.43 * log_age^3 + 0.14 * log_age^4)
  shape = function(E) E^(1 - gamma_LMXB) * exp(-E / 100)
  normalization = stats::integrate(shape, lower = 2, upper = 10)$value
  lum = LLMXB * shape(energy) / normalization * hc_keV_ang / wave^2
  list(SED = data.frame(wave = wave, lum = lum), LLMXB = LLMXB, age_Gyr = age_Gyr)
}
