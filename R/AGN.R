Fritz_interp = function(lum = 1e+44, ct = 40, rm = 60, an = 30, ta = 1, al = 4, be = -0.5,
                        Fritz = NULL){
  if(is.null(Fritz)){
    Fritz=NULL
    data('Fritz', envir = environment())
  }

  ctmix = interp_quick(ct, Fritz$ct)
  almix = interp_quick(al, Fritz$al)
  bemix = interp_quick(be, Fritz$be)
  tamix = interp_quick(ta, Fritz$ta)
  rmmix = interp_quick(rm, Fritz$rm)
  anmix = interp_quick(an, Fritz$an)

  slice = Fritz$Aspec[
    c(ctmix[1:2]),
    c(almix[1:2]),
    c(bemix[1:2]),
    c(tamix[1:2]),
    c(rmmix[1:2]),
    c(anmix[1:2]),
  ]

  weights = rep(1,64)
  weights = weights * rep(ctmix[3:4], each=1, times=32)
  weights = weights * rep(almix[3:4], each=2, times=16)
  weights = weights * rep(bemix[3:4], each=4, times=8)
  weights = weights * rep(tamix[3:4], each=8, times=4)
  weights = weights * rep(rmmix[3:4], each=16, times=2)
  weights = weights * rep(anmix[3:4], each=32, times=1)
  tempmat = matrix(as.numeric(slice),64,178)
  return(data.frame(wave=Fritz$Wave, lum=lum * colSums(tempmat * weights)))
}

SKIRTOR_interp = function(lum = 1e+44, ct = 40, rm = 60, an = 30, ta = 1, p = 1, q = 1,
                          SKIRTOR = NULL){

  if(is.null(SKIRTOR)){
    data('SKIRTOR', envir = environment())
  }


  tmix = interp_quick(ta, SKIRTOR$ta)
  pmix = interp_quick(p, SKIRTOR$p)
  qmix = interp_quick(q, SKIRTOR$q)
  oamix = interp_quick(ct, SKIRTOR$ct)
  rmmix = interp_quick(rm, SKIRTOR$rm)
  imix = interp_quick(an, SKIRTOR$an)

  slice = SKIRTOR$Aspec[c(tmix[1:2]), c(pmix[1:2]), c(qmix[1:2]),
                        c(oamix[1:2]), c(rmmix[1:2]), 1, c(imix[1:2]), ]

  weights = rep(1, 64)
  weights = weights * rep(tmix[3:4], each = 1, times = 32)
  weights = weights * rep(pmix[3:4], each = 2, times = 16)
  weights = weights * rep(qmix[3:4], each = 4, times = 8)
  weights = weights * rep(oamix[3:4], each = 8, times = 4)
  weights = weights * rep(rmmix[3:4], each = 16, times = 2)
  weights = weights * rep(imix[3:4], each = 32, times = 1)

  tempmat = matrix(as.numeric(slice), 64, 132)
  agn_spectrum = (colSums(tempmat * weights))/SKIRTOR$Wave


  agn_spectrum = (agn_spectrum/(3.839e33 * 1E11))*lum
  return(data.frame(wave=SKIRTOR$Wave, lum = agn_spectrum))

}

Fritz_anav_interp = function(lum = 1e+44, ct = 40, rm = 60, ta = 1, al = 4, be = -0.5,
                             Fritz_anav = NULL){
  if(is.null(Fritz_anav)){
    Fritz_anav = NULL
    data('Fritz_anav', envir = environment())
    Fritz_anav = get('Fritz_anav', envir = environment())
  }
  if(!inherits(Fritz_anav, 'Fritz_anav')){
    stop('Fritz_anav must be a Fritz_anav object.', call. = FALSE)
  }

  ctmix = interp_quick(ct, Fritz_anav$ct)
  almix = interp_quick(al, Fritz_anav$al)
  bemix = interp_quick(be, Fritz_anav$be)
  tamix = interp_quick(ta, Fritz_anav$ta)
  rmmix = interp_quick(rm, Fritz_anav$rm)

  slice = Fritz_anav$Aspec[
    c(ctmix[1:2]),
    c(almix[1:2]),
    c(bemix[1:2]),
    c(tamix[1:2]),
    c(rmmix[1:2]),
  ]

  weights = rep(1,32)
  weights = weights * rep(ctmix[3:4], each=1, times=16)
  weights = weights * rep(almix[3:4], each=2, times=8)
  weights = weights * rep(bemix[3:4], each=4, times=4)
  weights = weights * rep(tamix[3:4], each=8, times=2)
  weights = weights * rep(rmmix[3:4], each=16, times=1)
  tempmat = matrix(as.numeric(slice), 32, length(Fritz_anav$Wave))
  return(data.frame(wave = Fritz_anav$Wave, lum = lum * colSums(tempmat * weights)))
}


SKIRTOR_anav_interp = function(lum = 1e+44, ct = 40, rm = 60, ta = 1, p = 1, q = 1,
                               SKIRTOR_anav = NULL){

  if(is.null(SKIRTOR_anav)){
    SKIRTOR_anav = NULL
    data('SKIRTOR_anav', envir = environment())
    SKIRTOR_anav = get('SKIRTOR_anav', envir = environment())
  }
  if(!inherits(SKIRTOR_anav, 'SKIRTOR_anav')){
    stop('SKIRTOR_anav must be a SKIRTOR_anav object.', call. = FALSE)
  }

  tmix = interp_quick(ta, SKIRTOR_anav$ta)
  pmix = interp_quick(p, SKIRTOR_anav$p)
  qmix = interp_quick(q, SKIRTOR_anav$q)
  oamix = interp_quick(ct, SKIRTOR_anav$ct)
  rmmix = interp_quick(rm, SKIRTOR_anav$rm)

  slice = SKIRTOR_anav$Aspec[
    c(tmix[1:2]),
    c(pmix[1:2]),
    c(qmix[1:2]),
    c(oamix[1:2]),
    c(rmmix[1:2]),
    1,
  ]

  weights = rep(1,32)
  weights = weights * rep(tmix[3:4], each=1, times=16)
  weights = weights * rep(pmix[3:4], each=2, times=8)
  weights = weights * rep(qmix[3:4], each=4, times=4)
  weights = weights * rep(oamix[3:4], each=8, times=2)
  weights = weights * rep(rmmix[3:4], each=16, times=1)
  tempmat = matrix(as.numeric(slice), 32, length(SKIRTOR_anav$Wave))
  agn_spectrum = colSums(tempmat * weights)/SKIRTOR_anav$Wave
  agn_spectrum = (agn_spectrum/(3.839e33 * 1E11))*lum
  return(data.frame(wave = SKIRTOR_anav$Wave, lum = agn_spectrum))

}



AGN_xray = function(AGN_SED = NULL, alpha_ox = NULL, L2keV = NULL, gamma = 1.8,
                    energy_range = c(0.1, 30), n = 1000){
  if(!is.null(alpha_ox) && !is.null(L2keV)){
    stop('Supply only one of alpha_ox and L2keV.', call. = FALSE)
  }

  hc_keV_ang = kNIST2010PlanckConstant * .c_to_mps * 1e7 /
    NISTunits::kNIST2010electronVoltJouleRelationship

  if(is.null(L2keV)){
    if(is.null(alpha_ox)) alpha_ox = -1.8

    uv_wave = 2500
    usable = is.finite(AGN_SED$wave) & is.finite(AGN_SED$lum)
    sed_wave = AGN_SED$wave[usable]
    sed_lum = AGN_SED$lum[usable]
    if(!any(sed_wave <= uv_wave) || !any(sed_wave >= uv_wave)){
      stop('AGN_SED must cover 2500 Angstrom when L2keV is not supplied.', call. = FALSE)
    }
    at_uv = sed_wave == uv_wave
    lum_uv = if(any(at_uv)) mean(sed_lum[at_uv]) else approx(sed_wave, sed_lum, xout = uv_wave)$y
    lnu_uv = convert_wave2freq(lum_uv, uv_wave)
    L2keV = lnu_uv * 10^(alpha_ox / 0.3838)
  }

  energy = 10^seq(log10(energy_range[2]), log10(energy_range[1]), length.out = n)
  if(energy_range[1] <= 2 && energy_range[2] >= 2){
    energy = sort(unique(c(energy, 2)), decreasing = TRUE)
  }
  wave = hc_keV_ang / energy
  # L_nu and L_E have the same power-law slope since E = h * nu.
  lnu = L2keV * (energy / 2)^(1 - gamma)
  return(data.frame(wave = wave, lum = convert_freq2wave(lnu, wave)))
}

.AGN_add_spectrum = function(wave1, flux1, wave2, flux2){
  wave = sort(unique(c(wave1, wave2)))
  flux = approx(wave1, flux1, xout = wave, yleft = 0, yright = 0)$y +
    approx(wave2, flux2, xout = wave, yleft = 0, yright = 0)$y
  data.frame(wave = wave, flux = flux)
}
