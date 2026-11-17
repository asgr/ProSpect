#Empirical AGN jet radio continuum with a FREE normalisation, decoupled from any FIR anchor.
#This is the missing degree of freedom identified in the AGN models review: radiocont's Marvil
#terms (SF and AGN) are both FIR-locked, so radio excess has nowhere to go except into parameters
#that mean something else. jetcont adds a radio-excess component on top of an existing spectrum.
#
#Shape is the Callingham et al (2017) generic curved model,
#  S_nu = S_p / (1 - exp(-1)) * (nu/nu_p)^a_thin * (1 - exp(-(nu/nu_p)^(a_thick - a_thin))),
#which reduces to homogeneous self-absorbed synchrotron at a_thick = 2.5 and to a single power
#law as nu_p -> 0. Defaults are their fitted medians (a_thick = 0.88, a_thin = -0.77).

.jet_spec = function(freq, L14 = 0, nu_p = 0, alpha_thin = -0.77, alpha_thick = 0.88){
  #freq in Hz (rest frame); returns L_nu in Lsun/Hz with L_nu(1.4 GHz) = L14 exactly.
  #nu_p = 0 is the pure power-law limit (no absorption term).
  if(nu_p == 0){
    shape = (freq/1.4e9)^alpha_thin
  }else{
    dalpha = alpha_thick - alpha_thin
    shape = (freq/1.4e9)^alpha_thin *
      (1 - exp(-(freq/nu_p)^dalpha)) / (1 - exp(-(1.4e9/nu_p)^dalpha))
  }
  return(L14 * shape)
}

jetcont = function(wave, flux, z = 0, L14 = 0, nu_p = 0, alpha_thin = -0.77,
                   alpha_thick = 0.88, wavesamp = seq(8, 10.4, by = 0.02),
                   flux_in = 'freq', flux_out = flux_in,
                   H0 = 67.8, OmegaM = 0.308, OmegaL = 1 - OmegaM, ref,
                   LumDist_Mpc = NULL){
  #wave in Ang, flux in Jy (freq) or per-Ang equivalent (wave); observed frame if z > 0
  #L14 in Lsun/Hz REST FRAME at 1.4 GHz: the free jet normalisation (0 = no jet, strict no-op)
  #nu_p in Hz REST FRAME: turnover frequency (0 = pure power law)
  #Cosmology args match Lum2Flux/photom; z = 0 means luminosity space (see details)

  if(length(L14) != 1 | length(nu_p) != 1 | length(alpha_thin) != 1 |
     length(alpha_thick) != 1){
    stop('L14, nu_p, alpha_thin and alpha_thick must all be scalars.')
  }
  if(!is.finite(L14) | L14 < 0){
    stop('L14 must be finite and non-negative (Lsun/Hz at rest-frame 1.4 GHz).')
  }
  if(!is.finite(nu_p) | nu_p < 0){
    stop('nu_p must be finite and non-negative (Hz); use 0 for a pure power law.')
  }
  if(!is.finite(alpha_thin) | !is.finite(alpha_thick) | alpha_thick <= alpha_thin){
    stop('alpha_thick must exceed alpha_thin (rising below the turnover, falling above).')
  }

  if(!is.vector(wave)){
    if(dim(wave)[2] == 2){
      flux = wave[,2]
      wave = wave[,1]
    }
  }

  #No jet requested: return the input bitwise on its own grid (no union with wavesamp,
  #no frame round trip), so the default path never perturbs an existing spectrum.
  if(L14 == 0){
    return(data.frame(wave = wave, flux = flux))
  }

  #Per-Ang input must be converted at the OBSERVED wavelength (the frame it is measured
  #in); only then shift to rest frame. Unlike radiocont (which works in per-Ang throughout
  #and carries a (1+z) Jacobian), the internal arithmetic here is per-Hz, where the
  #observed/rest round trip carries no flux rescaling at all.
  if(flux_in == 'wave'){
    flux = convert_wave2freq(flux, wave)
  }
  wave = wave/(1 + z)

  #The jet is smooth in log-log but sharply curved near nu_p, so sample on a fine grid
  #spanning wavesamp and the input radio range. Terminate exactly at max(wave) so
  #addspec(extrap = 0) cannot leave a cliff (same tail logic as radiocont). Below 1e6 Ang
  #the jet is identically zero: it must never touch the dust FIR that anchors radiocont.
  wavesamp_maxneed = max(log10(wave))
  if(wavesamp_maxneed > max(wavesamp)){
    wavesamp_dlog = diff(wavesamp)
    wavesamp_step = if(any(wavesamp_dlog > 0)) min(wavesamp_dlog[wavesamp_dlog > 0]) else 0.02
    wavesamp_nadd = floor((wavesamp_maxneed - max(wavesamp))/wavesamp_step)
    wavesamp_nadd = min(wavesamp_nadd, 1e4) #cap tail resolution, as radiocont does
    if(wavesamp_nadd >= 1){
      wavesamp = c(wavesamp, max(wavesamp) + wavesamp_step*seq_len(wavesamp_nadd))
    }
  }
  wavesamp = sort(unique(c(wavesamp, wavesamp_maxneed)))
  #Keep the input's radio range even when wavesamp does not reach it (e.g. a LOFAR-only
  #spectrum); below 1e6 Ang the jet is identically zero either way.
  wavesamp = wavesamp[wavesamp >= min(6, min(log10(wave)))]
  wavesamp = 10^wavesamp[wavesamp >= 6]

  freq = .c_to_mps/(wavesamp/1e10) #Hz, rest frame
  jet_lum = .jet_spec(freq, L14 = L14, nu_p = nu_p,
                      alpha_thin = alpha_thin, alpha_thick = alpha_thick) #Lsun/Hz

  if(z > 0){
    #F_nu = L_nu(rest) * (1+z) / (4 pi D_L^2); the (1+z) is the bandwidth compression,
    #inverse of the 1/(1+z) in Lum2Flux (which is per-Ang).
    if(is.null(LumDist_Mpc)){
      LumDist_Mpc = cosdistLumDist(z = z, H0 = H0, OmegaM = OmegaM, OmegaL = OmegaL, ref = ref)
    }
    jet_flux = jet_lum * .lsol_to_erg * (1 + z) /
      (4*pi*(LumDist_Mpc * .mpc_to_cm)^2) * .cgs_to_jansky #Jy
  }else{
    #z = 0: luminosity space, L_nu in Lsun/Hz (the per-Hz analogue of the Lsol/Ang
    #luminosity spectra ProSpectSED emits; photom/bandpass handle the downstream units).
    jet_flux = jet_lum
  }

  output = addspec(wave, flux, wavesamp, jet_flux, extrap = 0)
  output$wave = output$wave*(1 + z)
  if(flux_out == 'wave'){
    output$flux = convert_freq2wave(output$flux, output$wave)
  }
  return(output)
}
