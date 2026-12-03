# Tests for the fitting-mode performance paths: the cached bandpass weights,
# the rewritten emissionLines, and speclib_sparse(). All three must reproduce
# the plain implementations to machine precision - a silent drift here would
# bias every fit.

test_that('bandpass matches the plain-R reference on all option combinations', {
  sed = .ps_sed()
  wave = sed$FinalFlux$wave
  flux = sed$FinalFlux$flux

  for (band in c('g_SDSS', 'K_VISTA', 'W3_WISE', 'S500_Herschel')) {
    filt = getfilt(band)
    af = approxfun(filt)
    expect_equal(bandpass(wave, flux, af),
                 .ps_bandpass_ref(wave, flux, af), tolerance = 1e-12)
    # matrix filters take the uncached branch
    expect_equal(bandpass(wave, flux, filt),
                 .ps_bandpass_ref(wave, flux, af), tolerance = 1e-12)
    # non-default options bypass the cache entirely
    resp = af(wave); resp[is.na(resp)] = 0
    dfreq = abs(c(0, diff(1 / wave)))
    energy_ref = sum(resp * flux * dfreq, na.rm = TRUE) /
      sum(resp * dfreq, na.rm = TRUE)
    expect_equal(bandpass(wave, flux, af, detect_type = 'energy'),
                 energy_ref, tolerance = 1e-12)
    flux_wave = convert_freq2wave(flux, wave)
    dwave = abs(c(0, diff(wave)))
    wave_ref = sum(resp * wave * flux_wave * dwave, na.rm = TRUE) /
      sum(resp * wave * dwave, na.rm = TRUE)
    expect_equal(bandpass(wave, flux, af, flux_out = 'wave'),
                 wave_ref, tolerance = 1e-12)
  }
})

test_that('bandpass cache reuses weights only for identical grids and filters', {
  sed = .ps_sed()
  wave = sed$FinalFlux$wave
  flux = sed$FinalFlux$flux
  af = approxfun(getfilt('r_SDSS'))

  first = bandpass(wave, flux, af)
  # same grid, different flux: cached weights, still exact
  expect_equal(bandpass(wave, flux * 3, af), 3 * first, tolerance = 1e-12)

  # shifted grid must not reuse the old weights
  wave2 = wave * 1.001
  expect_equal(bandpass(wave2, flux, af),
               .ps_bandpass_ref(wave2, flux, af), tolerance = 1e-12)

  # a rebuilt but identical filter curve hits the same cache entry safely
  af2 = approxfun(getfilt('r_SDSS'))
  expect_equal(bandpass(wave, flux, af2), first, tolerance = 1e-12)

  # a different filter with the same knots must not collide
  filt = getfilt('r_SDSS')
  filt[, 2] = filt[, 2] * (1 + 0.1 * sin(seq_len(nrow(filt))))
  af3 = approxfun(filt)
  expect_equal(bandpass(wave, flux, af3),
               .ps_bandpass_ref(wave, flux, af3), tolerance = 1e-12)

  # a plain function filter (no approxfun knots) bypasses the cache
  manual = function(w) af(w)
  expect_equal(bandpass(wave, flux, manual),
               .ps_bandpass_ref(wave, flux, af), tolerance = 1e-12)
})

test_that('emissionLines matches a literal reference across scalings and options', {
  # reference: the original algorithm structure (per-corner loops calling
  # .emissionLine with full-grid which()), kept here as the oracle
  ref_emission = function(scaling, Z, q = NULL, veldisp = 50, LSF = NULL,
                          range = 5, res = 0.5, LKL10) {
    Zw = interp_param(Z, LKL10$Z, log = TRUE)
    if (is.null(q)) q = Z2q(Z)
    qw = interp_param(q, LKL10$q, log = TRUE)
    wavegrid = ProSpect:::.makewavegrid(LKL10$Mappings[[1]]$wave,
                                        veldisp = veldisp, range = range, res = res)
    wavecen = LKL10$Mappings[[1]]$wave
    if (!is.null(LSF)) {
      if (is.function(LSF)) {
        vel_LSF = LSF(wavecen)
      } else if (is.matrix(LSF) | is.data.frame(LSF)) {
        vel_LSF = approx(log10(LSF[, 1]), LSF[, 2], xout = log10(wavecen), rule = 2)$y
      } else {
        vel_LSF = rep(LSF, length(wavecen))
      }
    } else {
      vel_LSF = NULL
    }
    lum = rep(0, length(wavegrid))
    for (zi in c('lo', 'hi')) {
      for (qi in c('lo', 'hi')) {
        if (Zw[, paste0('wt_', zi)] > 0 & qw[, paste0('wt_', qi)] > 0) {
          linelums = LKL10$Mappings[[Zw[, paste0('ID_', zi)]]][, qw[, paste0('ID_', qi)] + 3] *
            Zw[, paste0('wt_', zi)] * qw[, paste0('wt_', qi)]
          for (i in seq_along(wavecen)) {
            lum = lum + ProSpect:::.emissionLine(wavecen[i], veldisp = veldisp,
                                                 LSF = vel_LSF[i], linelum = linelums[i],
                                                 wavegrid = wavegrid)
          }
        }
      }
    }
    data.frame(wave = wavegrid, lum = lum * scaling)
  }

  e = new.env()
  data('LKL10_NormAll', envir = e)
  LKL10 = e$LKL10_NormAll

  cases = list(
    list(Z = 0.02),                          # exact Z node
    list(Z = 0.013, veldisp = 120),          # off-grid Z
    list(Z = 0.008, LSF = 100),              # scalar LSF
    list(Z = 0.03, LSF = function(w) 50 + w / 1e5),  # function LSF
    list(Z = 0.011, LSF = data.frame(wave = c(1000, 1e5), lsf = c(30, 150))),
    list(Z = 0.00005),                       # below the Z grid
    list(Z = 0.1),                           # above the Z grid
    list(Z = 0.02, q = 3e7, res = 0.2, range = 6),   # explicit q, wide range
    list(Z = 0.017, veldisp = 3000, res = 0.1)       # broad lines
  )
  for (cc in cases) {
    new = do.call(emissionLines, c(list(All_lum = 1e10, LKL10 = LKL10), cc))
    ref = do.call(ref_emission, c(list(scaling = 1e10, LKL10 = LKL10), cc))
    expect_identical(new$wave, ref$wave)
    pos = ref$lum > 0
    expect_equal(new$lum[pos], ref$lum[pos], tolerance = 1e-12)
    # points outside every line window must stay exactly zero
    expect_true(all(new$lum[!pos] == 0))
  }
})

test_that('emissionLines range>5 keeps the documented 5-sigma truncation', {
  # .emissionLine truncates at its own default range=5 even when the grid was
  # built wider; the fast path must preserve that (changing it would silently
  # alter line fluxes for range>5 users).
  e = new.env()
  data('LKL10_NormAll', envir = e)
  wide = emissionLines(All_lum = 1e10, range = 7, LKL10 = e$LKL10_NormAll)
  narrow = emissionLines(All_lum = 1e10, range = 5, LKL10 = e$LKL10_NormAll)
  # same total line luminosity to integration precision on the shared support
  common = narrow$wave
  flux_wide = approx(wide$wave, wide$lum, xout = common, rule = 2)$y
  expect_equal(sum(flux_wide), sum(narrow$lum), tolerance = 1e-3)
})

test_that('speclib_sparse reproduces in-place sparsening exactly', {
  lib = .ps_speclib()
  for (sp in c(1, 2, 5, 10)) {
    sparse_lib = speclib_sparse(lib, sparse = sp)
    a = .ps_photom(speclib = sparse_lib, sparse = 1)
    b = .ps_photom(sparse = sp)
    expect_equal(unname(a), unname(b), tolerance = 1e-12)
    expect_identical(sparse_lib$Wave,
                     lib$Wave[seq(1, length(lib$Wave), by = sp)])
  }
  # ages / weights / Z grid are untouched
  sl = speclib_sparse(lib, sparse = 5)
  expect_identical(sl$Age, lib$Age)
  expect_identical(sl$AgeWeights, lib$AgeWeights)
  expect_identical(sl$Z, lib$Z)
  # the input library is not mutated
  expect_identical(dim(lib$Zspec[[1]]), c(221L, 1221L))
  expect_error(speclib_sparse(lib, sparse = 0), 'positive integer')
  expect_error(speclib_sparse(lib, sparse = 2.5), 'positive integer')
})

test_that('the full fitting-mode fast path reproduces the plain path', {
  # pre-sparsified library + sparse=1 + emission + cached bandpass, versus
  # the standard call. Photometry must agree to machine precision.
  args_fast = .ps_args(
    speclib = speclib_sparse(.ps_speclib(), sparse = 10),
    sparse = 1,
    emission = TRUE
  )
  args_slow = .ps_args(emission = TRUE)
  fast = do.call(ProSpectSED, args_fast)
  slow = do.call(ProSpectSED, args_slow)
  expect_equal(unname(fast$Photom), unname(slow$Photom), tolerance = 1e-12)

  # and again with a parameter change (exercises cache reuse across calls)
  args_fast$tau_birth = 2
  args_slow$tau_birth = 2
  fast2 = do.call(ProSpectSED, args_fast)
  slow2 = do.call(ProSpectSED, args_slow)
  expect_equal(unname(fast2$Photom), unname(slow2$Photom), tolerance = 1e-12)

  # a veldisp change moves the emission grid: cache must invalidate cleanly
  args_fast$veldisp = 200
  args_slow$veldisp = 200
  fast3 = do.call(ProSpectSED, args_fast)
  slow3 = do.call(ProSpectSED, args_slow)
  expect_equal(unname(fast3$Photom), unname(slow3$Photom), tolerance = 1e-12)
})