# ProSpectSED jet wiring: opt-in jet_L14/jet_nu_p arguments and likelihood support.
# The jet must be additive (optical/FIR untouched), exactly normalised, and
# identifiable in the likelihood when radio bands are present.

.ps_jet_args = function(...) {
  .ps_args(
    filtout = NULL,
    waveout = seq(2, 10.3, by = 0.02),
    ...
  )
}

test_that('jet default off is a no-op and Jet output is NULL', {
  off = do.call(ProSpectSED, .ps_jet_args())
  expect_null(off$Jet)
  on = do.call(ProSpectSED, .ps_jet_args(jet_L14 = 0.01))
  off2 = do.call(ProSpectSED, .ps_jet_args(jet_L14 = 0))
  expect_equal(off$FinalLum$lum, off2$FinalLum$lum, tolerance = 1e-12)
  expect_false(is.null(on$Jet))
})

test_that('the jet leaves the optical and dust FIR untouched', {
  off = do.call(ProSpectSED, .ps_jet_args())
  on = do.call(ProSpectSED, .ps_jet_args(jet_L14 = 0.01, jet_nu_p = 440e6))
  sel = off$FinalLum$wave <= 1e6
  ratio = approx(on$FinalLum$wave, on$FinalLum$lum,
                 xout = off$FinalLum$wave[sel])$y / off$FinalLum$lum[sel]
  expect_equal(ratio, rep(1, sum(sel)), tolerance = 1e-10)
})

test_that('the jet adds radio excess monotonically in jet_L14', {
  w14 = ProSpect:::.c_to_mps / 1.4e9 * 1e10
  get14 = function(L14) {
    s = do.call(ProSpectSED, .ps_jet_args(z = 0, jet_L14 = L14))
    approx(s$FinalLum$wave, s$FinalLum$lum, xout = w14)$y
  }
  base = get14(0)
  faint = get14(0.003)
  bright = get14(0.03)
  expect_gt(faint, base)
  expect_gt(bright, faint)
  # excess scales linearly with L14 (the SF part is constant); tolerance covers
  # the log-grid interpolation of the merged spectrum at the 1.4 GHz probe
  expect_equal((bright - base) / (faint - base), 10, tolerance = 1e-4)
})

test_that('the Jet component luminosity matches .jet_spec', {
  s = do.call(ProSpectSED, .ps_jet_args(z = 0, jet_L14 = 0.01, jet_nu_p = 440e6))
  nu = ProSpect:::.c_to_mps / (s$Jet$wave / 1e10)
  pred = ProSpect:::.jet_spec(nu, L14 = 0.01, nu_p = 440e6) *
    (ProSpect:::.c_to_mps * 1e10) / s$Jet$wave^2
  expect_equal(s$Jet$lum / pred, rep(1, nrow(s$Jet)), tolerance = 1e-10)
})

# A top-hat radio "filter" for likelihood tests: the filtout contract is just an
# approxfun over the response curve.
.ps_radio_filt = function(nu_hz, frac = 0.05) {
  w = ProSpect:::.c_to_mps / nu_hz * 1e10
  approxfun(x = w * c(1 - frac, 1 + frac), y = c(1, 1), rule = 1)
}

.ps_jet_mock = function() {
  bands = c('g_SDSS', 'r_SDSS', 'K_VISTA', 'W3_WISE',
            'LOFAR150', 'VLA1400', 'VLA3000')
  filtout = c(.ps_filtout(bands[1:4]),
              list(LOFAR150 = .ps_radio_filt(150e6),
                   VLA1400 = .ps_radio_filt(1.4e9),
                   VLA3000 = .ps_radio_filt(3e9)))
  LumDist_Mpc = celestial::cosdistLumDist(z = 0.1, H0 = 67.8, OmegaM = 0.308)
  flux = do.call(ProSpectSED, .ps_args(
    filtout = filtout, sparse = 5, LumDist_Mpc = LumDist_Mpc,
    waveout = seq(2, 10.4, by = 0.02),
    jet_L14 = 0.01, jet_nu_p = 440e6
  ))$Photom
  truth = c(tau_birth = 1, jet_L14 = -2) # jet_L14 fitted in log space
  list(
    truth = truth,
    Data = list(
      flux = data.frame(filter = bands, pivwave = 1, flux = flux,
                        fluxerr = flux * 0.05),
      filtout = filtout,
      parm.names = names(truth),
      logged = 'jet_L14',
      speclib = .ps_speclib(),
      Dale = .ps_dale(),
      SFH = SFHfunc,
      arglist = list(z = 0.1, massfunc = massfunc_b5, LumDist_Mpc = LumDist_Mpc,
                     jet_nu_p = 440e6, waveout = seq(2, 10.4, by = 0.02))
    )
  )
}

test_that('the likelihood reproduces a jetted SED exactly at the truth', {
  mock = .ps_jet_mock()
  checked = ProSpectSEDlike(mock$truth, c(mock$Data, list(fit = 'check')))
  expect_equal(unname(checked$SEDout$Photom), mock$Data$flux$flux,
               tolerance = 1e-12)
  expect_false(is.null(checked$SEDout$Jet))
})

test_that('jet_L14 is identifiable in the likelihood with radio bands', {
  mock = .ps_jet_mock()
  at = ProSpectSEDlike(mock$truth, c(mock$Data, list(fit = 'optim')))
  fainter = ProSpectSEDlike(c(tau_birth = 1, jet_L14 = -3),
                            c(mock$Data, list(fit = 'optim')))
  brighter = ProSpectSEDlike(c(tau_birth = 1, jet_L14 = -1),
                             c(mock$Data, list(fit = 'optim')))
  expect_gt(fainter, at)
  expect_gt(brighter, at)
})