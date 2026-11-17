# jetcont: free-normalisation AGN jet radio continuum (R/jet.R).
# Assertions are exact invariants (normalisation, linearity, no-op identity,
# frame round trips) plus direction checks on the curved-model slopes.

.jet_w14 = log10(ProSpect:::.c_to_mps / 1.4e9 * 1e10)

test_that('L14 = 0 is a strict no-op', {
  w = 10^seq(8, 10.4, by = 0.05)
  f = rep(1e-4, length(w))
  out = jetcont(w, f, z = 0.1)
  expect_identical(out$flux, f)
  expect_identical(out$wave, w)
})

test_that('L14 normalisation is exact at rest-frame 1.4 GHz (z = 0)', {
  w = 10^(.jet_w14 + seq(-0.5, 0.5, by = 0.01))
  out = jetcont(w, rep(0, length(w)), z = 0, L14 = 1e15)
  i = which.min(abs(log10(out$wave) - .jet_w14))
  expect_equal(out$flux[i] / 1e15, 1, tolerance = 1e-12)
})

test_that('jet luminosity is linear in L14', {
  w = 10^seq(9, 10.4, by = 0.01)
  a = jetcont(w, rep(0, length(w)), L14 = 1e15)$flux
  b = jetcont(w, rep(0, length(w)), L14 = 3e15)$flux
  expect_equal(b / a, rep(3, length(a)), tolerance = 1e-12)
})

test_that('observed-frame flux conversion is exact at z > 0', {
  z = 0.1
  DL = celestial::cosdistLumDist(z = z, H0 = 67.8, OmegaM = 0.308, OmegaL = 0.692)
  pred = 1e15 * ProSpect:::.lsol_to_erg * (1 + z) /
    (4 * pi * (DL * ProSpect:::.mpc_to_cm)^2) * ProSpect:::.cgs_to_jansky
  lo = .jet_w14 + log10(1 + z)
  w = sort(unique(10^c(lo + seq(-0.5, 0.5, by = 0.01), lo)))
  out = jetcont(w, rep(0, length(w)), z = z, L14 = 1e15)
  i = which.min(abs(log10(out$wave) - lo))
  expect_equal(out$flux[i] / pred, 1, tolerance = 1e-10)
})

test_that('curved model has the right asymptotic slopes and a turnover', {
  w = 10^seq(8, 11.5, by = 0.01)
  out = jetcont(w, rep(0, length(w)), L14 = 1e15, nu_p = 440e6)
  nu = ProSpect:::.c_to_mps / (out$wave / 1e10)
  lo = nu < 44e6
  hi = nu > 4.4e9
  s_lo = coef(lm(log10(out$flux[lo]) ~ log10(nu[lo])))[2]
  s_hi = coef(lm(log10(out$flux[hi]) ~ log10(nu[hi])))[2]
  expect_equal(unname(s_hi), -0.77, tolerance = 1e-6)
  expect_gt(s_lo, 0.8)   # approaching alpha_thick = 0.88 from below
  expect_lt(s_lo, 0.88)
  # peak sits above nu_p for the generic curved model
  expect_gt(nu[which.max(out$flux)], 440e6)
})

test_that('nu_p = 0 is a pure power law', {
  w = 10^seq(9, 10.4, by = 0.01)
  out = jetcont(w, rep(0, length(w)), L14 = 1e15, nu_p = 0, alpha_thin = -0.5)
  nu = ProSpect:::.c_to_mps / (out$wave / 1e10)
  s = coef(lm(log10(out$flux) ~ log10(nu)))[2]
  expect_equal(unname(s), -0.5, tolerance = 1e-10)
})

test_that('jet never touches wavelengths below 1e6 Ang', {
  w = 10^seq(3, 10.4, by = 0.1)
  f = rep(1, length(w))
  out = jetcont(w, f, L14 = 1e15, nu_p = 440e6)
  sel = out$wave <= 1e6
  expect_equal(out$flux[sel], f[sel], tolerance = 1e-12)
})

test_that('wave/freq input-output round trips are consistent', {
  w = 10^seq(8, 10.4, by = 0.05)
  f = rep(1e-4, length(w))
  fw = convert_freq2wave(f, w)
  r1 = jetcont(w, fw, z = 0.1, L14 = 1e15, flux_in = 'wave', flux_out = 'wave')
  r2 = jetcont(w, f, z = 0.1, L14 = 1e15)
  # grids differ (addspec unions wavesamp), so compare on the common input nodes
  v1 = approx(r1$wave, convert_wave2freq(r1$flux, r1$wave), xout = r2$wave)$y
  expect_equal(v1 / r2$flux, rep(1, nrow(r2)), tolerance = 1e-10)
})

test_that('invalid parameters are rejected', {
  w = 10^seq(9, 10, by = 0.1)
  f = rep(0, length(w))
  expect_error(jetcont(w, f, L14 = -1))
  expect_error(jetcont(w, f, L14 = NaN))
  expect_error(jetcont(w, f, L14 = c(1, 2)))
  expect_error(jetcont(w, f, L14 = 1, nu_p = -1))
  expect_error(jetcont(w, f, L14 = 1, alpha_thick = -1))
})

test_that('composition with radiocont leaves the sub-micron spectrum intact', {
  w = 10^seq(6, 10.3, by = 0.05)
  # flat baseline in per-Ang units, generous radio tail
  f = rep(1e-10, length(w))
  rc = radiocont(w, f, flux_in = 'wave', flux_out = 'wave')
  jt = jetcont(rc$wave, rc$flux, z = 0, L14 = 1e15, nu_p = 440e6,
               flux_in = 'wave', flux_out = 'wave')
  sel = rc$wave <= 1e6
  expect_equal(approx(jt$wave, jt$flux, xout = rc$wave[sel])$y / rc$flux[sel],
               rep(1, sum(sel)), tolerance = 1e-10)
})