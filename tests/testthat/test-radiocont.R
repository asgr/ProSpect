# radiocont derives the whole radio SED from the input spectrum's own flux at the
# 1.4 GHz pivot, via a log-log approxfun. Zero flux anywhere near that pivot used
# to make log10(flux) = -Inf, and interpolating between two -Inf nodes yields NaN
# (-Inf + (Inf - Inf)*t), which propagated into FIR and every radio term.
#
# AGN-only spectra are the case that exposed it: the Fritz/SKIRTOR templates stop
# at 1e7 Ang, addspec(extrap=0) zero-fills beyond, and the pivot at 2.14e9 Ang is
# then bracketed by zeros. Stars normally mask this by filling the far-IR grid.

# Minimal reproducer: nonzero only below 1e7 Ang (where the AGN templates stop),
# exactly zero beyond, so the 1.4 GHz pivot at 2.14e9 Ang is bracketed by zeros.
.ps_zero_tail = function() {
  wave = 10^seq(6, 9.4, by = 0.05)
  flux = ifelse(wave <= 1e7, 1, 0)
  list(wave = wave, flux = flux)
}

test_that('radiocont stays finite when the 1.4 GHz pivot is bracketed by zeros', {
  z = .ps_zero_tail()

  # subtractonly is the branch that exposes the NaN directly. With addradio the
  # subsequent addspec() rebuild happens to mask it, so assert on both.
  sub = radiocont(z$wave, z$flux, flux_in = 'freq', subtractonly = TRUE)
  add = radiocont(z$wave, z$flux, flux_in = 'freq', subtractonly = FALSE)

  expect_true(all(is.finite(sub$flux)))
  expect_true(all(is.finite(add$flux)))
  expect_true(all(is.finite(sub$wave)))
  expect_true(all(is.finite(add$wave)))

  # Same again in per-Angstrom units, which is how ProSpectSED calls it.
  sub_w = radiocont(z$wave, z$flux, flux_in = 'wave', flux_out = 'wave',
                    subtractonly = TRUE)
  expect_true(all(is.finite(sub_w$flux)))
})

test_that('a zero-radio input generates no radio rather than NaN', {
  z = .ps_zero_tail()
  add = radiocont(z$wave, z$flux, flux_in = 'freq', subtractonly = FALSE)

  # FIR is anchored on a zero pivot flux, so the regenerated radio must be
  # numerically zero, not merely finite. This is the physical answer: an input
  # with no radio has no FIR proxy, hence no radio to subtract or add. What is
  # left is the 1e-200 floor radiocont applies to non-positive flux.
  dead = add$wave > 1e7
  expect_true(all(add$flux[dead] < 1e-100))

  sub = radiocont(z$wave, z$flux, flux_in = 'freq', subtractonly = TRUE)
  expect_true(all(sub$flux[sub$wave > 1e7] < 1e-100))

  # The nonzero part of the spectrum is passed through untouched.
  keep = add$wave <= 1e7
  expect_equal(add$flux[keep], z$flux[z$wave <= 1e7], tolerance = 1e-12)
})

test_that('AGN-only SEDs are finite over the default and radio-extended grids', {
  skip_if_not_installed('ProSpectData')

  e = new.env()
  data('SKIRTOR', package = 'ProSpectData', envir = e)

  agn_only = function(...) {
    args = list(
      SFH = NULL, speclib = NULL, Dale = .ps_dale(), AGN = e$SKIRTOR,
      AGNlum = 1e44, tau_screen = 0, z = 0, filters = NULL, filtout = NULL
    )
    user = list(...)
    for (name in names(user)) args[[name]] = user[[name]]
    do.call(ProSpectSED, args)
  }

  # Default waveout ends at 9.35, well past the 1e7 Ang template edge.
  sed = agn_only()
  expect_true(all(is.finite(sed$FinalLum$lum)))

  # Extending into the radio is the regime a jet model would need.
  wide = agn_only(waveout = seq(2, 10.5, by = 0.05))
  expect_true(all(is.finite(wide$FinalLum$lum)))

  # Both radio branches, since they share the pivot interpolation.
  for (addradio in c(FALSE, TRUE)) {
    sed = agn_only(addradio_AGN = addradio, waveout = seq(2, 10.5, by = 0.05))
    expect_true(all(is.finite(sed$FinalLum$lum)))
  }
})

test_that('the zero-flux floor does not change well-behaved spectra', {
  # The floor is set at the -200 sentinel already used for yleft/yright, so any
  # spectrum whose flux stays above 1e-200 must be unaffected. Guard against a
  # future change that floors at a level bright enough to bite real data.
  sed = .ps_sed(z = 0.05)
  wave = sed$FinalFlux$wave
  flux = sed$FinalFlux$flux

  expect_true(all(log10(flux[flux > 0]) > -200))

  # Defaults regenerate the Dale template radio, so the round trip is close to
  # an identity over the radio range.
  out = radiocont(wave, flux, z = 0.05)
  i = match(wave, out$wave)
  sel = wave > 1e6
  expect_equal(out$flux[i][sel], flux[sel], tolerance = 0.05)
})
