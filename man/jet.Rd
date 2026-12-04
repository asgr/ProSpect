\name{jetcont}
\alias{jetcont}
\title{
AGN Jet Radio Continuum with Free Normalisation
}
\description{
Adds an empirical AGN jet radio continuum to an existing spectrum, with a normalisation that is \emph{free} rather than anchored to the far-infrared. This is the radio-excess component that \code{\link{radiocont}} cannot provide: both the star-forming and AGN Marvil terms there are FIR-locked, so a jet-like radio excess has no degree of freedom to occupy. The spectral shape is the generic curved model of Callingham et al (2017), spanning pure power laws, flat cores and peaked (self-absorbed) spectra.
}
\usage{
jetcont(wave, flux, z = 0, L14 = 0, nu_p = 0, alpha_thin = -0.77,
    alpha_thick = 0.88, wavesamp = seq(8, 10.4, by = 0.02),
    flux_in = "freq", flux_out = flux_in, H0 = 67.8, OmegaM = 0.308,
    OmegaL = 1 - OmegaM, ref, LumDist_Mpc = NULL)
}
\arguments{
  \item{wave}{
Numeric vector; wavelength in Angstroms (observed frame if \option{z} > 0). For convenience, if a two column matrix or data frame is supplied then the first column is taken to be wave and the second to be \option{flux}.
}
  \item{flux}{
Numeric vector; flux spectral density in Jy (per Hz) or per Ang units (see \option{flux_in} and \option{flux_out}). At \option{z} = 0 this is instead a luminosity density (see Details).
}
  \item{z}{
Numeric scalar; redshift of the input spectrum. At \option{z} = 0 the function works in luminosity space (see Details).
}
  \item{L14}{
Numeric scalar; the jet luminosity density at rest-frame 1.4 GHz in Lsol/Hz. This is the free normalisation, independent of any FIR quantity. Must be finite and non-negative; the default 0 means no jet, and returns the input spectrum bitwise unchanged (a strict no-op). Note 1 Lsol/Hz = 3.83e26 W/Hz, so observed radio AGN spanning L_1.4 ~ 1e21 to 1e25 W/Hz correspond to L14 ~ 3e-6 to 0.03; the Sabater et al (2019) demographic threshold of 1e21 W/Hz is L14 ~ 2.6e-6.
}
  \item{nu_p}{
Numeric scalar; rest-frame turnover frequency in Hz. Below \option{nu_p} the spectrum rises as \option{alpha_thick}, above it falls as \option{alpha_thin}. The default 0 gives a pure power law with no turnover. Must be finite and non-negative.
}
  \item{alpha_thin}{
Numeric scalar; optically thin (high-frequency) spectral index, \eqn{F_\nu \propto \nu^{\alpha_{thin}}}{F_nu proportional to nu^alpha_thin}. Default -0.77 is the Callingham et al (2017) fitted median; typical range -1.2 to -0.3.
}
  \item{alpha_thick}{
Numeric scalar; self-absorbed (low-frequency) spectral index. Default 0.88 is the Callingham et al (2017) fitted median; the textbook homogeneous-source value is 2.5. Must exceed \option{alpha_thin}. Only used when \option{nu_p} > 0.
}
  \item{wavesamp}{
Numeric vector; log10 wavelength (Ang) sampling grid for the jet component. The default spans 1 micron to 2.5 m (120 MHz), covering LOFAR to mm. Automatically extended at its native spacing to \code{max(wave)} so no discontinuity is left at the grid end, and clipped below 1e6 Ang: the jet is radio-only and never touches the dust far-infrared that anchors \code{\link{radiocont}}.
}
  \item{flux_in}{
Character scalar; input flux type, 'freq' (default, per Hz) or 'wave' (per Ang).
}
  \item{flux_out}{
Character scalar; output flux type, 'freq' (default) or 'wave'.
}
  \item{H0}{
Numeric scalar; Hubble constant in km/s/Mpc, used only when \option{z} > 0. Matches \code{\link{Lum2Flux}}.
}
  \item{OmegaM}{
Numeric scalar; matter density parameter, used only when \option{z} > 0.
}
  \item{OmegaL}{
Numeric scalar; dark energy density parameter, used only when \option{z} > 0.
}
  \item{ref}{
Character scalar; optional reference cosmology passed to \code{\link[celestial]{cosdistLumDist}}, as in \code{\link{Lum2Flux}}.
}
  \item{LumDist_Mpc}{
Numeric scalar; optional pre-computed luminosity distance in Mpc, bypassing the cosmology call (useful inside likelihood loops).
}
}
\details{
The shape is the generic curved model of Callingham et al (2017),

\deqn{
S_\nu \propto \left(\frac{\nu}{\nu_p}\right)^{\alpha_{thin}} \left[1 - \exp\left(-\left(\frac{\nu}{\nu_p}\right)^{\alpha_{thick} - \alpha_{thin}}\right)\right]
}{
S_nu proportional to (nu/nu_p)^alpha_thin * [1 - exp(-(nu/nu_p)^(alpha_thick - alpha_thin))]
}

normalised so the luminosity density at rest-frame 1.4 GHz is exactly \option{L14}. It reduces to homogeneous self-absorbed synchrotron when \option{alpha_thick} = 2.5, to a flat core when \option{alpha_thin} = 0 with the turnover below the band, and to a single power law when \option{nu_p} = 0.

Unlike \code{\link{radiocont}}, nothing here is calibrated against the FIR: \option{L14} is an independent parameter, which is precisely what makes radio excess (a jet) identifiable against the FIR-anchored star-forming radio. The natural fitting parameterisation is log10(\option{L14}), or the offset of \option{L14} relative to the SF radio prediction, i.e. a q_IR excess.

Unit conventions follow the rest of the package. At \option{z} > 0 the input and output are observed-frame flux densities (Jy for 'freq'), with \eqn{F_\nu = L_\nu(\mathrm{rest}) (1+z) / (4 \pi D_L^2)}{F_nu = L_nu(rest) * (1+z) / (4 pi D_L^2)}. At \option{z} = 0 the function works in luminosity space: input and output are luminosity densities in Lsol/Hz (the per-Hz analogue of the Lsol/Ang luminosity spectra \code{\link{ProSpectSED}} emits), suitable for adding to a rest-frame luminosity spectrum before photometry.

The jet is added over wavelengths beyond 1e6 Ang only, using \code{\link{addspec}} with zero extrapolation, so the optical and dust far-infrared are untouched and the FIR anchor used by \code{\link{radiocont}} is unaffected. Order of operations matters when combining the two: run \code{radiocont} first (it must see the un-jetted spectrum to estimate the FIR), then \code{jetcont}.

The output grid is the union of the input grid and \option{wavesamp}. Beyond \code{max(wave)} the input spectrum is zero-extrapolated (the \code{\link{addspec}} convention), so the output there contains the jet alone: pass an input spectrum whose grid already spans the desired output range if a continuous baseline is wanted.

With \option{L14} = 0 the input is returned bitwise unchanged on its own grid, without unioning \option{wavesamp} or any frame/unit conversion, so the default is a strict no-op for existing workflows.
}
\value{
Data frame; first column \code{wave} (Angstroms, observed frame if \option{z} > 0), second column \code{flux} in the units of \option{flux_out} (or luminosity density at \option{z} = 0).
}
\references{
Callingham et al, 2017, ApJ, 836, 174 (arXiv:1612.05795). The generic curved model and the default slope medians. \cr
Martinez-Ramirez et al, 2024, A&A (arXiv:2405.12111). AGNfitter-rx, the closest published precedent for a jet term inside a galaxy SED fitter.
}
\author{
Aaron Robotham
}
\seealso{
\code{\link{radiocont}}, \code{\link{addspec}}, \code{\link{ProSpectSED}}
}
\examples{
# A pure power-law jet at z = 0.1 on top of a flat 0.1 mJy baseline.
# L14 = 1e-4 Lsol/Hz ~ 4e22 W/Hz, a moderate radio AGN. The baseline spans
# the full jet sampling range so the sum is continuous:
wave = 10^seq(8, 10.5, by = 0.05)
flux = rep(1e-4, length(wave)) #Jy
out = jetcont(wave, flux, z = 0.1, L14 = 1e-4)
plot(out, log = 'xy', type = 'l', xlab = 'Wave / Ang', ylab = 'Flux / Jy',
  ylim = c(1e-5, 1e-2))

# A peaked-spectrum jet (turnover at rest-frame 440 MHz):
out2 = jetcont(wave, flux, z = 0.1, L14 = 1e-4, nu_p = 440e6)
lines(out2, col = 'red')

# Default is a strict no-op:
identical(jetcont(wave, flux, z = 0.1)$flux, flux)
}
\concept{ radio }
