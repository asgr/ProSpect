\name{ProSpectSED}
\alias{ProSpectSED}
\alias{ProSpectSEDlike}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
Top Level ProSpect SED Functions
}
\description{
\code{ProSpectSED} computes a fully attenuated and re-emitted SED model incompassing star light (for a number of different star formation history models), dust and AGN. \code{ProSpectSEDlike} is an interface for computing likelihoods, and by extension is the workhorse code that allows model fitting using a number of techniques.
}
\usage{
ProSpectSED(SFH = SFHfunc, z = 0.1, tau_birth = 1, tau_screen = 0.3, tau_AGN = 1,
  pow_birth = -0.7, pow_screen = -0.7, pow_AGN = -0.7, alpha_SF_birth = 1,
  alpha_SF_screen = 3, alpha_SF_AGN = 0, AGNlum = 0, sparse = 5, speclib = NULL,
  Dale = NULL, AGN = NULL, filtout = NULL, filters = "all", Dale_M2L_func = NULL,
  returnall = TRUE, H0 = 67.8, OmegaM = 0.308, OmegaL = 1 - OmegaM,
  waveout = seq(2, 9.35, by = 0.01), ref, unimax = 1.38e+10, agemax = NULL,
  LumDist_Mpc = NULL, addradio_SF = FALSE, addradio_AGN = FALSE, Te_SF = 10000,
  ff_frac_SF = 0.1, ff_power_SF = -0.1, sy_power_SF = -0.8, Te_AGN = 10000,
  ff_frac_AGN = 0.1, ff_power_AGN = -0.1, sy_power_AGN = -0.8, jet_L14 = 0,
  jet_nu_p = 0, jet_alpha_thin = -0.77, jet_alpha_thick = 0.88, AGNct = 40, AGNrm = 60,
  AGNan = 30, AGNta = 1, AGNal = 4, AGNbe = -0.5, AGNp = 1, AGNq = 1, Eb = 0, L0 = 2175.8,
  LFWHM = 470, IGMabsorb = 0, Inoue14_LAFcoef = NULL, Inoue14_DLAcoef = NULL,
  AGN_screen_model = "viewing_angle", AGN_anav = NULL, ...)

ProSpectSEDlike(parm = c(8,9,10,10,0,-0.5,0.2), Data)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{SFH}{
Function; the star formation history to use. Must be one of \code{\link{SFHfunc}} of \code{\link{SFHburst}} (default).
}
  \item{z}{
Numeric scalar; cosmological redshift of the source. If the provided \option{z} = 0 then the returned fluxes will be absolute, i.e. absolute magnitudes if \option{outtype}='mag'. If \option{z} <= 0 then only luminosities are computed if \option{filtout}=NULL. If filters are provided via \option{filtout} then the \option{Photom} output returns Absolute AB magnitudes for convenience.
}
  \item{tau_birth}{
Numeric scalar; dust tau of birth clouds. Associated with sub 10 Myr star formation. See \code{\link{CF_birth}}.
}
  \item{tau_screen}{
Numeric scalar; dust tau of the dust screen. See \code{\link{CF_screen}}.
}
  \item{tau_AGN}{
Numeric scalar; dust tau of the AGN. See \code{\link{CF}}.
}
  \item{pow_birth}{
Numeric scalar; power to further raise the dust attenuation of birth clouds. See \code{\link{CF_birth}}.
}
  \item{pow_screen}{
Numeric scalar; power to further raise the dust attenuation of the dust screen. See \code{\link{CF_screen}}.
}
  \item{pow_AGN}{
Numeric scalar; power to further raise the dust attenuation of the AGN torus. See \code{\link{CF_screen}}.
}
  \item{alpha_SF_birth}{
Numeric scalar; alpha slope of the birth cloud dust. Lower values mean hotter dust. See \code{\link[ProSpectData:Dale]{Dale}}.
}
  \item{alpha_SF_screen}{
Numeric scalar; alpha slope of the screen dust. Lower values mean hotter dust. See \code{\link[ProSpectData:Dale]{Dale}}.
}
  \item{alpha_SF_AGN}{
Numeric scalar; alpha slope of the AGN torus dust. Lower values mean hotter dust. See \code{\link[ProSpectData:Dale]{Dale}}.
}
  \item{AGNlum}{
Numeric scalar; AGN bolometric luminosity in erg/s for both the Fritz and SKIRTOR.
}
  \item{sparse}{
Numeric scalar; amount of sparse sampling of the spectra to make. For fitting, \code{speclib_sparse(speclib, sparse=s)} can be pre-computed once and passed in via \option{speclib} with \option{sparse}=1 for identical output without the per-call sparsening cost (see \code{\link{speclib_sparse}}).
}
  \item{speclib}{
Object; optional. Pass in the spectral library directly. Must be one of \code{\link[ProSpectData:BC03lr]{BC03lr}}, \code{\link[ProSpectData:BC03hr]{BC03hr}}, \code{\link[ProSpectData:EMILES]{EMILES}} or \code{\link[ProSpectData:BPASS]{BPASS}}. Default of NULL will load the \code{\link[ProSpectData:BC03lr]{BC03lr}} library, but faster to pass it in if being used for e.g. fitting. Can also be a pre-sparsened library from \code{\link{speclib_sparse}} (use with \option{sparse}=1).
}
  \item{Dale}{
Object or scalar logical; optional. Pass in the Dale dust library \code{\link[ProSpectData:Dale_NormTot]{Dale_NormTot}} directly (otherwise will run, but not work correctly). Default of NULL will load the \code{\link[ProSpectData:Dale_NormTot]{Dale_NormTot}} library, but faster to pass it in if being used for e.g. fitting. If FALSE it will not re-emit the attenuated light in the MIR/FIR using Dale templates. This might be desired if the range of interest is purely the UV-NIR and you want faster generation/fitting (since the re-emitted dust will not be notable until at least the MIR).
}
  \item{AGN}{
Object; optional. Pass in the AGN template to use. Must be one of \code{\link{AGN_UnOb}}, \code{\link{AGN_UnOb_Sparse}}, \code{\link[ProSpectData:Fritz]{Fritz}}, or \code{\link[ProSpectData:SKIRTOR]{SKIRTOR}}. These objects have classes attached, when ensures the correct AGN code is executed (so users should not simply try to load their own specific AGN model).
}
  \item{AGN_screen_model}{
Character scalar; \code{"viewing_angle"} (default), \code{"angle_averaged"}, or \code{"None"}. Choice of AGN SED to calculate FIR emission due to UV attenuation by the ISM. The angle-averaged mode internally uses the matching \code{Fritz_anav} or \code{SKIRTOR_anav} template. \code{None} is equivalent to zero screen optical depth for the AGN only.
  }
  \item{AGN_anav}{
Object; optional. Pass in the angle-averaged AGN template to use when \option{AGN_screen_model} = \code{"angle_averaged"}. Must be one of \code{Fritz_anav} or \code{SKIRTOR_anav}. Providing this avoids reloading the averaged template from disk on each call.
}

  \item{filtout}{
Object; required. Pass in the photometric filters directly (either matrices of functions). If \code{filters} is a vector of filter names, this can be achieved efficiently with a command like: filtout=foreach(i = filters)\%do\%{getfilt(i)} or filtout=foreach(i = filters)\%do\%{approxfun(getfilt(i))}, where the latter will be faster (see \code{\link{getfilt}}).
}
  \item{filters}{
Character vector; names of filters to use. See \code{\link{filters}} for options. Default 'all' selects all filters, 'GAMA' returns just the classic GAMA survey filters. Can also be a list of matrices or functions to pass into \code{\link{bandpass}}. This creates increasingly faster code, but requires more user effort.
}
  \item{Dale_M2L_func}{
Function; if dust masses and luminosities are desired then the user should supply a function to convert \option{alpha_SF} to mass-to-light, e.g. \code{\link[ProSpectData:Dale_M2L_func]{Dale_M2L_func}}
}
  \item{returnall}{
Logical; if true then returns all the various sub SEDs. See Details. If FALSE then code just returns \option{photom_out} (photometry in Jansky).
}
  \item{H0}{
Numeric scalar; Hubble constant as defined at z=0 (default is H0=67.8 (km/s)/Mpc).
}
  \item{OmegaM}{
Numeric scalar; Omega Matter today (default is 0.308).
}
  \item{OmegaL}{
Numeric scalar; Omega Lambda today (default is for a flat Universe with OmegaL = 1 - OmegaM = 0.692).
}
  \item{waveout}{
Numeric vector; desired output log10 wavelength grid to use in Ang. Default covers typical range of galaxy SED data at a resolution good enough for broad band photometry. Spectroscopic work requires the resolution to be increase by a factor ~10. If \option{emission}=TRUE (to be passed down to \code{\link{SFHfunc}}) and \option{waveout} is missing (so not explicitly supplied by the user) then \option{waveout} is internally set to NULL, meaning the full available resolution is used to ensure a good reproduction of the emission features. This operation is generally desirable, since it would be a bad idea to produce emission features, but then sample the wavelength range too coarsely to see any!
}
  \item{ref}{
The name of a reference cosmology to use, one of 137 / 737 / Planck / Planck13 / Planck15 / Planck18 / WMAP / WMAP9 / WMAP7 / WMAP5 / WMAP3 / WMAP1 / Millennium / GiggleZ. Planck = Planck18 and WMAP = WMAP9. The usage is case insensitive, so wmap9 is an allowed input. This overrides any other settings for H0, OmegaM and OmegaL. If OmegaR is missing from the reference set then it is inherited from the function input (0 by default). See \code{\link[celestial:cosref]{cosref}} for details.
}
  \item{unimax}{
Numeric scalar; maximum allowed age of any stellar population relative to z=0 (i.e. today) in years. Any star formation that is older than this will be set to 0. Overridden by \option{agemax} if that is provided.
}
  \item{agemax}{
Numeric scalar; maximum allowed age of any stellar population relative to the redshift of the observed galaxy in years. Any star formation that is older than this will be set to 0. Overridden by \option{unimax} if provided. It is computational a bit faster to provide this since we do not need to compute a lookup time from the redshift.
}
  \item{LumDist_Mpc}{
Numeric scalar; Luminosity distance computed in units of cm. Default is NULL. The luminosity distance can be supplied for repeated computations when the redshift of the object is constant. This should be supplied using the "correct" cosmology (as near as possible), i.e. using H0 ~ 70 km/s/Mpc (not 100).
}
  \item{addradio_SF}{
Logical scalar; should free-free and synchrotron radio continuum linked to star-formation be computed and appended to the spectrum? If TRUE, emission range is controlled by \option{waveout}. Uses the \code{\link{radiocont}} function to compute and append the radio continuum (see there for details). Note that even with this set to FALSE (default) the output spectrum will still have the radio continuum computed for the \code{\link[ProSpectData:Dale]{Dale}} templates. The default arguments almost perfectly reproduce the  \code{\link[ProSpectData:Dale]{Dale}} results, so it is only necessary to set \option{addradio_SF} = TRUE if you want to change the \option{Te}, \option{ff_frac}, \option{ff_power} and \option{sy_power} parameters to non-default values.
}
  \item{Te_SF}{
Numeric scalar; effective HII nebular plasma temperature in Kelvin used in \code{\link{radiocont}}. Leave as the default (10,000 K), unless you know what you are doing.
}
  \item{ff_frac_SF}{
Numeric scalar; free-free HII nebular plasma thermal radio emission contribution fraction at 1.4 GHz used in \code{\link{radiocont}} (should be between 0.05 and 0.2 typically). By definition the fraction of radio synchrotron emission associated with star-formation at 1.4 GHz will be 1 - \option{ff_frac_SF}.
}
  \item{ff_power_SF}{
Numeric scalar; power-law slope of the free-free nebular plasma thermal radio emission associated with star-formation used in \code{\link{radiocont}}. Leave as the default (-0.1), unless you know what you are doing.
}
  \item{sy_power_SF}{
Numeric scalar; power-law slope of the synchrotron radio emission associated with star-formation used in \code{\link{radiocont}} (should be between -0.8 and -0.6 typically).
}
  \item{addradio_AGN}{
Logical; should separate free-free and synchrotron radio continuum associated with an AGN be added? Uses the \code{\link{radiocont}} function to compute and append the radio continuum (see there for details). If FALSE (default) then any radio continuum computed for the AGN component within \code{\link[ProSpectData:Dale]{Dale}} will be subtracted regardless of the value of \option{addradio_SF}.
}
  \item{Te_AGN}{
Numeric scalar; effective HII nebular plasma temperature in Kelvin used in \code{\link{radiocont}} for the AGN component. Leave as the default (10,000 K), unless you know what you are doing.
}
  \item{ff_frac_AGN}{
Numeric scalar; free-free HII nebular plasma thermal radio emission contribution fraction at 1.4 GHz used in \code{\link{radiocont}} for the AGN component (should be between 0.05 and 0.2 typically). By definition the radio synchrotron emission fraction of the AGN component at 1.4 GHz will be 1 - \option{ff_frac_AGN}.
}
  \item{ff_power_AGN}{
Numeric scalar; power-law slope of the free-free nebular plasma thermal radio emission associated with an AGN used in \code{\link{radiocont}}. Leave as the default (-0.1), unless you know what you are doing.
}
  \item{sy_power_AGN}{
Numeric scalar; power-law slope of the synchrotron radio emission associated with an AGN used in \code{\link{radiocont}} (should be between -0.8 and -0.6 typically).
}
  \item{jet_L14}{
Numeric scalar; extended jet (radio lobe) luminosity density at rest-frame 1.4 GHz in Lsun/Hz, passed to \code{\link{jetcont}}. This normalisation is free, i.e. NOT anchored to any FIR quantity, unlike the \code{radiocont} terms above: it represents radio excess from relic electrons ageing in the lobes, physically distinct from the FIR-locked core emission. The default 0 means no jet (strict no-op). Note 1 Lsun/Hz = 3.83e26 W/Hz, so typical radio AGN (L_1.4 ~ 1e21 to 1e25 W/Hz) have \option{jet_L14} ~ 3e-6 to 0.03. Can be fitted via \code{ProSpectSEDlike} (usually logged).
}
  \item{jet_nu_p}{
Numeric scalar; rest-frame jet turnover frequency in Hz, passed to \code{\link{jetcont}}. Below it the spectrum rises as \option{jet_alpha_thick} (self-absorbed), above it falls as \option{jet_alpha_thin}. The default 0 gives a pure power law. The turnover and thin slope encode the age of the relic electron population: older lobes have steeper slopes and lower turnovers. Can be fitted (usually logged).
}
  \item{jet_alpha_thin}{
Numeric scalar; optically thin jet spectral index passed to \code{\link{jetcont}}. Default -0.77 (Callingham et al 2017 median). Steeper values (down to ~ -1.2) indicate older, radiatively aged electron populations in the lobes.
}
  \item{jet_alpha_thick}{
Numeric scalar; self-absorbed jet spectral index passed to \code{\link{jetcont}}. Default 0.88 (Callingham et al 2017 median); homogeneous source theory gives 2.5. Only used when \option{jet_nu_p} > 0.
}
  \item{AGNct}{
Numeric scalar; opening angle of torus in degrees in the AGN Fritz/SKIRTOR models.
}
  \item{AGNrm}{
Numeric scalar; outer to inner torus radius ratio in the AGN Fritz/SKIRTOR models.
}
  \item{AGNan}{
Numeric scalar; angle of observation in degrees, where 0 is edge on with torus, and 90 is polar aligned in the AGN Fritz/SKIRTOR model.
}
  \item{AGNta}{
Numeric scalar; optical depth tau in the AGN Fritz/SKIRTOR model.
}
  \item{AGNal}{
Numeric scalar; gamma dust parameter in the AGN Fritz model.
}
  \item{AGNbe}{
Numeric scalar; Beta dust parameter in the AGN Fritz model.
}
  \item{AGNp}{
Numeric scalar; Index for the radial density gradient in the SKIRTOR AGN model.
  }
  \item{AGNq}{
Numeric scalar; Index for the angular density gradient in the SKIRTOR AGN model.
  }
  \item{parm}{
Numeric vector; arguments to be passed to \code{ProSpectSED}.
}
  \item{Data}{
Object; data object containing everything else needs. See Details.
}
  \item{Eb}{
Numeric scalar; Additional attenuation at the 2175.8 Ang dust bump. The default of 0 means this has no effect, MW is near 3.3, and typical galaxies are around \option{Eb}=1.
}
  \item{L0}{
Numeric scalar; location of the 2175.8 Ang dust bump in Angstroms (probably do not adjust this).
}
  \item{LFWHM}{
Numeric scalar; width of the 2175.8 Ang dust bump in Angstroms (probably do not adjust this).
}
  \item{IGMabsorb}{
Absorbing fraction for the intervening IGM. This should be thought of as absorption due to material between the galaxy of interest an the observer. This suppressing fraction is applied to wavelength in the Lyman regime (911.8 - 1215.7 Angstrom). Based on Songaila (2004) a resonable approximation for this is given by \option{IGMabsorb} = pnorm(z, mean=3.8, sd=1.2), meaning it is almost 0 (complete transmission) at low redshift and almost 1 (complete absorption) by redshift 8.
Alternatively, you can pass "Inoue14" and it will apply the wavelength dependent IGM absorption from Inoue (2014).
}
  \item{Inoue14_LAFcoef}{
Data frame with LAF coefficients needed for the Inoue (2014) IGM absorption model. If NULL, will read from relevant data file. Only necessary for IGMabsorb="Inoue14".
}
  \item{Inoue14_DLAcoef}{
Data frame with DLA coefficients needed for the Inoue (2014) IGM absorption model. If NULL, will read from relevant data file. Only necessary for IGMabsorb="Inoue14".
}
  \item{\dots}{
All further arguments are passed directly into \option{SFH}, so by this mechanism you can set function specific arguments that control the star formation history etc.
}
}
\details{
This function allows full modelling of quite sophisticated star formation histories, dust attenuation and re-emission, as well as correctly attenuated AGN. It is useful directly, but it is also the workhorse function for the \code{\link{ProSpectSEDlike}} function, that allows us to compute likelihoods against target data and fit models in a generic manner.

Some more info on the required \option{Data} list inputs:

\describe{
  \item{Data$flux}{
Data.frame, required; 3/4 columns: filter [band name; photom mode only], cenwave [central wavelength, Ang; photom mode only], wave [wavelength, Ang; spectral mode only], flux [Jy], fluxerr [Jy]. Note when using in photom mode you need to provide 4 columns, and in spectral mode you need to provide 3 columns, the flux and flux error columns are required for both photom and spectral mode.
}
  \item{Data$photom}{
Data.frame, required; 4 columns: filter [band name], cenwave [central wavelength, Ang], Ang; spectral mode only], flux [Jy], fluxerr [Jy]. This table should only be provided when \option{Data$mode} = 'both'.
}
  \item{Data$mode}{
Character scalar; the mode of operation. Options are 'photom' or NULL (where the \option{Data$flux} represents broad band photometry); 'spec' (where the \option{Data$flux} represents spectral data),  or 'both' (where the \option{Data$flux} represents spectral data, and \option{Data$photom} represents broad band photometry). Basically this should not be used (left as NULL) when using the most typical broadband photometry mode of fitting data. Setting to 'both' allows us to combine both broadband data with spectral data in a subregion. If using in this mode users need to be careful of the flux calibration in the overlap regime, i.e. if your spectrum covers the r-band and you also provide r-band photometry, is the spectrum when put through \code{\link{photom_flux}} consistent with this. You often see offsets due to aperture corrections, so basically a warning to MAKE SURE YOUR DATA IS INTERNALLY CONSISTENT FIRST.
}
  \item{Data$SFH}{
Function, required; the star formation history function to use. Must be one of \code{\link{SFHfunc}} or \code{\link{SFHburst}}.
}
  \item{Data$arglist}{
List, optional; named arguments and values that are passed directly into \code{ProSpectSED}. Arguments that are not matched in \code{ProSpectSED} are passed directly onto \option{SFH}, so by this mechanism you can set function specific arguments that control the star formation history, i.e. this allows you to set values to non default even when not fitting these parameters. You almost certainly want to at least specify Data$arglist$z (the object redshift) since this almost always differ from the fiducial default of \option{z}=0.1.
There are also additional arguments for redshift fitting mode: 'photoz', Boolean, fit for redshift or not; 'IGMfunc', a function that takes in z and returns IGM absorption between 0 and 1, can also be numeric/NULL/'Inoue14', if numeric this is the same as function(z)\{const\} where const is some constant IGM absorption value, if NULL no IGM absorption, if "Songaila04" use pnorm(z,3.2,1.8), if 'Inoue14' use IGM absorption from Inoue (2014); z_genSF, numeric scalar, redshift at which stars began forming, if NULL then stars start forming at the beginning of the Universe.
}
  \item{Data$speclib}{
List, optional but recommended; pass in the spectral library directly. Must be one of \code{\link[ProSpectData:BC03lr]{BC03lr}}, \code{\link[ProSpectData:BC03hr]{BC03hr}}, \code{\link[ProSpectData:EMILES]{EMILES}}.
}
  \item{Data$Dale}{
List, optional but recommended; pass in the Dale dust library directly (should be one of \option{Dale_NormTot}, \option{Dale_NormSFR} otherwise will run, but not work correctly). If set to FALSE then there will be no FIR re-emission.
}
  \item{Data$AGN}{
Object, optional; pass in the viewing-angle AGN template to use. Accepts the
same template classes as \option{AGN}, including Fritz and SKIRTOR.
}
  \item{Data$AGN_screen_model}{
Character scalar, optional; AGN emission mode passed to \code{ProSpectSED}.
It can also be supplied as \code{Data$arglist$AGN_screen_model}; a non-NULL
\code{Data$AGN_screen_model} takes precedence. Defaults to \code{"viewing_angle"}.
}
  \item{Data$AGN_anav}{
Object, optional; matching angle-averaged AGN library passed to
\code{ProSpectSED}. It can also be supplied as \code{Data$arglist$AGN_anav};
a non-NULL \code{Data$AGN_anav} takes precedence. See \option{AGN_anav}.
}
  \item{Data$filtout}{
List; required. Pass in the photometric filters directly. If \code{filters} is a vector of filter names, this can be achieved efficiently with a command like: filtout=foreach(i = filters)\%do\%{getfilt(i)} or filtout=foreach(i = filters)\%do\%{approxfun(getfilt(i))}, where the latter will be faster (see \code{\link{getfilt}}).
}
  \item{Data$fit}{
Character scalar, required; one of 'optim', 'LD' or 'check'. See Value for full information on what is output in each case. If missing it is set to 'optim'.
}
  \item{Data$like}{
Character scalar, required; specifies the type of likelihood. One of 'norm' (Normal), 'st' (Student-T) or 'chisq' (Chi-Square). If not one of these then all useful output is returned in a list. If missing it is set to 'st'.
}
  \item{Data$parm.names}{
Character vector, required; correctly named and position matched parameters for fitting. Must match length of \option{parm} in \code{ProSpectSEDlike}, and elements should correctly describe the respective values.
}
  \item{Data$logged}{
Logical vector, optional; match length of \option{parm} in \code{ProSpectSEDlike}, and elements should say which values should be raised to the power 10 when fitting. This is useful since scale parameters are better fit in log space, so Data$logged=TRUE for those elements. If missing assumes all parameters are to be fit in linear space.
}
  \item{Data$prior}{
Function, optional; a prior function that takes in the \option{parm} vector and returns a log-likelihood to be added to LL to form LP. If not provided then it is ignored internally. The user can expect the vector \option{parm} to have elements specified by \option{Data$parm.names} for ease.
}
  \item{Data$intervals}{
List, optional; has elements \option{lo} and \option{hi} which if provided must be the same length as \option{parm} in \code{ProSpectSEDlike}. These specify the lower and upper limits in the same linear/log space as \option{parm}, i.e. set \option{lo} to -1 if you do not want to logged unit to go below 0.1.
}
  \item{Data$constraints}{
Function, optional; a constraints function that takes in the\option{parm} vector and modifies it as required, updating with the new \option{parm} which is passed out. Using this you can control physical relationships between certain parameters if required. \option{Data$intervals} is passed after this, and always over-ride the constraints if there is a conflict. The user can expect the vector \option{parm} to have elements specified by \option{Data$parm.names} for ease.
}
  \item{Data$mon.names}{
Character vector, optional; can contain "dustmass.birth", "dustmass.screen", "dustmass.AGN", "dustmass.total" (dust masses in birth cloud, screen, AGN and total), "dustlum.birth", "dustlum.screen", "dustlum.AGN", "dustlum.total" (dust luminosities in birth cloud, screen, AGN and total), "LP" (log posterior), "masstot" (total mass formed) and "SFRburst" (stars formed in the most recent 10^8 years). You can also monitor fluxes via "flux.XXX", where XXX specifies the name of the band as given in Data$flux$filter. Only named monitored variables are returned, in the order specified.
}
  \item{Data$logbin}{
Logical, optional; should the automatic wavelength grid be evenly log spaced? If TRUE it will be evenly log spaced, if FALSE it will be evenly linearly spaced. Passed into \code{\link{specReBin}}. Say you have a wavelength 10 and 20, a linear bin would be at 15 and a log bin would be at 14.1.
}
  \item{Data$rough}{
Logical, otional; should rough interpolation be used to rebin the spectrum (default is TRUE) or should full be pixel integration be done (FALSE). Passed into \code{\link{specReBin}}.
}
  \item{Data$verbose}{
Logical, optional; should verbose messages be shown. If missing it is set to TRUE.
}
}
}
\value{
For \code{ProSpectSED}: \cr

If \option{returnall}=FALSE then we get a vector containing the \option{Photom} output, which is usually the photometry in Jansky (special case when \option{z} <= 0, where this is instead the Absolute AB magnitudes for convenience).

If \option{returnall}=TRUE, then we get a list containing:

\item{Photom}{Vector; photometry in Jansky. If \option{z} <= 0 and filters are provided via \option{filtout} then the \option{Photom} output returns Absolute AB magnitudes for convenience (i.e. source is placed at a distance of 10 pc).}
\item{FinalFlux}{Two column data.frame; Wavelength in Ang (wave), Flux density in Jansky (flux)}
\item{FinalLum}{Two column data.frame; Wavelength in Ang (wave), Total SED luminosity in Lsol / Ang (lum)}
\item{StarsAtten}{Two column data.frame; Wavelength in Ang (wave), Attenuated stellar SED luminosity in Lsol / Ang (lum)}
\item{StarsUnAtten}{Two column data.frame; Wavelength in Ang (wave), Unattenuated stellar SED luminosity in Lsol / Ang (lum)}
\item{DustEmit}{Two column data.frame; Wavelength in Ang (wave), Re-emitted stellar dust SED luminosity in Lsol / Ang (lum)}
\item{AGN}{Two column data.frame; Wavelength in Ang (wave), Attenuated and re-emitted AGN SED luminosity in Lsol / Ang (lum)}
\item{Jet}{Two column data.frame; Wavelength in Ang (wave), Extended jet radio luminosity in Lsol / Ang (lum). NULL when \option{jet_L14} = 0 (default).}
\item{Stars}{List; the full output of the relevant SFH function used. See \code{\link{SFHfunc}}}
\item{dustmass}{Numeric vector; contains dust mass for the birth cloud, screen, AGN and total in Msol (requires \option{Dale_M2L_func})}
\item{dustlum}{Numeric vector; contains dust luminosities for the birth cloud, screen, AGN and total in Lsol (requires \option{Dale_M2L_func})}
\item{call}{The original function call.}
\item{z}{Numeric scalar; the input redshift.}
\item{filtout}{List; the \option{filtout} list used.}
\item{filters}{List; the \option{filters} list used.}
\item{cosmo}{List; the input 'H0', 'OmegaM' and 'OmegaL'.}

For \code{ProSpectSEDlike}: \cr

Output depends on the flag for \option{Data$fit}, where it can be one of 'optim' (or 'CMA'), 'LD' (or 'LA'), or 'check'. \cr

The 'optim' output returns just the log-posterior value (LP). \cr

The 'LD' output returns the full structure required for \code{LaplacesDemon} and \code{LaplaceApproximation} and should be set as such when using those optimisers. \cr

The 'check' output return all the outputs for \code{LaplacesDemon} and \code{LaplaceApproximation} but additionally the full output of \code{ProSpectSED} with \option{returnall}=TRUE set as list item 'SEDout', and the input \option{Data} object as list item 'Data'. In the last case of \option{Data$fit}='check' it will be returned with class 'ProSpectSEDlike', which allows you to create a quick diagnostic plot via the \code{plot} method.
}

\references{
Robotham et al, 2020, MNRAS, 495, 905 \cr
Songaila, 2004, AJ, 127, 2598
}

\author{
Aaron Robotham
}

\seealso{
\code{\link{SFH}}, \code{\link{magABcalc}}, \code{\link{dustmass}}, \code{\link{optim}}, \code{\link{Inoue14_IGM}}
}

\examples{
data('BC03lr')
data('Dale_NormTot')
data('AGN_UnOb_Sparse')
data('Dale_M2L_func')
filters=c('FUV_GALEX', 'NUV_GALEX', 'u_SDSS', 'g_SDSS', 'r_SDSS', 'i_SDSS', 'Z_VISTA',
'Y_VISTA', 'J_VISTA', 'H_VISTA', 'K_VISTA', 'W1_WISE' , 'W2_WISE', 'W3_WISE', 'W4_WISE',
'P100_Herschel', 'P160_Herschel', 'S250_Herschel' , 'S350_Herschel', 'S500_Herschel')
filtout={}
for(i in filters){filtout=c(filtout,list(approxfun(getfilt(i))))}
#for(i in filters){filtout=c(filtout,list(getfilt(i)))} #This works too, but slower!

#Try playing around with the below to see what impact different AGN, dust etc have:

testSED=ProSpectSED(AGNlum=1e43, tau_birth=1, tau_screen=0.3, tau_AGN=2,
alpha_SF_birth=1, alpha_SF_screen=3, alpha_SF_AGN=0, speclib=BC03lr, Dale=Dale_NormTot,
AGN=AGN_UnOb_Sparse, filtout=filtout, Dale_M2L_func=Dale_M2L_func, returnall=TRUE)

plot(testSED$FinalLum, log='xy', xlim=c(1e2,1e7), ylim=c(1e2,1e7),
  xlab='Wavelength (Ang)', ylab='Lum (Lsol/Ang)', type='l', lwd=5)
lines(testSED$StarsUnAtten, col='blue', lty=2)
lines(testSED$StarsAtten, col='green')
lines(testSED$DustEmit, col='brown')
lines(testSED$AGN, col='purple')
legend('topright',
legend=c('Total Lum', 'Star Un-Atten', 'Stars Atten', 'Dust Emit', 'AGN'),
  col=c('black', 'blue', 'darkgreen', 'brown', 'purple'),
  lty=c(1,2,1,1,1),
  lwd=c(5,1,1,1,1)
)

# or easier:

plot(testSED)

#An example of a more physical SFH and ZH:

testSED2 = ProSpectSED(massfunc = massfunc_snorm, Z=Zfunc_massmap_box)
plot(testSED2)

## Example photoz with IGM absorption

testSED3 = ProSpectSED(z = 9, IGMabsorb = 1.0, ref = "Planck18", Dale = FALSE)
filtout = lapply(testSED3$filters, getfilt)
wavelength = sapply(filtout, cenwavefunc)
flux_data = data.frame(
  "cenwave" = wavelength,
  "flux" = testSED3$Photom,
  "fluxerr" = (0.05 * testSED3$Photom) + 1e-9,
  "filters" = testSED3$filters
)
Data=list(
  flux=flux_data,
  arglist=list(photoz = TRUE, ref = "Planck18", IGMfunc = "Songaila04", z_genSF = 30),
  filtout=filtout,
  speclib=BC03lr,
  SFH=SFHfunc,
  Dale = FALSE,
  Dale_M2L_func = NULL,
  AGN = NULL,
  parm.names=c('z'),
  mon.names=c("LP"),
  logged=c(FALSE),
  intervals=list(lo = c(0.0001),hi = c(25)),
  fit = 'optim',
  N=dim(flux_data)[1],
  verbose=FALSE
)
Data$flux$cenwave = flux_data$cenwave
startpoint = (Data$intervals$lo+Data$intervals$hi)/2
names(startpoint) = Data$parm.names

\dontrun{
optout = optim(par=startpoint, fn=ProSpectSEDlike, Data=Data,
method = 'L-BFGS-B', lower = Data$intervals$lo, upper = Data$intervals$hi)
Data$fit = 'check'
sedout = ProSpectSEDlike(parm=optout$par, Data=Data)
plot(testSED3)
plot(sedout)
}
}
% Add one or more standard keywords, see file 'KEYWORDS' in the
% R documentation directory.
\keyword{ SED }% use one of  RShowDoc("KEYWORDS")
