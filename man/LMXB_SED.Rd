\name{LMXB_SED}
\alias{LMXB_SED}
\title{Low-mass X-ray binary spectrum}
\description{Calculate an intrinsic LMXB X-ray spectrum and its 2--10 keV luminosity.}
\usage{
LMXB_SED(age, SMstar, gamma_LMXB = 1.56, weights = NULL, wave = NULL)
}
\arguments{
\item{age}{Non-negative stellar age in years, either a scalar or a vector with matching formed-mass weights. The mean age must be positive when \code{SMstar} is positive.}
\item{SMstar}{Stellar mass in solar masses.}
\item{gamma_LMXB}{Photon index of the cutoff power law; default 1.56.}
\item{weights}{Formed-mass weights for an age vector; required when \code{age} has more than one value.}
\item{wave}{Optional rest-frame wavelength grid in Angstrom. If NULL, uses the same 0.1--30 keV grid as \code{AGN_xray}.}
}
\details{
The Yang et al. (2022) age-dependent relation is evaluated at the mean stellar
age. For an age vector, the formed-mass-weighted mean approximates the
mass-weighted age in the underlying calibration. The coefficients are as
printed by Yang et al., but luminosity is normalized per \eqn{10^{10}} solar
masses, as in Fragos et al. (2013), rather than per solar mass. This corrects
an apparent inconsistency in the units printed by Yang et al. The underlying
calibration covers ages greater than zero and up to 13.7 Gyr; outside that
range the relation is extrapolated. Stellar mass definitions and IMF choices
may differ between the stellar library and the calibration.

The energy spectrum is a power law with an exponential cutoff at 100 keV,
normalized so its rest-frame 2--10 keV integral equals the predicted
luminosity. The default grid is truncated at 30 keV, not at the cutoff energy.
No X-ray absorption is included.
}
\value{A list containing \code{SED}, a data frame of rest-frame wavelength
\code{wave} in Angstrom and luminosity density \code{lum} in erg/s/Angstrom;
\code{LLMXB}, the rest-frame 2--10 keV luminosity in erg/s; and
\code{age_Gyr}, the mean stellar age used in Gyr. When \code{SMstar} is zero,
the luminosity and spectrum are zero and \code{age_Gyr} is \code{NA}.}
\references{Yang et al., 2020, arXiv:2001.08263; Yang et al., 2022,
arXiv:2201.03718; Fragos et al., 2013, arXiv:1306.1405.}
