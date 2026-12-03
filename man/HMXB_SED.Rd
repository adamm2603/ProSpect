\name{HMXB_SED}
\alias{HMXB_SED}
\title{High-mass X-ray binary spectrum}
\description{Calculate an intrinsic HMXB X-ray spectrum and its 2--10 keV luminosity.}
\usage{
HMXB_SED(Z, SFR, gamma_HMXB = 2, weights = NULL, wave = NULL)
}
\arguments{
\item{Z}{Metallicity mass fraction, either a scalar or a vector with matching formed-mass weights.}
\item{SFR}{Mean star formation rate over 100 Myr in Msol/yr.}
\item{gamma_HMXB}{Photon index of the cutoff power law; default 2.}
\item{weights}{Formed-mass weights for a metallicity vector; required when \code{Z} has more than one value.}
\item{wave}{Optional rest-frame wavelength grid in Angstrom. If NULL, uses the same 0.1--30 keV grid as \code{AGN_xray}.}
}
\details{
The Yang et al. (2022) metallicity-dependent relation gives the intrinsic
2--10 keV luminosity. For a metallicity vector, the relation is evaluated at
the formed-mass-weighted mean metallicity, an approximation for an evolving
history. The energy spectrum is a power law with an exponential cutoff at
100 keV, normalized so its rest-frame 2--10 keV integral equals the predicted
luminosity. The default grid is truncated at 30 keV, not at the cutoff energy.
No X-ray absorption is included.
}
\value{A list containing \code{SED}, a data frame of rest-frame wavelength
\code{wave} in Angstrom and luminosity density \code{lum} in erg/s/Angstrom;
\code{LHMXB}, the rest-frame 2--10 keV luminosity in erg/s; and
\code{Zrecent}, the metallicity used. When \code{SFR} is zero, the luminosity
and spectrum are zero and \code{Zrecent} is \code{NA}.}
\references{Yang et al., 2020, arXiv:2001.08263; Yang et al., 2022, arXiv:2201.03718.}
