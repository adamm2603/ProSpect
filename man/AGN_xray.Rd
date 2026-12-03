\name{AGN_xray}
\alias{AGN_xray}
\title{AGN X-ray Continuum}
\description{
Generate a rest-frame AGN X-ray power law normalised at 2 keV, with no
explicit viewing-angle dependence or attenuation.
}
\usage{
AGN_xray(AGN_SED = NULL, alpha_ox = NULL, L2keV = NULL, gamma = 1.8,
  energy_range = c(0.1, 30), n = 1000)
}
\arguments{
  \item{AGN_SED}{AGN spectrum with columns \code{wave} (Angstrom) and
  \code{lum} (erg/s/Angstrom). It must cover 2500 Angstrom if \code{L2keV}
  is not supplied, and is otherwise ignored.}
  \item{alpha_ox}{UV-to-X-ray spectral index between 2500 Angstrom and
  2 keV. Defaults to -1.8 if neither normalisation is supplied.}
  \item{L2keV}{Rest-frame monochromatic luminosity density per Hz at
  2 keV (erg/s/Hz). Supply at most one of \code{alpha_ox} and \code{L2keV}.}
  \item{gamma}{Photon index of the X-ray power law.}
  \item{energy_range}{Lower and upper energies of the output grid, in keV.}
  \item{n}{Number of logarithmically spaced energy samples. A point at
  exactly 2 keV is added if it is within the range and not already sampled.}
}
\details{
For an \code{alpha_ox} normalisation, the input luminosity density is
linearly interpolated at 2500 Angstrom and converted to luminosity density
per Hz. The 2 keV luminosity density is
\eqn{L_{\nu,2500} 10^{\alpha_{ox}/0.3838}}.

Luminosity density per unit energy is proportional to
\eqn{E^{1-\gamma}} and is returned per unit wavelength. The function
returns only the X-ray continuum on the requested energy grid; it does
not extend it outside that range or add it to the input spectrum.
}
\value{
A data frame with \code{wave} (rest-frame wavelength in Angstrom) and
\code{lum} (luminosity density in erg/s/Angstrom), in ascending wavelength order.
}
\examples{
AGN_xray(L2keV = 1e26, n = 10)
}
\author{
Adam Marshall
}
