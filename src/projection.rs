//! This module deals with parsing the projection specific keywords
//!
//! Zenithal, pseudo-cylindrical, cylindrical and conic projections
//! are supported. Bonne, Polyconic and cubic projections are not

use std::f64::consts::PI;

use mapproj::{
    conic::{cod::Cod, coe::Coe, coo::Coo, cop::Cop},
    cylindrical::{car::Car, cea::Cea, cyp::Cyp, mer::Mer},
    hybrid::hpx::Hpx,
    math::HALF_PI,
    pseudocyl::{ait::Ait, mol::Mol, par::Par, sfl::Sfl},
    zenithal::{
        air::Air,
        arc::Arc,
        azp::Azp,
        sin::{Sin, SinSlant},
        stg::Stg,
        szp::Szp,
        tan::Tan,
        zea::Zea,
        zpn::Zpn,
    },
    CanonicalProjection, CenteredProjection, LonLat,
};

use crate::params::WCSParams;

use super::Error;

#[derive(PartialEq, Debug)]
pub enum FiducialPoint {
    /// Fiducial point is the north pole (0, 90deg). This is the default for zenital projections
    NorthPole,
    /// Fiducial point is (0, 0). This is the default for cyl and pseudocyl projections
    Origin,
    UserSpeficied {
        /// Native Longitude of the fiducial point
        phi_0: f64,
        /// Native Latitude of the fiducial point
        theta_0: f64,
    },
}

impl FiducialPoint {
    /// Native latitude of the fiducial point
    fn theta_0(&self) -> f64 {
        match self {
            Self::NorthPole => 90.0,
            Self::Origin => 0.0,
            Self::UserSpeficied { theta_0, .. } => *theta_0,
        }
    }
}

/// Compute the celestial coordinates of the native pole, (alpha_p, delta_p)
///
/// Follows Calabretta & Greisen (2002), eqs. (8) to (10), with the
/// conventions of Sect. 2.4: of two valid solutions for delta_p, the one
/// closest to LATPOLE is chosen.
///
/// # Arguments
///
/// * `phi_p` - native longitude of the celestial pole (LONPOLE), in radians
/// * `theta_p` - LATPOLE, in radians
/// * `alpha_0` - celestial longitude of the fiducial point (CRVAL1), in radians
/// * `delta_0` - celestial latitude of the fiducial point (CRVAL2), in radians
/// * `fiducial_point` - the fiducial point position in the native system
///   (a user specified point is given in degrees, as in PV1_1 and PV1_2)
fn celestial_pole(
    phi_p: f64,
    theta_p: f64,
    alpha_0: f64,
    delta_0: f64,
    fiducial_point: &FiducialPoint,
) -> Result<LonLat, Error> {
    let (phi_0, theta_0) = match fiducial_point {
        FiducialPoint::NorthPole => {
            return Ok(LonLat::new(alpha_0, delta_0));
        }
        FiducialPoint::Origin => (0.0, 0.0),
        FiducialPoint::UserSpeficied { phi_0, theta_0 } => {
            (phi_0.to_radians(), theta_0.to_radians())
        }
    };
    if theta_0 == HALF_PI {
        return Ok(LonLat::new(alpha_0, delta_0));
    }

    let (s_t0, c_t0) = theta_0.sin_cos();
    let (s_phi, c_phi) = (phi_p - phi_0).sin_cos();
    let (s_d0, c_d0) = delta_0.sin_cos();

    // eq. (8)
    let x = c_t0 * c_phi;
    let y = s_t0;
    let z = x.hypot(y);
    let delta_p = if z == 0.0 {
        if delta_0 == 0.0 {
            // Any delta_p is valid, use LATPOLE
            Ok(theta_p)
        } else {
            Err(Error::CelestialPoleInvalid)
        }
    } else {
        let r = s_d0 / z;
        let r = if r.abs() > 1.0 && r.abs() < 1.0 + 1e-12 {
            r.signum()
        } else {
            r
        };
        if r.abs() > 1.0 {
            return Err(Error::CelestialPoleInvalid);
        }
        let u = y.atan2(x);
        let v = r.acos();
        let wrap = |d: f64| {
            if d > PI {
                d - 2.0 * PI
            } else if d < -PI {
                d + 2.0 * PI
            } else {
                d
            }
        };
        let (d1, d2) = (wrap(u + v), wrap(u - v));
        let tol = 1e-12;
        let ok1 = d1.abs() <= HALF_PI + tol;
        let ok2 = d2.abs() <= HALF_PI + tol;
        match (ok1, ok2) {
            (false, false) => Err(Error::CelestialPoleInvalid),
            (true, false) => Ok(d1),
            (false, true) => Ok(d2),
            // Two valid solutions: take the one closest to LATPOLE, and on a
            // tie `u - v`, as WCSLIB's `celset` does (it takes `u + v` only if
            // strictly closer). A tie is exact in theory when LATPOLE is the
            // midpoint, e.g. LATPOLE = 0 with theta_0 = 0 gives +-|delta_p|;
            // the radian arithmetic above can break it by a few ulp, so
            // differences below 1e-12 rad (2e-7 arcsec) count as a tie.
            (true, true) => Ok(if (theta_p - d1).abs() < (theta_p - d2).abs() - 1e-12 {
                d1
            } else {
                d2
            }),
        }
        .map(|d: f64| d.clamp(-HALF_PI, HALF_PI))
    }?;

    let alpha_p = if delta_0.abs() == HALF_PI {
        // Paper convention 1
        alpha_0
    } else if delta_p == HALF_PI {
        // Paper convention 2
        alpha_0 + phi_p - phi_0 - PI
    } else if delta_p == -HALF_PI {
        // Paper convention 2
        alpha_0 - phi_p + phi_0
    } else {
        // eq. (10)
        let (s_dp, c_dp) = delta_p.sin_cos();
        let a = s_phi * c_t0 / c_d0;
        let b = (s_t0 - s_dp * s_d0) / (c_dp * c_d0);
        alpha_0 - a.atan2(b)
    };

    Ok(LonLat::new(alpha_p, delta_p))
}

/// Celestial coordinates of the native origin (phi, theta) = (0, 0), from
/// eq. (2) of Calabretta & Greisen (2002)
fn native_origin(pole: &LonLat, phi_p: f64) -> LonLat {
    let (s_dp, c_dp) = pole.lat().sin_cos();
    let (s_pp, c_pp) = phi_p.sin_cos();
    let lon = pole.lon() + s_pp.atan2(-s_dp * c_pp);
    let lat = (c_dp * c_pp).clamp(-1.0, 1.0).asin();
    LonLat::new(lon, lat)
}

/// Position angle, east of north, of `to` seen from `from` (radians).
fn position_angle(from: &LonLat, to: &LonLat) -> f64 {
    let d_lon = to.lon() - from.lon();
    let (s_dl, c_dl) = d_lon.sin_cos();
    let (s_f, c_f) = from.lat().sin_cos();
    let (s_t, c_t) = to.lat().sin_cos();
    (c_t * s_dl).atan2(c_f * s_t - s_f * c_t * c_dl)
}

pub trait WCSCanonicalProjection: CanonicalProjection {
    fn parse_proj(params: &WCSParams) -> Result<(f64, CenteredProjection<Self>), Error>
    where
        Self: Sized,
    {
        // Parse the celestial longitude of the fiducial point
        let crval1 = params.crval1.unwrap_or(0.0);
        // Parse the celestial latitude of the fiducial point
        let crval2 = params.crval2.unwrap_or(0.0);
        let crval = LonLat::new(crval1.to_radians(), crval2.to_radians());

        // Parse the native longitude of the fiducial point. Zenithal projections
        // always take the zenithal path: PV1_1/PV1_2 (a fiducial point other than
        // the native pole needs the (x0, y0) offset of Paper II, Sect. 2.5, which is
        // not implemented) are ignored there, as are leftover TPV coefficients.
        let default_fiducial_point = Self::default_native_fiducial_point(params)?;
        let native_fiducial_point = match (params.pv1_1, params.pv1_2) {
            _ if default_fiducial_point == FiducialPoint::NorthPole => FiducialPoint::NorthPole,
            (Some(phi_0), Some(theta_0)) => FiducialPoint::UserSpeficied { phi_0, theta_0 },
            _ => default_fiducial_point,
        };

        let lonpole = params.lonpole.unwrap_or_else(|| {
            if crval2 >= native_fiducial_point.theta_0() {
                0.0
            } else {
                180.0
            }
        });
        let latpole = params.latpole.unwrap_or(90.0);

        let proj = Self::parse_internal_proj_params(params)?;
        let mut rotated_proj = CenteredProjection::new(proj);

        let positional_angle = if native_fiducial_point == FiducialPoint::NorthPole {
            let positional_angle = PI - lonpole.to_radians();
            rotated_proj
                .set_proj_center_from_lonlat_and_positional_angle(&crval, -positional_angle);
            positional_angle
        } else {
            let phi_p = lonpole.to_radians();
            let pole = celestial_pole(
                phi_p,
                latpole.to_radians(),
                crval1.to_radians(),
                crval2.to_radians(),
                &native_fiducial_point,
            )?;
            // The projection is centred on the native origin (phi, theta) = (0, 0),
            // which is the fiducial point (CRVAL) unless theta_0 != 0 (conics)
            let origin = if native_fiducial_point == FiducialPoint::Origin {
                crval.clone()
            } else {
                native_origin(&pole, phi_p)
            };
            // Native north at the origin points to the native pole
            let positional_angle = position_angle(&origin, &pole);
            rotated_proj
                .set_proj_center_from_lonlat_and_positional_angle(&origin, positional_angle);
            positional_angle
        };

        Ok((positional_angle, rotated_proj))
    }

    fn default_native_fiducial_point(params: &WCSParams) -> Result<FiducialPoint, Error>;

    fn parse_internal_proj_params(params: &WCSParams) -> Result<Self, Error>
    where
        Self: Sized;
}

// Zenithal projections
impl WCSCanonicalProjection for Azp {
    fn parse_internal_proj_params(params: &WCSParams) -> Result<Self, Error> {
        // mu given in spherical radii, default value: 0.0
        let mu = params.pv2_1.unwrap_or(0.0);
        // gamma given in deg, default value: 0.0
        let gamma = params.pv2_2.unwrap_or(0.0);

        let azp = Azp::from_params(mu, gamma.to_radians());

        Ok(azp)
    }

    fn default_native_fiducial_point(_: &WCSParams) -> Result<FiducialPoint, Error> {
        Ok(FiducialPoint::NorthPole)
    }
}

impl WCSCanonicalProjection for Szp {
    fn parse_internal_proj_params(params: &WCSParams) -> Result<Self, Error> {
        // mu given in spherical radii, default value: 0.0
        let mu = params.pv2_1.unwrap_or(0.0);
        // phi_c given in deg, default value: 0.0
        let phi_c = params.pv2_2.unwrap_or(0.0);
        // theta_c given in deg, default value: 90.0
        let theta_c = params.pv2_3.unwrap_or(90.0);

        let szp = Szp::from_params(mu, phi_c.to_radians(), theta_c.to_radians());

        Ok(szp)
    }

    fn default_native_fiducial_point(_: &WCSParams) -> Result<FiducialPoint, Error> {
        Ok(FiducialPoint::NorthPole)
    }
}

impl WCSCanonicalProjection for Tan {
    fn parse_internal_proj_params(_: &WCSParams) -> Result<Self, Error> {
        Ok(Tan::new())
    }

    fn default_native_fiducial_point(_: &WCSParams) -> Result<FiducialPoint, Error> {
        Ok(FiducialPoint::NorthPole)
    }
}

impl WCSCanonicalProjection for Stg {
    fn parse_internal_proj_params(_: &WCSParams) -> Result<Self, Error> {
        Ok(Stg::new())
    }

    fn default_native_fiducial_point(_: &WCSParams) -> Result<FiducialPoint, Error> {
        Ok(FiducialPoint::NorthPole)
    }
}

impl WCSCanonicalProjection for Sin {
    fn parse_internal_proj_params(_: &WCSParams) -> Result<Self, Error> {
        Ok(Sin::new())
    }

    fn default_native_fiducial_point(_: &WCSParams) -> Result<FiducialPoint, Error> {
        Ok(FiducialPoint::NorthPole)
    }
}

impl WCSCanonicalProjection for SinSlant {
    fn parse_internal_proj_params(params: &WCSParams) -> Result<Self, Error> {
        // xi dimensionless, default value: 0.0
        let xi = params.pv2_1.unwrap_or(0.0);
        // eta dimensionless, default value: 0.0
        let eta = params.pv2_2.unwrap_or(0.0);

        // mapproj's (xi, eta) are (PV2_1, PV2_2), as checked against WCSLIB
        let sin_slant = SinSlant::new(xi, eta);
        Ok(sin_slant)
    }

    fn default_native_fiducial_point(_: &WCSParams) -> Result<FiducialPoint, Error> {
        Ok(FiducialPoint::NorthPole)
    }
}

impl WCSCanonicalProjection for Arc {
    fn parse_internal_proj_params(_: &WCSParams) -> Result<Self, Error> {
        Ok(Arc::new())
    }

    fn default_native_fiducial_point(_: &WCSParams) -> Result<FiducialPoint, Error> {
        Ok(FiducialPoint::NorthPole)
    }
}

impl WCSCanonicalProjection for Zpn {
    fn parse_internal_proj_params(params: &WCSParams) -> Result<Self, Error> {
        let mut coeffs = [
            params.pv2_0,
            params.pv2_1,
            params.pv2_2,
            params.pv2_3,
            params.pv2_4,
            params.pv2_5,
            params.pv2_6,
            params.pv2_7,
            params.pv2_8,
            params.pv2_9,
            params.pv2_10,
            params.pv2_11,
            params.pv2_12,
            params.pv2_13,
            params.pv2_14,
            params.pv2_15,
            params.pv2_16,
            params.pv2_17,
            params.pv2_18,
            params.pv2_19,
            params.pv2_20,
        ]
        .into_iter()
        .rev()
        .skip_while(|p| p.is_none())
        .map(|p| p.unwrap_or(0.0))
        .collect::<Vec<_>>();

        coeffs.reverse();

        Zpn::from_params(coeffs).ok_or(Error::InitProjection(
            Zpn::NAME,
            "negative polynomial in [0, pi]",
        ))
    }

    fn default_native_fiducial_point(_: &WCSParams) -> Result<FiducialPoint, Error> {
        Ok(FiducialPoint::NorthPole)
    }
}

impl WCSCanonicalProjection for Zea {
    fn parse_internal_proj_params(_: &WCSParams) -> Result<Self, Error> {
        Ok(Zea::new())
    }

    fn default_native_fiducial_point(_: &WCSParams) -> Result<FiducialPoint, Error> {
        Ok(FiducialPoint::NorthPole)
    }
}

impl WCSCanonicalProjection for Air {
    fn parse_internal_proj_params(params: &WCSParams) -> Result<Self, Error> {
        // theta_b in deg, default value: 90.0
        let theta_b = params.pv2_1.unwrap_or(90.0);
        if theta_b <= -90.0 {
            return Err(Error::InitProjection(
                "AIR",
                "PV2_1 (theta_b) must be greater than -90 deg",
            ));
        }

        // mapproj takes rho_b = 90 deg - theta_b, the angular distance from the projection center
        let airy = Air::from_param((90.0 - theta_b).to_radians());
        Ok(airy)
    }

    fn default_native_fiducial_point(_: &WCSParams) -> Result<FiducialPoint, Error> {
        Ok(FiducialPoint::NorthPole)
    }
}

// Cylindrical projections
impl WCSCanonicalProjection for Cyp {
    fn parse_internal_proj_params(params: &WCSParams) -> Result<Self, Error> {
        // mu given in spherical radii, default value: 1.0
        let mu = params.pv2_1.unwrap_or(1.0);
        // lambda given in spherical radii, default value: 1.0
        let lambda = params.pv2_2.unwrap_or(1.0);

        let cyp = Cyp::from_params(mu, lambda);
        Ok(cyp)
    }

    fn default_native_fiducial_point(_: &WCSParams) -> Result<FiducialPoint, Error> {
        Ok(FiducialPoint::Origin)
    }
}

impl WCSCanonicalProjection for Cea {
    fn parse_internal_proj_params(params: &WCSParams) -> Result<Self, Error> {
        // lambda given in spherical radii, default value: 1.0
        let lambda = params.pv2_1.unwrap_or(1.0);

        let cea = Cea::from_param(lambda);
        Ok(cea)
    }

    fn default_native_fiducial_point(_: &WCSParams) -> Result<FiducialPoint, Error> {
        Ok(FiducialPoint::Origin)
    }
}

impl WCSCanonicalProjection for Car {
    fn parse_internal_proj_params(_: &WCSParams) -> Result<Self, Error> {
        Ok(Car::default())
    }

    fn default_native_fiducial_point(_: &WCSParams) -> Result<FiducialPoint, Error> {
        Ok(FiducialPoint::Origin)
    }
}

impl WCSCanonicalProjection for Mer {
    fn parse_internal_proj_params(_: &WCSParams) -> Result<Self, Error> {
        Ok(Mer::default())
    }

    fn default_native_fiducial_point(_: &WCSParams) -> Result<FiducialPoint, Error> {
        Ok(FiducialPoint::Origin)
    }
}

// Pseudo-cylindrical projections
impl WCSCanonicalProjection for Sfl {
    fn parse_internal_proj_params(_: &WCSParams) -> Result<Self, Error> {
        Ok(Sfl::default())
    }

    fn default_native_fiducial_point(_: &WCSParams) -> Result<FiducialPoint, Error> {
        Ok(FiducialPoint::Origin)
    }
}

impl WCSCanonicalProjection for Par {
    fn parse_internal_proj_params(_: &WCSParams) -> Result<Self, Error> {
        Ok(Par::default())
    }

    fn default_native_fiducial_point(_: &WCSParams) -> Result<FiducialPoint, Error> {
        Ok(FiducialPoint::Origin)
    }
}

impl WCSCanonicalProjection for Mol {
    fn parse_internal_proj_params(_: &WCSParams) -> Result<Self, Error> {
        Ok(Mol::default())
    }

    fn default_native_fiducial_point(_: &WCSParams) -> Result<FiducialPoint, Error> {
        Ok(FiducialPoint::Origin)
    }
}

impl WCSCanonicalProjection for Ait {
    fn parse_internal_proj_params(_: &WCSParams) -> Result<Self, Error> {
        Ok(Ait::default())
    }

    fn default_native_fiducial_point(_: &WCSParams) -> Result<FiducialPoint, Error> {
        Ok(FiducialPoint::Origin)
    }
}

// Conic projections
impl WCSCanonicalProjection for Cop {
    fn parse_internal_proj_params(params: &WCSParams) -> Result<Self, Error> {
        // theta_a given in deg, has no default value
        if let Some(theta_a) = params.pv2_1 {
            // eta given in deg, default value: 0
            let eta = params.pv2_2.unwrap_or(0.0);

            let cop = Cop::from_params(theta_a.to_radians(), eta.to_radians());
            Ok(cop)
        } else {
            Err(Error::InitProjection(
                Cop::NAME,
                "PV2_1 = theta_a must be defined as it has no default value",
            ))
        }
    }

    fn default_native_fiducial_point(params: &WCSParams) -> Result<FiducialPoint, Error> {
        if let Some(theta_a) = params.pv2_1 {
            Ok(FiducialPoint::UserSpeficied {
                phi_0: 0.0,
                theta_0: theta_a,
            })
        } else {
            Err(Error::InitProjection(
                Cop::NAME,
                "PV2_1 = theta_a must be defined as it has no default value",
            ))
        }
    }
}

impl WCSCanonicalProjection for Coe {
    fn parse_internal_proj_params(params: &WCSParams) -> Result<Self, Error> {
        // theta_a given in deg, has no default value
        if let Some(theta_a) = params.pv2_1 {
            // eta given in deg, default value: 0
            let eta = params.pv2_2.unwrap_or(0.0);

            let cop = Coe::from_params(theta_a.to_radians(), eta.to_radians());
            Ok(cop)
        } else {
            Err(Error::InitProjection(
                Coe::NAME,
                "PV_1 = theta_a must be defined as it has no default value",
            ))
        }
    }

    fn default_native_fiducial_point(params: &WCSParams) -> Result<FiducialPoint, Error> {
        if let Some(theta_a) = params.pv2_1 {
            Ok(FiducialPoint::UserSpeficied {
                phi_0: 0.0,
                theta_0: theta_a,
            })
        } else {
            Err(Error::InitProjection(
                Coe::NAME,
                "PV2_1 = theta_a must be defined as it has no default value",
            ))
        }
    }
}

impl WCSCanonicalProjection for Cod {
    fn parse_internal_proj_params(params: &WCSParams) -> Result<Self, Error> {
        // theta_a given in deg, has no default value
        if let Some(theta_a) = params.pv2_1 {
            // eta given in deg, default value: 0
            let eta = params.pv2_2.unwrap_or(0.0);

            let cod = Cod::from_params(theta_a.to_radians(), eta.to_radians());
            Ok(cod)
        } else {
            Err(Error::InitProjection(
                Cod::NAME,
                "PV_1 = theta_a must be defined as it has no default value",
            ))
        }
    }

    fn default_native_fiducial_point(params: &WCSParams) -> Result<FiducialPoint, Error> {
        if let Some(theta_a) = params.pv2_1 {
            Ok(FiducialPoint::UserSpeficied {
                phi_0: 0.0,
                theta_0: theta_a,
            })
        } else {
            Err(Error::InitProjection(
                Cod::NAME,
                "PV2_1 = theta_a must be defined as it has no default value",
            ))
        }
    }
}

impl WCSCanonicalProjection for Coo {
    fn parse_internal_proj_params(params: &WCSParams) -> Result<Self, Error> {
        // theta_a given in deg, has no default value
        if let Some(theta_a) = params.pv2_1 {
            // eta given in deg, default value: 0
            let eta = params.pv2_2.unwrap_or(0.0);

            let coo = Coo::from_params(theta_a.to_radians(), eta.to_radians());
            Ok(coo)
        } else {
            Err(Error::InitProjection(
                Coo::NAME,
                "PV_1 = theta_a must be defined as it has no default value",
            ))
        }
    }

    fn default_native_fiducial_point(params: &WCSParams) -> Result<FiducialPoint, Error> {
        if let Some(theta_a) = params.pv2_1 {
            Ok(FiducialPoint::UserSpeficied {
                phi_0: 0.0,
                theta_0: theta_a,
            })
        } else {
            Err(Error::InitProjection(
                Coo::NAME,
                "PV2_1 = theta_a must be defined as it has no default value",
            ))
        }
    }
}

impl WCSCanonicalProjection for Hpx {
    fn parse_internal_proj_params(_: &WCSParams) -> Result<Self, Error> {
        Ok(Hpx {})
    }

    fn default_native_fiducial_point(_: &WCSParams) -> Result<FiducialPoint, Error> {
        Ok(FiducialPoint::Origin)
    }
}
