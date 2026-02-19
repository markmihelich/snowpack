/*
 *  SNOWPACK stand-alone
 *
 *  Copyright WSL Institute for Snow and Avalanche Research SLF, DAVOS, SWITZERLAND
*/
/*  This file is part of Snowpack.
    Snowpack is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    Snowpack is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with Snowpack.  If not, see <http://www.gnu.org/licenses/>.
*/
/**
 * @file Meteo.cc
 * @author Michael Lehning and others
 * @brief Computes missing meteorological information such as friction velocity and roughness length
 * - 29.10.2002: Michael Lehning implements Micromet()
 * - 15.03.2005: Andy and Michi implement stability correction for turbulent fluxes in the hope
 *               that this will also improve the little bit too strong melting of the version 8.1
 */
#include <meteoio/MeteoIO.h>
using namespace mio;

#include <snowpack/Meteo.h>
#include <snowpack/Constants.h>
#include <snowpack/Laws_sn.h>
#include <snowpack/Utils.h>

/************************************************************
* non-static section                                       *
************************************************************/

Meteo::Meteo(const SnowpackConfig& cfg)
       : canopy(cfg),
         roughness_length(cfg.get("ROUGHNESS_LENGTH", "Snowpack")),
         height_of_wind_value(cfg.get("HEIGHT_OF_WIND_VALUE", "Snowpack")),
         stability(MO_HOLTSLAG),
         research_mode(cfg.get("RESEARCH", "SnowpackAdvanced")),
         useCanopyModel(cfg.get("CANOPY", "Snowpack")),
         adjust_height_of_wind_value(cfg.get("ADJUST_HEIGHT_OF_WIND_VALUE", "SnowpackAdvanced"))
{
	const std::string stability_model = cfg.get("ATMOSPHERIC_STABILITY", "Snowpack");
	stability = getStability(stability_model);
}

// Meteo::Meteo(const Meteo& mt)
//        : canopy(mt.canopy),
//        roughness_length(mt.roughness_length),
//        height_of_wind_value(mt.height_of_wind_value),
//        stability(mt.stability),
//        research_mode(mt.research_mode),
//        useCanopyModel(mt.useCanopyModel),
//        adjust_height_of_wind_value(mt.adjust_height_of_wind_value)
// {}
//
// Meteo& Meteo::operator=(const Meteo& mt)
// {
// 	if (this != &mt) {
// 		canopy = mt.canopy;
// 		roughness_length = mt.roughness_length;
// 		height_of_wind_value = mt.height_of_wind_value;
// 		stability = mt.stability;
// 		research_mode = mt.research_mode;
// 		useCanopyModel = mt.useCanopyModel;
// 		adjust_height_of_wind_value = mt.adjust_height_of_wind_value;
// 	}
//
// 	return *this;
// }

/**
 * @brief Parse the given string an return the matching atmospheric stability algorithm
 * @param[in] stability_model Atmospheric stability model specification
 * @return Stability model
 */
Meteo::ATM_STABILITY Meteo::getStability(const std::string& stability_model)
{
	if (stability_model=="RICHARDSON")
		return RICHARDSON; //Simplified Richardson number stability correction
	else if (stability_model=="NEUTRAL")
		return NEUTRAL; //Assume neutral stratification. Should be used with BC_CHANGE=1, i.e., Dirichlet bc but also recommended with Neumann b.c., i.e., BC_CHANGE=0
	else if (stability_model=="MO_MICHLMAYR")
		return MO_MICHLMAYR; //Standard MO iteration with Paulson and Stearns & Weidner (can be used with BC_CHANGE=0)
	else if (stability_model=="MO_STEARNS")
		return MO_STEARNS;
	else if (stability_model=="MO_HOLTSLAG")
		return MO_HOLTSLAG; //should be much better during melt periods than MICHLMAYR_MO
	else if (stability_model=="MO_LOG_LINEAR")
		return MO_LOG_LINEAR;
	else if (stability_model=="MO_SCHLOEGL_UNI")
		return MO_SCHLOEGL_UNI;
	else if (stability_model=="MO_SCHLOEGL_MULTI")
		return MO_SCHLOEGL_MULTI;
	else if (stability_model=="MO_SCHLOEGL_MULTI_OFFSET")
		return MO_SCHLOEGL_MULTI_OFFSET;
	else if (stability_model=="MONIN_OBUKHOV") //HACK: temporary
		throw InvalidArgumentException("Atmospheric stability model \""+stability_model+"\" is now called 'MO_MICHLMAYR'", AT);
	else if (stability_model=="NEUTRAL_MO") //HACK: temporary
		throw InvalidArgumentException("Atmospheric stability model \""+stability_model+"\" is now called 'NEUTRAL'", AT);
	else
		throw InvalidArgumentException("Atmospheric stability model \""+stability_model+"\" is not supported!", AT);
}

/**
 * @brief Set the atmospheric stability to a given value
 * @param i_stability Stability model (see possible values in constructor)
 */
void Meteo::setStability(const Meteo::ATM_STABILITY& i_stability)
{
	stability = i_stability;
}

/**
 * @brief Get the atmospheric stability
 * @return Stability model (see possible values in constructor)
 */
Meteo::ATM_STABILITY Meteo::getStability() const
{
	return stability;
}

/**
 * @brief Richardson stability correction.
 * @param ta_v Virtual air temperature.
 * @param t_surf_v Virtual surface temperature.
 * @param zref Reference height.
 * @param vw Wind speed.
 * @param z_ratio Ratio of heights.
 * @param ustar Friction velocity.
 * @param psi_s Stability correction for scalars.
 */
void Meteo::RichardsonStability(const double& ta_v, const double& t_surf_v, const double& zref, const double& vw, const double& z_ratio, double &ustar, double &psi_s)
{
	const double Ri = Constants::g / t_surf_v * (ta_v - t_surf_v) * zref / Optim::pow2(vw);
	double psi_m;

	if (Ri < 0.) { // unstable
		const double stab_ratio = Ri;
		const double dummy = pow((1. - 15. * stab_ratio), 0.25);
		psi_m = log((0.5 * (1. + dummy*dummy)) * (0.5 * (1. + dummy)) * (0.5 * (1. + dummy)))
				- 2. * atan(dummy) + 0.5 * Constants::pi;
		psi_s = 2. * log(0.5 * (1. + dummy*dummy));
	} else if (Ri < 0.1999) { // stable
		const double stab_ratio = Ri / (1. - 5. * Ri);
		psi_m = psi_s = -5. * stab_ratio;
	} else {
		const double stab_ratio = Ri / (1. - 5. * 0.1999);
		psi_m = psi_s = -5. * stab_ratio;
	}

	ustar = Constants::karman * vw / (z_ratio - psi_m);
}

/**
 * @brief Monin-Obukhov stability correction.
 * @param use_stability Stability model to use.
 * @param ta_v Virtual air temperature.
 * @param t_surf_v Virtual surface temperature.
 * @param t_surf Surface temperature.
 * @param zref Reference height.
 * @param vw Wind speed.
 * @param z_ratio Ratio of heights.
 * @param ustar Friction velocity.
 * @param psi_s Stability correction for scalars.
 * @param psi_m Stability correction for momentum.
 */
void Meteo::MOStability(const ATM_STABILITY& use_stability, const double& ta_v, const double& t_surf_v, const double& t_surf, const double& zref, const double& vw, const double& z_ratio, double &ustar, double &psi_s, double &psi_m)
{
	if (use_stability == NEUTRAL) { //prevent recomputing ustar, for consistency
		psi_m = psi_s = 0.;
		return;
	}

	ustar = Constants::karman * vw / (z_ratio - psi_m);
	const double Tstar = Constants::karman * (t_surf_v - ta_v) / (z_ratio - psi_s);
	const double stab_ratio = -Constants::karman * zref * Tstar * Constants::g / (t_surf * Optim::pow2(ustar));

	if (stab_ratio > 0.) { // stable
		switch(use_stability) {
			case MO_HOLTSLAG: {
			// Holtslag and DeBruin (1988) prepared from Ed Andreas
			psi_m = psi_s = -(0.7 * stab_ratio + 0.75 * (stab_ratio - 14.28)
			                           * exp(-0.35 * stab_ratio) + 10.71);
			return;
			}

			case MO_STEARNS: {
			// Stearns & Weidner, 1993, eq (9), note ln x^2 in the paper is ln(x^2) not ln^2(x)
			const double dummy1 = pow((1. + 5. * stab_ratio), 0.25);
			psi_m = log(Optim::pow2(1. + dummy1)) + log(1. + Optim::pow2(dummy1))
					- 2. * atan(dummy1) - 4./3. * Optim::pow3(dummy1) + 0.8247;
			// Stearns & Weidner, 1993, eq (10), note ln x^2 in the paper is ln(x^2) not ln^2(x)
			const double dummy2 = Optim::pow2(dummy1);
			psi_s = log(Optim::pow2(1. + dummy2))
					- 2. * dummy2 - 2./3. * Optim::pow3(dummy2) + 1.2804;
			return;
			}

			case MO_MICHLMAYR: { //default, old MO
			// Stearns & Weidner, 1993 modified by Michlmayr, 2008
			const double dummy1 = pow((1. + 5. * stab_ratio), 0.25);
			psi_m = log(1. + dummy1) * log(1. + dummy1) + log(1. + Optim::pow2(dummy1))
					- 1. * atan(dummy1) - 0.5 * Optim::pow3(dummy1) + 0.8247;
			const double dummy2 = Optim::pow2(dummy1);
			psi_s = log(1. + dummy2) * log(1. + dummy2)
					- 1. * dummy2 - 0.3 * Optim::pow3(dummy2) + 1.2804;
			return;
			}

			case MO_LOG_LINEAR: {
			//log_linear
			psi_m = psi_s = -5.* stab_ratio;
			return;
			}

			case MO_SCHLOEGL_UNI: {
			//schloegl univariate: bin univariate 2/3 datasets
			psi_m = -1.62 * stab_ratio;
			psi_s = -2.96 * stab_ratio;
			return;
			}

			case MO_SCHLOEGL_MULTI: {
			//All multivariate 2/3 without offset
			psi_m = - 65.35 *(ta_v - t_surf_v)/(0.5 * (ta_v + t_surf_v)) + 0.0017 * zref * Constants::g/pow(vw,2);
			psi_s = - 813.21 *(ta_v - t_surf_v)/(0.5 *(ta_v + t_surf_v)) - 0.0014 * zref * Constants::g/pow(vw,2);
			return;
			}

			case MO_SCHLOEGL_MULTI_OFFSET: {
			//All multivariate 2/3 with offset
			psi_m = -0.69 - 15.47 * (ta_v - t_surf_v)/(0.5 * (ta_v + t_surf_v)) + 0.0059 * zref * Constants::g/pow(vw,2);
			psi_s = 6.73 -688.18 * (ta_v - t_surf_v)/(0.5 * (ta_v + t_surf_v)) - 0.0023 * zref * Constants::g/pow(vw,2);
			return;
			}

			default:
			throw InvalidArgumentException("Unsupported atmospheric stability parametrization", AT);
		}
	} else { //unstable
		// Paulson - the original
		const double dummy1 = pow((1. - 15. * stab_ratio), 0.25);
		psi_m = 2. * log(0.5 * (1. + dummy1)) + log(0.5 * (1. + Optim::pow2(dummy1)))
				- 2. * atan(dummy1) + 0.5 * Constants::pi;
		// Stearns & Weidner, 1993, eq (8) for scalars, note ln x^2 in the paper is ln(x^2) not ln^2(x)
		const double dummy2 = pow((1. - 22.5 * stab_ratio), 1./3.);
		psi_s = log(pow(1. + dummy2 + Optim::pow2(dummy2), 1.5)) - 1.732 * atan(0.577 * (1. + 2. * dummy2)) + 0.1659;
	}
}

/**
 * @brief Atmospheric stability correction for wind values.
 * This makes an iteration to find z0 and ustar at the same time
 * @param[in] MdataCurrent meteorological data
 * @param Xdata Snow station data
 * @param adjust_VW_height if set to false, assumes a constant measurement height for wind values (default: true, ie.
 * take into account the snow height decreasing the sensor height above the surface)
 */
void Meteo::MicroMet(const SnowStation& Xdata, CurrentMeteo &Mdata, const bool& adjust_VW_height) const
{
	static const unsigned int max_iter = 100;

	//Adapting the roughness length value depending on the presence or absence of snow
	Mdata.z0 = ((Xdata.cH - Xdata.Ground) > 0.03)? roughness_length : Xdata.BareSoil_z0;;

	// Ideal approximation of pressure and vapor pressure
	const double p0 = Atmosphere::stdAirPressure(Xdata.meta.position.getAltitude());
	const double sat_vap = Atmosphere::vaporSaturationPressure(Mdata.ta);
	const double vw = std::max(0.3, Mdata.vw);

	// Initialize snow surface temperature as well as virtual temperatures for stability
	const double t_surf = Xdata.Ndata[Xdata.getNumberOfElements()].T;
	const double ta_v = Mdata.ta * (1. + 0.377 * sat_vap / p0);
	const double t_surf_v = t_surf * (1. + 0.377 * sat_vap / p0);

	// Adjust for snow height if fixed_height_of_wind=false
	const double zref = (adjust_VW_height)
				? std::max(
					    0.5,
					    height_of_wind_value - (Xdata.cH - Xdata.Ground + ( (Xdata.findMarkedReferenceLayer() == Constants::undefined) ? (0.) : (Xdata.findMarkedReferenceLayer() - Xdata.Ground) ))
					  )
				: height_of_wind_value ;
	// In case of ventilation ... Wind pumping displacement depth (m)
	const double d_pump = (SnLaws::wind_pump)? SnLaws::compWindPumpingDisplacement(Xdata) : 0.;

	// Iterate to find atmospheric stability
	// initial guess (neutral)
	static const double eps1 = 1.e-3;
	double psi_m = 0., psi_s = 0.;
	const double z_ratio = log((zref - d_pump) / Mdata.z0);
	double ustar_old, ustar = Constants::karman * vw / (z_ratio - psi_m); //at first, psi_m=0
	unsigned int iter = 0;
	do {
		iter++;
		ustar_old = ustar;

		// Stability corrections: compute ustar, psi_s & potentially psi_m
		if (stability==RICHARDSON) {
			RichardsonStability(ta_v, t_surf_v, zref, vw, z_ratio, ustar, psi_s); //compute ustar & psi_s
		} else if (!research_mode && (Mdata.tss > 273.) && (Mdata.ta > 277.)) {
			//force MO_MICHLMAYR for operational mode when temperatures are high enough
			MOStability(Meteo::MO_MICHLMAYR, ta_v, t_surf_v, t_surf, zref, vw, z_ratio, ustar, psi_s, psi_m);
		} else {
			MOStability(stability, ta_v, t_surf_v, t_surf, zref, vw, z_ratio, ustar, psi_s, psi_m);
		}
	} while ( (iter<max_iter) && (fabs(ustar_old - ustar) > eps1) );

	if(iter==max_iter) {
		prn_msg(__FILE__, __LINE__, "wrn", Mdata.date,
		        "Stability correction did not converge (azi=%.0lf, slope=%.0lf) --> assume neutral",
		        Xdata.meta.getAzimuth(), Xdata.meta.getSlopeAngle());
		Mdata.ustar = Constants::karman * vw / z_ratio;
		Mdata.psi_s = 0.;
		return;
	}

	// Save the values in the global Mdata data structure to use it later
	Mdata.ustar = Constants::karman * vw / (z_ratio - psi_m);
	Mdata.psi_s = psi_s;
}

/**
 * @brief Compute atmospheric stability related parameters and if necessary run canopy model
 * @details
 * \li with CANOPY set:
 * 		In case of an existing canopy, call canopy routine, which computes precipitation, radiation,
 * 		friction velocity and reference temperature for the surface below the canopy.
 * 		Note that solar radiation may change also in dg_cn_Canopy(). \n
 * 		- Mdata->iswr  incoming global solar radiation (direct + diffuse), adapted to canopy
 * 		- Mdata->rswr  reflected global solar radiation (diffuse), adapted to canopy
 * 		- Mdata->ustar friction velocity, adapted to canopy
 * 		- Mdata->z0    roughness length, adapted to canopy
 * 		- Mdata->ea    atmospheric emissivity below canopy, i.e., to give correct
 * 		               longwave radiation as function of air temperature, however
 * 		               modified to include effect of canopy
 * \li without canopy (CANOPY is not set):
 * 		For bare soil as well as snowed-in canopy or some other problems, compute the roughness
 * 		length z0, the friction velocity ustar as well as the atmospheric stability correction
 * 		psi_s for scalar heat fluxes
 * 		- Mdata->ustar friction velocity
 * 		- Mdata->z0    roughness length
 * 		- psi_s        stability correction for scalar heat fluxes
 * @param Mdata meteorological forcing
 * @param Xdata snow profile data
 * @param runCanopyModel should the canopy module also be called?
 * @param i_adjust_height_of_wind_value should the height of wind values be adjusted?
 */
void Meteo::compMeteo(CurrentMeteo &Mdata, SnowStation &Xdata, const bool runCanopyModel,
                     const bool i_adjust_height_of_wind_value)
{
	// adjust_height_of_wind_value should be passed externally in order to allow to change it for each
	// pixel in Alpine3D
	bool canopy_status = true;
	if (useCanopyModel && runCanopyModel) {	// The canopy model should not necessarily be called at every call to compMeteo
		canopy_status = canopy.runCanopyModel(Mdata, Xdata, roughness_length, height_of_wind_value,
		                                      i_adjust_height_of_wind_value);
	}

	if (!(useCanopyModel) || canopy_status==false) {
		MicroMet(Xdata, Mdata, i_adjust_height_of_wind_value);
	}
}

void Meteo::compMeteo(CurrentMeteo &Mdata, SnowStation &Xdata, const bool runCanopyModel)
{
	//run with the default value as read from the initial cfg file
	compMeteo(Mdata, Xdata, runCanopyModel, adjust_height_of_wind_value);
}



// /**
//  * @brief Compute measured snow depth change rate to detect growing grass (canopy) vs. snowfall on bare ground
//  * @param Mdata Current meteorological data
//  * @param Xdata Snow station data
//  * @param hs_a3hl6 snow depth average from t_now - 6 h to t_now - 3 h
//  * @return whether grass should be detected
//  */
// bool Meteo::compHSrate(CurrentMeteo& Mdata, const SnowStation& Xdata, const double& hs_a3hl6)
// {
// 	if (Xdata.getNumberOfNodes() == Xdata.SoilNode+1) { //Detect only when there is no snow pack yet.
// 		if ((hs_a3hl6 != Constants::undefined) && (Mdata.hs_a3h != Constants::undefined)) {
// 			// NOTE we compare two consecutive time spans of 3 hours and take the rate from
// 			//      the "middle" of the two time spans. hs_rate is in m h-1.
// 			Mdata.hs_rate = (Mdata.hs_a3h - hs_a3hl6) / 3.;
// 			return true;
// 		} else {
// 			Mdata.hs_rate = Constants::undefined;
// 			return false;
// 		}
// 	} else {
// 		Mdata.tss_a12h = Constants::undefined;
// 		Mdata.tss_a24h = Constants::undefined;
// 		Mdata.hs_rate = Constants::undefined;
// 		return false;
// 	}
// }

// /**
//  * @brief Compute radiation components (direct, diff, emissivity, sun position)
//  * @param station Snow station data
//  * @param sun Sun object
//  * @param cfg Snowpack configuration
//  * @param Mdata Current meteorological data
//  */
// void Meteo::compRadiation(const SnowStation &station, mio::SunObject &sun, SnowpackConfig &cfg, CurrentMeteo &Mdata)
// {
// 	const double iswr_ref = (sw_mode == "REFLECTED") ?  Mdata.rswr/station.Albedo : Mdata.iswr;
//
// 	sun.calculateRadiation(Mdata.ta, Mdata.rh, station.Albedo);
// 	double H_toa, H_direct, H_diffuse;
// 	sun.getHorizontalRadiation(H_toa, H_direct, H_diffuse);
// 	const double Md = sun.getSplitting(iswr_ref);
// 	double dir_h, diff;
// 	if ((iswr_ref > 0.) && (H_direct > 0.)) {
// 		dir_h = (1. - Md)*iswr_ref;
// 		diff = Md*iswr_ref;
// 	} else {
// 		if (iswr_ref > 0.) {
// 			dir_h = 0.;
// 			diff = std::max(Md*iswr_ref, H_diffuse);
// 		} else {
// 			dir_h = 0.;
// 			diff = 0.;
// 		}
// 	}
//
// 	if (sw_mode == "REFLECTED") {
// 		Mdata.rswr = (dir_h + diff)*station.Albedo;
// 	} else {
// 		Mdata.iswr = dir_h + diff; //usually = iswr_ref except for corner cases
// 	}
//
// 	if (force_sw_mode) {
// 		// Sometimes, there is no snow left on the ground at the station (-> rswr is small)
// 		// but there is still some snow left in the simulation, which then is hard to melt
// 		// if we find this is such a situation, we set iswr to the potential radiation.
// 		// Such a correction is only needed for flat field, the others will inherit it
// 		// What snow depth should be used?
// 		const bool use_hs_meas = enforce_snow_height && (station.meta.getSlopeAngle() < Constants::min_slope_angle);
// 		const double hs = (use_hs_meas)? station.mH - station.Ground : station.cH - station.Ground;
// 		const double iswr_factor = Mdata.rswr / (dir_h+diff+Constants::eps); //avoiding "0/0"
//
// 		if ((hs>0 && hs<0.1) && Mdata.rh<0.7 && iswr_factor<0.3) {
// 			dir_h = H_direct;
// 			diff = H_diffuse;
// 			Mdata.iswr = dir_h+diff;
// 			if (Mdata.iswr>0. && (Mdata.rswr/Mdata.iswr) < (2.0*station.SoilAlb))
// 				Mdata.rswr = Mdata.iswr * 2.0*station.SoilAlb;
// 			else
// 				Mdata.rswr = 0.;
// 			cfg.addKey("SW_MODE", "Snowpack", "BOTH");  // as both Mdata.iswr and Mdata.rswr were reset
// 			sw_mode = "BOTH"; // as both Mdata.iswr and Mdata.rswr were reset
// 		}
// 	}
//
// 	//if needed and possible, recompute ilwr and ea now that we have a good iswr (computed from rswr with a good parametrized albedo)
// 	if (Mdata.poor_ea) {
// 		if (dataGenerator==nullptr) dataGenerator = new mio::DataGenerator(cfg, std::set<std::string>({"ILWR"}));
// 		mio::MeteoData md(Mdata.date, station.meta);
// 		md("TA") = Mdata.ta;
// 		md("TSS") = Mdata.tss;
// 		md("RH") = Mdata.rh;
// 		md("HS") = Mdata.hs;
// 		md("ISWR") = Mdata.iswr;
// 		md("RSWR") = Mdata.rswr;
// 		std::vector<mio::MeteoData> vecMeteo( {md} );
//
// 		dataGenerator->fillMissing( vecMeteo );
// 		Mdata.ea = SnLaws::AirEmissivity(vecMeteo.front(), variant);
// 	}
//
// 	Mdata.diff = diff;
// 	Mdata.dir_h = dir_h;
// 	double azimuth, elevation;
// 	sun.position.getHorizontalCoordinates(azimuth, elevation);
// 	Mdata.elev = elevation*mio::Cst::to_rad;
// }
//
//
//
//
//
//
//
//
//
// /**
//  * @brief Projects radiation on slope
//  * @param[in] sector Snow station data
//  * @param[in] sun Sun object
//  * @param Mdata Current meteorological data
//  * @param surfFluxes Surface fluxes
//  */
// void Meteo::radiationOnSlope(const SnowStation &sector, const mio::SunObject &sun, CurrentMeteo &Mdata, SurfaceFluxes &surfFluxes)
// {
// 	//diff remains the same as on flat field
// 	double dir_slope;
// 	if (sector.meta.getSlopeAngle() > Constants::min_slope_angle) {
// 		dir_slope = sun.position.getHorizontalOnSlope(sector.meta.getAzimuth(), sector.meta.getSlopeAngle(), Mdata.dir_h, 9.);
// 		if ( (Mdata.dir_h+Mdata.diff) > 0. ) {
// 			Mdata.iswr = std::min(dir_slope + Mdata.diff, Constants::solcon);
// 			Mdata.rswr = sector.Albedo*Mdata.iswr;
// 		} else {
// 			Mdata.iswr = 0.;
// 			Mdata.rswr = 0.;
// 		}
// 	} else {
// 		dir_slope = Mdata.dir_h;
// 	}
//
// 	// Assign radiation values to Sdata
// 	surfFluxes.sw_hor  += (Mdata.dir_h+Mdata.diff);
// 	surfFluxes.sw_dir  += dir_slope;
// 	surfFluxes.sw_diff += Mdata.diff;
// }
//
// void Meteo::editMeteoData(mio::MeteoData& md) const
// { //HACK: these should be handled by DataGenerators
// 	if (md(MeteoData::PSUM_PH)==IOUtils::nodata) {
// 		const double ta = md(MeteoData::TA);
// 		if (ta!=IOUtils::nodata)
// 			md(MeteoData::PSUM_PH) = (ta>=IOUtils::C_TO_K(thresh_rain))? 1. : 0.; //fallback: simple temp threshold
// 	}
//
// 	//Add the atmospheric emissivity as a parameter
// 	if (!md.param_exists("EA")) {
// 		md.addParameter("EA");
// 		md("EA") = SnLaws::AirEmissivity(md, variant);
// 	}
// 	// Snow stations without separate wind station use their own wind for local drifting and blowing snow
// 	if (!md.param_exists("VW_DRIFT")) md.addParameter("VW_DRIFT");
// 	if (md("VW_DRIFT") == mio::IOUtils::nodata)
// 		md("VW_DRIFT") = md(MeteoData::VW);
// 	if (!md.param_exists("DW_DRIFT")) md.addParameter("DW_DRIFT");
// 	if (md("DW_DRIFT") == mio::IOUtils::nodata)
// 		md("DW_DRIFT") = md(MeteoData::DW);
// }
//
// // Return true if snowpack can compute the next timestep, else false
// bool Meteo::validMeteoData(const mio::MeteoData& md, const std::string& StationName, const unsigned int& nslopes) const
// {
// 	bool miss_ta=false, miss_tsg=false, miss_rh=false, miss_precip=false, miss_splitting=false, miss_hs=false;
// 	bool miss_rad=false, miss_ea=false, miss_wind=false, miss_drift=false, miss_adv=false;
//
// 	if (md(MeteoData::TA) == mio::IOUtils::nodata)
// 		miss_ta=true;
// 	if (soil_flux==false && md(MeteoData::TSG) == mio::IOUtils::nodata)
// 		miss_tsg=true;
// 	if (md(MeteoData::RH) == mio::IOUtils::nodata)
// 		miss_rh=true;
// 	if ((variant != "ANTARCTICA")
// 	        && ((md(MeteoData::ISWR) == mio::IOUtils::nodata) && (md(MeteoData::RSWR) == mio::IOUtils::nodata))) {
// 		if (md.param_exists("NET_SW") && md("NET_SW")!=mio::IOUtils::nodata) miss_rad=false; //net shortwave must be called NET_SW
// 		else miss_rad=true;
// 	}
// 	if (enforce_snow_height && (md(MeteoData::HS) == mio::IOUtils::nodata))
// 		miss_hs=true;
// 	if (!enforce_snow_height && (md(MeteoData::PSUM) == mio::IOUtils::nodata) )
// 		miss_precip=true;
// 	if (!enforce_snow_height && (md(MeteoData::PSUM_PH) == mio::IOUtils::nodata) )
// 		miss_splitting=true;
// 	if (md("EA") == mio::IOUtils::nodata)
// 		miss_ea=true;
// 	if (md(MeteoData::VW) ==mio::IOUtils::nodata)
// 		miss_wind=true;
// 	if (nslopes>1 && (md("DW_DRIFT")==mio::IOUtils::nodata || md("VW_DRIFT")==mio::IOUtils::nodata))
// 		miss_drift=true;
// 	if (advective_heat && md("ADV_HEAT")==mio::IOUtils::nodata)
// 		miss_adv=true;
//
// 	if (miss_ta || miss_tsg || miss_rh || miss_rad || miss_precip || miss_splitting || miss_hs || miss_ea || miss_wind || miss_drift || miss_adv) {
// 		mio::Date now;
// 		now.setFromSys();
// 		std::cerr << "[E] [" << now.toString(mio::Date::ISO) << "] ";
// 		std::cerr << StationName << " missing { ";
// 		if (miss_ta) std::cerr << "TA ";
// 		if (miss_tsg) std::cerr << "TSG ";
// 		if (miss_rh) std::cerr << "RH ";
// 		if (miss_rad) std::cerr << "sw_radiation ";
// 		if (miss_hs) std::cerr << "HS ";
// 		if (miss_precip) std::cerr << "precipitation ";
// 		if (miss_splitting) std::cerr << "precip_splitting ";
// 		if (miss_ea) std::cerr << "lw_radiation ";
// 		if (miss_wind) std::cerr << "VW ";
// 		if (miss_drift) std::cerr << "drift ";
// 		if (miss_adv) std::cerr << "adv_heat ";
// 		std::cerr << "} on " << md.date.toString(mio::Date::ISO) << "\n";
// 		return false;
// 	}
// 	return true;
// }
//
// void Meteo::copyMeteoData(const mio::MeteoData& md, CurrentMeteo& Mdata,
//                    const double& prevailing_wind_dir, bool &iswr_is_net) const
// {
// 	Mdata.date   = Date::rnd(md.date, 1);
// 	Mdata.ta     = md(MeteoData::TA);
// 	Mdata.rh     = md(MeteoData::RH);
// 	if (md.param_exists("RH_AVG"))
// 		Mdata.rh_avg = md("RH_AVG");
// 	Mdata.vw     = md(MeteoData::VW);
// 	Mdata.dw     = md(MeteoData::DW);
// 	Mdata.vw_max = md(MeteoData::VW_MAX);
// 	if (md.param_exists("VW_AVG"))
// 		Mdata.vw_avg = md("VW_AVG");
//
// 	Mdata.vw_drift = md("VW_DRIFT");
// 	if (Mdata.vw_drift != mio::IOUtils::nodata) Mdata.vw_drift *= wind_scaling_factor;
// 	Mdata.dw_drift = md("DW_DRIFT");
// 	if (Mdata.dw_drift == mio::IOUtils::nodata) Mdata.dw_drift = prevailing_wind_dir;
//
// 	Mdata.iswr   = md(MeteoData::ISWR);
// 	Mdata.rswr   = md(MeteoData::RSWR);
//
// 	//if ea was parametrized in SnLaws::AirEmissivity without either TAU_CLD or ISWR, it is of bad quality
// 	Mdata.ea  = md("EA");
// 	if (md(MeteoData::ILWR)!=IOUtils::nodata || md(MeteoData::TAU_CLD)!=IOUtils::nodata || md(MeteoData::ISWR)!=IOUtils::nodata) {
// 		Mdata.poor_ea = false;
// 	} else {
// 		Mdata.poor_ea = true;
// 	}
//
// 	if (md.param_exists("NET_LW"))
// 		Mdata.lw_net = md("NET_LW");
// 	else
// 		Mdata.lw_net = IOUtils::nodata;
// 	Mdata.tss = md(MeteoData::TSS);
// 	if (md.param_exists("TSS_A12H") && (md("TSS_A12H") != mio::IOUtils::nodata))
// 		Mdata.tss_a12h = md("TSS_A12H");
// 	else
// 		Mdata.tss_a12h = Constants::undefined;
// 	if (md.param_exists("TSS_A24H") && (md("TSS_A24H") != mio::IOUtils::nodata))
// 		Mdata.tss_a24h = md("TSS_A24H");
// 	else
// 		Mdata.tss_a24h = Constants::undefined;
// 	Mdata.ts0 = md(MeteoData::TSG);
//
// 	Mdata.psum_ph = md(MeteoData::PSUM_PH);
// 	Mdata.psum = md(MeteoData::PSUM);
// 	if (md.param_exists("PSUM_TECH"))
// 		Mdata.psum_tech = md("PSUM_TECH");
// 	else
// 		Mdata.psum_tech = Constants::undefined;
//
// 	Mdata.hs = md(MeteoData::HS);
// 	if (md.param_exists("HS_A3H") && (md("HS_A3H") != mio::IOUtils::nodata))
// 		Mdata.hs_a3h = md("HS_A3H");
// 	else
// 		Mdata.hs_a3h = Constants::undefined;
//
// 	// Add measured new snow density if available
// 	if (md.param_exists("RHO_HN"))
// 		Mdata.rho_hn = md("RHO_HN");
//
// 	// Add geo_heat if available
// 	if(md.param_exists("GEO_HEAT"))
// 		Mdata.geo_heat = md("GEO_HEAT");
// 	else
// 		Mdata.geo_heat = mio::IOUtils::nodata;
//
// 	// Add advective heat (for permafrost) if available
// 	if (md.param_exists("ADV_HEAT"))
// 		Mdata.adv_heat = md("ADV_HEAT");
//
// 	// Temporarly copy Net_SW to iswr, the real iswr/rswr will be computed in setShortWave()
// 	if (md.param_exists("NET_SW")) {
// 		Mdata.iswr = md("NET_SW");
// 		iswr_is_net = true;
// 	}
// }
//
// double Meteo::getHS_last3hours(mio::IOManager &io, const mio::Date& current_date)
// {
// 	std::vector<mio::MeteoData> MyMeteol3h;
//
// 	try {
// 		io.getMeteoData(current_date - 3.0/24.0, MyMeteol3h);  // meteo data with 3 h (left) lag
// 	} catch (...) {
// 		std::cerr << "[E] failed to read meteo data with 3 hours (left) lag\n";
// 		throw;
// 	}
//
// 	if (MyMeteol3h[0].param_exists("HS_A3H") && (MyMeteol3h[0]("HS_A3H") != mio::IOUtils::nodata))
// 		return MyMeteol3h[0]("HS_A3H");
// 	else
// 		return Constants::undefined;
// }
//
// /**
//  * @brief Make sure that both short wave fluxes get at least a "realistic" value.
//  * @details
//  * If both iswr and rswr are available and larger than a given threshold, compute the measured albedo. If only
//  * one of iswr/rswr is provided, compute the other one based on Xdata.Albedo. If the provided iswr is
//  * actually a net short wave radiation, compute iswr and rswr based on Xdata.Albedo.
//  * @note This should only be done for flat field or single slope station
//  * @param[in] Mdata Current meteorological forcings
//  * @param[in] Xdata Snow station
//  * @param[in] iswr_is_net If set to true, this means that iswr actually contains net short wave radiation
//  */
// void Meteo::setShortWave(CurrentMeteo& Mdata, const SnowStation& Xdata, const bool& iswr_is_net)
// {
// 	if ((Mdata.iswr > 5.) && (Mdata.rswr > 3.) && !iswr_is_net)
// 		Mdata.mAlbedo = Mdata.rswr / Mdata.iswr;
// 	else
// 		Mdata.mAlbedo = Constants::undefined;
//
// 	if (iswr_is_net) {
// 		const double netSW = Mdata.iswr;
// 		if(netSW==0.) { //this should only happen at night
// 			Mdata.iswr = 0.;
// 			Mdata.rswr = 0.;
// 			return;
// 		}
// 		const double cAlbedo = Xdata.Albedo;
// 		Mdata.iswr = netSW / (1. - cAlbedo);
// 		Mdata.rswr = netSW / (1./cAlbedo - 1.);
// 		return;
// 	}
//
// 	if (Mdata.iswr == mio::IOUtils::nodata)
// 		Mdata.iswr = Mdata.rswr / Xdata.Albedo;
// 	if (Mdata.rswr == mio::IOUtils::nodata)
// 		Mdata.rswr = Mdata.iswr * Xdata.Albedo;
// }
//
// //for a given config (that can be altered) and original meteo data, prepare the snowpack data structures
// //This means that all tweaking of config MUST be reflected in the config object
// void Meteo::dataForCurrentTimeStep(CurrentMeteo& Mdata, SurfaceFluxes& surfFluxes, std::vector<SnowStation>& vecXdata,
//                             const Slope& slope, SnowpackConfig& cfg,
//                             SunObject &sun,
//                             double& precip, const double& lw_in, const double hs_a3hl6,
//                             double& tot_mass_in,
//                             const bool& iswr_is_net)
// {
// 	SnowStation &currentSector = vecXdata[slope.sector]; //alias: the current station
// 	const bool isMainStation = (slope.sector == slope.mainStation);
// 	const bool perp_to_slope = cfg.get("PERP_TO_SLOPE", "SnowpackAdvanced");
// 	if (Mdata.tss == mio::IOUtils::nodata) {
// 		cfg.addKey("MEAS_TSS", "Snowpack", "false");
// 	}
//
// 	// Reset Surface and Canopy Data to zero if you seek current values
// 	const bool avgsum_time_series = cfg.get("AVGSUM_TIME_SERIES", "Output");
// 	if (!avgsum_time_series) {
// 		const bool cumsum_mass = cfg.get("CUMSUM_MASS", "Output");
// 		surfFluxes.reset(cumsum_mass);
// 		if (useCanopyModel)
// 			currentSector.Cdata.reset(cumsum_mass);
// 		if(!cumsum_mass) {
// 			for(auto& station:vecXdata) {
// 				station.reset_water_fluxes();
// 			}
// 		}
// 		const bool mass_balance = cfg.get("MASS_BALANCE", "SnowpackAdvanced");
// 		if (mass_balance) {
// 			// Do an initial mass balance check
// 			if (!massBalanceCheck(currentSector, surfFluxes, tot_mass_in))
// 				prn_msg(__FILE__, __LINE__, "msg+", Mdata.date, "Mass error during initial check!");
// 		}
// 	}
// 	// Reset surfFluxes.drift and surfFluxes.mass[MS_WIND] anyway since you use these to transport eroded snow
// 	surfFluxes.drift = 0.;
// 	surfFluxes.mass[SurfaceFluxes::MS_WIND] = 0.;
//
// 	if (isMainStation) {
// 		// Check for growing grass
// 		if (!compHSrate(Mdata, currentSector, hs_a3hl6))
// 			cfg.addKey("DETECT_GRASS", "SnowpackAdvanced", "false");
//
// 		// Set iswr/rswr and measured albedo
// 		setShortWave(Mdata, currentSector, iswr_is_net);
// 		compRadiation(currentSector, sun, cfg, Mdata);
// 	} else { // Virtual slope
// 		cfg.addKey("CHANGE_BC", "Snowpack", "false");
// 		cfg.addKey("MEAS_TSS", "Snowpack", "false");
// 		Mdata.tss = Constants::undefined;
// 		Mdata.lw_net = Constants::undefined;
// 		cfg.addKey("ENFORCE_MEASURED_SNOW_HEIGHTS", "Snowpack", "true");
// 		//enforce_snow_height = true;
// 		cfg.addKey("DETECT_GRASS", "SnowpackAdvanced", "false");
// 	}
//
// 	// Project irradiance on slope; take care of measured snow depth and/or precipitations too
// 	// HACK: //Call compRadiation before using sw_mode, since it could be reset in compRadiation!
// 	if (!perp_to_slope) {
// 		radiationOnSlope(currentSector, sun, Mdata, surfFluxes);
// 		if ( ((sw_mode == "REFLECTED") || (sw_mode == "BOTH"))
// 			&& (currentSector.meta.getSlopeAngle() > Constants::min_slope_angle)) { // Do not trust blindly measured RSWR on slopes
// 			cfg.addKey("SW_MODE", "Snowpack", "INCOMING"); // as Mdata.iswr is the sum of dir_slope and diff
// 			//sw_mode = "INCOMING";
// 		}
// 		if (Mdata.psum != mio::IOUtils::nodata) {
// 			projectPrecipitations(currentSector.meta.getSlopeAngle(), Mdata.psum, Mdata.hs);
// 		}
// 	}
//
// 	// Check if ILWR can be derived from NET_LW and TSS
// 	if (Mdata.lw_net != mio::IOUtils::nodata && Mdata.tss != mio::IOUtils::nodata) {
// 		const double emmisivity = (vecXdata[slope.mainStation].getNumberOfElements() > vecXdata[slope.mainStation].SoilNode) ? Constants::emissivity_snow : vecXdata[slope.mainStation].SoilEmissivity;
// 		const double ilwr = Mdata.lw_net + emmisivity * Constants::stefan_boltzmann * Optim::pow4(Mdata.tss);
// 		Mdata.lw_net = IOUtils::nodata;
// 		Mdata.ea = SnLaws::AirEmissivity(ilwr, Mdata.ta, variant);
// 	}
//
// 	bool adjust_height_of_wind_value;
// 	cfg.getValue("ADJUST_HEIGHT_OF_WIND_VALUE", "SnowpackAdvanced", adjust_height_of_wind_value);
// 	// Find the Wind Profile Parameters, w/ or w/o canopy; take care of canopy
// 	compMeteo(Mdata, currentSector, true, adjust_height_of_wind_value);
//
// 	if (isMainStation) {
// 		// Update precipitation memory of main station
// 		if (Mdata.psum != mio::IOUtils::nodata) {
// 			precip += Mdata.psum;
// 		}
//
// 		if (Mdata.hs != mio::IOUtils::nodata) {
// 			currentSector.mH = Mdata.hs + currentSector.Ground;
// 		}
// 	} else { // Virtual slope
// 		currentSector.mH = Constants::undefined;
//
// 		// A) Compute depth of snowfall (hn*) and new snow density (rho_hn*)
// 		double hn_slope = 0., rho_hn_slope = SnLaws::min_hn_density;
// 		if (vecXdata[slope.mainStation].hn > 0.) {
// 			// Assign new snow depth and density from station field (usually flat)
// 			hn_slope = vecXdata[slope.mainStation].hn * currentSector.cos_sl;
// 			rho_hn_slope = vecXdata[slope.mainStation].rho_hn;
// 		}
// 		/*
// 		 * Snow redistribution on slopes: Add windward eroded snow to lee slope
// 		 * These are very important lines: Note that deposition is treated here (lee)
// 		 * while erosion is treated in SnowDrift.c (windward).
// 		*/
// 		if (slope.snow_redistribution && (slope.sector == slope.lee)) {
// 			// If it is not snowing, use surface snow density on windward slope
// 			if (!(hn_slope > 0.)) {
// 				rho_hn_slope = vecXdata[slope.luv].rho_hn;
// 			}
// 			// Add eroded mass from windward slope
// 			if (rho_hn_slope != 0.) {
// 				hn_slope += vecXdata[slope.luv].ErosionMass / rho_hn_slope;
// 			}
// 			vecXdata[slope.luv].ErosionMass = 0.;
// 		}
// 		// Update depth of snowfall on slopes.
// 		// This may include contributions from drifting snow eroded on the windward (luv) slope.
// 		if ((hn_slope > 0.) && (vecXdata[slope.mainStation].cH > 0.01)) {
// 			currentSector.hn = hn_slope;
// 			currentSector.rho_hn = rho_hn_slope;
// 		}
//
// 		// B) Check whether to use incoming longwave as estimated from station field
// 		const bool meas_incoming_longwave = cfg.get("MEAS_INCOMING_LONGWAVE", "SnowpackAdvanced");
// 		if (!meas_incoming_longwave && lw_in!=IOUtils::nodata) {
// 			Mdata.ea = SnLaws::AirEmissivity(lw_in, Mdata.ta, variant, true); // In this case, lw_in is an estimate, and we enforce max limit on ea.
// 		}
// 	}
// }

