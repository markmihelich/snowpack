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
 * @file Meteo.h
 * @author Charles Fierz
 * @version 9.x
 * @date -
 */

#ifndef METEO_H
#define METEO_H

#include <meteoio/MeteoIO.h>

#include <snowpack/SnowpackConfig.h>
#include <snowpack/snowpackCore/Canopy.h>
#include <snowpack/DataClasses.h>

class Meteo {
	public:
		//except Richardson and Neutral, all are standard MO iterations with the specified stability correction. In unstable conditions, they use Paulson and Stearns & Weidner, 1993, for scalars
		typedef enum {
			RICHARDSON,  ///< Simplified Richardson number stability correction
			NEUTRAL,  ///< Assume neutral stratification
			MO_LOG_LINEAR, ///< Simple log-linear model
			MO_HOLTSLAG, ///< Holtslag and DeBruin (1988) prepared from Ed Andreas
			MO_STEARNS, ///< Stearns C. and Weidner G., <i>"sensible and latent heat flux estimates in antarctica"</i>, Antarctic meteorology and climatology: studies based on automatic weather stations, Antarctic Research Series, <b>61</b>, pp 190--138, 1993
			MO_MICHLMAYR, ///< Stearns & Weidner, 1993 modified by Michlmayr, 2008
			MO_SCHLOEGL_UNI, ///< Schloegl univariate, see Schlögl et al. <i>"How do stability corrections perfom over snow in the stable boundary layer?"</i>, Boundary-Layer Meteorol., in review, 2016
			MO_SCHLOEGL_MULTI, ///< Schloegl multivariate without offset
			MO_SCHLOEGL_MULTI_OFFSET ///<Schloegl multivariate with offset
		} ATM_STABILITY;

		Meteo(const SnowpackConfig& i_cfg);
		Meteo(const Meteo& mt);
		Meteo& operator=(const Meteo& mt); ///<Assignement operator
		virtual ~Meteo();

		void editMeteoData(mio::MeteoData& md) const;
		bool validMeteoData(const mio::MeteoData& md, const std::string& StationName, const unsigned int& nslopes) const;
		void copyMeteoData(const mio::MeteoData& md, CurrentMeteo& Mdata,
		                   const double& prevailing_wind_dir, bool &iswr_is_net) const;
		static double getHS_last3hours(mio::IOManager &io, const mio::Date& current_date);
		
		static void setShortWave(CurrentMeteo& Mdata, const SnowStation& Xdata, const bool& iswr_is_net);
		void dataForCurrentTimeStep(CurrentMeteo& Mdata, SurfaceFluxes& surfFluxes, std::vector<SnowStation>& vecXdata,
									const Slope& slope, SnowpackConfig& cfg,
									mio::SunObject &sun,
									double& precip, const double& lw_in, const double hs_a3hl6,
									double& tot_mass_in,
									const bool& iswr_is_net);
		
		static void projectPrecipitations(const double& SlopeAngle, double& precips, double& hs);
		static bool compHSrate(CurrentMeteo& Mdata, const SnowStation& vecXdata, const double& hs_a3hl6);
		void compMeteo(CurrentMeteo &Mdata, SnowStation &Xdata, const bool runCanopyModel,
		               const bool adjust_height_of_wind_value);
		void compRadiation(const SnowStation &station, mio::SunObject &sun, SnowpackConfig &cfg, CurrentMeteo &Mdata);
		static void radiationOnSlope(const SnowStation &sector, const mio::SunObject &sun, CurrentMeteo &Mdata, SurfaceFluxes &surfFluxes);
		void setStability(const ATM_STABILITY& i_stability);
		static ATM_STABILITY getStability(const std::string& stability_model);
		ATM_STABILITY getStability() const;

 	private:
		void MicroMet(const SnowStation& Xdata, CurrentMeteo& Mdata, const bool& adjust_VW_height=true) const;
		static double getParameterAverage(mio::IOManager& io, const mio::MeteoData::Parameters& param,
		                                  const mio::Date& current_date, const int& time_span, const int& increment);
		static void RichardsonStability(const double& ta_v, const double& t_surf_v, const double& zref,
		                                const double& vw, const double& z_ratio, double &ustar, double &psi_s);
		static void MOStability(const ATM_STABILITY& use_stability, const double& ta_v, const double& t_surf_v, const double& t_surf,
		                                       const double& zref, const double& vw, const double& z_ratio, double &ustar, double &psi_s, double &psi_m);

		Canopy canopy;
		mio::DataGenerator *dataGenerator; ///< pointer so we don't have to construct an expensive object if not needed
		double roughness_length; ///< Initial estimate of the snow roughness length for the site; will be adjusted iteratively, default value and operational mode: 0.002 m
		double height_of_wind_value; ///< Define the heights of the meteo measurements above ground (m). Required for surface energy exchange computation and for drifting and blowing snow.
		double thresh_rain; ///< If no datagenerator has been configured, rain only for air temperatures warmer than threshold (degC)
		double wind_scaling_factor; ///< Used to scale wind for blowing and drifting snowpack (from statistical analysis)
		std::string variant; ///< Snowpack variant, such as SEAICE, POLAR, etc
		std::string sw_mode; ///< SHort wave can be provided as incoming, reflected or both
		ATM_STABILITY stability; ///< Atmospheric stability correction model
		bool research_mode; ///< Either research mode or operational mode (this is some kind of "meta setting" that toggle some defaults values)
		bool useCanopyModel; ///< Defines whether the canopy model is used. OUT_CANOPY must also be set to dump canopy parameters to file; see Constants_local.h
		bool enforce_snow_height; ///< Assimilate the measured snow height or rely on rain gauge measurements for mass input
		bool advective_heat; ///< If set to true, allow "injecting" some heat flux in the soil
		bool soil_flux; ///< Lower boundary condition either on temperatures (Dirichlet) or fluxes (Neumann)
		bool force_sw_mode; ///< Adjust for correct radiation input if ground is effectively bare. It HAS to be set to true in operational mode
};

#endif //END of Meteo.h
