# Sterodynamics projections for PROTECT
# Victor Malagon Santos, 17.06.2024

import numpy as np
import os
import pandas as pd
from ebm3_sterodynamics import energy_balance_model as ebm3
import csv
import xarray as xr
from sklearn import linear_model
import re
import time
import warnings
# import netCDF4
# import h5py
# import scipy
# import pickle

"""
Created on Fri Jun  7 11:24:19 2024

For any model you have up tp 2300, you want a set of scaling coefficients 
for ssp126 and ssp585, as those thwo a typically the ones available up to 2300.
Those scenarios are used to get a pattern of regression coefficient used for
SSP interpolation and probabilistic projections using FAIR.

@author: vmalagonsantos
"""


# functions
def fetch_erfs_from_rcmip(path, scenarios):
    """
    function to read scenario-dependent ERF from RCMIP csv

    Input parameters:
    path        = path to RCMIP csv
    scenarios   = desired ssp's

    Output: Adds results of extreme sea-level analysis for all stations to the
    station data dictionary.

    erfs        = effective radiative forcing per scenario and year
    erfyears    = corresponding years (1750-2500)
    """

    erfyears = np.arange(1750, 2501)
    ssp_idx = {
        "ssp119": 212,
        "ssp126": 231,
        "ssp245": 308,
        "ssp370": 59,
        "ssp585": 404,
    }  # location in table

    with open(path) as csv_file:
        csv_reader = csv.reader(csv_file)
        rows = list(csv_reader)

    erfs = np.empty((len(scenarios), len(erfyears)))

    for s, scen in enumerate(scenarios):
        try:
            erfs[s, :] = rows[ssp_idx[scen]][7:]
        except KeyError:
            raise KeyError(f"Scenario '{scen}' not found in ssp_idx lookup table")
        except IndexError:
            raise IndexError(
                f"Row index {ssp_idx[scen]} out of range for scenario '{scen}' "
                f"(CSV has {len(rows)} rows)"
            )
        except ValueError as e:
            raise ValueError(f"Could not assign ERF data for scenario '{scen}': {e}")

    return erfs, erfyears


def angd(lat0, lon0, qlat, qlon):

    # Convert the input from degrees to radians
    (lat0, lon0) = np.radians((lat0, lon0))
    (qlat, qlon) = np.radians((qlat, qlon))

    # Calculate the angle between the vectors
    temp = np.arctan2(
        np.sqrt(
            (np.cos(qlat) * np.sin(qlon - lon0)) ** 2
            + (
                np.cos(lat0) * np.sin(qlat)
                - np.sin(lat0) * np.cos(qlat) * np.cos(qlon - lon0)
            )
            ** 2
        ),
        (
            np.sin(lat0) * np.sin(qlat)
            + np.cos(lat0) * np.cos(qlat) * np.cos(qlon - lon0)
        ),
    )

    # Convert the results from radians to degrees and return
    return np.degrees(temp)


def NearestPoint(qlat, qlon, lats, lons, tol=None):

    # Get the distance between the query point and all the possible points
    dist = angd(lats, lons, qlat, qlon)

    # Which is the closest point
    nearest_idx = np.argmin(dist)

    # Is the point within the tolerance?
    if isinstance(tol, (int, float)):
        if dist[nearest_idx] > tol:
            return None

    return nearest_idx


def NearestPoints(qlats, qlons, lats, lons, tol):

    if len(qlats) != len(qlons):
        raise Exception(
            "Query lats ({}) and lons ({}) differ in length".format(
                len(qlats), len(qlons)
            )
        )

    idx = map(
        lambda qlat, qlon: NearestPoint(qlat, qlon, lats, lons, tol), qlats, qlons
    )

    return list(idx)


def localize_slopes(model, slope, lats, lons, site_ids, site_lats, site_lons):
    """Select finite coefficients from the nearest cell or its immediate neighbors."""
    lats = np.asarray(lats)
    lons = np.asarray(lons)
    if (
        lats.ndim != 1
        or lons.ndim != 1
        or not len(lats)
        or not len(lons)
        or slope.shape != (3, len(lats), len(lons))
    ):
        raise ValueError(f"Invalid coefficient grid for model {model}")
    if len(site_ids) != len(site_lats) or len(site_ids) != len(site_lons):
        raise ValueError("Location IDs and coordinates differ in length")
    if not np.all(np.isfinite(lats)) or not np.all(np.isfinite(lons)):
        raise ValueError(f"Non-finite grid coordinates for model {model}")
    if not np.all(np.isfinite(site_lats)) or not np.all(np.isfinite(site_lons)):
        raise ValueError("Location coordinates must be finite")

    grid_lons, grid_lats = np.meshgrid(lons, lats)
    finite = np.all(np.isfinite(slope), axis=0)
    localized = np.full((3, len(site_ids)), np.nan)
    missing = []

    cyclic_size = 0
    if len(lons) > 1:
        steps = np.diff(lons)
        span = abs(lons[-1] - lons[0])
        if np.allclose(steps, steps[0]):
            if np.isclose(span, 360):
                cyclic_size = len(lons) - 1
            elif np.isclose(span + abs(steps[0]), 360):
                cyclic_size = len(lons)

    for site, (lat, lon) in enumerate(zip(site_lats, site_lons)):
        distance = angd(grid_lats, grid_lons, lat, lon)
        i, j = np.unravel_index(np.argmin(distance), distance.shape)
        candidates = []
        for row in range(max(0, i - 1), min(len(lats), i + 2)):
            for col in range(j - 1, j + 2):
                if cyclic_size:
                    col %= cyclic_size
                elif col < 0 or col >= len(lons):
                    continue
                if finite[row, col]:
                    candidates.append((row, col))
                if (
                    cyclic_size
                    and cyclic_size == len(lons) - 1
                    and col == 0
                    and finite[row, -1]
                ):
                    candidates.append((row, len(lons) - 1))
        if not candidates:
            missing.append(str(site_ids[site]))
            continue
        row, col = min(candidates, key=lambda point: distance[point])
        localized[:, site] = slope[:, row, col]

    if missing:
        warnings.warn(
            f"Model {model}: no finite coefficients in the nearest cell or its "
            f"immediate neighbors for {len(missing)} location(s) "
            f"(IDs: {', '.join(missing)}); samples drawn from this model will be NaN "
            "at those locations.",
            RuntimeWarning,
            stacklevel=2,
        )
    return localized


def ReadLocationFile(location_file):

    # Initialize variables to hold data and site information
    names = []
    ids = []
    lats = []
    lons = []

    # Compile the regex for finding commented lines
    comment_regex = re.compile(r"^#")

    # Open the rate file
    with open(location_file, "r") as f:
        # Loop over the lines of the file
        for line in f:
            # Skip commented lines
            if re.search(comment_regex, line):
                continue

            # Split the line into components
            (this_name, this_id, this_lat, this_lon) = line.split("\t")

            # Store the information
            names.append(this_name)
            ids.append(int(this_id))
            lats.append(float(this_lat))
            lons.append(float(this_lon))

    # Cast everything as numpy arrays
    names = np.array(names)
    ids = np.array(ids)
    lats = np.array(lats)
    lons = np.array(lons)

    # Return variables
    return (names, ids, lats, lons)


def read_zos_series(modeldir, files):
    datasets = []
    calendar = None
    for filename in files:
        dataset = xr.open_dataset(os.path.join(modeldir, filename), decode_times=False)
        time = dataset["time"]
        units = time.attrs.get("units")
        if not units:
            raise ValueError(f"{filename}: time units are required to determine years")
        file_calendar = time.attrs.get("calendar", "standard")
        if calendar is not None and file_calendar != calendar:
            raise ValueError(f"Inconsistent time calendars in {modeldir}: {files}")
        calendar = file_calendar
        dates = xr.coding.times.decode_cf_datetime(
            time.values, units, calendar, use_cftime=True
        )
        datasets.append(dataset.assign_coords(time=("time", dates)))
    return xr.concat(datasets, dim="time").sortby("time")


def annual_zos(dataset, model):
    time = dataset["time"]
    if len(np.unique(time.values)) != len(time):
        raise ValueError(f"Model {model}: overlapping simulation times")
    years = time.dt.year.values
    return dataset.assign_coords(years=("time", years)).groupby("years").mean(dim="time")


# Smooth ZOS and ZOSTOGA over 19 year smoothing window
def nanSmooth(x, w=19):
    idx = np.flatnonzero(~np.isnan(x))
    temp = x
    if len(idx) > 0:
        temp[idx] = Smooth(x[idx], w)
    return temp


def Smooth(x, w=19):
    out0 = np.convolve(x, np.ones(w, dtype="double"), "valid") / w
    r = np.arange(1, w - 1, 2, dtype="double")
    start = np.cumsum(x[: w - 1])[::2] / r
    stop = (np.cumsum(x[:-w:-1])[::2] / r)[::-1]
    y = np.concatenate((start, out0, stop))
    return y


def ebm3_oceandynamics_postprocess(
    scenario,
    pipeline_id,
    nsamps,
    seed,
    pyear_start,
    pyear_end,
    pyear_step,
    locationfile,
    baseyear,
    climate_data_file,
    rfmip,
    params,
    zosdir,
    global_sl_out_file,
    local_rsl_out_file,
    local_rsl_quantile_out_file,
):

    projyears = np.arange(pyear_start, pyear_end + 1, pyear_step)

    (_, site_ids, site_lats, site_lons) = ReadLocationFile(locationfile)

    # get temperature from FaIR simulations: INPUT FROM CLIMATE STEP. We need both gsat and oceantemp
    cf = xr.open_dataset(
        climate_data_file,
        group=scenario,
        engine="netcdf4",
    )
    gsat = cf["surface_temperature"].sel(years=projyears) - cf[
        "surface_temperature"
    ].sel(years=np.arange(baseyear - 9, baseyear + 10)).mean(dim="years")
    otemp = cf["deep_ocean_temperature"].sel(years=projyears) - cf[
        "deep_ocean_temperature"
    ].sel(years=np.arange(baseyear - 9, baseyear + 10)).mean(dim="years")

    # INPUT temperature file from ebm3 global
    # gte_file = f'{pipeline_id}_globalsl.nc'
    gte_file = global_sl_out_file

    # INPUT get models and parameters
    paramdir = params

    erfs, erfyears = fetch_erfs_from_rcmip(rfmip, [scenario])

    ebm_param = pd.read_csv(paramdir)

    # find available zos simulations - ignoring hidden files
    model_has_zos = [f for f in os.listdir(zosdir) if not f.startswith(".")]

    ## FITTING
    slopes = []
    # intercept = []

    for model in model_has_zos:
        model_param = ebm_param[ebm_param["model"].eq(model)]
        modeldir = os.path.join(zosdir, model)
        model_files = sorted(os.listdir(modeldir))

        scenario_files = [f for f in model_files if scenario in f]
        for filename in scenario_files:
            variants = [
                part
                for part in os.path.splitext(filename)[0].split("_")
                if re.fullmatch(r"r\d+(?:i\d+p\d+(?:f\d+)?)?", part)
            ]
            if not variants:
                warnings.warn(
                    f"Model {model}: cannot identify a run variant in {filename}.",
                    RuntimeWarning,
                    stacklevel=2,
                )
                continue
            variant = variants[0]
            model_var_param = model_param[
                model_param["run"].str.contains(variant, regex=False, na=False)
            ]
            hist_files = [
                f for f in model_files
                if "hist" in f and variant in os.path.splitext(f)[0].split("_")
            ]
            ssp_files = [
                f for f in scenario_files
                if variant in os.path.splitext(f)[0].split("_")
            ]
            if not model_var_param.empty and hist_files and ssp_files:
                break
        else:
            warnings.warn(
                f"Model {model}: no matching historical and {scenario} simulations "
                "with EBM parameters; skipping.",
                RuntimeWarning,
                stacklevel=2,
            )
            continue

        print(" ")
        print(f"Estimating regression parameters for model: {model}, run: {variant}")

        # get model parameters
        c1 = np.array(model_var_param.get("C1"))
        c2 = np.array(model_var_param.get("C2"))
        c3 = np.array(model_var_param.get("C3"))
        k1 = np.array(model_var_param.get("kappa1"))
        k2 = np.array(model_var_param.get("kappa2"))
        k3 = np.array(model_var_param.get("kappa3"))
        e = np.array(model_var_param.get("epsilon"))
        f4 = np.array(model_var_param.get("F_4xCO2"))
        se = np.array(model_var_param.get("sigma_eta"))
        sx = np.array(model_var_param.get("sigma_xi"))
        gamma = np.array(model_var_param.get("gamma"))
        # nit = np.array(model_var_param.get("nit"))

        # Model setup 3lm
        ebm_obj = ebm3.EnergyBalanceModel(
            ocean_heat_capacity=[c1[0], c2[0], c3[0]],
            ocean_heat_transfer=[
                k1[0],
                k2[0],
                k3[0],
            ],  ## change this placeholder value
            deep_ocean_efficacy=e[0],
            forcing_4co2=f4[0],
            stochastic_run=False,
            sigma_eta=se[0],
            sigma_xi=sx[0],
            gamma_autocorrelation=gamma[0],
            seed=None,
            timestep=1,
            n_timesteps=2500 - 1750,
        )

        # Run model for different scenarios
        ebm_obj.add_forcing(erfs[0, :], erfyears)
        ebm_obj.run()
        temp3 = ebm_obj.temperature

        attrs = {
            "description": "surface and deep temperature obtained by EBM-3LM",
            "contact": "Victor Malagon Santos, victor.malagon.santos@nioz.nl",
        }

        temp3_xr = xr.Dataset(
            {"temperature": (["years", "layers"], temp3)},
            coords={"layers": ["surface", "inter", "deep"], "years": erfyears},
            attrs=attrs,
        )

        # reference to base year
        temp3_xr = temp3_xr - temp3_xr.sel(years=baseyear)
        # .sel(years=np.arange(baseyear-9,baseyear+10)).mean(dim='years')

        hist_xr = read_zos_series(modeldir, hist_files)
        ssp_xr = read_zos_series(modeldir, ssp_files)
        for coordinate in ("lat", "lon"):
            if not np.array_equal(hist_xr[coordinate].values, ssp_xr[coordinate].values):
                raise ValueError(f"Model {model}: historical and scenario grids differ")
        hist_am = annual_zos(hist_xr, model)
        ssp_am = annual_zos(ssp_xr, model)
        ssp_years = ssp_am["years"].values
        targyears = ssp_years[ssp_years >= 2020]
        if len(targyears) < 19:
            warnings.warn(
                f"Model {model}: fewer than 19 {scenario} years from 2020; skipping.",
                RuntimeWarning,
                stacklevel=2,
            )
            continue
        if not np.all(np.diff(targyears) == 1):
            raise ValueError(f"Model {model}: missing years in {scenario} training data")
        if not np.all(np.isin(targyears, erfyears)):
            raise ValueError(
                f"Model {model}: {scenario} training years extend beyond available "
                "EBM forcing years"
            )
        if targyears[0] > 2020:
            warnings.warn(
                f"Model {model}: {scenario} training begins in {targyears[0]}, "
                "after 2020.",
                RuntimeWarning,
                stacklevel=2,
            )
        if len(projyears) and projyears[-1] > targyears[-1]:
            warnings.warn(
                f"Model {model}: {scenario} training ends in {targyears[-1]}; "
                f"projections through {projyears[-1]} extrapolate beyond that period.",
                RuntimeWarning,
                stacklevel=2,
            )

        hist_has_baseyear = baseyear in hist_am["years"].values
        ssp_has_baseyear = baseyear in ssp_years
        if hist_has_baseyear and ssp_has_baseyear:
            raise ValueError(f"Model {model}: base year occurs in both simulations")
        if not hist_has_baseyear and not ssp_has_baseyear:
            warnings.warn(
                f"Model {model}: base year {baseyear} is missing; skipping.",
                RuntimeWarning,
                stacklevel=2,
            )
            continue
        reference = hist_am if hist_has_baseyear else ssp_am
        reference = reference.where(reference["zos"] < 99999).sel(years=baseyear)
        zos_am = ssp_am.where(ssp_am["zos"] < 99999).sel(years=targyears) - reference

        # % fitting stage
        nlon = len(zos_am["lon"])
        nlat = len(zos_am["lat"])

        # get temperature for desired scenario
        Ts = np.array(
            temp3_xr["temperature"].sel(years=targyears).sel(layers="surface")
        )
        Ti = np.array(
            temp3_xr["temperature"].sel(years=targyears).sel(layers="inter")
        )
        Td = np.array(
            temp3_xr["temperature"].sel(years=targyears).sel(layers="deep")
        )

        zos = np.array(zos_am["zos"].sel(years=targyears))

        slope = np.zeros((3, nlat, nlon))
        slope[:] = np.nan
        smoothwin = 19

        reg = linear_model.LinearRegression()
        # for i in tqdm(range(nlat)):
        #     sleep(3)
        for i in range(nlat):
            for j in range(nlon):
                y = np.array(
                    Smooth(zos[:, i, j], w=smoothwin)
                )  # reducing varability
                x1 = Ts.flatten()
                x2 = Ti.flatten()
                x3 = Td.flatten()
                x = np.transpose((x1, x2, x3))

                try:
                    reg.fit(x, y)
                    slope[0, i, j] = reg.coef_[0]  # slope coefficient of T surface
                    slope[1, i, j] = reg.coef_[1]  # slope coefficient of T inter
                    slope[2, i, j] = reg.coef_[2]  # slope coefficient of T deep
                    # intercept[m,i,j] = reg.intercept_

                except ValueError:
                    slope[0, i, j] = np.nan
                    slope[1, i, j] = np.nan
                    slope[2, i, j] = np.nan
                    # intercept[m,i,j] = np.nan

        slopes.append((model, slope, zos_am["lat"].values, zos_am["lon"].values))

    if not slopes:
        raise ValueError("No ocean dynamics models could be fitted")

    slopes = [
        localize_slopes(model, slope, lats, lons, site_ids, site_lats, site_lons)
        for model, slope, lats, lons in slopes
    ]

    # nsamps
    samples = np.array(gsat["samples"])

    # RESAMPLE SLOPE PARAMETERS
    nsims = len(slopes)

    rng = np.random.default_rng(seed)
    if nsamps > nsims:
        run_idx = np.arange(nsims)
        sample_idx = rng.choice(nsims, nsamps, nsamps > nsims)
    else:
        run_idx = rng.choice(nsims, nsamps, nsamps > nsims)
        sample_idx = np.arange(nsamps)

    ## resample slopes
    slopes_resampled = [slopes[i] for i in sample_idx]

    dsl = np.empty((nsamps, len(projyears), len(site_ids)))
    dsl[:] = np.nan

    for sample in samples:
        slope = slopes_resampled[sample]
        # print(sample)

        # prepare slopes
        slope_s = slope[0, :]
        slope_i = slope[1, :]
        slope_d = slope[2, :]

        # obtain fair temepratures
        Tfs = np.array(gsat.sel(samples=sample))  # surface temperature from fair
        Tfi = np.array(
            otemp.sel(layers=1).sel(samples=sample)
        )  # intermediate temperature from fair
        Tfd = np.array(
            otemp.sel(layers=2).sel(samples=sample)
        )  # deep temperature from fair

        # % project
        dsl[sample, :, :] = (
            np.multiply.outer(Tfs, slope_s)
            + np.multiply.outer(Tfi, slope_i)
            + np.multiply.outer(Tfd, slope_d)
        )

        # dsl = np.multiply.outer(Tfs, slope_s) + np.multiply.outer(Tfi, slope_i) + np.multiply.outer(Tfd, slope_d)

    ncvar_attributes = {"description": "Dynamic Sea Level"}

    nc_missing_value = np.nan
    # Generate the output xarray
    dsl_xr = xr.Dataset(
        {
            "sea_level_change": (
                ("samples", "years", "locations"),
                dsl,
                {"units": "mm", "missing_value": nc_missing_value},
            ),
            "lat": (("locations"), site_lats),
            "lon": (("locations"), site_lons),
        },
        coords={
            "years": projyears,
            "locations": site_ids,
            "samples": np.arange(nsamps),
        },
        attrs=ncvar_attributes,
    )

    # make sure projections have 0 mean. This weighted average only works for regular grids.
    # Must be edited to accomodate other grids if zos is not in 1x1.

    weights = np.cos(np.deg2rad(dsl_xr.lat))
    weights.name = "weights"

    dsl_xr_weighted = dsl_xr.weighted(weights)
    # dsl_xr_weighted
    weighted_mean = dsl_xr_weighted.mean(("locations"))

    # Appply 0mean correction to dsl, and add GTE to get sterodynamics

    gte = xr.open_dataset(gte_file)

    gte = gte["sea_level_change"].values[:, :, 0]
    sdsl = (
        dsl * 1000
        - np.repeat(
            np.array(weighted_mean["sea_level_change"])[:, :, np.newaxis],
            len(site_ids),
            axis=2,
        )
        + np.repeat(gte[0:nsamps, :, np.newaxis], len(site_ids), axis=2)
    )

    ncvar_attributes = {
        "description": "Local SLR contributions from thermal expansion and dynamic sea-level using EBM3",
        "history": "Created " + time.ctime(time.time()),
        "source": "SLR Framework: PROTECT 2300",
        "scenario": scenario,  # change to scenario later
        "baseyear": baseyear,
    }

    nc_missing_value = np.nan
    # Generate the output xarray
    local_out = xr.Dataset(
        {
            "sea_level_change": (
                ("samples", "years", "locations"),
                sdsl,
                {"units": "mm", "missing_value": nc_missing_value},
            ),
            "lat": (("locations"), site_lats),
            "lon": (("locations"), site_lons),
        },
        coords={
            "years": projyears,
            "locations": site_ids,
            "samples": np.arange(nsamps),
        },
        attrs=ncvar_attributes,
    )
    # Write these samples to a temporary netcdf file
    # local_out.to_netcdf("{0}_localsl.nc".format(pipeline_id), encoding={"sea_level_change": {"dtype": "f4", "zlib": True, "complevel":4, "_FillValue": nc_missing_value}})
    local_out.to_netcdf(
        local_rsl_out_file,
        encoding={
            "sea_level_change": {
                "dtype": "f4",
                "zlib": True,
                "complevel": 4,
                "_FillValue": nc_missing_value,
            }
        },
    )
    local_outq = local_out.quantile(
        [0.01, 0.05, 0.17, 0.50, 0.83, 0.95, 0.99], dim="samples"
    )
    local_outq.to_netcdf(
        local_rsl_quantile_out_file,
        encoding={
            "sea_level_change": {
                "dtype": "f4",
                "zlib": True,
                "complevel": 4,
                "_FillValue": nc_missing_value,
            }
        },
    )


def ebm3_oceandynamics_project_fn(
    scenario,
    nsamps,
    seed,
    pyear_start,
    pyear_end,
    pyear_step,
    baseyear,
    location_file,
    pipeline_id,
    climate_data_file,
    rfmip,
    params,
    zosdir,
    global_sl_out_file,
    lslr_out_file,
    lslr_quantile_out_file,
):

    if lslr_out_file is not None and lslr_quantile_out_file is not None:
        print("Local output files provided, running fingerprinting.")
        ebm3_oceandynamics_postprocess(
            scenario,
            pipeline_id,
            nsamps,
            seed,
            pyear_start,
            pyear_end,
            pyear_step,
            location_file,
            baseyear,
            climate_data_file,
            rfmip,
            params,
            zosdir,
            global_sl_out_file=global_sl_out_file,
            local_rsl_out_file=lslr_out_file,
            local_rsl_quantile_out_file=lslr_quantile_out_file,
        )
    else:
        print(
            "Local output files not provided, skipping post-processing and only running global projections."
        )
