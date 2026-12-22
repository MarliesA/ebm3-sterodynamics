"""Project local sterodynamic sea level using pre-trained CMIP6 patterns."""

import time

import click
import numpy as np
import xarray as xr

from ebm3_sterodynamics.training import LAYERS, TRAINING_BASEYEAR


def read_locations(path):
    names, ids, lats, lons = [], [], [], []
    with open(path) as stream:
        for line in stream:
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            name, identifier, lat, lon = line.strip().split("\t")
            names.append(name)
            ids.append(int(identifier))
            lats.append(float(lat))
            lons.append(float(lon))
    if not ids:
        raise ValueError(f"No locations found in {path}")
    if len(set(ids)) != len(ids):
        raise ValueError(f"Duplicate location IDs in {path}")
    if not np.isfinite(lats).all() or not np.isfinite(lons).all():
        raise ValueError(f"Non-finite location coordinates in {path}")
    if np.any(np.abs(lats) > 90):
        raise ValueError(f"Location latitude outside [-90, 90] in {path}")
    return np.asarray(ids), np.asarray(lats), np.asarray(lons)


def load_coefficients(path):
    with xr.open_dataset(path) as source:
        ds = source.load()
    if "coefficients" not in ds:
        raise ValueError("Coefficient file must contain 'coefficients'")
    coef = ds["coefficients"]
    if coef.dims != ("model", "layer", "lat", "lon"):
        raise ValueError("Coefficient dimensions must be model, layer, lat, lon")
    if list(coef.layer.values) != list(LAYERS) or coef.sizes["model"] == 0:
        raise ValueError("Coefficient file must contain models and all three layers")
    if coef.sizes["lat"] == 0 or coef.sizes["lon"] == 0:
        raise ValueError("Coefficient grid must not be empty")
    if len(np.unique(coef.model.values)) != coef.sizes["model"]:
        raise ValueError("Coefficient model identifiers must be unique")
    if not np.isfinite(coef.lat).all() or not np.isfinite(coef.lon).all():
        raise ValueError("Coefficient grid contains non-finite coordinates")
    if np.isinf(coef.values).any():
        raise ValueError("Coefficient file contains infinite values")
    if ds.attrs.get("training_baseyear") != TRAINING_BASEYEAR:
        raise ValueError(
            f"Coefficient file must use training base year {TRAINING_BASEYEAR}"
        )
    return coef


def nearest_points(site_lats, site_lons, latitudes, longitudes):
    grid_lon, grid_lat = np.meshgrid(longitudes, latitudes)
    grid_lat = np.deg2rad(grid_lat.ravel())
    grid_lon = np.deg2rad(grid_lon.ravel())
    result = []
    for lat, lon in zip(np.deg2rad(site_lats), np.deg2rad(site_lons)):
        cos_distance = np.sin(lat) * np.sin(grid_lat) + np.cos(lat) * np.cos(
            grid_lat
        ) * np.cos(lon - grid_lon)
        result.append(np.argmax(cos_distance))
    return np.asarray(result)


def project_oceandynamics(
    climate,
    thermal,
    coefficients,
    locations,
    scenario,
    nsamps,
    seed,
    projection_years,
    baseyear,
    pipeline_id,
):
    ids, lats, lons = locations
    grid_indices = nearest_points(
        lats, lons, coefficients.lat.values, coefficients.lon.values
    )
    nmodels = coefficients.sizes["model"]
    rng = np.random.default_rng(seed)
    model_indices = rng.choice(nmodels, nsamps, replace=nsamps > nmodels)
    model_patterns = coefficients.values.reshape(nmodels, 3, -1)[:, :, grid_indices]
    patterns = model_patterns[model_indices].copy()
    for location, grid_index in enumerate(grid_indices):
        valid = np.isfinite(model_patterns[:, :, location]).all(axis=1)
        if not valid.any():
            click.echo(
                f"Warning: location {ids[location]} has no valid ocean-dynamics "
                "model coefficients at its nearest grid cell; output will be missing",
                err=True,
            )
            continue
        missing = ~valid[model_indices]
        if missing.any():
            location_rng = np.random.default_rng(
                np.random.SeedSequence([seed, int(grid_index)])
            )
            replacements = location_rng.choice(np.flatnonzero(valid), size=missing.sum())
            patterns[missing, :, location] = model_patterns[replacements, :, location]
    reference_years = np.arange(baseyear - 9, baseyear + 10)
    surface = climate.surface_temperature.isel(samples=slice(0, nsamps))
    deep = climate.deep_ocean_temperature.isel(samples=slice(0, nsamps))
    surface = surface.sel(years=projection_years) - surface.sel(
        years=reference_years
    ).mean("years")
    deep = deep.sel(years=projection_years) - deep.sel(years=reference_years).mean(
        "years"
    )
    temperatures = np.stack(
        [
            surface.transpose("samples", "years").values,
            deep.isel(layers=0).transpose("samples", "years").values,
            deep.isel(layers=1).transpose("samples", "years").values,
        ],
        axis=2,
    )
    dsl_mm = np.einsum("syl,slp->syp", temperatures, patterns) * 1000
    thermal_mm = thermal.sea_level_change.isel(locations=0).values
    sdsl = dsl_mm + thermal_mm[:, :, None]
    result = xr.Dataset(
        {
            "sea_level_change": (
                ("samples", "years", "locations"),
                sdsl,
                {
                    "units": "mm",
                    "description": "Thermal expansion plus dynamic sea level",
                },
            ),
            "lat": ("locations", lats),
            "lon": ("locations", lons),
        },
        coords={
            "samples": surface.samples.values,
            "years": projection_years,
            "locations": ids,
        },
        attrs={
            "description": "Local thermal expansion and dynamic sea level using EBM3",
            "history": "Created " + time.ctime(),
            "source": f"FACTS: {pipeline_id}",
            "scenario": scenario,
            "baseyear": baseyear,
        },
    )
    quantiles = result.quantile(
        [0.01, 0.05, 0.17, 0.50, 0.83, 0.95, 0.99], dim="samples"
    )
    quantiles.attrs = result.attrs.copy()
    return result, quantiles
