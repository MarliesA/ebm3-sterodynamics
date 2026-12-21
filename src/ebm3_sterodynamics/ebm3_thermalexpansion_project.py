"""Project global thermal expansion from FaIR layer temperatures."""

import time

import numpy as np
import pandas as pd
import xarray as xr


def project_thermal(
    climate,
    params_file,
    coef_file,
    scenario,
    nsamps,
    projection_years,
    pipeline_id,
    seed,
    baseyear,
):
    params = pd.read_csv(params_file)
    capacities = params[["clim_c1", "clim_c2", "clim_c3"]]
    nsims = 1001
    if len(capacities) < min(nsamps, nsims):
        raise ValueError(
            "Thermal parameter file contains too few climate configurations"
        )
    rng = np.random.default_rng(seed)
    if nsamps > nsims:
        sample_idx = rng.choice(nsims, nsamps, replace=True)
    else:
        sample_idx = np.arange(nsamps)
    c1, c2, c3 = capacities.iloc[sample_idx].to_numpy().T
    if not np.isfinite(np.stack([c1, c2, c3])).all():
        raise ValueError("Thermal parameters contain non-finite heat capacities")
    surface = climate.surface_temperature.isel(samples=slice(0, nsamps)).transpose(
        "years", "samples"
    )
    deep = climate.deep_ocean_temperature.isel(samples=slice(0, nsamps)).transpose(
        "years", "samples", "layers"
    )
    if not np.isfinite(surface.values).all() or not np.isfinite(deep.values).all():
        raise ValueError(f"Climate group {scenario!r} contains non-finite temperatures")
    years = climate.years.values
    with xr.open_dataset(coef_file) as expansion:
        coefficients = expansion["expcoefs"].values
        models = expansion["model"].values
    if not np.isfinite(coefficients).all() or coefficients.size == 0:
        raise ValueError("Thermal expansion coefficients are empty or non-finite")
    heat = surface.values * c1 + deep.values[:, :, 0] * c2 + deep.values[:, :, 1] * c3
    # The original implementation integrates annual differences in heat content.
    heat = (heat - heat[0]) * (4 * np.pi * (6.37e6) ** 2) * (365 * 24 * 3.6e3) * 1e-24
    expcoef_samples = np.random.default_rng(seed).normal(
        loc=np.mean(coefficients), scale=np.std(coefficients), size=nsamps
    )
    gte = heat * expcoef_samples
    gte -= gte[np.flatnonzero(years == baseyear)[0], :]
    indices = np.searchsorted(years, projection_years)
    return xr.Dataset(
        {
            "sea_level_change": (
                ("samples", "years", "locations"),
                (gte[indices].T[:, :, None] * 1000).astype("f4"),
                {"units": "mm"},
            )
        },
        coords={
            "years": projection_years,
            "samples": surface.samples.values,
            "locations": np.array([-1], dtype="i8"),
        },
        attrs={
            "description": "Global thermal expansion from the three-layer model",
            "history": "Created " + time.ctime(),
            "source": f"FACTS: {pipeline_id}",
            "scenario": scenario,
            "baseyear": baseyear,
            "comment": "Included Models: " + ",".join(str(model) for model in models),
        },
    )
