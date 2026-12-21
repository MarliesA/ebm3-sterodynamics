"""Fit CMIP6 dynamic sea-level pattern coefficients."""

import csv
import re
from pathlib import Path

import click
import numpy as np
import pandas as pd
import scipy.linalg
import xarray as xr

from ebm3_sterodynamics.energy_balance_model import EnergyBalanceModel

TRAINING_START = 2020
TRAINING_END = 2299
TRAINING_BASEYEAR = 2010
SCENARIOS = ("ssp126", "ssp585")
LAYERS = ("surface", "intermediate", "deep")


def smooth(values, window=19):
    """Apply the original centred moving average and truncated edge windows."""
    middle = np.convolve(values, np.ones(window) / window, "valid")
    divisors = np.arange(1, window - 1, 2, dtype=float)
    start = np.cumsum(values[: window - 1])[::2] / divisors
    end = (np.cumsum(values[:-window:-1])[::2] / divisors)[::-1]
    return np.concatenate((start, middle, end))


def fit_patterns(temperatures, sea_levels):
    """Fit slopes using one intercept across the two concatenated scenarios."""
    x = np.concatenate(temperatures, axis=0)
    if not np.isfinite(x).all():
        raise ValueError("Training temperatures contain non-finite values")
    x_centered = x - x.mean(axis=0)
    shape = sea_levels[0].shape[1:]
    slopes = np.full((3, *shape), np.nan)
    for i in range(shape[0]):
        for j in range(shape[1]):
            series = [values[:, i, j] for values in sea_levels]
            if not all(np.isfinite(values).all() for values in series):
                continue
            y = np.concatenate([smooth(values) for values in series])
            slopes[:, i, j] = scipy.linalg.lstsq(x_centered, y - y.mean())[0]
    return slopes


def read_forcing(path):
    # These are the row positions used by the existing RFMIP implementation.
    with open(path, newline="") as stream:
        rows = list(csv.reader(stream))
    years = np.arange(1750, 2501)
    forcing = []
    for scenario, index in zip(SCENARIOS, (231, 404)):
        if index >= len(rows):
            raise ValueError(f"RFMIP file has no row {index} for {scenario}")
        values = np.asarray(rows[index][7:], dtype=float)
        if len(values) != len(years) or not np.isfinite(values).all():
            raise ValueError(f"Invalid annual RFMIP forcing for {scenario}")
        forcing.append(values)
    return years, forcing


def validate_training_years(start_year, end_year):
    if start_year < 1750 or end_year > 2500:
        raise ValueError("Training years must be within the RFMIP range 1750-2500")
    if end_year - start_year + 1 < 19:
        raise ValueError("Training period must contain at least 19 years")


def coefficient_output_path(output, start_year, end_year):
    path = Path(output)
    suffix = f"_{start_year}_{end_year}"
    if path.stem.endswith(suffix):
        return path
    return path.with_name(f"{path.stem}{suffix}{path.suffix}")


def contains_years(path, years):
    with xr.open_dataset(path) as ds:
        present = ds.time.dt.year.values
        return np.isin(years, present).all()


def find_model_inputs(
    directory, model_parameters, start_year=TRAINING_START, end_year=TRAINING_END
):
    files = sorted(path for path in directory.iterdir() if path.is_file())
    candidates = sorted(
        {
            match.group(0)
            for path in files
            if any(scenario in path.name for scenario in SCENARIOS)
            for match in [re.search(r"r\d+i\d+p\d+f\d+", path.name)]
            if match
        }
    )
    years = np.arange(start_year, end_year + 1)
    for variant in candidates:
        params = model_parameters[
            model_parameters["run"].astype(str).str.contains(variant, regex=False)
        ]
        if params.empty:
            continue
        matched = {
            scenario: [
                path
                for path in files
                if scenario in path.name
                and variant in path.name
                and contains_years(path, years)
            ]
            for scenario in SCENARIOS
        }
        historical = [
            path
            for path in files
            if "hist" in path.name
            and variant in path.name
            and contains_years(path, [TRAINING_BASEYEAR])
        ]
        if historical and all(matched.values()):
            if (
                len(params) != 1
                or len(historical) != 1
                or any(len(paths) != 1 for paths in matched.values())
            ):
                raise ValueError(
                    f"{directory.name} {variant}: ambiguous parameters or ZOS files"
                )
            return (
                variant,
                params.iloc[0],
                historical[0],
                [matched[scenario][0] for scenario in SCENARIOS],
            )
    return None


def annual_means(data, years):
    """Read and average ZOS in bounded blocks rather than loading centuries."""
    data_years = data.time.dt.year.values
    missing = np.setdiff1d(years, data_years)
    if len(missing):
        raise ValueError(f"ZOS data missing required years: {missing.tolist()}")
    dtype = np.result_type(data.dtype, np.float32)
    result = np.empty((len(years), data.sizes["lat"], data.sizes["lon"]), dtype=dtype)
    for offset in range(0, len(years), 60):
        block_years = years[offset : offset + 60]
        indices = np.flatnonzero(np.isin(data_years, block_years))
        block = data.isel(time=slice(indices[0], indices[-1] + 1)).values
        block = np.asarray(block, dtype=dtype).copy()
        block[~np.isfinite(block) | (block >= 99999)] = np.nan
        block_time = data_years[indices[0] : indices[-1] + 1]
        for index, year in enumerate(block_years):
            values = block[block_time == year]
            count = np.isfinite(values).sum(axis=0)
            result[offset + index] = np.divide(
                np.nansum(values, axis=0),
                count,
                out=np.full(count.shape, np.nan, dtype=dtype),
                where=count > 0,
            )
    return result


def annual_zos(historical, future, start_year=TRAINING_START, end_year=TRAINING_END):
    with xr.open_dataset(historical) as hist, xr.open_dataset(future) as ssp:
        for label, ds in (("historical", hist), ("scenario", ssp)):
            if "zos" not in ds or ds["zos"].dims != ("time", "lat", "lon"):
                raise ValueError(f"{label} ZOS must have dimensions time, lat, lon")
            if (
                not ds.indexes["time"].is_unique
                or not ds.indexes["time"].is_monotonic_increasing
            ):
                raise ValueError(f"{label} ZOS timestamps are duplicated or unordered")
        if not np.array_equal(hist.lat, ssp.lat) or not np.array_equal(
            hist.lon, ssp.lon
        ):
            raise ValueError(f"Grid mismatch between {historical} and {future}")
        hist_end = hist.time.dt.strftime("%Y-%m-%dT%H:%M:%S").values[-1]
        ssp_start = ssp.time.dt.strftime("%Y-%m-%dT%H:%M:%S").values[0]
        if hist_end >= ssp_start:
            raise ValueError(f"{historical} and {future}: overlapping timestamps")
        years = np.arange(start_year, end_year + 1)
        reference = annual_means(hist.zos, np.array([TRAINING_BASEYEAR]))[0]
        annual = annual_means(ssp.zos, years)
        return xr.DataArray(
            annual - reference,
            dims=("year", "lat", "lon"),
            coords={"year": years, "lat": hist.lat.values, "lon": hist.lon.values},
        )


def train(
    rfmip, params_file, zosdir, output,
    start_year=TRAINING_START, end_year=TRAINING_END,
):
    validate_training_years(start_year, end_year)
    years, forcing = read_forcing(rfmip)
    params = pd.read_csv(params_file)
    required = [
        "model",
        "run",
        "C1",
        "C2",
        "C3",
        "kappa1",
        "kappa2",
        "kappa3",
        "epsilon",
        "F_4xCO2",
        "sigma_eta",
        "sigma_xi",
        "gamma",
    ]
    missing = set(required) - set(params.columns)
    if missing:
        raise ValueError(f"Missing EBM parameter columns: {sorted(missing)}")
    all_slopes, models, variants, sources = [], [], [], []
    lat = lon = None
    for directory in sorted(Path(zosdir).iterdir()):
        if not directory.is_dir() or directory.name.startswith("."):
            continue
        model_params = params[params["model"] == directory.name]
        selected = find_model_inputs(directory, model_params, start_year, end_year)
        if selected is None:
            click.echo(
                f"Skipping {directory.name}: no matching variant covering "
                f"{start_year}-{end_year}", err=True
            )
            continue
        variant, row, historical, futures = selected
        click.echo(f"Selected {directory.name} {variant}:")
        for path in (historical, *futures):
            click.echo(f"  {path}")
        sea_levels = [
            annual_zos(historical, path, start_year, end_year) for path in futures
        ]
        if lat is None:
            lat, lon = sea_levels[0].lat.values, sea_levels[0].lon.values
        for data in sea_levels:
            if not np.array_equal(lat, data.lat) or not np.array_equal(lon, data.lon):
                raise ValueError(
                    f"{directory.name}: ZOS grid differs from other models"
                )
        temperatures = []
        for values in forcing:
            ebm = EnergyBalanceModel(
                ocean_heat_capacity=[row.C1, row.C2, row.C3],
                ocean_heat_transfer=[row.kappa1, row.kappa2, row.kappa3],
                deep_ocean_efficacy=row.epsilon,
                forcing_4co2=row.F_4xCO2,
                stochastic_run=False,
                sigma_eta=row.sigma_eta,
                sigma_xi=row.sigma_xi,
                gamma_autocorrelation=row.gamma,
                timestep=1,
                n_timesteps=len(years),
            )
            ebm.add_forcing(values, 1)
            ebm.run()
            reference = ebm.temperature[years == TRAINING_BASEYEAR]
            selected_years = (years >= start_year) & (years <= end_year)
            temperatures.append(ebm.temperature[selected_years] - reference)
        slopes = fit_patterns(temperatures, [data.values for data in sea_levels])
        if not np.isfinite(slopes).any():
            raise ValueError(f"{directory.name}: no grid cells could be fitted")
        all_slopes.append(slopes)
        models.append(directory.name)
        variants.append(variant)
        sources.append("; ".join(str(p) for p in (historical, *futures)))
        click.echo(f"Fitted {directory.name} ({variant})")
    if not all_slopes:
        raise ValueError("No CMIP6 models have matching inputs for the training period")
    output_ds = xr.Dataset(
        {
            "coefficients": (
                ("model", "layer", "lat", "lon"),
                np.stack(all_slopes),
                {"units": "m K-1", "description": "Pattern-scaling slopes"},
            ),
            "variant": ("model", variants),
            "zos_sources": ("model", sources),
        },
        coords={"model": models, "layer": list(LAYERS), "lat": lat, "lon": lon},
        attrs={
            "training_scenarios": ", ".join(SCENARIOS),
            "training_start_year": start_year,
            "training_end_year": end_year,
            "training_baseyear": TRAINING_BASEYEAR,
            "method": "OLS with intercept; 19-year smoothed ZOS; slopes only",
            "rfmip_source": str(rfmip),
            "ebm_parameters_source": str(params_file),
        },
    )
    output_ds.to_netcdf(
        output, encoding={"coefficients": {"zlib": True, "complevel": 4}}
    )


@click.command()
@click.option("--rfmip", required=True, type=click.Path(exists=True, dir_okay=False))
@click.option(
    "--oceandynamics-params-file",
    required=True,
    type=click.Path(exists=True, dir_okay=False),
)
@click.option("--zosdir", required=True, type=click.Path(exists=True, file_okay=False))
@click.option("--output", required=True, type=click.Path(dir_okay=False),
              help="Base output filename; the training years are appended.")
@click.option("--start-year", default=TRAINING_START, show_default=True, type=int)
@click.option("--end-year", default=TRAINING_END, show_default=True, type=int)

def main(rfmip, oceandynamics_params_file, zosdir, output, start_year, end_year):
    """Train reusable CMIP6 ocean-dynamics coefficients."""
    output = coefficient_output_path(output, start_year, end_year)
    train(rfmip, oceandynamics_params_file, zosdir, output, start_year, end_year)
    click.echo(f"Saved {output}")
