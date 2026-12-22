"""Command-line entry point for sterodynamic projections."""

import os
import tempfile
from pathlib import Path

import click
import netCDF4
import numpy as np
import xarray as xr

from ebm3_sterodynamics.ebm3_oceandynamics_project import (
    load_coefficients,
    project_oceandynamics,
    read_locations,
)
from ebm3_sterodynamics.ebm3_thermalexpansion_project import project_thermal
from ebm3_sterodynamics.training import TRAINING_BASEYEAR


def climate_groups(path, nsamps, projection_years, baseyear):
    with netCDF4.Dataset(path) as root:
        groups = list(root.groups)
    if not groups:
        raise ValueError("Climate file contains no scenario groups")
    if len(groups) != 1:
        raise ValueError(
            "Climate file must contain exactly one scenario group; "
            f"found {len(groups)}: {', '.join(groups)}"
        )
    required_years = np.unique(
        np.r_[projection_years, baseyear, np.arange(baseyear - 9, baseyear + 10)]
    )
    for group in groups:
        with xr.open_dataset(path, group=group, engine="netcdf4") as ds:
            if "surface_temperature" not in ds or "deep_ocean_temperature" not in ds:
                raise ValueError(
                    f"Climate group {group!r} is missing temperature variables"
                )
            if ds.surface_temperature.dims != ("years", "samples"):
                raise ValueError(f"Climate group {group!r}: invalid surface dimensions")
            if ds.deep_ocean_temperature.dims != ("years", "samples", "layers"):
                raise ValueError(
                    f"Climate group {group!r}: invalid deep ocean dimensions"
                )
            if ds.sizes["samples"] < nsamps or ds.sizes["layers"] != 2:
                raise ValueError(
                    f"Climate group {group!r}: insufficient samples or wrong layer count"
                )
            years = ds.years.values
            if len(np.unique(years)) != len(years) or np.any(np.diff(years) <= 0):
                raise ValueError(
                    f"Climate group {group!r}: years must be unique and increasing"
                )
            if len(np.unique(ds.samples.values)) != ds.sizes["samples"]:
                raise ValueError(
                    f"Climate group {group!r}: sample identifiers must be unique"
                )
            missing = np.setdiff1d(required_years, years)
            if len(missing):
                raise ValueError(
                    f"Climate group {group!r} is missing years {missing.tolist()}"
                )
    return groups


@click.command()
@click.option("--nsamps", default=20000, show_default=True, type=click.IntRange(min=1))
@click.option("--seed", default=1234, show_default=True, type=int)
@click.option(
    "--pyear-start", default=2020, show_default=True, type=click.IntRange(min=2000)
)
@click.option(
    "--pyear-end", default=2100, show_default=True, type=click.IntRange(max=2300)
)
@click.option("--pyear-step", default=10, show_default=True, type=click.IntRange(min=1))
@click.option("--baseyear", default=TRAINING_BASEYEAR, show_default=True, type=int)
@click.option("--location-file", type=click.Path(exists=True, dir_okay=False))
@click.option("--pipeline-id", default="", type=str)
@click.option(
    "--climate-data-file", required=True, type=click.Path(exists=True, dir_okay=False)
)
@click.option(
    "--oceandynamics-coefficients-file", type=click.Path(exists=True, dir_okay=False)
)
@click.option(
    "--thermal-expansion-params-file",
    required=True,
    type=click.Path(exists=True, dir_okay=False),
)
@click.option(
    "--coef-file", required=True, type=click.Path(exists=True, dir_okay=False)
)
@click.option("--output-gslr-file", required=True, type=click.Path(dir_okay=False))
@click.option("--output-lslr-file", type=click.Path(dir_okay=False))
@click.option("--output-lslr-quantile-file", type=click.Path(dir_okay=False))
def main(
    nsamps,
    seed,
    pyear_start,
    pyear_end,
    pyear_step,
    baseyear,
    location_file,
    pipeline_id,
    climate_data_file,
    oceandynamics_coefficients_file,
    thermal_expansion_params_file,
    coef_file,
    output_gslr_file,
    output_lslr_file,
    output_lslr_quantile_file,
):
    """Project the single scenario group in a climate-step NetCDF file."""
    if pyear_start > pyear_end:
        raise click.UsageError("Projection start year must not exceed end year")
    local_requested = (
        output_lslr_file is not None or output_lslr_quantile_file is not None
    )
    if local_requested and not all(
        (
            output_lslr_file,
            output_lslr_quantile_file,
            location_file,
            oceandynamics_coefficients_file,
        )
    ):
        raise click.UsageError(
            "Local projections require both local outputs, locations and ocean coefficients"
        )
    if baseyear != TRAINING_BASEYEAR:
        click.echo(
            f"Warning: projection base year {baseyear} differs from training base year {TRAINING_BASEYEAR}",
            err=True,
        )
    projection_years = np.arange(pyear_start, pyear_end + 1, pyear_step)
    groups = climate_groups(climate_data_file, nsamps, projection_years, baseyear)
    coefficients = (
        load_coefficients(oceandynamics_coefficients_file) if local_requested else None
    )
    locations = read_locations(location_file) if local_requested else None
    destinations = [output_gslr_file]
    if local_requested:
        destinations.extend([output_lslr_file, output_lslr_quantile_file])
    resolved = [Path(path).resolve() for path in destinations]
    if len(set(resolved)) != len(resolved):
        raise click.UsageError("Output paths must be distinct")
    inputs = [climate_data_file, thermal_expansion_params_file, coef_file]
    if local_requested:
        inputs.extend([location_file, oceandynamics_coefficients_file])
    if set(resolved) & {Path(path).resolve() for path in inputs}:
        raise click.UsageError("Output paths must not overwrite input files")
    staged = []
    try:
        for path in resolved:
            with tempfile.NamedTemporaryFile(
                prefix=f".{path.name}.", suffix=".nc", dir=path.parent, delete=False
            ) as file:
                staged.append(Path(file.name))
        for group in groups:
            with xr.open_dataset(
                climate_data_file, group=group, engine="netcdf4"
            ) as climate:
                thermal = project_thermal(
                    climate,
                    thermal_expansion_params_file,
                    coef_file,
                    group,
                    nsamps,
                    projection_years,
                    pipeline_id,
                    seed,
                    baseyear,
                )
                outputs = [thermal]
                if local_requested:
                    outputs.extend(
                        project_oceandynamics(
                            climate,
                            thermal,
                            coefficients,
                            locations,
                            group,
                            nsamps,
                            seed,
                            projection_years,
                            baseyear,
                            pipeline_id,
                        )
                    )
                for ds, path in zip(outputs, staged):
                    ds.to_netcdf(
                        path,
                        mode="w",
                        engine="netcdf4",
                        encoding={"sea_level_change": {"zlib": True, "complevel": 4}},
                    )
            click.echo(f"Projected climate group {group}")
        for temporary, destination in zip(staged, resolved):
            os.replace(temporary, destination)
    finally:
        for temporary in staged:
            if temporary.exists():
                temporary.unlink()
