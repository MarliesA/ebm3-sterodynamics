# ebm3-sterodynamics

This module is based on the [ebm3/sterodynamics](https://github.com/radical-collaboration/facts/tree/development/modules/ebm3/sterodynamics) module of [FACTS1](https://github.com/radical-collaboration/facts/tree/development/modules/ebm3/sterodynamics).

The workflow has two stages: train the CMIP6 ocean-dynamics pattern coefficients
once, then reuse the resulting NetCDF file for projections.

## Example

This application can run on emissions-projected climate data generated from the [fair2-climate](https://github.com/fact-sealevel/fair2-climate) module in the FACTS2 framework which is based on the Finite Amplitude Impulse Response (FaIR) v2 [model](https://docs.fairmodel.net/en/stable/intro.html).

### Setup

From your project root, create directories to hold input and output data and download the input data required to run this module.

```shell
mkdir -p ./data/input
# download data
curl -sL https://zenodo.org/records/16024082/files/tlm_sterodynamics_cmip6_ebm3_data.tgz | tar -zx -C ./data/input
curl -sL https://zenodo.org/records/11506798/files/ebm3_thermal_expansion_data.tgz | tar -zx -C ./data/input

#make dir for output data
mkdir -p ./data/output
```

>[!IMPORTANT]
> This module **requires** a `climate.nc` file that is the output of the FACTS2 [fair2-climate](https://github.com/fact-sealevel/fair2-climate) module, which is created outside of this prototype. See the example in that repository's README to run the module and create the output file. Before running this example, manually move the file into `./data/input` and ensure that the filename matches that passed to `--climate-data-file`. The climate file must contain at least the number of samples specified by `--nsamps`.

Build the container locally as described below before running the examples.

### Train the ocean-dynamics coefficients

Training requires the RFMIP forcing CSV, the CMIP6 three-layer EBM parameters
CSV and preprocessed ZOS files arranged by model under `cmip6/zos/<model>/`.
For each eligible model, matching historical, SSP1-2.6 and SSP5-8.5 files and
EBM parameters are required for the same variant. Each scenario file must
contain every year in the selected training period. All models must use the
same one-dimensional latitude and longitude grid. ZOS must already be detrended
and have its global ocean mean removed; the trainer does not perform those
preprocessing steps. ZOS values are assumed to be in metres.

The fit jointly uses SSP1-2.6 and SSP5-8.5 for **2020–2299 inclusive** by
default. `--start-year` and `--end-year` change the inclusive interval; the
training reference year remains **2010**. The interval must span at least
19 years and be within the RFMIP forcing years 1750–2500. Historical and
scenario times must be CF-decodable and include the reference and training
years. Ineligible models are reported; incompatible selected inputs produce
an error. The trainer fits an intercept and saves the three slopes for each
grid cell, using 19-year smoothed ZOS.

```shell
docker run --rm \
-v ./data/input:/mnt/data_in:ro \
-v ./data/output:/mnt/data_out \
--entrypoint ebm3-sterodynamics-train ebm3-sterodynamics \
--rfmip /mnt/data_in/ebm3_project_data/rfmip-radiative-forcing-annual-means-v4-0-0.csv \
--oceandynamics-params-file /mnt/data_in/ebm3_project_data/4xCO2_cummins_ebm3_cmip6.csv \
--zosdir /mnt/data_in/cmip6/zos/ \
--start-year 2020 \
--end-year 2299 \
--output /mnt/data_out/oceandynamics_coefficients.nc
```

The years are appended to the output name, giving
`oceandynamics_coefficients_2020_2299.nc` in this example. If the supplied
name already ends in the selected year suffix, the suffix is not repeated.
The file contains `coefficients(model, layer, lat, lon)` in m/K, with layers
`surface`, `intermediate`, and `deep`, model names, variants, ZOS source paths
and calibration metadata. Model order is deterministic. The paths in the
metadata describe inputs used at training time; archive those inputs alongside
the coefficient file if full reproducibility is needed.

### Run projections

Copy the trained coefficients into the input directory:

```shell
cp ./data/output/oceandynamics_coefficients_2020_2299.nc ./data/input/
```

Run the application in a container. The climate file must have exactly one
top-level scenario group; files with multiple groups are rejected.
No `--scenario` argument is needed. The group must contain
`surface_temperature(years, samples)` and
`deep_ocean_temperature(years, samples, layers)`, with two deep layers, the
requested projection years, the base year, and the 19 years centred on it.
The first `--nsamps` climate samples are used.

```shell
docker run --rm \
-v ./data/input:/mnt/data_in:ro \
-v ./data/output:/mnt/data_out \
ebm3-sterodynamics \
--nsamps 1000 \
--seed 1234 \
--pyear-start 2020 \
--pyear-end 2150 \
--pyear-step 10 \
--baseyear 2010 \
--location-file /mnt/data_in/location.lst \
--pipeline-id aaa \
--climate-data-file /mnt/data_in/climate_1000.nc \
--oceandynamics-coefficients-file /mnt/data_in/oceandynamics_coefficients_2020_2299.nc \
--coef-file /mnt/data_in/ebm3_project_data/scmpy3LM_RCMIP_CMIP6calpm_n18_expcoefs.nc \
--thermal-expansion-params-file /mnt/data_in/ebm3_project_data/calibrated_constrained_parameters.csv \
--output-gslr-file /mnt/data_out/gslr.nc \
--output-lslr-file /mnt/data_out/lslr.nc \
--output-lslr-quantile-file /mnt/data_out/lslr_quantile.nc
```

For global thermal expansion only, omit both local output options,
`--location-file` and `--oceandynamics-coefficients-file`. For local output,
all four are required. The projection base year defaults to 2010; other base
years are accepted with a warning because the coefficient training reference
remains 2010.

The pre-trained coefficients and model set do not change with projection years.
Applying coefficients outside their training interval is extrapolation. This
differs from the original module, whose fitting period and model selection
depended on the request. Model coefficients are sampled without replacement
when the number of samples does not exceed the number of fitted models, and
with replacement otherwise. At each location, if a selected model lacks valid
coefficients, it is replaced by a model with valid coefficients at that grid
cell, sampled with replacement. This can assign different models to the same
sample at different locations. Locations without any valid models remain
missing and generate a warning. A fixed seed and coefficient file reproduce the
same model selection. Thermal expansion retains the existing parameter
sampling convention, which assumes the climate samples and thermal parameters
are aligned.

## Features

Projection arguments:
```shell
Usage: ebm3-sterodynamics [OPTIONS]

Options:
  --nsamps INTEGER RANGE          Number of samples to generate
                                  [default: 20000; x>=1]
  --seed INTEGER                  Seed value for random number
                                  generator  [default: 1234]
  --pyear-start INTEGER RANGE     Projection year start  [default:
                                  2020; x>=2000]
  --pyear-end INTEGER RANGE       Projection year end  [default: 2100;
                                  x<=2300]
  --pyear-step INTEGER RANGE      Projection year step  [default: 10;
                                  x>=1]
  --baseyear INTEGER              Year to which projections are
                                  referenced  [default: 2010]
  --location-file FILE            Path to file that contains name, id,
                                  lat, and lon of points for
                                  localization
  --pipeline-id TEXT              Unique identifier for this instance
                                  of the module.
  --climate-data-file FILE        NetCDF file containing surface and
                                  deep ocean temperature data  [required]
  --oceandynamics-coefficients-file FILE
                                  Pre-trained ocean-dynamics coefficients
  --thermal-expansion-params-file FILE
                                  Full path to the calibrated
                                  constrained parameters file  [required]
  --coef-file FILE                Full path to expansion coefficient
                                  file  [required]
  --output-gslr-file FILE         Path to the output file for global
                                  sea-level rise  [required]
  --output-lslr-file FILE         Path to the initial local output file
  --output-lslr-quantile-file FILE
                                  Path to the initial local quantile
                                  file
  --help                          Show this message and exit.
```

See the current help documentation by passing the `--help` flag when running the application, for example:
```shell
docker run --rm ebm3-sterodynamics --help
docker run --rm --entrypoint ebm3-sterodynamics-train ebm3-sterodynamics --help
```

## Build the container locally
You can build the container with Docker by running the following command from the repository root:

```shell
docker build -t ebm3-sterodynamics .
```

## Results
This module writes a global SLR contribution projection NetCDF file. Optionally, it also writes projections of contribution to local relative sea level.

Each output file is a plain NetCDF file with the scenario recorded as a global
attribute. The global file contains thermal expansion; local
files contain thermal expansion plus dynamic sea level, in millimetres. The
quantile file contains the 1st, 5th, 17th, 50th, 83rd, 95th and 99th percentiles.
No mean is subtracted across the requested locations: an arbitrary location
selection is not a global ocean grid. Thermal expansion is centred on the
single base year; the dynamic component uses the 19-year mean centred on that
year, as in the original projection code.

## Tests

With the project dependencies installed:

```shell
python -m unittest discover -s tests -v
```

## Support
Source code is available online at https://github.com/fact-sealevel/ebm3-sterodynamics. This software is open source, available under the MIT license.

Please file issues in the issue tracker at https://github.com/fact-sealevel/ebm3-sterodynamics/issues.
