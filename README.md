# earthsciencekit

| | |
|:--|:-:|
| Package | [![PyPI version](https://badgen.net/pypi/v/earthsciencekit)](https://pypi.org/project/earthsciencekit/) [![Python versions](https://badgen.net/pypi/python/earthsciencekit)](https://pypi.org/project/earthsciencekit/) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23465493.svg)](https://doi.org/10.5281/zenodo.23465493) |
| Quality | [![License](https://img.shields.io/github/license/cpoli/earthsciencekit)](https://github.com/cpoli/earthsciencekit/blob/main/LICENSE) [![CI](https://github.com/cpoli/earthsciencekit/actions/workflows/ci.yml/badge.svg)](https://github.com/cpoli/earthsciencekit/actions/workflows/ci.yml) [![Coverage](https://badgen.net/badge/coverage/100%25/green)](#coverage) |
| Documentation | [![Docs](https://badgen.net/badge/docs/cpoli.github.io%2Fearthsciencekit/blue)](https://cpoli.github.io/earthsciencekit/) |
| Code style | [![Ruff](https://badgen.net/badge/code%20style/ruff/purple)](https://github.com/astral-sh/ruff) |
| Downloads | [![Downloads](https://static.pepy.tech/badge/earthsciencekit)](https://pepy.tech/project/earthsciencekit) [![Downloads/Month](https://static.pepy.tech/badge/earthsciencekit/month)](https://pepy.tech/project/earthsciencekit) |
| Community | [![GitHub Stars](https://img.shields.io/github/stars/cpoli/earthsciencekit)](https://github.com/cpoli/earthsciencekit) [![GitHub Forks](https://img.shields.io/github/forks/cpoli/earthsciencekit)](https://github.com/cpoli/earthsciencekit) [![Contributors](https://img.shields.io/github/contributors/cpoli/earthsciencekit)](https://github.com/cpoli/earthsciencekit/graphs/contributors) [![Last Commit](https://img.shields.io/github/last-commit/cpoli/earthsciencekit/main)](https://github.com/cpoli/earthsciencekit/commits/main) |
| Try it online | [![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/cpoli/earthsciencekit/blob/main/notebooks/quickstart.ipynb) [![JupyterLite](https://jupyterlite.rtfd.io/en/latest/_static/badge.svg)](https://cpoli.github.io/earthsciencekit/lite/lab/) |

**Inspectable Earth-system computations for learning and teaching.**
earthsciencekit is a Python toolkit for learning and teaching the Earth
sciences: plate tectonics and seismology, the atmosphere, climate and
oceans, geophysics and volcanology, hydrology, glaciers and landscapes. Its
323 models (305 algebraic equations and 18 sampled dynamic models) each
document their units, input bounds and applicability, dynamic results plot
and animate themselves, and each domain's docs walk through the field's
breakthroughs in historical order, more than 170 of them in all, each
linked to a gallery example that reproduces it.

![Stommel's wind-driven gyre, Rikitake's chaotic two-disc dynamo, and the IGRF-13 geomagnetic field with the South Atlantic Anomaly, all drawn with earthsciencekit](https://raw.githubusercontent.com/cpoli/earthsciencekit/main/docs/source/_static/images/readme_hero.png)

- **For students:** watch a gyre crowd into a western boundary current,
  flip a dynamo's polarity, draw down a well and settle a sand grain, in a
  few lines each.
- **For instructors:** ten domains, one consistent API, nearly 180 gallery
  examples (each downloadable as a notebook or runnable in the browser),
  and a model guide per domain with its equations, conventions and checks.
- **Honest about its limits:** every model states where it applies, and
  [Limitations](https://cpoli.github.io/earthsciencekit/limitations.html) lists what
  the models leave out.

Release 0.3.0 has the first nine domains; `geomorphology` is unreleased.

## Install

```bash
pip install earthsciencekit   # Python 3.10+
```

The only runtime dependencies are NumPy, SciPy and Matplotlib. For
development: `pip install -e ".[dev]"` (see [CONTRIBUTING.md](CONTRIBUTING.md)).

## Quick start

A one-box climate under a 4 W/m^2 forcing warms toward F / lambda:

```python
import numpy as np
from earthsciencekit.climate import simulate_one_box
from earthsciencekit.units import convert

time = convert(np.linspace(0, 100, 201), "year", "s")
result = simulate_one_box(4, 1.2, 2e8, time)  # forcing, restoring, heat capacity
print(result.summary())  # final anomaly 3.33 K
figure, axes = result.plot()
animation = result.animate(interval=40)
```

The [quickstart notebook](https://github.com/cpoli/earthsciencekit/blob/main/notebooks/quickstart.ipynb)
runs in Colab from the badge above, or in the browser with JupyterLite.

Conventions are the same everywhere: SI units unless an argument says
otherwise, latitude and angles in radians, and explicit conversions through
`earthsciencekit.units.convert`. Algebraic functions accept scalars and broadcast
arrays, and reject nonfinite values and inputs outside their physical
bounds. Sampled histories copy their arrays, keep their labels, and support
plots and animation export.

## Subpackages

Domain subpackages, each with runnable examples linked below:

- [`earthsciencekit.plate_tectonics`](https://cpoli.github.io/earthsciencekit/api/gallery/plate_tectonics/) -- Euler rotation, finite rotations and their composition, spreading, subduction, isostasy, flexure, convection, hotspots, cooling. 27 models.

  ![Sea-floor subsidence and heat flow with age, and the flexure of a plate under a load](https://raw.githubusercontent.com/cpoli/earthsciencekit/main/docs/source/_static/images/readme_plate_tectonics.png)

- [`earthsciencekit.seismology`](https://cpoli.github.io/earthsciencekit/api/gallery/seismology/) -- Elastic, surface and head waves, rays and travel times in a layered Earth, interfaces, magnitudes, pulses, rebound. 25 models.

  ![Refraction travel times, the Gutenberg-Richter law, and a damped oscillator](https://raw.githubusercontent.com/cpoli/earthsciencekit/main/docs/source/_static/images/readme_seismology.png)

- [`earthsciencekit.atmosphere`](https://cpoli.github.io/earthsciencekit/api/gallery/atmosphere/) -- Hydrostatics, dry and moist thermodynamics, condensation level, CAPE and CIN, humidity, stratification, rotation, Rossby waves, barotropic vorticity. 30 models.

  ![Saturation vapour pressure, a lifted parcel on a temperature-pressure diagram, and Rossby wave speeds](https://raw.githubusercontent.com/cpoli/earthsciencekit/main/docs/source/_static/images/readme_atmosphere.png)

- [`earthsciencekit.climate`](https://cpoli.github.io/earthsciencekit/api/gallery/climate/) -- Radiation, greenhouse layers, insolation, forcing, feedback, two-box response, diffusive energy balance, ice-albedo hysteresis, red noise, heat storage, carbon and sea level. 30 models.

  ![Snowball-Earth bistability, two-box warming, and daily insolation by latitude](https://raw.githubusercontent.com/cpoli/earthsciencekit/main/docs/source/_static/images/readme_climate.png)

- [`earthsciencekit.oceanography`](https://cpoli.github.io/earthsciencekit/api/gallery/oceanography/) -- Tides, trochoidal and dispersive waves, density, the 75-term TEOS-10 polynomial and cabbeling, dynamic method, Ekman spiral, gyres, two-box overturning, abyssal mixing. 25 models.

  ![The Ekman spiral, a Stommel gyre, and ocean-wave dispersion](https://raw.githubusercontent.com/cpoli/earthsciencekit/main/docs/source/_static/images/readme_oceanography.png)

- [`earthsciencekit.geophysics`](https://cpoli.github.io/earthsciencekit/api/gallery/geophysics/) -- Gravity anomalies, normal gravity and flattening, satellite J2, Stokes's geoid, dipole and Gauss coefficients, Schmidt harmonics and field synthesis, paleomagnetic poles, reversal anomalies, Love numbers, GRACE water, Rikitake dynamo. 33 models.

  ![The gravity anomaly of a buried sphere, the magnetic anomaly of a magnetized block, and the Rikitake attractor](https://raw.githubusercontent.com/cpoli/earthsciencekit/main/docs/source/_static/images/readme_geophysics.png)

- [`earthsciencekit.volcanology`](https://cpoli.github.io/earthsciencekit/api/gallery/volcanology/) -- Decay and radiometric ages, radiocarbon, Pb-Pb, concordia and isochron dating, Rayleigh and crystal fractionation, lattice strain, isotope thermometry, magma viscosity and ascent, diffusive bubble growth, Mogi inflation, plume and column heights, VEI. 28 models.

  ![U-Pb concordia, trace elements in a crystallizing melt, and an eruption column](https://raw.githubusercontent.com/cpoli/earthsciencekit/main/docs/source/_static/images/readme_volcanology.png)

- [`earthsciencekit.hydrology`](https://cpoli.github.io/earthsciencekit/api/gallery/hydrology/) -- Water balance, Darcy and Dupuit flow, Theis and Cooper-Jacob wells, steady and transient Richards, Green-Ampt and Horton infiltration, Chézy and Manning channels, unit hydrographs, Muskingum and kinematic-wave routing, degree-day snowmelt, Penman-Monteith evaporation, Horton's stream laws, TOPMODEL. 45 models.

  ![Theis drawdown, Nash unit hydrographs, and Muskingum routing](https://raw.githubusercontent.com/cpoli/earthsciencekit/main/docs/source/_static/images/readme_hydrology.png)

- [`earthsciencekit.glaciology`](https://cpoli.github.io/earthsciencekit/api/gallery/glaciology/) -- Glen's flow law, Forbes's viscous slab, Nye's plastic ice sheet and crevasses, Weertman sliding, shallow-ice and Vialov profiles, flowline glacier, mass balance, Stefan sea ice, glacial isostasy and Haskell rebound, ice-core dating, Herron-Langway firn and gas-age offset, positive-degree-day melt, Schoof grounding line. 43 models.

  ![Glen's flow law through an ice column, the Vialov ice-sheet profile, and firn densification](https://raw.githubusercontent.com/cpoli/earthsciencekit/main/docs/source/_static/images/readme_glaciology.png)

- [`earthsciencekit.geomorphology`](https://cpoli.github.io/earthsciencekit/api/gallery/geomorphology/) -- Stokes and Ferguson-Church settling, the Shields threshold, Rouse suspension, Meyer-Peter and Müller bedload, hillslope creep and fault scarps, soil production, stream power, graded and transient river profiles, chi, Hack, Flint and Strahler, hydraulic geometry, effective discharge, blown sand and dunes, cosmogenic erosion rates. 37 models. Not yet released.

  ![The Shields curve, a degrading fault scarp, and a river's long profile](https://raw.githubusercontent.com/cpoli/earthsciencekit/main/docs/source/_static/images/readme_geomorphology.png)

Shared infrastructure, used across the subpackages above rather than
standalone toolkits:

- `earthsciencekit.units` -- explicit unit conversion; nothing is converted implicitly.
- `earthsciencekit.constants` -- shared physical constants.
- `earthsciencekit.integrators` and `earthsciencekit.results` -- a validated ODE wrapper over
  `scipy.integrate.solve_ivp` and the `TimeSeries` result every dynamic
  model returns.

## Learn

- [History](https://cpoli.github.io/earthsciencekit/history/index.html): each domain's
  breakthroughs, dated and linked to the APIs, each with its own gallery
  example.
- Model guides: one per domain, with its equations, conventions and
  independent checks, for example
  [climate](https://cpoli.github.io/earthsciencekit/guides/climate.html).
- [Validation](https://cpoli.github.io/earthsciencekit/validation.html) and
  [Limitations](https://cpoli.github.io/earthsciencekit/limitations.html): the evidence
  behind each model, and where it stops applying.

## Design

earthsciencekit uses NumPy and SciPy for mature numerics and writes each
model as its governing expression, so the equation in the docstring is the
code that runs. Every algebraic model validates its inputs, runs under
strict floating-point error checks and rejects nonfinite results; every
docstring states the units, the applicability limit and the equation, with
a doctested example. Nothing evaluates formulas at runtime or touches the
network.

## Test

Tests live alongside each subpackage, at `earthsciencekit/<name>/tests/`, with
cross-cutting tests in `earthsciencekit/tests/`.

```bash
MPLBACKEND=Agg python -m pytest                       # everything
MPLBACKEND=Agg python -m pytest earthsciencekit/climate  # a single subpackage
python -m ruff check . && python -m ruff format --check .
python -m build
```

Tests include independent analytic solutions, conservation balances,
limiting cases and invalid-input contracts, and treat every warning as an
error. CI runs them on Python 3.10 and 3.15, and again on Python 3.10 at the
exact dependency floors. See [CONTRIBUTING.md](CONTRIBUTING.md) before
opening a PR.

### Coverage

```bash
MPLBACKEND=Agg python -m pytest -n auto --dist worksteal --cov=earthsciencekit --cov-report=term-missing
```

4173 tests, with 100% statement and branch coverage of production code
enforced, including validators and visualization; only test files are
omitted. Coverage measures execution, not physical applicability. Exact
release results are in [VERIFICATION.md](VERIFICATION.md).

## Docs

Built docs are hosted at <https://cpoli.github.io/earthsciencekit/>. To build locally:

```bash
pip install -e ".[docs]"
cd docs && make html
```

The build executes every gallery script and treats warnings as errors. The
README figures are regenerated with `python docs/make_readme_figure.py`.

## Related toolkits

earthsciencekit belongs to a family of Python toolkits for learning and teaching,
built the same way:

- [blockchainkit](https://github.com/cpoli/blockchainkit) -- cryptography, consensus and blockchain systems
- [chemistrykit](https://github.com/cpoli/chemistrykit) -- computational chemistry
- [cybersecuritykit](https://github.com/cpoli/cybersecuritykit) -- cybersecurity
- [engineeringkit](https://github.com/cpoli/engineeringkit) -- computational engineering
- [financialkit](https://github.com/cpoli/financialkit) -- quantitative finance
- [generativeaikit](https://github.com/cpoli/generativeaikit) -- language models and generative AI
- [mathematicskit](https://github.com/cpoli/mathematicskit) -- computational mathematics
- [physicskit](https://github.com/cpoli/physicskit) -- computational physics
- [tbkit](https://github.com/cpoli/tbkit) -- tight-binding models, band topology and quantum transport

## Citation

If you use earthsciencekit in your research, please cite it; see
[CITATION.cff](CITATION.cff). Each release is archived on Zenodo with its own
DOI; the DOI badge above links the latest release.

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md). Educational models should have
explicit equations, units, assumptions, independent benchmarks and an
executable example.

## License

MIT -- see [LICENSE](LICENSE).
