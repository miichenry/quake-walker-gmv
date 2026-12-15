# Quake Walker GMV

**Ground Motion Visualization for dense geophone arrays.** Watch seismic
waves from distant earthquakes walk across a dense nodal array.

![Python](https://img.shields.io/badge/python-3.9%2B-blue)
![License: GPL-3.0](https://img.shields.io/badge/license-GPL--3.0-blue)
![Code style: PEP 8](https://img.shields.io/badge/code%20style-PEP%208-orange)

<p align="center">
  <img src="docs/gmv_explainer.gif" alt="Animated walkthrough of the GMV method: earthquake location and ray path, instrument response removal, band-pass filtering and normalization, mapping amplitude to colour, and the final animated array map" width="800">
</p>

Quake Walker GMV turns continuous miniSEED recordings from a dense array of
SmartSolo IGU-16HR geophones (or any similar nodes) into an animation of the
recorded wavefield. Each station is a dot coloured by the vertical ground
velocity at that instant: red when the ground moves up, blue when it moves
down. Under the map, a reference waveform shows a moving time cursor and the
predicted phase arrivals.

This project is adapted from the IRIS
[GMV code](https://github.com/iris-edu/gmv) behind the EarthScope
[GMV data product](https://ds.iris.edu/ds/products/gmv/)
([Trabant et al., 2012](https://doi.org/10.1785/0220120032)). It reworks that code for
temporary dense deployments, where stations are a few hundred metres apart
rather than hundreds of kilometres. Like the original, it is distributed
under the GNU GPL v3.

## Contents

- [Features](#features)
- [How it works](#how-it-works)
- [Installation](#installation)
- [Quick start](#quick-start)
- [Configuration](#configuration)
- [Input data](#input-data)
- [Regenerating the README animation](#regenerating-the-readme-animation)
- [Contributing](#contributing)
- [Citation and references](#citation-and-references)
- [License](#license)

## Features

- Reads miniSEED and removes the instrument response from SAC PZ or RESP
  files. The format is detected automatically, and each serial-number
  prefix can have its own response file.
- Sets the time window automatically from TauP (iasp91) arrivals: it runs
  from just before P until after the Rayleigh wave (R1).
- Decimates in cascaded stages, applies a zero-phase band-pass and
  normalizes each trace, so stations of different gain can be compared.
- Draws a map with a topographic basemap, a great-circle path to the
  epicentre and a globe inset.
- Outputs MP4 (via ffmpeg) or GIF animations, or a single PNG snapshot at
  any time offset.
- `catalog.py` queries the USGS FDSN catalogue for events recorded during
  a deployment and writes a ready-to-run config for each one.

## How it works

| Step | What happens | Code |
| ---- | ------------ | ---- |
| 1 | Find the time window, from predicted P minus a margin to R1 plus a margin | `compute_time_window` |
| 2 | Read miniSEED for every station in the window, with a buffer for filter edge effects | `load_and_process_waveforms` |
| 3 | Remove the instrument response (poles and zeros) to get ground velocity | `remove_response_with_paz` |
| 4 | Decimate in stages of at most 16 each | `cascaded_decimate` |
| 5 | Apply a zero-phase band-pass (default 0.5–2 Hz) | ObsPy `Trace.filter` |
| 6 | Normalize each trace by its absolute maximum, giving values from −1 to +1 | `load_and_process_waveforms` |
| 7 | At each frame, colour every station by its amplitude and move the cursor | `create_animation` |

Playback speed is set by `realtime_factor`: for example, 10 means one second
of animation shows ten seconds of ground motion.

## Installation

Python 3.9 or newer is required.

```bash
git clone https://github.com/miichenry/quake-walker-gmv.git
cd quake-walker-gmv
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

Optional extras:

```bash
pip install contextily        # topographic basemap tiles
pip install imageio-ffmpeg    # MP4 export if ffmpeg is not on your PATH
```

## Quick start

```bash
# 1. Copy the example config and point it at your data
cp config/example_config.yaml config/my_event.yaml

# 2. Render the animation (GIF by default)
python gmv.py config/my_event.yaml

# MP4 instead of GIF
python gmv.py config/my_event.yaml --format mp4

# A single frame 800 s after the origin time
python gmv.py config/my_event.yaml --snapshot 800

# Custom output path (the extension is added automatically)
python gmv.py config/my_event.yaml --output output/my_event
```

To find events and generate configs for a whole deployment:

```bash
python catalog.py --start 2026-08-29 --end 2026-09-26 --minmag 5.5 \
    --plot --generate-configs
```

On a SLURM cluster, use `run_gmv.sh`:

```bash
sbatch run_gmv.sh config/my_event.yaml mp4
```

## Configuration

All settings live in one YAML file.
[`config/example_config.yaml`](config/example_config.yaml) is a complete,
commented template.

| Section | Purpose |
| ------- | ------- |
| `earthquake` | Epicentre, depth, magnitude, origin time (UTC) |
| `time_window` | Automatic window (`before_P`, `after_R1`) or a fixed one (`pre_event_seconds`, `post_event_seconds`) |
| `data` | miniSEED directories, station CSV and response files |
| `processing` | Channel, output units, pre-filter, decimation and band-pass settings |
| `animation` | Format, playback speed, frame rate, map extent, colour map, markers, reference station |

## Input data

**miniSEED files** are matched by station, channel and date:

```text
SS.<station>.SW.<channel>.<serial>.<YYYY.MM.DD>.*.miniseed
```

**Station CSV**, one row per station and channel:

```text
station,channel,longitude,latitude,elevation,serial_number
00001,DPZ,19.80,49.33,512,453000123
```

**Instrument response**: SAC pole-zero (`.pz`) or RESP files, matched by
the leading digits of each sensor's serial number. This lets 2 Hz and 5 Hz
SmartSolo nodes in the same array use the correct response:

```yaml
resp_files:
  "4530": responses/smartsolo_5Hz.pz
  "4236": responses/smartsolo_2Hz.pz
```

## Regenerating the README animation

The animation above is drawn from synthetic data by
[`docs/make_readme_gif.py`](docs/make_readme_gif.py). It needs `ffmpeg` on
your PATH:

```bash
python docs/make_readme_gif.py
```

## Contributing

Bug reports and pull requests are welcome. Please open an issue first to
discuss larger changes. Code follows [PEP 8](https://peps.python.org/pep-0008/)
and is checked with [Ruff](https://docs.astral.sh/ruff/). The settings are
in `pyproject.toml`:

```bash
pip install ruff
ruff check . && ruff format --check .
```

## Citation and references

If you use this tool in published work, please cite this repository and the
original GMV product:

- Trabant, C., Hutko, A. R., Bahavar, M., Karstens, R., Ahern, T., &
  Aster, R. (2012). Data products at the IRIS DMC: Stepping stones for
  research and other applications. *Seismological Research Letters*,
  83(5), 846–854. https://doi.org/10.1785/0220120032
- IRIS GMV source code: https://github.com/iris-edu/gmv
  (doi:10.17611/dp/gmv.code.1)
- EarthScope GMV product: https://ds.iris.edu/ds/products/gmv/

## License

This program is free software: you can redistribute it and/or modify it
under the terms of the [GNU General Public License v3.0](LICENSE).

- Copyright © 2026 Michail Henry (adaptation for dense geophone arrays)
- Copyright © 2020 IRIS (Incorporated Research Institutions for
  Seismology), original [GMV code](https://github.com/iris-edu/gmv)

This program is distributed in the hope that it will be useful, but
WITHOUT ANY WARRANTY; see the GNU General Public License for details.
