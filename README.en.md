# Ariadne Do 0.3.0

**English** · [简体中文](README.md)

Ariadne Do processes single-crystal diffraction data, solves structures, jointly refines twinned crystals, and helps you review checkCIF alerts. One Rust executable provides a command-line interface (CLI), an interactive terminal workbench (TUI), and a Model Context Protocol (MCP) server over stdio.

Ariadne Do uses the AriadneXL structure and observation models by default. It supports CIF, SHELX INS/RES, HKLF 4 and 5, FCF, MTZ, XDS ASCII, and Scalepack.

[Download v0.3.0](https://github.com/Tongji-SESE-GuLab/Ariadne-Do/releases/tag/v0.3.0) · [macOS · Apple Silicon](https://github.com/Tongji-SESE-GuLab/Ariadne-Do/releases/download/v0.3.0/ariadne-do-0.3.0-macos-arm64.zip) · [Linux · CUDA](https://github.com/Tongji-SESE-GuLab/Ariadne-Do/releases/download/v0.3.0/ariadne-do-0.3.0-linux-x86_64-cuda.tar.gz) · [Source code](https://github.com/Tongji-SESE-GuLab/Ariadne-Do/releases/download/v0.3.0/ariadne-do-0.3.0-source.tar.gz) · [MCP guide](agent.md)

![Ariadne Do terminal workbench home screen](docs/screens/home.png)

[Home](docs/screens/home.png) · [80×24](docs/screens/small.png) · [Compact view](docs/screens/thin.png) · [Unit cell projection](docs/screens/summary.png) · [Alert review](docs/screens/review.png)

## Install and open a structure

Download and extract the archive for your platform. The macOS build runs on Apple Silicon and uses Accelerate. The Linux x86-64 build targets NVIDIA `sm_86` GPUs and requires glibc 2.39 or later, OpenBLAS, libmvec, CUDA 12, cuBLAS 12, and cuSOLVER 11. For other configurations, see the [build guide](docs/BUILD.md).

On macOS, double-click `Ariadne Do.command` to browse the bundled examples. To install the program and open the NaCl example, run these commands from the extracted directory.

```sh
./install.sh
A="$HOME/CrystallographyPrograms/ariadne-do"
DO="$A/bin/ariadne-do"
"$DO" tui "$A/examples/NaCl.cif"
```

The installer creates a command link at `~/.local/bin/ariadne-do` and saves any previous installation in a timestamped directory. You can also run `bin/ariadne-do` directly or choose a different location with `./install.sh --prefix "$HOME/apps/ariadne-do" --no-link`.

Run `ariadne-do` from any project directory to open the home screen. Use `ariadne-do tui model.cif` to open a structure directly.

## Navigate the terminal workbench

| View | Keyboard shortcuts |
|---|---|
| Home | Use `↑` and `↓` to select an item, `Enter` to open it, `p` to type or paste a path, `o` to browse directories, and `Backspace` to go up one level. |
| All views | Press `h` for home, `1`–`9` or `Tab` to change views, `/` to search, `?` for help, and `q` to quit. |
| Structure summary | Press `Space` to cycle through the oblique view and projections along the a, b, and c axes. Press `t` to switch between the direct and reciprocal cells. |
| Alerts | Filter by level with `A`, `B`, `C`, or `G`. Press `0` to show all levels, `u` to group alerts by issue, `w` to write a response, and `e` to export. |
| Datasets | Press `9` to open the view. Use `Space` to select additional datasets, `y` to compare intensities, `l` to scale and merge, and `p` to export. |
| Calculations | Press `:` to open the command bar and enter `view -o "structure 3D.html"` to create an offline structure viewer. |

Responses stay in the current session until you export them. Before quitting, press `e` and enter a new directory name to save the full report. When you launch the app by double-clicking, relative output paths start in your home directory.

Set `ARIADNE_TUI_COLORS=256` or `ARIADNE_TUI_COLORS=truecolor` to select a color mode. To save a snapshot, pass `home`, `summary`, `alerts`, or a page number to `--tui-page`. HTML snapshots preserve the characters and colors visible in the terminal and support offline zooming in a browser.

```sh
ariadne-do tui "$A/examples" --snapshot --term-size 124x36 -o home.html
ariadne-do tui review/report.json --tui-page alerts --snapshot --term-size 132x32 -o alerts.html
```

## Check a structure and prepare a report

```sh
ariadne-do check model.cif --fcf data.fcf --mode experiment --deep --json
ariadne-do report model.cif --fcf data.fcf --mode experiment --deep --out-dir review
ariadne-do read checkcif.html --out-dir original
ariadne-do catalog PLAT232_ALERT_2_B --pretty
```

Open `review/report.html` to filter alerts and write a response to each one. The `report.json` and `alerts.csv` files retain every occurrence of each alert. Use `responses.json` to continue editing and `reply.cif` for Validation Response Form (VRF) entries. Add `--pdf` to generate a PDF with a local installation of Chrome or Chromium.

The exit code is `0` when no alert meets the selected threshold, `1` when an alert meets it, and `2` when input processing or a calculation fails. For batch processing, `--fail-on none` keeps all findings in the report and lets the job continue when it encounters alerts.

| Goal | Options |
|---|---|
| Check the model using the original numerical precision and periodic connectivity | `--rules scientific` (default) |
| Compare results with current PLATON conventions | `--rules current --mode experiment --deep` |
| Review a published structure using the rules for a particular date | `--rules archive --as-of 2012-06`. Omit `--as-of` to use the publication metadata. |
| Use the original IUCr report as the reference and list differences from local results | `--engine checkcif --reference checkcif.html --rules archive` |
| Run a locally installed copy of PLATON | `--engine platon` |

```sh
ariadne-do report model.cif --fcf data.fcf --mode experiment --deep \
  --engine checkcif --reference checkcif.html --rules archive --out-dir reconciled
ariadne-do review model.cif --fcf data.fcf --mode experiment --deep --pretty
ariadne-do read checkcif.html --responses responses.json --format vrf -o reply.cif
```

Routine checks and report imports run locally. The command `ariadne-do official model.cif --submit` sends the specified CIF to the IUCr. Keep the original HTML report and its date when citing the IUCr results.

## Prepare AriadneXL input and refine a twin

```sh
ariadne-do inspect model.cif --hkl data.hkl --json
ariadne-do prepare model.cif --hkl data.hkl --out-dir xl-input
ariadne-do prepare model.res --hkl data.hkl --target shelx --out-dir shelx-copy
ariadne-do refine model.cif --hkl data.hkl --out-dir fit
ariadne-do evidence fit --topic review --json
```

Given a structure and reflection data, `prepare` writes `model.cif`, `model.json`, `experiment.json`, `request.json`, and the observations. For HKLF 5, `observations.json` links each measured total intensity to the contributions from its twin domains. Use `--shelx-controls` to translate SHELX constraints and restraints. The output records how Ariadne Do handled each instruction.

The following example uses a published nickel complex. Both twin domains share one structural model. Ariadne Do jointly refines the atomic coordinates, displacement parameters, and domain fractions.

```sh
D="$HOME/CrystallographyPrograms/ariadne-do/examples/hklf5"
ariadne-do refine "$D/model.cif" --hkl "$D/overlap.hkl" --hklf 5 \
  --same-phase --domain-fractions 0.58962,0.41038 --refine-fractions \
  --joint-backend cpu --out-dir nickel-fit
ariadne-do evidence nickel-fit --topic observations --group 813 --pretty
ariadne-do tui nickel-fit
```

On Linux with an NVIDIA GPU, select `--joint-backend cuda` or `--joint-backend cuda-mixed`. The `auto` setting chooses a backend based on the problem size and the current session. Use `--same-phase` when the domains share the same structural model. If you change the weights or starting values, check the rank of the refinement system, the standard uncertainties of the domain fractions, the residuals, and the independent reflection families for each run.

## Process reflections and analyze symmetry and geometry

```sh
ariadne-do xprep data.mtz --columns I,SIGI --merge -o merged.hkl
ariadne-do xprep XDS_ASCII.HKL --merge -o merged.mtz
ariadne-do reduce data.hkl --meta experiment.json --pretty
ariadne-do newsym model.cif --sg auto --hkl data.hkl --out-dir projected
ariadne-do geometry model.cif --hbond-ha 2.7 --hbond-da 3.5 --hbond-angle 120 \
  --normalize-dh N=1.015,O=0.983 --json
ariadne-do coordination model.cif --full --json
ariadne-do void model.cif --probe 1.2 --grid 0.2 --json
ariadne-do view model.cif --format html -o crystal.html
```

The hydrogen-bond search adjusts donor–hydrogen (D–H) distances in a local coordinate frame. The output includes the original geometry and the normalized hydrogen positions. The input coordinates remain unchanged.

## Start the MCP server

```sh
ariadne-do mcp --root "$PWD"
ariadne-do mcp --root "$PWD" --agent --allow-write
```

Choose one command to start the server on demand. The first opens a read-only session. The second uses `--agent` for a shorter tool list and `--allow-write` to let the server create job directories and write reports. See the [MCP guide](agent.md) for configuration examples.

### Further reading

- [Project goals and deliverables](docs/GOALS.md)
- [602 alert codes, source references, and historical comparisons](docs/alert-coverage.csv)
- [PLATON and XPREP workflow equivalents](docs/CAPABILITIES.md)
- [Validation methods, development records, and timings](docs/RESULTS.md)
- [Build instructions and platform dependencies](docs/BUILD.md)
- [Twin refinement example and data sources](examples/hklf5/README.md)
- [Licenses and third-party data](THIRD_PARTY.md)
