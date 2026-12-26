# First run tutorial

This tutorial runs the runaway greenhouse example that ships with JANUS. By the
end you will have a plot of outgoing longwave radiation (OLR) against surface
temperature for a pure steam atmosphere. The plot compares the JANUS curve with
4 curves from published papers.

!!! info "Prerequisites"
    Complete the [standalone installation](../How-to/installation.md). The `develop` extra includes the MORS stellar evolution package. JANUS already depends on `toml`. Both examples need SOCRATES, the Oak spectral file and solar spectrum. MORS also fetches the Baraffe evolution tracks.

## 1. What the example does

`examples/demo_runaway_greenhouse.py` sets a pure H₂O atmosphere
to 20 surface temperatures from 200 K to 2800 K. At each temperature it computes the OLR with a moist temperature profile and SOCRATES radiative transfer. The result is the classic **runaway greenhouse curve**.

A runaway greenhouse can occur when a planet absorbs more stellar energy than its atmosphere can radiate to space. This example prescribes the surface temperatures. It does not predict the orbital distance at which a runaway starts.

The plot compares the JANUS curve with 4 published curves, each digitised from a figure.

- Kopparapu et al. (2013)[^cite-kopparapu2013], Goldblatt et al. (2013)[^cite-goldblatt2013] and Hamano et al. (2015)[^cite-hamano2015]:
  all 3 are digitised from Fig. 12a of Hamano et al. (2015).
- Selsis et al. (2023)[^cite-selsis2023]: the fully convective curve (dash-dot line) of their Fig. 2.

The JANUS run uses a surface pressure of 300 bar (`P_surf` in the config). Fig. 12 of Hamano et al. (2015) is for 260 bar, and Fig. 2 of Selsis et al. (2023) for 270 bar above the critical temperature of water.

The data files are in `src/janus/data/comparison_data/`.

## 2. Run it

!!! warning "Save your output"
    Each example deletes the existing `output/` directory in the current folder before it starts. Copy any results you need elsewhere before either run.

From the root of the JANUS repository, run

```bash
python examples/demo_runaway_greenhouse.py
```

The script reports each surface temperature in the terminal. Open `output/runaway_demo.pdf` or `output/runaway_demo.png`. The horizontal axis stops at 2700 K and the vertical axis at 500 W/m². The final calculation at 2800 K lies outside the plot.

## 3. Understanding the output

The horizontal axis gives surface temperature. The vertical axis gives the thermal flux that escapes at the top of the atmosphere.

**The plateau.** As the surface warms, the outgoing flux changes little over a broad temperature range. Much of the radiation escapes from cooler layers where water condenses. The temperature of these layers changes less than the surface temperature. This is the Simpson-Nakajima radiation limit.

**The rise.** At higher surface temperatures the outgoing flux rises steeply. The temperature at the surface alone cannot tell you whether water still condenses higher in the atmosphere.

**Comparison with published curves.** The [regression test](../Validation/solve_pt.md) uses a stored JANUS value of 279.0 W/m² at the sampled temperature of 1705.3 K. Linear interpolation of the comparison files gives 278.8 W/m² for Hamano et al. (2015) and 274.3 W/m² for Selsis et al. (2023).
At 2200 K the curves separate. Interpolation in the comparison files gives about 420 W/m² for Hamano and 604 W/m² for Selsis. The Selsis value exceeds the vertical limit of the plot.
The curve of Hamano et al. (2015) also lies apart from that of Goldblatt et al. (2013) in this part.
Hamano et al. (2015) discuss this gap with their Fig. 12.
They name differences in the treatment of the water vapour continuum absorption as its probable cause.
The curve of Selsis et al. (2023) uses fully convective temperature profiles. Their other curves use self-consistent profiles and depend on the host star. The example omits them.

## 4. Change the orbital distance

`examples/demo_instellation.py` moves the planet from 0.3 to 1.4 astronomical units (au) in seven samples. The incoming stellar flux decreases as the planet moves outwards. For each orbit, `MCPA_CBL` solves for the surface temperature of a steam atmosphere above a 3000 K magma ocean. The surface pressure is 280 bar.

!!! warning "Keep the first plot"
    Save the runaway greenhouse plot outside `output/` before you continue. This command deletes that directory.

```bash
python examples/demo_instellation.py
```

Open `output/inst_3000K.pdf` for the summary and `output/data_3000K.csv` for the fluxes and temperatures. Each distance has a temperature plot and a netCDF column. For example, the first pair is `profile0.30AU.jpg` and `profile0.30AU.nc` under `output/`.

## 5. Next steps

- Change `vol_mixing` in `examples/demo_runaway_greenhouse.py` to add CO₂ or N₂. JANUS normalises the mole fractions. Save the first plot outside `output/` before you repeat the run, then compare the curves.
- To sample different orbital distances, edit the endpoints of `r_arr` in `examples/demo_instellation.py`. Keep seven samples because the loop runs seven times.

In the greenhouse example, `mean_distance` in [config_runaway.toml](https://github.com/FormingWorlds/JANUS/blob/main/src/janus/data/tests/config_runaway.toml) sets the incident stellar flux. A larger distance reduces the incident flux. The plot shows the upward thermal flux at the top of the atmosphere for prescribed surface temperatures.
- See the [physical model](../Explanations/model.md) for the equations.

[^cite-kopparapu2013]: R. K. Kopparapu, R. Ramirez, J. F. Kasting, V. Eymet, T. D. Robinson, S. Mahadevan, R. C. Terrien, S. Domagal-Goldman, V. Meadows, R. Deshpande, *[Habitable Zones around Main-sequence Stars: New Estimates](https://doi.org/10.1088/0004-637X/765/2/131)*, The Astrophysical Journal, 765, 131, 2013. [SciX](https://scixplorer.org/abs/2013ApJ...765..131K/abstract).

[^cite-goldblatt2013]: C. Goldblatt, T. D. Robinson, K. J. Zahnle, D. Crisp, *[Low simulated radiation limit for runaway greenhouse climates](https://doi.org/10.1038/ngeo1892)*, Nature Geoscience, 6, 661-667, 2013. [SciX](https://scixplorer.org/abs/2013NatGe...6..661G/abstract).

[^cite-hamano2015]: K. Hamano, H. Kawahara, Y. Abe, M. Onishi, G. L. Hashimoto, *[Lifetime and Spectral Evolution of a Magma Ocean with a Steam Atmosphere: Its Detectability by Future Direct Imaging](https://doi.org/10.1088/0004-637X/806/2/216)*, The Astrophysical Journal, 806, 216, 2015. [SciX](https://scixplorer.org/abs/2015ApJ...806..216H/abstract).

[^cite-selsis2023]: F. Selsis, J. Leconte, M. Turbet, G. Chaverot, É. Bolmont, *[A cool runaway greenhouse without surface magma ocean](https://doi.org/10.1038/s41586-023-06258-3)*, Nature, 620, 287-291, 2023. [SciX](https://scixplorer.org/abs/2023Natur.620..287S/abstract).
