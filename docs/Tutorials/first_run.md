# First run tutorial

This tutorial runs the runaway greenhouse example that ships with JANUS. By the
end you will have a plot of outgoing longwave radiation (OLR) against surface
temperature for a pure steam atmosphere. The plot compares the JANUS curve with
4 curves from published papers.

!!! info "Prerequisites"
    Complete the [installation](../How-to/installation.md) steps first. You will also need
    the `mors` stellar evolution package and `toml`:

    ```bash
    pip install -r examples/requirements.txt
    ```

## 1. What the example does

`examples/demo_runaway_greenhouse.py` sets a pure H₂O atmosphere
to 20 surface temperatures from 200 K to 2800 K. At each temperature it computes the OLR with the full JANUS pipeline
(moist pseudoadiabat + SOCRATES radiative transfer). The result is the classic **runaway greenhouse curve**.
The plot compares it with 4 published curves, each digitized from a figure:

- Kopparapu et al. (2013)[^cite-kopparapu2013], Goldblatt et al. (2013)[^cite-goldblatt2013] and Hamano et al. (2015)[^cite-hamano2015]:
  all 3 are digitized from Fig. 12a of Hamano et al. (2015).
- Selsis et al. (2023)[^cite-selsis2023]: the fully convective curve (dash-dot line) of their Fig. 2.

The water inventory corresponds to 300 bar (`P_surf`). If the vapour would be supersaturated at the surface, JANUS reduces the gas pressure to the saturation pressure and removes the excess water. Fig. 12 of Hamano et al. (2015) is for 260 bar, and Fig. 2 of Selsis et al. (2023) for 270 bar above the critical temperature of water.

The data files are in `src/janus/data/comparison_data/`.

## 2. Run it

From the root of the JANUS checkout, run the example in a new directory. The script creates `output/` and stops if that path already exists.

```bash
mkdir runaway && (cd runaway && python ../examples/demo_runaway_greenhouse.py)
```

The run takes a few minutes, since each of the 20 surface temperatures calls SOCRATES
twice. You should see progress logged to the terminal:

```
INFO - Start
INFO - Running JANUS...
INFO - T_surf = 200 K
...
INFO - T_surf = 2800 K
INFO - Making plot
INFO - Done!
```

The script writes the plot to `runaway/output/`:

```
runaway/output/runaway_demo.pdf
runaway/output/runaway_demo.png
```

---

## 3. Understanding the output

The plot shows OLR as a function of surface temperature.

**The plateau**: OLR barely changes between ~350 K and ~1600 K, staying near
277 W m⁻². This is the **Simpson-Nakajima radiation limit**: the photosphere
is trapped within the saturated water vapour region, so increasing the surface
temperature barely changes the emitting temperature. Compare this limit with the
globally averaged **absorbed** stellar flux. The incident flux alone cannot tell
you whether an ocean evaporates.

**The steep rise** above about 1800 K occurs as the saturated region retreats
to higher altitudes. Radiation from hotter layers escapes through spectral
windows, so OLR rises steeply.

**The JANUS curve** sits close to the curves of Hamano et al. (2015) and Selsis et al. (2023) on the plateau.
At 1705.3 K the test pins the JANUS value at 279.0 W m⁻², and linear interpolation of the data files gives 278.8 W m⁻² (Hamano) and 274.3 W m⁻² (Selsis).
Where the OLR rises again, the published curves separate: at 2200 K they give 416 W m⁻² (Hamano) and 604 W m⁻² (Selsis).
The curve of Hamano et al. (2015) also lies apart from that of Goldblatt et al. (2013) in this part.
Hamano et al. (2015) discuss this gap with their Fig. 12.
They name differences in the treatment of the water vapour continuum absorption as its probable cause.
The curve of Selsis et al. (2023) uses fully convective temperature profiles; the other curves of their Fig. 2, which are not plotted here, use self-consistent profiles and depend on the host star.

## 4. The other example

`examples/demo_instellation.py` increases the orbital distance from 0.3 to
1.4 au. The planet receives less stellar radiation as it moves farther from
the star. Run the command from the checkout root. Give this example its own
directory because it also stops if `output/` exists.

```console
mkdir instellation && (cd instellation && python ../examples/demo_instellation.py)
```

## 5. Next steps

- Modify `vol_mixing` in the script to add a CO₂ or N₂ background gas and see
  how it shifts the radiation limit
- Change `mean_distance` in the config located at [src/janus/data/tests/config_runaway](https://github.com/FormingWorlds/JANUS/blob/main/src/janus/data/tests/config_runaway.toml) to move the planet closer or further
  from its star
- See the [physical model overview](../Explanations/model.md) for the equations
  behind the pseudoadiabat and radiative transfer

[^cite-kopparapu2013]: R. K. Kopparapu, R. Ramirez, J. F. Kasting, V. Eymet, T. D. Robinson, S. Mahadevan, R. C. Terrien, S. Domagal-Goldman, V. Meadows, R. Deshpande, *[Habitable Zones around Main-sequence Stars: New Estimates](https://doi.org/10.1088/0004-637X/765/2/131)*, The Astrophysical Journal, 765, 131, 2013. [SciX](https://scixplorer.org/abs/2013ApJ...765..131K/abstract).

[^cite-goldblatt2013]: C. Goldblatt, T. D. Robinson, K. J. Zahnle, D. Crisp, *[Low simulated radiation limit for runaway greenhouse climates](https://doi.org/10.1038/ngeo1892)*, Nature Geoscience, 6, 661-667, 2013. [SciX](https://scixplorer.org/abs/2013NatGe...6..661G/abstract).

[^cite-hamano2015]: K. Hamano, H. Kawahara, Y. Abe, M. Onishi, G. L. Hashimoto, *[Lifetime and Spectral Evolution of a Magma Ocean with a Steam Atmosphere: Its Detectability by Future Direct Imaging](https://doi.org/10.1088/0004-637X/806/2/216)*, The Astrophysical Journal, 806, 216, 2015. [SciX](https://scixplorer.org/abs/2015ApJ...806..216H/abstract).

[^cite-selsis2023]: F. Selsis, J. Leconte, M. Turbet, G. Chaverot, É. Bolmont, *[A cool runaway greenhouse without surface magma ocean](https://doi.org/10.1038/s41586-023-06258-3)*, Nature, 620, 287-291, 2023. [SciX](https://scixplorer.org/abs/2023Natur.620..287S/abstract).
