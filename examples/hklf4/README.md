# 5-Bromo-1,3,4-thiadiazol-2-amine

Batirbay Torambetov et al., Acta Crystallographica E 82 (2026), DOI [10.1107/S2056989026005335](https://doi.org/10.1107/S2056989026005335), YZ2080, PMC13239017.

The 1,012 signed measured intensities and uncertainties were transcribed from the [deposited structure factors](https://pmc-oa-opendata.s3.amazonaws.com/PMC13239017.1/e-82-00732-Isup2.hkl). Cell, composition, space group, Z and wavelength come from the [CIF](https://pmc-oa-opendata.s3.amazonaws.com/PMC13239017.1/e-82-00732-sup1.cif). The example HKL contains neither phases nor calculated structure factors. Please cite the paper when using these data.

Ariadne Do generated the seven non-hydrogen sites in model.cif by Patterson search. To start from intensities alone, run the following from this directory with a fresh output path.

```sh
ariadne-do solve data.hkl --meta experiment.json --phasing patterson --out-dir solved
ariadne-do solve data.hkl --meta experiment.json --phasing patterson --holdout 0.10 --seed 1729 --out-dir held-out
```

The second command reserves reflection families before the position search. Reusing model.cif instead would start with positions estimated from the complete set.
