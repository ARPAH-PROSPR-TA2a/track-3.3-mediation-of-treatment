# Mediation Example

All participant identifiers, sample identifiers, demographic characteristics, clinical measurements, outcomes and omics measurements in these examples are simulated.

Run the example with the saved inputs from the Track 3.3 repository root.

```bash
Rscript mediation/Examples/run_mediation_example.R
```

## Reproduce the data

`generate_example_data.R` uses a fixed seed to generate the same 48 participants
and 60 proteins as the Track 1.1.1 example. Each participant has three visits,
with 12 participants in each treatment and sex group. The script simulates
a continuous outcome from the standardized change in `PROT_00001` at the first
follow-up, treatment, BMI and Gaussian noise.

Check the saved data without writing files.

```bash
Rscript mediation/Examples/generate_example_data.R --check
```

To regenerate the data, upstream estimates and mediation results, run

```bash
Rscript mediation/Examples/generate_example_data.R
Rscript mediation/Examples/generate_example_inputs.R
Rscript mediation/Examples/run_mediation_example.R
```

`generate_example_inputs.R` uses the sibling `../Track1.1.1` checkout by
default. Set `TRACK111_DIR` when it lives elsewhere:

```bash
TRACK111_DIR=/path/to/Track1.1.1 \
  Rscript mediation/Examples/generate_example_inputs.R
```

The committed input result objects let the final mediation example run without
the Track 1.1.1 checkout. The live input-generation test regenerates them in a
temporary directory and checks current upstream compatibility when that
checkout is available.

## Synthetic multi-arm example

The standalone example creates three treatment arms, fits joint alpha models,
then runs the common-beta OutcomeWAS model and passes its results into
mediation:

```bash
Rscript mediation/Examples/run_multiarm_example.R /tmp/fast_multiarm_mediation
```

The optional argument selects an output directory; without it the script uses
R's temporary directory. All data are simulated, and the script needs no
Track 1.1.1 checkout or production data. Its alpha fit demonstrates the same
joint active-versus-control contract rather than splitting the study into
separate two-group fits.

Inspect the preserved treatment contrasts and labels, the common beta reused
for each analyte's indirect effects, and the saved provenance. The products
`alpha_1 * beta` and `alpha_3 * beta` differ because the interventions have
different alpha effects. No treatment interactions or model-selection option
are needed; the outcome model is the same as in the binary example.
