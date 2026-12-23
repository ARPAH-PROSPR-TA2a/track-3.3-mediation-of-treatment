# OutcomeWAS examples

All participant identifiers, sample identifiers, demographic characteristics, clinical measurements, outcomes and omics measurements in these examples are simulated.

The two-arm examples share 197 participants and 573 samples. Every participant
has a baseline visit and at least one follow-up. Each panel has 30 analytes.
The first analyte in each panel shares a simulated signal with the outcome.
The DNAm example uses public probe names so the pipeline can demonstrate
filtering. The small panel triggers expected warnings about absent probes.

Run these commands from the repository root to rebuild the inputs, results,
reports and figures. The generator uses seed `33031` and reads only the two
bundled probe lists in `outcomewas/Data/`.

```bash
Rscript outcomewas/Examples/generate_example_data.R
Rscript outcomewas/Examples/run_DNAm_example.R
Rscript outcomewas/Examples/run_proteomics_example.R
Rscript outcomewas/Examples/run_metabolomics_example.R
```

To verify the four saved inputs without writing files, run
`Rscript outcomewas/Examples/generate_example_data.R --check`.

The separate three-arm example generates its own inputs. Run
`Rscript outcomewas/Examples/run_multiarm_example.R` and optionally pass an
output directory to retain the results after the R session ends.
