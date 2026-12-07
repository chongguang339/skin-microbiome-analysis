# SourceTracker palm and cup files

The OTU count table supplies all sample IDs. P1–P8 are the eight palm sources. Cup samples are divided into GL, SS, PP and PU, with separate groups for three and nine contacts. Original suffixes such as `SS63-2` are part of the sample ID.

| Material | Three contacts | Nine contacts |
| --- | --- | --- |
| GL | `GL_3.tsv` | `GL_9.tsv` |
| SS | `SS_3.tsv` | `SS_9.tsv` |
| PP | `PP_3.tsv` | `PP_9.tsv` |
| PU | `PU_3.tsv` | `PU_9.tsv` |

Each file in `mappings/otu_table/` has 16 data rows. The eight palms are labeled `source`, followed by one cup per participant labeled `sink`. The `Env` value equals the corresponding `sample` ID on every row.

## Input files

`otu_counts_example.csv` contains six OTUs and all 72 sample columns from the supplied example. Each file in `example_inputs/` contains the same six OTU rows and only the 16 sample columns for the corresponding mapping, in mapping-file order. For study estimates, supply the full original integer OTU counts, with an `OTU` column followed by sample columns.

## Running the R script

Place the full count table at `otu_counts.csv` alongside `run_sourcetracker.R` and the official `SourceTracker.r` core (v1.0.1). This command fits each of the eight groups separately.

```sh
Rscript run_sourcetracker.R otu_counts.csv sourcetracker_proportions.csv mappings/otu_table
```

To select a single group, pass its mapping file. For example, the SS three-contact group uses these files.

```sh
Rscript run_sourcetracker.R example_inputs/SS_3_example.csv SS_3_proportions.csv mappings/otu_table/SS_3.tsv
```

The output contains one row per cup. P1–P8 and Unknown are estimated source fractions. The `paired_palm_fraction` column copies the fraction for the recorded handler.
