# ATAC

::: bixverse.atac
    options:
      members: false
      show_root_heading: false
      show_root_toc_entry: false

Worked through in [Joint RNA and ATAC](../vignettes/atac_multiome.ipynb) and
[ATAC without RNA](../vignettes/atac_only.ipynb). The ATAC-only loaders,
`bv.io.load_atac_fragments` and `bv.io.load_atac_tenx`, are on the
[I/O page](io.md); the `SingleCellsAtac` class on the [core page](core.md).

## Adding the counts

::: bixverse.atac.add_atac_tenx
    options:
      heading_level: 3

::: bixverse.atac.add_atac_fragments
    options:
      heading_level: 3

::: bixverse.atac.AtacInfo
    options:
      heading_level: 3

## Barcodes and fragment files

::: bixverse.atac.barcode_fragment_counts
    options:
      heading_level: 3

::: bixverse.atac.read_cellranger_barcodes
    options:
      heading_level: 3

::: bixverse.atac.merge_fragments
    options:
      heading_level: 3

## QC and multiplets

::: bixverse.atac.fragment_qc
    options:
      heading_level: 3

::: bixverse.atac.fragment_profiles
    options:
      heading_level: 3

::: bixverse.atac.amulet
    options:
      heading_level: 3

## Peaks

::: bixverse.atac.call_peaks
    options:
      heading_level: 3

::: bixverse.atac.remove_blacklisted
    options:
      heading_level: 3

::: bixverse.atac.annotate_peaks
    options:
      heading_level: 3

## TF-IDF and LSI

::: bixverse.atac.run_tfidf
    options:
      heading_level: 3

::: bixverse.atac.find_top_features
    options:
      heading_level: 3

::: bixverse.atac.calculate_lsi
    options:
      heading_level: 3

::: bixverse.atac.get_lsi_depth_cor
    options:
      heading_level: 3

## Gene activity and links

::: bixverse.atac.gene_activity
    options:
      heading_level: 3

::: bixverse.atac.get_gene_activity
    options:
      heading_level: 3

::: bixverse.atac.peak_to_gene
    options:
      heading_level: 3

## Mapping and integration

::: bixverse.atac.project_lsi
    options:
      heading_level: 3

::: bixverse.atac.run_rlsi
    options:
      heading_level: 3
