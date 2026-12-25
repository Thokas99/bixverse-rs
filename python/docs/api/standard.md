# One-call steps

![The steps of bixverse.standard in order, with what each writes or returns. Only load and filter_cells leave cells out.](../assets/standard.svg){ width="540" }

::: bixverse.standard
    options:
      members: false
      show_root_heading: false
      show_root_toc_entry: false

## Load and filter

::: bixverse.standard
    options:
      show_root_heading: false
      show_root_toc_entry: false
      heading_level: 3
      members:
        - load
        - qc
        - scrublet
        - filter_cells

## Embed and cluster

::: bixverse.standard
    options:
      show_root_heading: false
      show_root_toc_entry: false
      heading_level: 3
      members:
        - hvg
        - pca
        - neighbours
        - cluster
        - umap

## Differential testing

::: bixverse.standard
    options:
      show_root_heading: false
      show_root_toc_entry: false
      heading_level: 3
      members:
        - markers
        - pseudobulk_de
        - nebula
