# One-call steps

<picture>
  <source media="(max-width: 600px)" srcset="../../assets/standard-phone.svg">
  <img src="../../assets/standard.svg" alt="What each bixverse.standard call does to the cells: load, clean, map and compare.">
</picture>

::: bixverse.standard
    options:
      members: false
      show_root_heading: false
      show_root_toc_entry: false

<picture>
  <source media="(max-width: 600px)" srcset="../../assets/standard-results-phone.svg">
  <img src="../../assets/standard-results.svg" alt="How bixverse.standard sits on Rust, where each call puts its result, and the argument names the calls share.">
</picture>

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
