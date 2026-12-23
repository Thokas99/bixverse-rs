# SEACells

SEACells groups similar cells into metacells by kernel archetypal analysis.
bixverse runs it on the CPU (`bixverse`) and on the GPU (`bixverse-gpu`).

!!! quote "Cite"
    Persad S, Choo ZN, Dien C, *et al.* SEACells infers transcriptional and
    epigenomic cellular states from single-cell genomics data.
    *Nat Biotechnol* **41**, 1746-1757 (2023).
    [doi:10.1038/s41587-023-01716-9](https://doi.org/10.1038/s41587-023-01716-9).
    [Original implementation](https://github.com/dpeerlab/SEACells).

## The method

Single-cell counts are sparse. Summing them over a whole cluster helps, but it
hides the differences between the cell states inside that cluster. A metacell
is a much smaller group of very similar cells, whose counts are added together.

SEACells builds a kernel `K` that measures how similar neighbouring cells are
in an embedding. The kernel is Gaussian, with a width set for each cell from
the distance to its median neighbour. Archetypal analysis then approximates
`K` as `K·B·A`: `B` builds each archetype from real cells, and `A` writes each
cell as a weighted mix of archetypes. The two are updated in turn with the
Frank-Wolfe algorithm, and each cell joins the archetype with its largest
weight.

``` mermaid
flowchart LR
  A[Embedding] --> B[kNN graph] --> C[Adaptive Gaussian kernel]
  C --> D[Archetypal analysis] --> E[One archetype per cell] --> F[Summed counts]
```

## In bixverse

The fit runs in Rust. A cached neighbour graph is reused; `k` (default 25)
applies when the graph is rebuilt. Where the archetypes start depends on size:

| Case | Starting archetypes |
|---|---|
| `n_landmarks` set | Spread along diffusion components extended from landmark cells (Nyström) |
| Otherwise, up to `greedy_threshold` cells (default 20,000) | Spread along diffusion components, topped up by greedy column selection |
| Otherwise, more cells than that | Drawn at random |

Very small weights are dropped during the updates (`pruning`, on by default).
Archetypes that end up with no cells are removed, so you can get slightly fewer
metacells than you asked for.

## Input and output

| | Contents |
|---|---|
| Input | A `SingleCells` object with PCA or another embedding, and `n_sea_cells` |
| Output | A `MetaCells` object: summed raw counts, a normalised layer, and the member cells of each metacell |
| Diagnostics | `rss` per iteration, the archetype cells, and whether the fit converged |

## Example

`sc` is a `SingleCells` object with PCA and a neighbour graph already computed.

```python
params = bv.params.SeacellsParams(
    n_sea_cells=250, min_iter=10, convergence_epsilon=0.001
)
seacells = bv.metacells.generate_seacells(sc, params)
seacells
```

```text
MetaCells(
  method=seacell, merged=False,
  meta_cells=250, genes=12464,
  cells_aggregated=6881, source_obs_rows=6881,
  hvg=False, pca=False, embeddings=none,
  knn=False, graph=False, residuals=False,
  stale=none
)
```

For the GPU, call `bixverse_gpu.metacells.generate_seacells` with the same
arguments.

![Histogram of the number of cells in each SEACells metacell](figures/seacells_cells_per_metacell.png){ width="480" }

Cells per metacell in the example above (CD34+ cells).

![UMAP of the 250 SEACells metacells coloured by Leiden cluster](figures/seacells_umap.png){ width="480" }

The 250 metacells on their own UMAP, coloured by Leiden cluster.

## How it compares

The [meta cells vignette](../vignettes/meta_cells.ipynb) runs four methods on
the same CD34+ cells. SEACells puts about half of its metacells in low-density
regions of the data, against about 40% for SuperCell and under a quarter for
hdWGCNA-style and MetaCells2. Its separation is close to SuperCell's, and its
mean compactness is higher (worse) than that of SuperCell and hdWGCNA-style.
This is one data set, not a benchmark.

![Stacked bars of the share of metacells in high, mid and low density regions for four methods](figures/seacells_density.png){ width="480" }

Where each method places its metacells.

![Violin plots of metacell cell type purity for four methods](figures/seacells_purity.png){ width="420" }

Cell type purity (higher is better).

![Violin plots of metacell compactness for four methods](figures/seacells_compactness.png){ width="420" }

Compactness (lower is better).

![Violin plots of metacell separation for four methods](figures/seacells_separation.png){ width="420" }

Separation (higher is better).

The vignette has the code for every figure. All arguments are in the
[API reference](../api/metacells.md).
