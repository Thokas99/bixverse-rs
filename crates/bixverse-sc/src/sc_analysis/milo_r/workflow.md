
## Neighbourhood groups and differential expression

Grouping summarises overlapping neighbourhoods with concordant differential
abundance (DA). Edge weights count shared cells. Grouping uses unweighted
Louvain on edges with sufficient overlap between significant neighbourhoods
of the same DA direction. An optional limit on differences in log fold
change further prunes the graph. Significant isolates form singleton groups.
Non-significant, untested and empty neighbourhoods are unassigned.

Use independent biological samples or donors as replicates. Each group
reports the union of its member cells. For markers, cells shared between
groups are excluded from both sides, and each donor needs cells on both
sides to contribute to the paired edgeR test. For one-vs-rest markers,
reference counts are pooled within each donor. A within-group test instead
compares experimental conditions using one pseudobulk per sample and a
sample-level design with the desired covariates and contrast.

The example takes an embedding and its kNN indices, a gene-major raw-count
reader over the same cells, and a sample-level design. Rows are in sample-ID
order. Columns include an intercept, condition and any covariates. Use a
single coefficient or contrast for directional DA. Here, coefficient 1 is the
condition effect.

```no_run
use bixverse_methods::methods::dge_bulk::{EdgeRQlParams, run_edger_ql};
use bixverse_sc::prelude::{ScErrors, SingleCellReading};
use bixverse_sc::sc_analysis::milo_r::{
    MiloRParams, build_nhood_graph, group_nhoods, make_milor_nhoods,
    nhood_group_dge, nhood_group_markers, spatial_fdr,
};
use edge_rs::glm::test::Tested;
use faer::MatRef;

fn analyse<S: SingleCellReading>(
    embedding: MatRef<'_, f32>,
    neighbours: &[Vec<usize>],
    reader: &S,
    sample_ids: &[usize],
    genes: &[usize],
    design: &[f64],
    n_coef: usize,
) -> Result<(), ScErrors> {
    let n_samples = design.len() / n_coef;
    let tested = Tested::Coef(vec![1]);
    let nhoods = make_milor_nhoods(
        embedding, neighbours, sample_ids, n_samples,
        &MiloRParams::default(), 42, 0,
    )?;
    let n = nhoods.index_cells.len();
    let da = run_edger_ql(
        &nhoods.sample_counts, n, n_samples, design, n_coef, &tested,
        &EdgeRQlParams { filter: false, robust: true, legacy: true, ..Default::default() },
    )?;
    let mut log_fc = vec![f64::NAN; n];
    let mut p = vec![f64::NAN; n];
    for (row, hood) in (0..n).filter(|&hood| da.genes_to_keep[hood]).enumerate() {
        log_fc[hood] = da.log_fc[row];
        p[hood] = da.p_val[row];
    }
    let fdr = spatial_fdr(&p, &nhoods.kth_distances)?;
    let overlap = build_nhood_graph(&nhoods)?;
    let groups = group_nhoods(&overlap, &log_fc, &fdr, 0.1, 2, None, 42)?;
    for (id, group) in groups.groups().iter().enumerate() {
        println!("Group {id}: {} neighbourhoods, {} unique cells, {} exclusive cells",
            group.nhoods.len(), group.cells.len(), group.exclusive_cells.len());
    }

    let params = EdgeRQlParams::default();
    if groups.groups().len() >= 2 {
        // Use groups with adequate paired replication. This compares 0 to 1.
        let markers = nhood_group_markers(
            reader, genes, &groups, 0, Some(1), sample_ids, &params, 0,
        )?;
        let kept_genes = genes.iter().zip(&markers.dge.genes_to_keep)
            .filter_map(|(&gene, &keep)| keep.then_some(gene));
        for (row, gene) in kept_genes.enumerate() {
            if markers.dge.fdr[row] < 0.05 {
                println!("Marker gene {gene}, log2FC {}", markers.dge.log_fc[row]);
            }
        }
    }
    if !groups.groups().is_empty() {
        // Use a group with adequate replication for this condition contrast.
        let within = nhood_group_dge(
            reader, genes, &groups, 0, sample_ids, design, n_coef, &tested, &params, 0,
        )?;
        println!("Within-group DE used {} samples", within.sample_ids.len());
    }
    Ok(())
}
```

Marker log fold changes are target versus reference. Within-group log fold
changes follow the tested coefficient or contrast. Both paths use the
existing raw-count pseudobulk and edgeR quasi-likelihood pipeline. BH
adjustment covers retained genes in each contrast, with no adjustment across
groups or contrasts. It does not account for DA-guided selection. Treat
results from the same data used for DA as exploratory characterisation.

References: [Milo (Dann et al., 2022)](https://doi.org/10.1038/s41587-021-01033-z),
[miloR](https://github.com/MarioniLab/miloR),
[pertpy Milo](https://pertpy.scverse.org/en/stable/api/tools/pertpy.tools.Milo.html),
and [edgeR QL (Chen, Lun and Smyth, 2016)](https://doi.org/10.12688/f1000research.8987.2).
