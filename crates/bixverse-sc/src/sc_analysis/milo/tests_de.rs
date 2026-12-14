use super::de::{DeDesign, adjust_spatial};
use super::*;

#[test]
fn milode_spatial_uses_only_tested_neighbours_and_includes_diagonal() {
    let nhoods = MiloRNhoods {
        index_cells: vec![0, 1, 3, 5],
        nhoods_i: vec![0, 1, 2, 1, 2, 3, 3, 4, 5],
        nhoods_j: vec![0, 0, 0, 1, 1, 1, 2, 2, 3],
        nhoods_x: vec![1.0; 9],
        n_cells: 6,
        kth_distances: vec![],
        sample_counts: vec![],
        nhood_overlap: vec![],
    };
    let gene = |gene, p_value| MiloDeGene {
        gene,
        p_value,
        log_fc: 1.0,
        f_stat: 2.0,
        fdr: 0.9,
        spatial_fdr: f64::NAN,
    };
    let mut a = vec![
        vec![gene(0, 0.01), gene(1, 0.01), gene(3, 0.15), gene(4, 0.0)],
        vec![gene(0, 0.03), gene(2, 0.7), gene(4, 0.0)],
        vec![gene(0, 0.9), gene(1, 0.4), gene(4, 0.5)],
        vec![gene(3, 0.15)],
    ];
    adjust_spatial(&build_nhood_graph(&nhoods).unwrap(), &mut a).unwrap();
    let expected = [
        vec![0.035, 0.025, 0.15, 0.0],
        vec![0.7 * 0.03 / (0.2 + 1.0 / 6.0), 0.7, 0.0],
        vec![0.9, 0.4, 0.5],
        vec![0.15],
    ];
    for (genes, expected) in a.iter().zip(expected) {
        for (res, want) in genes.iter().zip(expected) {
            assert!((res.spatial_fdr - want).abs() < 1e-14);
            assert_eq!(res.fdr, 0.9);
        }
    }
}

#[test]
fn milode_preserves_pairs_and_neighbourhood_status() {
    use bixverse_sc_data::store::in_memory::{InMemoryCounts, NormLayer};
    use edge_rs::glm::test::Tested;

    let n_samples = 12;
    let n_genes = 48;
    let n_cells = n_samples * 4;
    let mut rng = StdRng::seed_from_u64(42);
    let mut data = Vec::new();
    let mut indices = Vec::new();
    let mut offsets = vec![0u64];
    for cell in 0..n_cells {
        for gene in 0..n_genes - 1 {
            let count = rng.random_range(3..18) + gene as u32 % 4;
            let treated = (cell / 4) % 2 == 1;
            let count = if (gene == 0 && treated) || (gene == 1 && !treated) {
                5 * count
            } else {
                count
            };
            data.push(count);
            indices.push(gene as u32);
        }
        offsets.push(data.len() as u64);
    }
    let counts = CompressedSparseData2::<u32, f32>::from_parts(
        data,
        indices,
        offsets,
        None,
        CompressedSparseFormat::Csr,
        (n_cells, n_genes),
    );
    let store = InMemoryCounts::new(
        &counts.data,
        &counts.indices,
        counts.indptr.iter().map(|&p| p as usize).collect(),
        true,
        counts.shape,
        NormLayer::Derived { target_size: 1e4 },
        Some(1e4),
    )
    .unwrap();
    let reader = store.cells();
    let mut nhoods = MiloRNhoods {
        index_cells: vec![0, 1, 2, 0],
        nhoods_i: Vec::new(),
        nhoods_j: Vec::new(),
        nhoods_x: Vec::new(),
        n_cells,
        kth_distances: vec![],
        sample_counts: vec![],
        nhood_overlap: vec![],
    };
    for cell in (0..n_cells).rev() {
        for (hood, keep) in [
            (0, true),
            (1, cell / 4 < 1),
            (2, cell % 4 < if cell / 4 == 11 { 2 } else { 3 }),
        ] {
            if keep {
                nhoods.nhoods_i.extend([cell, cell]);
                nhoods.nhoods_j.extend([hood, hood]);
                nhoods.nhoods_x.extend([1.0, 1.0]);
            }
        }
    }

    let sample_ids: Vec<_> = (0..n_cells).map(|c| c / 4).collect();
    let n_coef = 7;
    let design: Vec<_> = (0..n_samples)
        .flat_map(|sample| {
            let mut row = [0.0; 7];
            row[sample / 2] = 1.0; // Donor indicator.
            row[6] = (sample % 2) as f64;
            row
        })
        .collect();
    let tested = Tested::Contrast {
        values: vec![0., 0., 0., 0., 0., 0., 1.],
        n_contrasts: 1,
    };
    let genes: Vec<_> = (0..n_genes).rev().collect();
    let params = MiloDeParams::default();
    let run = |selection: &[usize], test: &Tested| {
        let de_design = DeDesign {
            design: design.clone(),
            n_coef,
            tested: test.clone(),
        };
        de_nhoods(
            &reader,
            &genes,
            &nhoods,
            Some(selection),
            &sample_ids,
            &de_design,
            &params,
        )
    };
    let out = run(&[3, 2, 0, 1], &tested).unwrap();
    assert_eq!(
        out.iter().map(|h| h.nhood).collect::<Vec<_>>(),
        [3, 2, 0, 1]
    );
    assert_eq!(out[0].status, MiloDeStatus::Empty);
    assert_eq!(out[3].status, MiloDeStatus::InsufficientSamples);
    assert_eq!(out[1].samples, (0..11).map(|s| (s, 3)).collect::<Vec<_>>());
    assert_eq!(out[1].status, MiloDeStatus::Tested);
    assert_eq!(out[2].status, MiloDeStatus::Tested);
    assert_eq!(out[2].genes.len(), n_genes - 1);
    assert!(out[2].genes[0].log_fc > 1.0 && out[2].genes[0].fdr < 0.05);
    assert!(out[2].genes[1].log_fc < -1.0 && out[2].genes[1].fdr < 0.05);
    let single = run(&[0], &tested).unwrap();
    assert_eq!(single[0].genes[0].p_value, out[2].genes[0].p_value);
    assert_eq!(single[0].genes[0].p_value, single[0].genes[0].spatial_fdr);
    assert!(run(&[0, 0], &tested).is_err());
    assert!(run(&[0], &Tested::Coef(vec![n_coef])).is_err());
}
#[test]
fn milode_matches_pinned_edger_reference_fixture() {
    use bixverse_sc_data::store::in_memory::{InMemoryCounts, NormLayer};
    use edge_rs::glm::test::Tested;

    // MarioniLab/miloDE@8e3c91fe961797eaef76f4a395977e8ba11150dd;
    // R 4.6.2, edgeR 4.10.7. Follows de_test_single_neighbourhood():
    // sample pseudobulks, filterByExpr, TMM, estimateDisp, robust glmQLFit,
    // glmQLFTest and BH. edgeR's default legacy setting is false.
    const SAMPLES: usize = 6;
    const CELLS_PER_SAMPLE: usize = 4;
    const N_CELLS: usize = SAMPLES * CELLS_PER_SAMPLE;
    const N_GENES: usize = 5;
    const NHOOD_COUNTS: [[u32; SAMPLES]; N_GENES] = [
        [12, 11, 13, 30, 31, 29],
        [30, 28, 32, 12, 13, 11],
        [20, 22, 18, 21, 19, 20],
        [9, 20, 11, 20, 8, 17],
        [0, 0, 0, 0, 0, 0],
    ];
    const INNER_COUNTS: [[u32; SAMPLES]; N_GENES] = [
        [8, 7, 9, 20, 20, 19],
        [20, 19, 22, 8, 8, 7],
        [13, 15, 12, 14, 13, 13],
        [6, 13, 8, 13, 5, 11],
        [0, 0, 0, 0, 0, 0],
    ];

    let mut dense = vec![0u32; N_CELLS * N_GENES];
    for sample in 0..SAMPLES {
        for gene in 0..N_GENES {
            let outer = NHOOD_COUNTS[gene][sample];
            let inner = INNER_COUNTS[gene][sample];
            for cell in 0..CELLS_PER_SAMPLE - 1 {
                dense[(sample * CELLS_PER_SAMPLE + cell) * N_GENES + gene] =
                    inner / 3 + if (cell as u32) < inner % 3 { 1 } else { 0 };
            }
            dense[(sample * CELLS_PER_SAMPLE + CELLS_PER_SAMPLE - 1) * N_GENES + gene] =
                outer - inner;
        }
    }

    let mut data = Vec::new();
    let mut indices = Vec::new();
    let mut indptr = vec![0u64];
    for row in dense.chunks_exact(N_GENES) {
        for (gene, &count) in row.iter().enumerate() {
            if count > 0 {
                data.push(count);
                indices.push(gene as u32);
            }
        }
        indptr.push(data.len() as u64);
    }
    let counts = CompressedSparseData2::<u32, f32>::from_parts(
        data,
        indices,
        indptr,
        None,
        CompressedSparseFormat::Csr,
        (N_CELLS, N_GENES),
    );
    let store = InMemoryCounts::new(
        &counts.data,
        &counts.indices,
        counts
            .indptr
            .iter()
            .map(|&offset| offset as usize)
            .collect(),
        true,
        counts.shape,
        NormLayer::Derived { target_size: 1e4 },
        Some(1e4),
    )
    .unwrap();
    let reader = store.cells();

    let mut nhoods_i = (0..N_CELLS).collect::<Vec<_>>();
    nhoods_i.extend((0..SAMPLES).flat_map(|sample| {
        (0..CELLS_PER_SAMPLE - 1).map(move |cell| sample * CELLS_PER_SAMPLE + cell)
    }));
    let mut nhoods_j = vec![0; N_CELLS];
    nhoods_j.extend(std::iter::repeat_n(1, SAMPLES * (CELLS_PER_SAMPLE - 1)));
    let nhoods = MiloRNhoods {
        index_cells: vec![0, 1],
        nhoods_x: vec![1.0; nhoods_i.len()],
        nhoods_i,
        nhoods_j,
        n_cells: N_CELLS,
        kth_distances: vec![],
        sample_counts: vec![],
        nhood_overlap: vec![],
    };
    let sample_ids = (0..N_CELLS)
        .map(|cell| cell / CELLS_PER_SAMPLE)
        .collect::<Vec<_>>();
    let design = DeDesign {
        design: (0..SAMPLES)
            .flat_map(|sample| [1.0, if sample >= SAMPLES / 2 { 1.0 } else { 0.0 }])
            .collect(),
        n_coef: 2,
        tested: Tested::Coef(vec![1]),
    };
    let result = de_nhoods(
        &reader,
        &(0..N_GENES).collect::<Vec<_>>(),
        &nhoods,
        None,
        &sample_ids,
        &design,
        &MiloDeParams::default(),
    )
    .unwrap();

    let expected: [[[f64; 5]; 4]; 2] = [
        [
            [
                1.01160656316015,
                21.1967635371168,
                2.93341803475914e-4,
                5.8668360695183e-4,
                2.93341803475914e-4,
            ],
            [
                -1.61434785439577,
                55.7973422318979,
                1.3342854956276e-6,
                5.3371419825105e-6,
                2.89095190719321e-6,
            ],
            [
                -0.30167858674704,
                1.76055041503971,
                2.0318195095531e-1,
                2.7090926794041e-1,
                2.26101775967178e-1,
            ],
            [
                -0.13246732033482,
                9.3707052097306e-2,
                7.63463506775324e-1,
                7.63463506775324e-1,
                7.63463506775324e-1,
            ],
        ],
        [
            [
                1.56758884659730,
                51.1780722646873,
                2.2910629964234e-6,
                9.1642519856937e-6,
                4.25483127907206e-6,
            ],
            [
                -1.10961676910272,
                25.5567997371604,
                1.1705919567323e-4,
                2.3411839134646e-4,
                1.1705919567323e-4,
            ],
            [
                0.28357977529975,
                1.58499399289862,
                2.26101775967178e-1,
                3.0146903462290e-1,
                2.26101775967178e-1,
            ],
            [
                0.38418452053160,
                8.0894306483904e-1,
                3.8177004696560e-1,
                3.8177004696560e-1,
                7.09001515793261e-1,
            ],
        ],
    ];

    for (hood, expected) in result.iter().zip(expected) {
        assert_eq!(hood.status, MiloDeStatus::Tested);
        assert_eq!(
            hood.genes.iter().map(|gene| gene.gene).collect::<Vec<_>>(),
            [0, 1, 2, 3]
        );
        for (gene, expected) in hood.genes.iter().zip(expected) {
            for (name, actual, expected) in [
                ("logFC", gene.log_fc, expected[0]),
                ("F", gene.f_stat, expected[1]),
                ("PValue", gene.p_value, expected[2]),
                ("FDR", gene.fdr, expected[3]),
                ("spatial FDR", gene.spatial_fdr, expected[4]),
            ] {
                let tolerance = 1e-12 + expected.abs() * 1e-6;
                assert!(
                    (actual - expected).abs() <= tolerance,
                    "nhood {}, gene {}, {name}: got {actual}, expected {expected}",
                    hood.nhood,
                    gene.gene,
                );
            }
        }
    }
}
