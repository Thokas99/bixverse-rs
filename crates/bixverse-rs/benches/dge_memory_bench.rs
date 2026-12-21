//! Heap, footprint and wall time of the Mann-Whitney DGE paths on a real store.
//!
//! The cell store is built from an h5ad through `stream_h5_counts` with the
//! pilot QC of `gene_file_bench`, the gene store with `write_gene_file`. Both
//! are cached in `DGE_MEM_DIR` on the h5ad file name.
//!
//! A counting global allocator gives the live heap exactly; a sampler thread
//! records it every few milliseconds next to the process footprint and the
//! resident size (`proc_pid_rusage`). Resident minus footprint is roughly the
//! clean mapped store pages, so heap and mapped file pages come apart.
//!
//! Stages (`DGE_MEM_ONLY`, comma separated, default all):
//!
//! * `two` - `calculate_dge_grps_mann_whitney`, a group of `DGE_MEM_N1` cells
//!   against one of `DGE_MEM_N2`, drawn at random from the store. With
//!   labels, the two largest groups.
//! * `rest` - `calculate_dge_one_vs_rest_mann_whitney` over every cell in
//!   `DGE_MEM_GROUPS` random groups, or in the labelled groups.
//! * `many` - `calculate_dge_one_vs_many_auroc` over the same groups, with the
//!   first `DGE_MEM_REFS` groups (default all) as references.
//! * `sweep` - wall time and peak heap of norm-only gene reads per nnz
//!   budget and cell reads per batch size, the sweep behind
//!   `SCAN_GENE_BATCH_NNZ` and `TWO_GROUP_CELL_BATCH`.
//!
//! Each stage prints its peak heap, footprint and resident size, and a
//! timeline (maximum per window) to line up with the verbose phase prints.
//! `DGE_MEM_LABELS=<file>` takes the groups from a file with one label per
//! h5ad row, blank for a cell in no group. The QC's kept rows are cached next
//! to the store to map them.
//! With `DGE_MEM_DUMP=<dir>` the results are written there as raw bytes, so
//! two builds can be compared with `cmp`.
//!
//! Run with:
//! ```text
//! DGE_MEM_H5AD=/path/to.h5ad DGE_MEM_DIR=/path/to/stores \
//!   cargo bench -p bixverse-rs --features hdf5-static --bench dge_memory_bench
//! ```

#![cfg(feature = "h5")]

use std::alloc::{GlobalAlloc, Layout, System};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::time::{Duration, Instant};

use rand::SeedableRng;
use rand::rngs::SmallRng;
use rand::seq::SliceRandom;

use bixverse_rs::prelude::*;
use bixverse_rs::single_cell::sc_analysis::dge_pathway_scores::{
    DgeAurocMultiRes, DgeMannWhitneyRes, calculate_dge_grps_mann_whitney,
    calculate_dge_one_vs_many_auroc, calculate_dge_one_vs_rest_mann_whitney,
};
use bixverse_rs::single_cell::sc_data::store::gene_file::write_gene_file;
use bixverse_rs::single_cell::sc_data::store::reader::ParallelSparseReader;
use bixverse_rs::single_cell::sc_data::store::v4::ChunkCodec;
use bixverse_rs::single_cell::sc_data::store::{chunk::DataLayerReturn, plan_nnz_ranges};

///////////////
// Allocator //
///////////////

/// System allocator that tracks the live heap.
struct Counting;

/// Live heap bytes.
static LIVE: AtomicUsize = AtomicUsize::new(0);

/// Peak of [LIVE] since the last reset.
static PEAK: AtomicUsize = AtomicUsize::new(0);

unsafe impl GlobalAlloc for Counting {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        let p = unsafe { System.alloc(layout) };
        if !p.is_null() {
            let now = LIVE.fetch_add(layout.size(), Ordering::Relaxed) + layout.size();
            PEAK.fetch_max(now, Ordering::Relaxed);
        }
        p
    }

    unsafe fn alloc_zeroed(&self, layout: Layout) -> *mut u8 {
        let p = unsafe { System.alloc_zeroed(layout) };
        if !p.is_null() {
            let now = LIVE.fetch_add(layout.size(), Ordering::Relaxed) + layout.size();
            PEAK.fetch_max(now, Ordering::Relaxed);
        }
        p
    }

    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        unsafe { System.dealloc(ptr, layout) };
        LIVE.fetch_sub(layout.size(), Ordering::Relaxed);
    }

    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
        let p = unsafe { System.realloc(ptr, layout, new_size) };
        if !p.is_null() {
            if new_size >= layout.size() {
                let d = new_size - layout.size();
                let now = LIVE.fetch_add(d, Ordering::Relaxed) + d;
                PEAK.fetch_max(now, Ordering::Relaxed);
            } else {
                LIVE.fetch_sub(layout.size() - new_size, Ordering::Relaxed);
            }
        }
        p
    }
}

#[global_allocator]
static GLOBAL: Counting = Counting;

/////////////
// Sampler //
/////////////

/// One sample: `(seconds since start, live heap, footprint, resident)`.
type Sample = (f64, usize, u64, u64);

/// Process footprint and resident size in bytes.
///
/// On Linux the footprint is `RssAnon` and the resident size `VmRSS`.
///
/// ### Returns
///
/// `(phys_footprint, resident_size)`, or zeros on any other platform.
fn rusage() -> (u64, u64) {
    #[cfg(target_os = "macos")]
    {
        let mut info: libc::rusage_info_v2 = unsafe { std::mem::zeroed() };
        let rc = unsafe {
            libc::proc_pid_rusage(
                libc::getpid(),
                libc::RUSAGE_INFO_V2,
                &mut info as *mut _ as *mut libc::rusage_info_t,
            )
        };
        assert_eq!(rc, 0, "proc_pid_rusage");
        (info.ri_phys_footprint, info.ri_resident_size)
    }
    #[cfg(target_os = "linux")]
    {
        let status = std::fs::read_to_string("/proc/self/status").unwrap_or_default();
        let field = |key: &str| {
            status
                .lines()
                .find_map(|l| l.strip_prefix(key))
                .and_then(|v| v.trim().trim_end_matches("kB").trim().parse::<u64>().ok())
                .map_or(0, |kb| kb * 1024)
        };
        (field("RssAnon:"), field("VmRSS:"))
    }
    #[cfg(not(any(target_os = "macos", target_os = "linux")))]
    (0, 0)
}

/// Run `f` with the sampler on and print its memory profile.
///
/// ### Params
///
/// * `name` - Stage name
/// * `f` - The stage
///
/// ### Returns
///
/// What `f` returns.
fn profiled<R>(name: &str, f: impl FnOnce() -> R) -> R {
    let stop = Arc::new(AtomicBool::new(false));
    let start = Instant::now();
    let base_heap = LIVE.load(Ordering::Relaxed);
    let (base_fp, base_rss) = rusage();
    PEAK.store(base_heap, Ordering::Relaxed);

    let sampler = {
        let stop = Arc::clone(&stop);
        std::thread::spawn(move || {
            let mut samples: Vec<Sample> = Vec::with_capacity(1 << 16);
            while !stop.load(Ordering::Relaxed) {
                let (fp, rss) = rusage();
                samples.push((
                    start.elapsed().as_secs_f64(),
                    LIVE.load(Ordering::Relaxed),
                    fp,
                    rss,
                ));
                std::thread::sleep(Duration::from_millis(2));
            }
            samples
        })
    };

    let out = f();
    let wall = start.elapsed().as_secs_f64();
    stop.store(true, Ordering::Relaxed);
    let samples = sampler.join().expect("sampler");
    let gb = |b: f64| b / 1e9;

    let peak_heap = PEAK.load(Ordering::Relaxed);
    let peak_fp = samples.iter().map(|s| s.2).max().unwrap_or(0);
    let peak_rss = samples.iter().map(|s| s.3).max().unwrap_or(0);
    eprintln!(
        "[{name}] wall {wall:.2} s | heap base {:.2} GB peak {:.2} GB (+{:.2}) | footprint base {:.2} peak {:.2} GB | resident base {:.2} peak {:.2} GB",
        gb(base_heap as f64),
        gb(peak_heap as f64),
        gb((peak_heap - base_heap) as f64),
        gb(base_fp as f64),
        gb(peak_fp as f64),
        gb(base_rss as f64),
        gb(peak_rss as f64),
    );

    let window = (wall / 40.0).max(0.05);
    eprintln!("[{name}] timeline, max per {window:.2} s window: t, heap, footprint, resident (GB)");
    let mut w0 = 0.0;
    while w0 < wall {
        let in_w: Vec<&Sample> = samples
            .iter()
            .filter(|s| s.0 >= w0 && s.0 < w0 + window)
            .collect();
        if !in_w.is_empty() {
            eprintln!(
                "  {:6.2} {:6.2} {:6.2} {:6.2}",
                w0,
                gb(in_w.iter().map(|s| s.1).max().unwrap() as f64),
                gb(in_w.iter().map(|s| s.2).max().unwrap() as f64),
                gb(in_w.iter().map(|s| s.3).max().unwrap() as f64),
            );
        }
        w0 += window;
    }
    out
}

/////////////
// Helpers //
/////////////

/// Read a value from the environment.
///
/// ### Params
///
/// * `key` - Variable name
///
/// ### Returns
///
/// The parsed value, or `None` when unset or unparsable.
fn env<T: std::str::FromStr>(key: &str) -> Option<T> {
    std::env::var(key).ok().and_then(|v| v.parse().ok())
}

/// Build the cell store from an h5ad unless cached, as `gene_file_bench`.
///
/// ### Params
///
/// * `h5ad` - Input file, CSR in `X`
/// * `cell_path` - Store path
/// * `kept_path` - Where the kept h5ad rows go, one per line
fn ensure_cell_store(h5ad: &Path, cell_path: &Path, kept_path: &Path) {
    use bixverse_rs::single_cell::sc_data::h5::h5ad::{parse_raw_slot, stream_h5_counts};
    use bixverse_rs::single_cell::sc_data::h5::scan::get_h5ad_dimensions;
    use bixverse_rs::single_cell::sc_data::store::quality::MinCellQuality;

    if cell_path.exists() {
        return;
    }
    let dims = get_h5ad_dimensions(h5ad).expect("h5ad dimensions");
    let qc = MinCellQuality {
        min_unique_genes: 100,
        min_lib_size: 250,
        min_cells: 5,
        target_size: 1e4,
    };
    let (kept_cells, kept_genes, quality) = stream_h5_counts(
        h5ad,
        cell_path,
        "csr",
        dims.n_obs,
        dims.n_var,
        qc,
        parse_raw_slot("X").expect("slot"),
        None,
        true,
    )
    .expect("stream_h5_counts");
    eprintln!("cell store: {kept_cells} cells x {kept_genes} genes");
    let rows: Vec<String> = quality.cell_indices.iter().map(usize::to_string).collect();
    std::fs::write(kept_path, rows.join("\n")).expect("kept rows");
}

/// Write the result vectors as raw little-endian bytes.
///
/// ### Params
///
/// * `path` - Output file
/// * `res` - Results, in order
fn dump(path: &Path, res: &[DgeMannWhitneyRes]) {
    let mut f = std::io::BufWriter::new(std::fs::File::create(path).expect("dump file"));
    for r in res {
        for v in [&r.lfc, &r.auroc, &r.prop1, &r.prop2] {
            for x in v.iter() {
                f.write_all(&x.to_le_bytes()).expect("write");
            }
        }
        for v in [&r.z_scores, &r.p_vals, &r.fdr] {
            for x in v.iter() {
                f.write_all(&x.to_le_bytes()).expect("write");
            }
        }
        for &k in &r.genes_to_keep {
            f.write_all(&[k as u8]).expect("write");
        }
    }
}

/// Write the one-vs-many result vectors as raw little-endian bytes.
///
/// ### Params
///
/// * `path` - Output file
/// * `res` - Results, in order
fn dump_multi(path: &Path, res: &[DgeAurocMultiRes]) {
    let mut f = std::io::BufWriter::new(std::fs::File::create(path).expect("dump file"));
    let mut put = |b: &[u8]| f.write_all(b).expect("write");
    for r in res {
        for v in r.auroc.iter().chain(&r.lfc).chain(&r.prop_other) {
            v.iter().for_each(|x| put(&x.to_le_bytes()));
        }
        for v in [&r.prop_ref, &r.median_auroc, &r.min_auroc] {
            v.iter().for_each(|x| put(&x.to_le_bytes()));
        }
        for v in r.z_scores.iter().chain(&r.p_vals).chain(&r.fdr) {
            v.iter().for_each(|x| put(&x.to_le_bytes()));
        }
        for v in [&r.simes_p, &r.simes_fdr, &r.max_p, &r.max_p_fdr] {
            v.iter().for_each(|x| put(&x.to_le_bytes()));
        }
        r.min_rank
            .iter()
            .for_each(|&x| put(&(x as u64).to_le_bytes()));
        r.genes_to_keep.iter().for_each(|&k| put(&[k as u8]));
    }
}

/// Groups from a file with one label per h5ad row.
///
/// ### Params
///
/// * `path` - The labels file, blank lines for cells in no group
/// * `kept_path` - The kept h5ad rows, in store order
/// * `n_cells` - Cells in the store
///
/// ### Returns
///
/// The cell indices of each label, largest group first.
fn groups_from_labels(path: &Path, kept_path: &Path, n_cells: usize) -> Vec<Vec<usize>> {
    let text = std::fs::read_to_string(path).expect("labels file");
    let labels: Vec<&str> = text.split('\n').collect();
    let kept = std::fs::read_to_string(kept_path).expect("kept rows");
    let kept: Vec<usize> = kept.lines().map(|l| l.parse().expect("row")).collect();
    assert_eq!(kept.len(), n_cells, "one kept row per stored cell");
    let mut by_label: rustc_hash::FxHashMap<&str, Vec<usize>> = Default::default();
    for (cell, &row) in kept.iter().enumerate() {
        if !labels[row].is_empty() {
            by_label.entry(labels[row]).or_default().push(cell);
        }
    }
    let mut groups: Vec<Vec<usize>> = by_label.into_values().collect();
    groups.sort_by(|a, b| b.len().cmp(&a.len()).then(a[0].cmp(&b[0])));
    groups
}

//////////
// Main //
//////////

fn main() {
    let h5ad: PathBuf = env("DGE_MEM_H5AD").expect("DGE_MEM_H5AD");
    let dir: PathBuf = env("DGE_MEM_DIR").unwrap_or_else(std::env::temp_dir);
    let n1: usize = env("DGE_MEM_N1").unwrap_or(95_000);
    let n2: usize = env("DGE_MEM_N2").unwrap_or(600_000);
    let n_groups: usize = env("DGE_MEM_GROUPS").unwrap_or(18);
    let only: String = env("DGE_MEM_ONLY").unwrap_or_default();
    let dump_dir: Option<PathBuf> = env("DGE_MEM_DUMP");
    let labels: Option<PathBuf> = env("DGE_MEM_LABELS");
    let run = |name: &str| only.is_empty() || only.split(',').any(|o| o.trim() == name);

    let stem = format!(
        "dge_mem_{}",
        h5ad.file_stem().expect("file name").to_string_lossy()
    );
    let cell_path = dir.join(format!("{stem}_cells.bin"));
    let gene_path = dir.join(format!("{stem}_genes.bin"));
    let kept_path = dir.join(format!("{stem}_kept.txt"));
    ensure_cell_store(&h5ad, &cell_path, &kept_path);
    if !gene_path.exists() {
        write_gene_file(
            cell_path.to_str().expect("utf-8"),
            gene_path.to_str().expect("utf-8"),
            Some(500_000_000),
            ChunkCodec::Lz4,
            true,
        )
        .expect("write_gene_file");
    }
    eprintln!("{} threads", rayon::current_num_threads());

    let cells = ParallelSparseReader::new(cell_path.to_str().expect("utf-8")).expect("cells");
    let n_cells = cells.dims().total_cells;
    let mut order: Vec<usize> = (0..n_cells).collect();
    order.shuffle(&mut SmallRng::seed_from_u64(42));

    let groups: Vec<Vec<usize>> = match &labels {
        Some(path) => groups_from_labels(path, &kept_path, n_cells),
        None => {
            let mut groups: Vec<Vec<usize>> = vec![Vec::new(); n_groups];
            for (i, &c) in order.iter().enumerate() {
                groups[i % n_groups].push(c);
            }
            groups.iter_mut().for_each(|g| g.sort_unstable());
            groups
        }
    };
    let n_groups = groups.len();
    eprintln!(
        "{n_groups} groups, sizes {:?}",
        groups.iter().map(Vec::len).collect::<Vec<_>>()
    );

    if run("two") {
        // sorted, as a cell selection from obs comes
        let (g1, g2) = if labels.is_some() {
            (groups[0].clone(), groups[1].clone())
        } else {
            assert!(n1 + n2 <= n_cells, "groups exceed {n_cells} cells");
            let mut g1 = order[..n1].to_vec();
            let mut g2 = order[n1..n1 + n2].to_vec();
            g1.sort_unstable();
            g2.sort_unstable();
            (g1, g2)
        };
        eprintln!(
            "two groups: {} vs {} of {n_cells} cells",
            g1.len(),
            g2.len()
        );
        let res = profiled("two", || {
            calculate_dge_grps_mann_whitney(&cells, &g1, &g2, 0.05, "twosided", true, 1)
                .expect("two")
        });
        if let Some(d) = &dump_dir {
            dump(&d.join("two.bin"), std::slice::from_ref(&res));
        }
    }

    if run("sweep") {
        let genes = ParallelSparseReader::new(gene_path.to_str().expect("utf-8")).expect("genes");
        let gene_nnz = genes.get_all_gene_nnz().expect("gene nnz");
        let total: usize = gene_nnz.iter().sum();
        eprintln!("gene batches, norm only, whole gene file ({total} nnz)");
        eprintln!("  budget_nnz  batches  max_batch_nnz  wall_s  peak_heap_gb");
        for shift in [20, 22, 24, 26, 28] {
            let budget = 1usize << shift;
            let ranges = plan_nnz_ranges(&gene_nnz, Some(budget));
            let max_b = ranges
                .iter()
                .map(|&(a, b)| gene_nnz[a..b].iter().sum::<usize>())
                .max()
                .unwrap_or(0);
            PEAK.store(LIVE.load(Ordering::Relaxed), Ordering::Relaxed);
            let t = Instant::now();
            for &(a, b) in &ranges {
                let block: Vec<usize> = (a..b).collect();
                let csc = genes
                    .read_genes_sparse::<u32>(&block, None, &DataLayerReturn::Norm)
                    .expect("read genes");
                std::hint::black_box(&csc);
            }
            eprintln!(
                "  2^{shift:<8} {:7} {:14} {:7.2} {:13.2}",
                ranges.len(),
                max_b,
                t.elapsed().as_secs_f64(),
                PEAK.load(Ordering::Relaxed) as f64 / 1e9
            );
        }
        let mut sel = order[..n1 + n2.min(n_cells - n1)].to_vec();
        sel.sort_unstable();
        eprintln!("cell batches, norm only, {} cells", sel.len());
        eprintln!("  batch  wall_s  peak_heap_gb");
        for shift in [12, 14, 16, 18] {
            let batch = 1usize << shift;
            PEAK.store(LIVE.load(Ordering::Relaxed), Ordering::Relaxed);
            let t = Instant::now();
            for block in sel.chunks(batch) {
                let csr = cells
                    .read_cells_sparse::<u32>(block, &DataLayerReturn::Norm)
                    .expect("read cells");
                std::hint::black_box(&csr);
            }
            eprintln!(
                "  2^{shift:<4} {:7.2} {:13.2}",
                t.elapsed().as_secs_f64(),
                PEAK.load(Ordering::Relaxed) as f64 / 1e9
            );
        }
    }

    if run("rest") {
        let genes = ParallelSparseReader::new(gene_path.to_str().expect("utf-8")).expect("genes");
        let mut gene_nnz = genes.get_all_gene_nnz().expect("gene nnz");
        gene_nnz.sort_unstable_by(|a, b| b.cmp(a));
        eprintln!(
            "one-vs-rest: {n_groups} groups over {n_cells} cells; gene nnz max {}, 100th {}, 1000th {}",
            gene_nnz[0],
            gene_nnz[99.min(gene_nnz.len() - 1)],
            gene_nnz[999.min(gene_nnz.len() - 1)]
        );
        let res = profiled("rest", || {
            calculate_dge_one_vs_rest_mann_whitney(&genes, &groups, 0.05, "twosided", true, 1)
                .expect("rest")
        });
        if let Some(d) = &dump_dir {
            dump(&d.join("rest.bin"), &res);
        }
    }

    if run("many") {
        let genes = ParallelSparseReader::new(gene_path.to_str().expect("utf-8")).expect("genes");
        let n_refs: usize = env("DGE_MEM_REFS").unwrap_or(n_groups).min(n_groups);
        let references: Vec<usize> = (0..n_refs).collect();
        eprintln!("one-vs-many: {n_groups} groups, {n_refs} references");
        let res = profiled("many", || {
            calculate_dge_one_vs_many_auroc(&genes, &groups, &references, 0.05, "greater", true, 1)
                .expect("many")
        });
        if let Some(d) = &dump_dir {
            dump_multi(&d.join("many.bin"), &res);
        }
    }
}
