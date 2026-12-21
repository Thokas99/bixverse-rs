//! Helpers for fast ranking of expression for differential gene expression or
//! AUCell type analyses.

////////////
// Consts //
////////////

/// Group label of a cell that sits in no group and is skipped by the scan.
pub const NO_GROUP: u16 = u16::MAX;

//////////////////
// Single cells //
//////////////////

/// Rank one cell's expression into a reused dense buffer
///
/// Ascending midranks: implicit zeros share one midrank and the stored values
/// are ranked above them.
///
/// ### Params
///
/// * `indices` - Gene indices of the stored values
/// * `data` - Stored (normalised) values, same length as `indices`
/// * `n_genes` - Total number of genes
/// * `out` - Reused output buffer, resized to `n_genes`
/// * `sort_buf` - Reused sort scratch
///
/// ### Returns
///
/// Nothing; `out` holds one midrank per gene.
pub(crate) fn rank_cell_into(
    indices: &[u32],
    data: &[f32],
    n_genes: usize,
    out: &mut Vec<f32>,
    sort_buf: &mut Vec<(u32, usize)>,
) {
    let num_nonzeros = data.len();
    let num_zeros = n_genes - num_nonzeros;
    out.clear();

    if num_nonzeros == 0 {
        out.resize(n_genes, (1.0 + n_genes as f32) / 2.0);
        return;
    }

    let (zero_shift, target): (f32, &dyn Fn(usize) -> usize) = if num_zeros == 0 {
        out.resize(n_genes, 0.0);
        (0.0, &|i| i)
    } else {
        out.resize(n_genes, (1.0 + num_zeros as f32) / 2.0);
        (num_zeros as f32, &|i| indices[i] as usize)
    };

    sort_buf.clear();
    sort_buf.extend(data.iter().enumerate().map(|(i, v)| (v.to_bits(), i)));
    sort_buf.sort_unstable_by_key(|&(bits, _)| bits);

    let n = sort_buf.len();
    let mut i = 0;
    while i < n {
        let current = sort_buf[i].0;
        let start = i;
        while i < n && sort_buf[i].0 == current {
            i += 1;
        }
        let avg_rank = (start + i + 1) as f32 / 2.0;
        for &(_, pos) in &sort_buf[start..i] {
            out[target(pos)] = avg_rank + zero_shift;
        }
    }
}

/// Bucket the stored values of a CSR matrix by column in a single flat buffer
///
/// A counting pass sizes every column exactly, so the fill is one sequential
/// pass over the non-zeros with no reallocation. Within a column the entries
/// keep row order.
///
/// ### Params
///
/// * `row_ptr` - CSR row pointers
/// * `col_indices` - CSR column indices
/// * `nrow` - Number of rows
/// * `ncol` - Number of columns
/// * `make` - Builds the stored entry from `(position in the CSR arrays, row)`
///
/// ### Returns
///
/// `(flat, offsets)`, where column `j` is `flat[offsets[j]..offsets[j + 1]]`
#[cfg(test)]
fn bucket_by_column<V: Copy + Default>(
    row_ptr: &[usize],
    col_indices: &[u32],
    nrow: usize,
    ncol: usize,
    make: impl Fn(usize, usize) -> V,
) -> (Vec<V>, Vec<usize>) {
    let nnz = row_ptr[nrow];
    let mut offsets = vec![0_usize; ncol + 1];
    for &col in &col_indices[..nnz] {
        offsets[col as usize + 1] += 1;
    }
    for j in 0..ncol {
        offsets[j + 1] += offsets[j];
    }

    let mut cursor = offsets[..ncol].to_vec();
    let mut flat = vec![V::default(); nnz];
    for row in 0..nrow {
        for i in row_ptr[row]..row_ptr[row + 1] {
            let col = col_indices[i] as usize;
            flat[cursor[col]] = make(i, row);
            cursor[col] += 1;
        }
    }

    (flat, offsets)
}

/// Split a flat buffer into disjoint mutable per-column slices
///
/// ### Params
///
/// * `flat` - The flat buffer
/// * `offsets` - Column offsets from [bucket_by_column]
///
/// ### Returns
///
/// One mutable slice per column.
pub(crate) fn split_by_offsets<'a, V>(flat: &'a mut [V], offsets: &[usize]) -> Vec<&'a mut [V]> {
    let mut rest = flat;
    let mut out = Vec::with_capacity(offsets.len() - 1);
    for w in offsets.windows(2) {
        let (head, tail) = rest.split_at_mut(w[1] - w[0]);
        out.push(head);
        rest = tail;
    }
    out
}

/// Tie-correction contribution of a single tie group.
///
/// `t^3 - t`, which is zero for `t <= 1`, so the caller never needs to branch.
///
/// ### Params
///
/// * `t` - Size of the tie group.
///
/// ### Returns
///
/// The `t^3 - t` term for the Mann-Whitney variance correction.
#[inline(always)]
fn tie_contribution(t: usize) -> f64 {
    let t = t as f64;
    t * t * t - t
}

/// Below this length the comparison sort is used: the radix histograms would
/// cost more than the sort itself.
const RADIX_MIN_LEN: usize = 256;

/// Widest radix digit. Keeps a histogram inside the L1 cache.
const RADIX_MAX_BITS: u32 = 11;

/// Sort by a `u32` key with a least significant digit radix sort.
///
/// Only the bits in which the keys differ are sorted on. Normalised counts
/// span a narrow range, so that saves a pass.
///
/// ### Params
///
/// * `data` - The values, sorted in place
/// * `buf` - Reused scratch
/// * `key` - The sort key of a value
pub(crate) fn radix_sort_by_key<T: Copy + Default>(
    data: &mut [T],
    buf: &mut Vec<T>,
    key: impl Fn(T) -> u32,
) {
    if data.len() < RADIX_MIN_LEN {
        data.sort_unstable_by_key(|&v| key(v));
        return;
    }

    let (min, max) = data.iter().fold((u32::MAX, 0), |(lo, hi), &v| {
        let k = key(v);
        (lo.min(k), hi.max(k))
    });
    let bits = u32::BITS - (max - min).leading_zeros();
    if bits == 0 {
        return;
    }
    let passes = bits.div_ceil(RADIX_MAX_BITS);
    let width = bits.div_ceil(passes);
    let mask = (1_usize << width) - 1;

    buf.clear();
    buf.resize(data.len(), T::default());
    let mut starts = [0_usize; 1 << RADIX_MAX_BITS];
    let (mut src, mut dst) = (&mut *data, &mut buf[..]);

    for pass in 0..passes {
        let digit = |v: T| ((key(v) - min) >> (pass * width)) as usize & mask;

        starts[..=mask].fill(0);
        for &v in src.iter() {
            starts[digit(v)] += 1;
        }
        let mut next = 0;
        for start in &mut starts[..=mask] {
            next += std::mem::replace(start, next);
        }
        for &v in src.iter() {
            let start = &mut starts[digit(v)];
            dst[*start] = v;
            *start += 1;
        }
        std::mem::swap(&mut src, &mut dst);
    }

    // after an odd number of passes the result sits in the scratch
    if passes % 2 == 1 {
        dst.copy_from_slice(src);
    }
}

/// Pack a non-negative normalised value and its group into one `u32`.
///
/// The sign bit of a non-negative value is free, so the bits move up by one and
/// the group takes the lowest. The packed words sort like the values.
///
/// ### Params
///
/// * `value` - The normalised value, non-negative (`-0.0` is taken as `0.0`)
/// * `grp1` - Whether the cell is in group 1
///
/// ### Returns
///
/// The packed entry: `f32` bits shifted up by one, lowest bit set for group 1.
#[inline(always)]
pub(crate) fn pack_two_group(value: f32, grp1: bool) -> u32 {
    let bits = (value + 0.0).to_bits();
    debug_assert!(bits >> 31 == 0, "negative normalised value");
    bits << 1 | u32::from(grp1)
}

/// Rank sum of group 1 and the tie term of one gene from its packed entries.
///
/// Midranks over all cells of the gene, the implicit zeros one tie group,
/// reduced on the fly. The order of `entries` on input does not matter.
///
/// ### Params
///
/// * `entries` - The gene's stored values of both groups, packed by
///   [pack_two_group]. Sorted in place.
/// * `buf` - Reused sort scratch
/// * `n_grp1` - Cells in group 1
/// * `nrow` - Cells in both groups
///
/// ### Returns
///
/// `(rank_sum_grp1, tie_term)`, where `tie_term` is `sum(t^3 - t)` over the
/// gene's tie groups, including the block of implicit zeros.
pub(crate) fn rank_sum_two_groups(
    entries: &mut [u32],
    buf: &mut Vec<u32>,
    n_grp1: usize,
    nrow: usize,
) -> (f64, f64) {
    let num_nonzeros = entries.len();
    let num_zeros = nrow - num_nonzeros;

    let mut rank_sum = 0.0_f64;
    let mut tie_term = tie_contribution(num_zeros);
    let mut nonzeros_grp1 = 0_usize;

    radix_sort_by_key(entries, buf, |e| e >> 1);

    let mut i = 0;
    while i < num_nonzeros {
        let start_idx = i;
        let current_value = entries[i] >> 1;
        let mut in_grp1 = 0_usize;
        while i < num_nonzeros && entries[i] >> 1 == current_value {
            in_grp1 += (entries[i] & 1) as usize;
            i += 1;
        }
        let midrank = (start_idx + i + 1 + 2 * num_zeros) as f64 / 2.0;
        rank_sum += in_grp1 as f64 * midrank;
        tie_term += tie_contribution(i - start_idx);
        nonzeros_grp1 += in_grp1;
    }

    // Whatever is left of group 1 sits in the shared zero block
    let zeros_grp1 = n_grp1 - nonzeros_grp1;
    rank_sum += zeros_grp1 as f64 * (1.0 + num_zeros as f64) / 2.0;

    (rank_sum, tie_term)
}

/// Per-gene rank-sum statistics for two groups of cells, fused into the scan
///
/// Group 1 occupies rows `0..n_grp1` of the CSR data and group 2 the remainder,
/// so the caller concatenates the two groups in that order. Reduces each gene's
/// midranks to a rank sum and a tie term (see `rank_sum_two_groups`). Test-only:
/// the reference the gene-wise scans are checked against. The transient
/// is one packed `u32` per stored value next to the CSR.
///
/// Both accumulators are `f64`. The rank sum reaches ~2.5e9 at 50k cells,
/// well past what `f32` can accumulate without swamping the test statistic.
///
/// ### Params
///
/// * `row_ptr` - The row pointer in the given CSR data.
/// * `col_indices` - The col indices of the data.
/// * `data` - The normalised count data, non-negative.
/// * `n_grp1` - Number of leading rows belonging to group 1.
/// * `nrow` - Number of rows (cells) across both groups.
/// * `ncol` - Number of columns (genes).
///
/// ### Returns
///
/// One `(rank_sum_grp1, tie_term)` per gene, where `tie_term` is `sum(t^3 - t)`
/// over the gene's tie groups, including the block of implicit zeros.
#[cfg(test)]
pub(crate) fn csr_rank_sum_stats_two_groups(
    row_ptr: &[usize],
    col_indices: &[u32],
    data: &[f32],
    n_grp1: usize,
    nrow: usize,
    ncol: usize,
) -> Vec<(f64, f64)> {
    let (mut flat, offsets) = bucket_by_column(row_ptr, col_indices, nrow, ncol, |i, row| {
        pack_two_group(data[i], row < n_grp1)
    });

    use rayon::prelude::*;

    split_by_offsets(&mut flat, &offsets)
        .into_par_iter()
        .map_init(Vec::new, |buf, entries| {
            rank_sum_two_groups(entries, buf, n_grp1, nrow)
        })
        .collect()
}

/// `t^3 - t` in exact integer arithmetic.
///
/// `u128` because the implicit-zero block alone reaches `t^3 ~ 1e19` at two
/// million cells, past `u64`.
///
/// ### Params
///
/// * `t` - Size of the tie group.
///
/// ### Returns
///
/// The `t^3 - t` term.
#[inline(always)]
fn tie_contribution_exact(t: u64) -> u128 {
    let t = t as u128;
    t * t * t - t
}

////////////////////
// GeneGroupStats //
////////////////////

/// Marks a group that is not a reference.
const NO_SLOT: usize = usize::MAX;

/// Reference counts are padded to a multiple of this, so the update over the
/// references vectorises without a remainder loop.
const REF_LANES: usize = 4;

/// Tie blocks up to this length are folded in cell by cell.
///
/// Cells with the same count and library size tie, so blocks of a few cells are
/// the common case. Their quadratic pair loop is cheaper than touching every
/// reference, which is what larger blocks do.
const SMALL_BLOCK: usize = 8;

/// Pack a non-negative normalised value and its group into one sortable `u64`.
///
/// ### Params
///
/// * `value` - The normalised value, non-negative (`-0.0` is taken as `0.0`)
/// * `group` - The group label
///
/// ### Returns
///
/// The `f32` bits in the upper half, the group in the lower.
#[inline(always)]
fn pack_group(value: f32, group: u16) -> u64 {
    u64::from((value + 0.0).to_bits()) << 32 | u64::from(group)
}

/// Per-gene Mann-Whitney statistics of many cell groups, from one sort of the
/// gene's non-zeros.
///
/// [Self::sweep_rest] tests every group against all other grouped cells and
/// costs a constant per non-zero. [Self::sweep_pairs] tests every group against
/// each of the references and costs one step per non-zero and reference. All
/// counts are exact integers.
///
/// The struct doubles as per-thread scratch: [Self::gather] and the sweeps
/// reset what they write, so one instance serves every gene a thread sees.
pub struct GeneGroupStats {
    /// Cells per group
    sizes: Vec<usize>,
    /// Non-zero cells per group
    pub nnz: Vec<u64>,
    /// Sum of the normalised values per group
    pub sum: Vec<f64>,
    /// The gene's grouped non-zeros, see [pack_group]
    values: Vec<u64>,
    /// Sort scratch
    sort_buf: Vec<u64>,
    /// `2 U(g, rest)` per group
    u2_rest: Vec<u64>,
    /// `sum (t^3 - t)` over tie blocks of all grouped cells pooled
    tie_pooled: u128,
    /// Column of each reference in the group x reference arrays, [NO_SLOT] for the others
    slot: Vec<usize>,
    /// References plus padding, the row length of the group x reference arrays
    stride: usize,
    /// `2 U(h, r)`, row-major group `h` x reference `r`. Meaningless where both
    /// are the same group.
    u2: Vec<u64>,
    /// `2 n_h n_r`, laid out as `u2`
    pairs2: Vec<u64>,
    /// `sum (e_g^3 - e_g)` over the gene's tie blocks, per group
    tie_own: Vec<u128>,
    /// `sum e_h e_r (e_h + e_r)` over the gene's tie blocks, laid out as `u2`
    tie_cross: Vec<u128>,
    /// Cells per reference strictly below the current block
    less_than: Vec<u64>,
    /// Cells per reference inside the current block
    equal_ref: Vec<u64>,
    /// Cells per group inside the current block
    equal: Vec<u64>,
    /// Groups present in the current block
    active: Vec<usize>,
}

impl GeneGroupStats {
    /// Allocate the statistics and scratch.
    ///
    /// ### Params
    ///
    /// * `sizes` - Number of cells per group.
    /// * `references` - The groups [Self::sweep_pairs] compares against.
    ///   Duplicates are fine, empty if only [Self::sweep_rest] is used.
    ///
    /// ### Returns
    ///
    /// The zeroed structure.
    pub fn new(sizes: &[usize], references: &[usize]) -> Self {
        let n_groups = sizes.len();
        let mut references = references.to_vec();
        references.sort_unstable();
        references.dedup();
        let mut slot = vec![NO_SLOT; n_groups];
        for (s, &r) in references.iter().enumerate() {
            slot[r] = s;
        }
        let stride = match references.len() {
            n @ (0 | 1) => n,
            n => n.next_multiple_of(REF_LANES),
        };
        let mut pairs2 = vec![0; n_groups * stride];
        for (h, &n_h) in sizes.iter().enumerate() {
            for (s, &r) in references.iter().enumerate() {
                pairs2[h * stride + s] = 2 * n_h as u64 * sizes[r] as u64;
            }
        }

        Self {
            sizes: sizes.to_vec(),
            nnz: vec![0; n_groups],
            sum: vec![0.0; n_groups],
            values: Vec::new(),
            sort_buf: Vec::new(),
            u2_rest: vec![0; n_groups],
            tie_pooled: 0,
            slot,
            stride,
            u2: vec![0; n_groups * stride],
            pairs2,
            tie_own: vec![0; n_groups],
            tie_cross: vec![0; n_groups * stride],
            less_than: vec![0; stride],
            equal_ref: vec![0; stride],
            equal: vec![0; n_groups],
            active: Vec::with_capacity(n_groups),
        }
    }

    /// Collect a gene's grouped non-zeros, their counts and sums per group.
    ///
    /// Cheap relative to the sweeps, so the caller can apply the proportion
    /// filter in between and skip the sort for genes it drops.
    ///
    /// ### Params
    ///
    /// * `data_norm` - The gene's normalised values.
    /// * `indices` - The gene's cell indices, aligned with `data_norm`.
    /// * `lookup` - Group label per cell of the store, [NO_GROUP] for cells
    ///   outside every group.
    pub fn gather(&mut self, data_norm: &[f32], indices: &[u32], lookup: &[u16]) {
        self.nnz.fill(0);
        self.sum.fill(0.0);
        self.values.clear();

        for (&cell, &value) in indices.iter().zip(data_norm) {
            let group = lookup[cell as usize];
            if group == NO_GROUP {
                continue;
            }
            self.nnz[group as usize] += 1;
            self.sum[group as usize] += value as f64;
            self.values.push(pack_group(value, group));
        }
    }

    /// Rank the gathered values of every group against all other groups pooled.
    ///
    /// Sums the ranks per group, so the work does not depend on the number of
    /// groups beyond one pass over them.
    pub fn sweep_rest(&mut self) {
        radix_sort_by_key(&mut self.values, &mut self.sort_buf, |e| (e >> 32) as u32);

        // the implicit zeros form the lowest block
        let n_total: usize = self.sizes.iter().sum();
        let zeros = (n_total - self.values.len()) as u64;
        for ((rank2, &size), &nnz) in self.u2_rest.iter_mut().zip(&self.sizes).zip(&self.nnz) {
            *rank2 = (size as u64 - nnz) * (zeros + 1);
        }
        self.tie_pooled = tie_contribution_exact(zeros);

        let mut below = zeros;
        for block in self.values.chunk_by(|a, b| a >> 32 == b >> 32) {
            let t = block.len() as u64;
            let midrank2 = 2 * below + t + 1;
            for &entry in block {
                self.u2_rest[entry as u32 as usize] += midrank2;
            }
            if t > 1 {
                self.tie_pooled += tie_contribution_exact(t);
            }
            below += t;
        }

        // rank sum to U
        for (u2, &size) in self.u2_rest.iter_mut().zip(&self.sizes) {
            let n = size as u64;
            *u2 -= n * (n + 1);
        }
    }

    /// Rank the gathered values of every group against each reference.
    pub fn sweep_pairs(&mut self) {
        self.u2.fill(0);
        self.tie_own.fill(0);
        self.tie_cross.fill(0);
        self.less_than.fill(0);

        // the implicit zeros form the lowest block
        for g in 0..self.sizes.len() {
            let zeros = self.sizes[g] as u64 - self.nnz[g];
            if zeros > 0 {
                self.add_to_block(g, zeros);
            }
        }
        self.close_block();

        let mut values = std::mem::take(&mut self.values);
        radix_sort_by_key(&mut values, &mut self.sort_buf, |e| (e >> 32) as u32);

        for block in values.chunk_by(|a, b| a >> 32 == b >> 32) {
            if block.len() <= SMALL_BLOCK {
                self.fold_small_block(block);
                continue;
            }
            for &entry in block {
                self.add_to_block(entry as u32 as usize, 1);
            }
            self.close_block();
        }

        self.values = values;
    }

    /// Fold a tie block of a few cells into the accumulators.
    ///
    /// Gives what [Self::add_to_block] and [Self::close_block] would: every sum
    /// over groups in the block is written as a sum over its cells.
    ///
    /// ### Params
    ///
    /// * `block` - The packed entries of the block.
    #[inline]
    fn fold_small_block(&mut self, block: &[u64]) {
        let stride = self.stride;

        for &entry in block {
            let h = entry as u32 as usize;
            if stride == 1 {
                self.u2[h] += 2 * self.less_than[0];
                continue;
            }
            let row = &mut self.u2[h * stride..(h + 1) * stride];
            for (u, lt) in row
                .as_chunks_mut::<REF_LANES>()
                .0
                .iter_mut()
                .zip(self.less_than.as_chunks::<REF_LANES>().0)
            {
                for lane in 0..REF_LANES {
                    u[lane] += 2 * lt[lane];
                }
            }
        }

        // an untied value has no tie terms
        if block.len() > 1 {
            for &entry in block {
                self.equal[entry as u32 as usize] += 1;
            }
            for &entry in block {
                let h = entry as u32 as usize;
                let e = self.equal[h];
                self.tie_own[h] += (e * e - 1) as u128;
                for &other in block {
                    let r = other as u32 as usize;
                    let slot = self.slot[r];
                    if slot != NO_SLOT {
                        self.u2[h * stride + slot] += 1;
                        self.tie_cross[h * stride + slot] += (e + self.equal[r]) as u128;
                    }
                }
            }
            for &entry in block {
                self.equal[entry as u32 as usize] = 0;
            }
        }

        for &entry in block {
            let slot = self.slot[entry as u32 as usize];
            if slot != NO_SLOT {
                self.less_than[slot] += 1;
            }
        }
    }

    /// Add cells of a group to the current tie block.
    ///
    /// ### Params
    ///
    /// * `g` - The group.
    /// * `cells` - Number of cells, non-zero.
    #[inline]
    fn add_to_block(&mut self, g: usize, cells: u64) {
        if self.equal[g] == 0 {
            self.active.push(g);
        }
        self.equal[g] += cells;
        if self.slot[g] != NO_SLOT {
            self.equal_ref[self.slot[g]] += cells;
        }
    }

    /// Fold the current tie block into the accumulators and advance
    /// `less_than` past it.
    fn close_block(&mut self) {
        for &h in &self.active {
            let e = self.equal[h];
            let span = h * self.stride..(h + 1) * self.stride;

            let row = &mut self.u2[span.clone()];
            for ((u, &lt), &eq) in row.iter_mut().zip(&self.less_than).zip(&self.equal_ref) {
                *u += e * (2 * lt + eq);
            }

            self.tie_own[h] += tie_contribution_exact(e);
            for (cross, &eq) in self.tie_cross[span].iter_mut().zip(&self.equal_ref) {
                if eq > 0 {
                    *cross += (e * eq) as u128 * (e + eq) as u128;
                }
            }
        }

        for (lt, eq) in self.less_than.iter_mut().zip(&mut self.equal_ref) {
            *lt += *eq;
            *eq = 0;
        }
        for &g in &self.active {
            self.equal[g] = 0;
        }
        self.active.clear();
    }

    /// Index of a pair in the group x reference arrays.
    ///
    /// ### Params
    ///
    /// * `r` - The reference group. Panics if it was not passed to [Self::new].
    /// * `h` - The other group.
    ///
    /// ### Returns
    ///
    /// The flat index.
    #[inline]
    fn pair_index(&self, r: usize, h: usize) -> usize {
        let slot = self.slot[r];
        assert!(slot != NO_SLOT, "group {r} is not a reference");
        h * self.stride + slot
    }

    /// U statistic of a reference against group `h`, after [Self::sweep_pairs].
    ///
    /// ### Params
    ///
    /// * `r` - The reference group.
    /// * `h` - The other group, `!= r`.
    ///
    /// ### Returns
    ///
    /// `U(r, h)`, ties counting a half.
    #[inline]
    pub fn u_pair(&self, r: usize, h: usize) -> f64 {
        let i = self.pair_index(r, h);
        (self.pairs2[i] - self.u2[i]) as f64 / 2.0
    }

    /// `sum (t^3 - t)` over the tie blocks of a reference and group `h` pooled,
    /// after [Self::sweep_pairs].
    ///
    /// ### Params
    ///
    /// * `r` - The reference group.
    /// * `h` - The other group, `!= r`.
    ///
    /// ### Returns
    ///
    /// The pair's tie term.
    #[inline]
    pub fn tie_pair(&self, r: usize, h: usize) -> f64 {
        let cross = self.tie_cross[self.pair_index(r, h)];
        (self.tie_own[r] + self.tie_own[h] + 3 * cross) as f64
    }

    /// U statistic of group `g` against every other group pooled, after
    /// [Self::sweep_rest].
    ///
    /// ### Params
    ///
    /// * `g` - The group.
    ///
    /// ### Returns
    ///
    /// `U(g, rest)`, ties counting a half.
    #[inline]
    pub fn u_rest(&self, g: usize) -> f64 {
        self.u2_rest[g] as f64 / 2.0
    }

    /// `sum (t^3 - t)` over the tie blocks of all grouped cells, after
    /// [Self::sweep_rest].
    ///
    /// ### Returns
    ///
    /// The pooled tie term, shared by every one-vs-rest comparison.
    #[inline]
    pub fn tie_pooled(&self) -> f64 {
        self.tie_pooled as f64
    }
}

///////////
// Tests //
///////////

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    #[test]
    fn test_rank_sum_stats_matches_materialised() {
        // Anchor test: the fused kernel must agree with brute-force midranks
        // and tie groups over the dense columns.
        // Matrix (6 cells x 4 genes), first 3 cells are group 1:
        // [2.0, 0.0, 1.0, 0.0]
        // [0.0, 3.0, 1.0, 0.0]
        // [5.0, 0.0, 0.0, 0.0]
        // [1.0, 3.0, 4.0, 0.0]
        // [0.0, 0.0, 1.0, 0.0]
        // [2.0, 1.0, 0.0, 0.0]
        let row_ptr = vec![0, 2, 4, 5, 8, 9, 11];
        let col_indices: Vec<u32> = vec![0, 2, 1, 2, 0, 0, 1, 2, 2, 0, 1];
        let data = vec![2.0, 1.0, 3.0, 1.0, 5.0, 1.0, 3.0, 4.0, 1.0, 2.0, 1.0];

        let n_grp1 = 3;
        let (nrow, ncol) = (6, 4);

        let stats =
            csr_rank_sum_stats_two_groups(&row_ptr, &col_indices, &data, n_grp1, nrow, ncol);

        let mut dense = vec![[0.0_f32; 4]; nrow];
        for row in 0..nrow {
            for i in row_ptr[row]..row_ptr[row + 1] {
                dense[row][col_indices[i] as usize] = data[i];
            }
        }
        for gene in 0..ncol {
            let column: Vec<f32> = dense.iter().map(|r| r[gene]).collect();
            let midrank = |x: f32| {
                let below = column.iter().filter(|&&y| y < x).count() as f64;
                let tied = column.iter().filter(|&&y| y == x).count() as f64;
                below + (tied + 1.0) / 2.0
            };
            let rank_sum: f64 = column[..n_grp1].iter().map(|&x| midrank(x)).sum();
            let mut tie = 0.0;
            for (i, &x) in column.iter().enumerate() {
                if column[..i].contains(&x) {
                    continue;
                }
                let t = column.iter().filter(|&&y| y == x).count() as f64;
                tie += t * t * t - t;
            }
            assert_relative_eq!(stats[gene].0, rank_sum, epsilon = 1e-9);
            assert_relative_eq!(stats[gene].1, tie, epsilon = 1e-9);
        }

        // Gene 3 is empty, so all six cells share one tie group
        assert_relative_eq!(stats[3].0, 3.0 * 3.5, epsilon = 1e-9);
        assert_relative_eq!(stats[3].1, 6.0 * 6.0 * 6.0 - 6.0, epsilon = 1e-9);
    }

    /// The tie-correction term sums `t^3 - t` over every tie group, including
    /// the implicit group the structural zeros form.
    #[test]
    fn test_rank_sum_stats_tie_term() {
        // Single gene over 6 cells: values [1.0, 1.0, 1.0, 2.0, 2.0, 0.0].
        // Tie groups: three 1.0s, two 2.0s and a single implicit zero.
        // S = (27 - 3) + (8 - 2) + (1 - 1) = 30
        let row_ptr = vec![0, 1, 2, 3, 4, 5, 5];
        let col_indices: Vec<u32> = vec![0, 0, 0, 0, 0];
        let data = vec![1.0, 1.0, 1.0, 2.0, 2.0];

        let stats = csr_rank_sum_stats_two_groups(&row_ptr, &col_indices, &data, 3, 6, 1);

        assert_relative_eq!(stats[0].1, 30.0, epsilon = 1e-9);
        // Zero sits at rank 1, the three 1.0s share midrank 3, the two 2.0s
        // share midrank 5.5. Group 1 is the first three cells, all 1.0s.
        assert_relative_eq!(stats[0].0, 9.0, epsilon = 1e-9);
    }

    /// With every value distinct there is no tie group, so the correction term
    /// has to be exactly zero rather than merely small.
    #[test]
    fn test_rank_sum_stats_no_ties() {
        // Six distinct values, no zeros: S must be exactly 0.
        let row_ptr = vec![0, 1, 2, 3, 4, 5, 6];
        let col_indices: Vec<u32> = vec![0, 0, 0, 0, 0, 0];
        let data = vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0];

        let stats = csr_rank_sum_stats_two_groups(&row_ptr, &col_indices, &data, 3, 6, 1);

        assert_relative_eq!(stats[0].1, 0.0, epsilon = 1e-9);
        // Group 1 holds the three lowest values, so ranks 1 + 2 + 3
        assert_relative_eq!(stats[0].0, 6.0, epsilon = 1e-9);
    }

    /// The radix sort orders like a comparison sort, for any key range and for
    /// odd and even pass counts, and leaves constant keys alone.
    #[test]
    fn test_radix_sort_by_key() {
        let mut buf = Vec::new();
        for mask in [0, 0xff, 0xf_ffff, 0x3ff_ffff, u32::MAX] {
            let mut state = 0x9e37_79b9_u64;
            let mut data: Vec<u64> = (0..3 * RADIX_MIN_LEN as u64)
                .map(|i| {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                    u64::from((state >> 32) as u32 & mask) << 32 | i
                })
                .collect();
            let mut expected = data.clone();
            expected.sort_unstable();
            radix_sort_by_key(&mut data, &mut buf, |e| (e >> 32) as u32);
            assert_eq!(data, expected, "mask {mask:x}");
        }
    }

    /// Reference `(U, tie term)` of cells `a` against cells `b` for one gene,
    /// via the two-group kernel on a single-column CSR.
    fn two_group_reference(column: &[f32], a: &[usize], b: &[usize]) -> (f64, f64) {
        let mut row_ptr = vec![0_usize];
        let mut col_indices: Vec<u32> = Vec::new();
        let mut data: Vec<f32> = Vec::new();
        for &cell in a.iter().chain(b) {
            if column[cell] != 0.0 {
                col_indices.push(0);
                data.push(column[cell]);
            }
            row_ptr.push(col_indices.len());
        }

        let (rank_sum, tie) = csr_rank_sum_stats_two_groups(
            &row_ptr,
            &col_indices,
            &data,
            a.len(),
            a.len() + b.len(),
            1,
        )[0];
        let n1 = a.len() as f64;
        (rank_sum - n1 * (n1 + 1.0) / 2.0, tie)
    }

    /// Run [GeneGroupStats] on one gene column.
    fn group_stats(column: &[f32], lookup: &[u16], sizes: &[usize]) -> GeneGroupStats {
        let mut indices: Vec<u32> = Vec::new();
        let mut data: Vec<f32> = Vec::new();
        for (cell, &v) in column.iter().enumerate() {
            if v != 0.0 {
                indices.push(cell as u32);
                data.push(v);
            }
        }

        let references: Vec<usize> = (0..sizes.len()).collect();
        let mut stats = GeneGroupStats::new(sizes, &references);
        stats.gather(&data, &indices, lookup);
        stats.sweep_rest();
        stats.sweep_pairs();
        stats
    }

    /// Every pair and every one-vs-rest out of the single sweep must match the
    /// two-group kernel run on those groups alone, U and tie term both, with
    /// ties inside and across groups, zeros, and an ungrouped cell.
    #[test]
    fn test_group_stats_matches_two_group_kernel() {
        // 10 cells, cell 9 in no group
        let groups: Vec<Vec<usize>> = vec![vec![0, 1, 2], vec![3, 4, 5, 6], vec![7, 8]];
        let mut lookup = vec![NO_GROUP; 10];
        for (g, cells) in groups.iter().enumerate() {
            for &c in cells {
                lookup[c] = g as u16;
            }
        }
        let sizes: Vec<usize> = groups.iter().map(|g| g.len()).collect();

        let columns: [[f32; 10]; 4] = [
            [1.0, 2.0, 0.0, 2.0, 0.0, 1.0, 3.0, 2.0, 0.0, 5.0],
            [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0],
            [4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0],
            [0.0, 7.0, 6.0, 1.0, 2.0, 3.0, 0.0, 0.0, 9.0, 0.0],
        ];

        for (gene, column) in columns.iter().enumerate() {
            let stats = group_stats(column, &lookup, &sizes);

            for g in 0..3 {
                for h in (0..3).filter(|&h| h != g) {
                    let (u, tie) = two_group_reference(column, &groups[g], &groups[h]);
                    assert_relative_eq!(stats.u_pair(g, h), u, epsilon = 1e-12);
                    assert_relative_eq!(stats.tie_pair(g, h), tie, epsilon = 1e-12);
                }

                let rest: Vec<usize> = (0..3)
                    .filter(|&h| h != g)
                    .flat_map(|h| groups[h].iter().copied())
                    .collect();
                let (u, tie) = two_group_reference(column, &groups[g], &rest);
                assert_relative_eq!(stats.u_rest(g), u, epsilon = 1e-12);
                assert_relative_eq!(stats.tie_pooled(), tie, epsilon = 1e-12);
            }

            // the ungrouped cell 9 never reaches the counts
            let nnz: u64 = stats.nnz.iter().sum();
            let expected = column[..9].iter().filter(|&&v| v != 0.0).count() as u64;
            assert_eq!(nnz, expected, "gene {gene}");
        }
    }

    /// Tie blocks on both sides of [SMALL_BLOCK], with one, some and all groups
    /// as references, must match the two-group kernel exactly.
    #[test]
    fn test_group_stats_block_sizes_and_references() {
        let n_groups = 6;
        let lookup: Vec<u16> = (0..240).map(|c| (c * 7 % n_groups) as u16).collect();
        let groups: Vec<Vec<usize>> = (0..n_groups)
            .map(|g| (0..240).filter(|&c| lookup[c] as usize == g).collect())
            .collect();
        let sizes: Vec<usize> = groups.iter().map(Vec::len).collect();

        // few levels give large blocks, many levels small ones
        for levels in [3_u64, 20, 90, 2_000] {
            let mut state = levels;
            let column: Vec<f32> = (0..240)
                .map(|_| {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                    ((state >> 33) % levels) as f32
                })
                .collect();
            let (indices, data): (Vec<u32>, Vec<f32>) = column
                .iter()
                .enumerate()
                .filter(|&(_, &v)| v != 0.0)
                .map(|(c, &v)| (c as u32, v))
                .unzip();

            for references in [vec![4], vec![5, 1], (0..n_groups).collect()] {
                let mut stats = GeneGroupStats::new(&sizes, &references);
                stats.gather(&data, &indices, &lookup);
                stats.sweep_pairs();
                for &r in &references {
                    for h in (0..n_groups).filter(|&h| h != r) {
                        let (u, tie) = two_group_reference(&column, &groups[r], &groups[h]);
                        assert_eq!(stats.u_pair(r, h), u, "{levels} levels, {r} vs {h}");
                        assert_eq!(stats.tie_pair(r, h), tie, "{levels} levels, {r} vs {h}");
                    }
                }
            }
        }
    }

    /// Reusing one instance across genes must not leak state from the
    /// previous gene.
    #[test]
    fn test_group_stats_scratch_reuse() {
        let lookup = vec![0_u16, 0, 1, 1];
        let sizes = [2_usize, 2];
        let a = [1.0_f32, 2.0, 3.0, 4.0];
        let b = [4.0_f32, 3.0, 0.0, 1.0];

        let fresh = group_stats(&b, &lookup, &sizes);

        let mut reused = GeneGroupStats::new(&sizes, &[0, 1]);
        for column in [&a, &b] {
            let mut indices: Vec<u32> = Vec::new();
            let mut data: Vec<f32> = Vec::new();
            for (cell, &v) in column.iter().enumerate() {
                if v != 0.0 {
                    indices.push(cell as u32);
                    data.push(v);
                }
            }
            reused.gather(&data, &indices, &lookup);
            reused.sweep_rest();
            reused.sweep_pairs();
        }

        assert_eq!(reused.u_pair(0, 1), fresh.u_pair(0, 1));
        assert_eq!(reused.tie_pair(0, 1), fresh.tie_pair(0, 1));
        assert_eq!(reused.tie_pooled(), fresh.tie_pooled());
        assert_eq!(reused.nnz, fresh.nnz);
        assert_eq!(reused.sum, fresh.sum);
        // group 0 sits entirely above group 1
        assert_eq!(fresh.u_pair(0, 1), 4.0);
    }
}
