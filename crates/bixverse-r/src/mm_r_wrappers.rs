//! Contains R-specific functions for multi modal single cell data, especially
//! around extracting method-specific parameters from lists.

use extendr_api::{List, Robj};
use std::collections::HashMap;

use crate::r_rust_interface::{r_list_count, r_list_real, r_list_to_map};
use crate::{prelude::VecConvert, single_cell::multi_modal::wnn::parse_sigma_method};
use bixverse_rs::single_cell::sc_processing::knn::KnnParams;

use crate::FromRList;
use bixverse_rs::single_cell::multi_modal::{adt::dsb::DsbParams, wnn::WnnParams};
use bixverse_rs::single_cell::sc_analysis::scslide::{SampleDmParams, ScSlideParams};

///////////////
// WnnParams //
///////////////

impl FromRList for WnnParams {
    /// Generate WnnParams from a flat R list. Falls back to defaults for any
    /// missing field.
    ///
    /// ### Params
    ///
    /// * `r_list` - The R list to parse
    ///
    /// ### Returns
    ///
    /// The [WnnParams]
    fn from_r_list(r_list: List) -> extendr_api::Result<Self> {
        let knn_params = KnnParams::from_r_list(r_list.clone())?;
        let params: HashMap<&str, Robj> = r_list_to_map(r_list)?;
        let defaults = Self::default();

        let k_nn = params
            .get("k_nn")
            .and_then(|v| v.as_integer())
            .map(|v| v as usize)
            .unwrap_or(defaults.k_nn);

        let knn_range = params
            .get("knn_range")
            .and_then(|v| v.as_integer())
            .map(|v| v as usize)
            .unwrap_or(defaults.knn_range);

        let sigma_method = match params.get("sigma_method").and_then(|v| v.as_str()) {
            Some(s) => parse_sigma_method(s)
                .ok_or_else(|| extendr_api::Error::Other(format!("Invalid sigma_method: {s}")))?,
            None => defaults.sigma_method,
        };

        let sigma_idx = params
            .get("sigma_idx")
            .and_then(|v| v.as_integer())
            .map(|v| v as usize)
            .unwrap_or(defaults.sigma_idx);

        let s_nn = params
            .get("s_nn")
            .and_then(|v| v.as_integer())
            .map(|v| v as usize)
            .unwrap_or(defaults.s_nn);

        let sd_scale = params
            .get("sd_scale")
            .and_then(|v| v.as_real())
            .map(|v| v as f32)
            .unwrap_or(defaults.sd_scale);

        let kernel_power = params
            .get("kernel_power")
            .and_then(|v| v.as_real())
            .map(|v| v as f32)
            .unwrap_or(defaults.kernel_power);

        let cross_const = params
            .get("cross_const")
            .and_then(|v| v.as_real())
            .map(|v| v as f32)
            .unwrap_or(defaults.cross_const);

        let sigma_floor = params
            .get("sigma_floor")
            .and_then(|v| v.as_real())
            .map(|v| v as f32)
            .unwrap_or(defaults.sigma_floor);

        Ok(Self {
            k_nn,
            knn_range,
            sigma_method,
            sigma_idx,
            s_nn,
            sd_scale,
            kernel_power,
            cross_const,
            sigma_floor,
            knn_params,
        })
    }
}

///////////////
// DspParams //
///////////////

/// Generate the DsbParams from an R list + isotype indices
///
/// ### Params
///
/// * `r_list` - The R list to parse
/// * `isotype_indices` - The indices of the isotypes in the data
///
/// ### Returns
///
/// The [DsbParams]
pub fn dsb_params_from_r_list(
    r_list: List,
    isotype_indices: Vec<i32>,
) -> extendr_api::Result<DsbParams> {
    let params: HashMap<&str, Robj> = r_list_to_map(r_list)?;
    let defaults = DsbParams::default();

    let denoise_counts = params
        .get("denoise_counts")
        .and_then(|v| v.as_bool())
        .unwrap_or(defaults.denoise_counts);

    let use_isotype_controls = params
        .get("use_isotype_controls")
        .and_then(|v| v.as_bool())
        .unwrap_or(defaults.use_isotype_controls);

    let isotype_indices = isotype_indices.r_int_convert();

    let pseudocount = params
        .get("pseudocount")
        .and_then(|v| v.as_real())
        .unwrap_or(defaults.pseudocount);

    let quantile_low = params.get("quantile_low").and_then(|v| v.as_real());
    let quantile_high = params.get("quantile_high").and_then(|v| v.as_real());
    let quantile_clip = match (quantile_low, quantile_high) {
        (Some(lo), Some(hi)) => Some((lo, hi)),
        _ => defaults.quantile_clip,
    };

    Ok(DsbParams {
        denoise_counts,
        use_isotype_controls,
        isotype_indices,
        pseudocount,
        quantile_clip,
    })
}

/////////////
// scSLIDE //
/////////////

impl FromRList for ScSlideParams {
    /// Generate ScSlideParams from a flat R list. Falls back to defaults for
    /// any missing field.
    ///
    /// ### Params
    ///
    /// * `r_list` - The R list to parse
    ///
    /// ### Returns
    ///
    /// The [ScSlideParams], or an error if `modality_weights` is not two
    /// numbers
    fn from_r_list(r_list: List) -> extendr_api::Result<Self> {
        let knn_params = KnnParams::from_r_list(r_list.clone())?;
        let params: HashMap<&str, Robj> = r_list_to_map(r_list)?;
        let d = Self::default();
        let count = |key: &str, default: usize| -> extendr_api::Result<usize> {
            Ok(r_list_count(&params, key)?.unwrap_or(default))
        };
        let real = |key: &str, default: f64| -> extendr_api::Result<f64> {
            Ok(r_list_real(&params, key)?.unwrap_or(default))
        };

        let modality_weights = match params.get("modality_weights") {
            Some(v) => match v.as_real_vector().as_deref() {
                Some([pca, pls]) => [*pca as f32, *pls as f32],
                _ => {
                    return Err(extendr_api::Error::Other(
                        "'modality_weights' must be two numbers".to_string(),
                    ));
                }
            },
            None => d.modality_weights,
        };

        Ok(Self {
            n_cells_per_donor: count("n_cells_per_donor", d.n_cells_per_donor)?,
            n_landmarks: count("n_landmarks", d.n_landmarks)?,
            n_comp: count("n_comp", d.n_comp)?,
            add_cor_genes: params
                .get("add_cor_genes")
                .and_then(|v| v.as_bool())
                .unwrap_or(d.add_cor_genes),
            cor_top_prop: real("cor_top_prop", d.cor_top_prop)?,
            cor_min_pct: real("cor_min_pct", d.cor_min_pct)?,
            cor_min_cells: count("cor_min_cells", d.cor_min_cells)?,
            scale_max: real("scale_max", d.scale_max)?,
            n_folds: count("n_folds", d.n_folds)?,
            wnn_k: count("wnn_k", d.wnn_k)?,
            knn_range: count("knn_range", d.knn_range)?,
            sigma_k: count("sigma_k", d.sigma_k)?,
            modality_weights,
            k_count: count("k_count", d.k_count)?,
            leverage_n_sketch: count("leverage_n_sketch", d.leverage_n_sketch)?,
            leverage_eps: real("leverage_eps", d.leverage_eps)?,
            knn_params,
        })
    }
}

impl FromRList for SampleDmParams {
    /// Generate SampleDmParams from an R list. Falls back to defaults for any
    /// missing field.
    ///
    /// ### Params
    ///
    /// * `r_list` - The R list to parse
    ///
    /// ### Returns
    ///
    /// The [SampleDmParams]
    fn from_r_list(r_list: List) -> extendr_api::Result<Self> {
        let params: HashMap<&str, Robj> = r_list_to_map(r_list)?;
        let d = Self::default();

        Ok(Self {
            n_dcs: r_list_count(&params, "n_dcs")?.unwrap_or(d.n_dcs),
            k: r_list_count(&params, "k")?.unwrap_or(d.k),
            t: r_list_count(&params, "t")?.unwrap_or(d.t),
            alpha_norm: r_list_real(&params, "alpha_norm")?.unwrap_or(d.alpha_norm),
            scale_max: r_list_real(&params, "scale_max")?.unwrap_or(d.scale_max),
        })
    }
}
