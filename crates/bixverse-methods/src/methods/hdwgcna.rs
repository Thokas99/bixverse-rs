//! Weighted gene co-expression network analysis for prepared expression matrices.

use bixverse_core::core::base::cors_similarity::column_pairwise_cor;
use bixverse_core::errors::CoreErrors;
use faer::{Mat, MatRef};

use crate::errors::MethodsErrors;

/// Adjacency transformation applied to correlation values.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub enum NetworkType {
    /// Shift correlation to `[0, 1]` before raising it to the selected power.
    #[default]
    Signed,
    /// Raise absolute correlation to the selected power.
    Unsigned,
    /// Raise positive correlation to the selected power and discard negative values.
    SignedHybrid,
}

/// Correlation method used for gene-pair similarities.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub enum CorrelationMethod {
    /// Pearson product-moment correlation.
    #[default]
    Pearson,
    /// Pearson correlation of column ranks.
    Spearman,
    /// Tukey biweight midcorrelation with tuning constant nine.
    Bicor,
}

/// Scale-free topology and connectivity metrics for one soft-thresholding power.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PowerFit {
    /// Soft-thresholding power.
    pub power: u32,
    /// Signed coefficient of determination for log connectivity frequencies.
    pub scale_free_fit_r_squared: f64,
    /// Slope of log frequency against log connectivity.
    pub slope: f64,
    /// Mean node connectivity after soft-thresholding.
    pub mean_connectivity: f64,
}

/// Evaluate scale-free fit and mean connectivity at each candidate power.
///
/// `expr` has samples in rows and genes in columns. Adjacency diagonals are
/// excluded from connectivity. Constant genes have zero off-diagonal
/// correlation.
pub fn test_soft_powers(
    expr: MatRef<'_, f64>,
    powers: &[u32],
    network_type: NetworkType,
    correlation: CorrelationMethod,
) -> Result<Vec<PowerFit>, MethodsErrors> {
    validate_expression(expr, powers)?;

    let correlations = correlation_matrix(expr, correlation);
    let n_genes = expr.ncols();
    let mut fits = Vec::with_capacity(powers.len());

    for &power in powers {
        let mut connectivity = vec![0.0; n_genes];
        for i in 0..n_genes {
            for j in 0..n_genes {
                if i != j {
                    connectivity[i] += adjacency(correlations[(i, j)], power, network_type);
                }
            }
        }

        let (scale_free_fit_r_squared, slope) = scale_free_fit(&connectivity);
        let mean_connectivity = connectivity.iter().sum::<f64>() / n_genes as f64;
        fits.push(PowerFit {
            power,
            scale_free_fit_r_squared,
            slope,
            mean_connectivity,
        });
    }

    Ok(fits)
}

fn validate_expression(
    expr: MatRef<'_, f64>,
    powers: &[u32],
) -> Result<(), MethodsErrors> {
    if expr.nrows() < 3 || expr.ncols() < 2 {
        return Err(CoreErrors::InvalidArgument(
            "hdWGCNA needs at least three samples and two genes".to_owned(),
        )
        .into());
    }
    if powers.is_empty() || powers.contains(&0) {
        return Err(CoreErrors::InvalidArgument(
            "hdWGCNA powers must be non-empty and greater than zero".to_owned(),
        )
        .into());
    }
    if (0..expr.nrows()).any(|i| (0..expr.ncols()).any(|j| !expr[(i, j)].is_finite())) {
        return Err(CoreErrors::InvalidArgument(
            "hdWGCNA expression must contain only finite values".to_owned(),
        )
        .into());
    }
    Ok(())
}

fn correlation_matrix(expr: MatRef<'_, f64>, method: CorrelationMethod) -> Mat<f64> {
    let n_genes = expr.ncols();
    let mut result = match method {
        CorrelationMethod::Pearson => column_pairwise_cor(&expr, false),
        CorrelationMethod::Spearman => column_pairwise_cor(&expr, true),
        CorrelationMethod::Bicor => biweight_correlation_matrix(expr),
    };

    for i in 0..n_genes {
        result[(i, i)] = 1.0;
        for j in (i + 1)..n_genes {
            let value = result[(i, j)];
            let value = if value.is_finite() {
                value.clamp(-1.0, 1.0)
            } else {
                0.0
            };
            result[(i, j)] = value;
            result[(j, i)] = value;
        }
    }

    result
}

fn biweight_correlation_matrix(expr: MatRef<'_, f64>) -> Mat<f64> {
    let n_samples = expr.nrows();
    let n_genes = expr.ncols();
    let pearson = column_pairwise_cor(&expr, false);
    let columns: Vec<_> = (0..n_genes)
        .map(|j| {
            let values: Vec<_> = (0..n_samples).map(|i| expr[(i, j)]).collect();
            let center = median(&values);
            let deviations: Vec<_> = values.iter().map(|value| (value - center).abs()).collect();
            let mad = median(&deviations);
            let weighted: Vec<_> = if mad == 0.0 {
                Vec::new()
            } else {
                values
                    .iter()
                    .map(|value| {
                        let u = (value - center) / (9.0 * mad);
                        if u.abs() < 1.0 {
                            (value - center) * (1.0 - u * u).powi(2)
                        } else {
                            0.0
                        }
                    })
                    .collect()
            };
            let norm = weighted.iter().map(|value| value * value).sum::<f64>().sqrt();
            (weighted, norm, mad == 0.0 || norm == 0.0)
        })
        .collect();

    let mut result = Mat::<f64>::zeros(n_genes, n_genes);
    for i in 0..n_genes {
        result[(i, i)] = 1.0;
        for j in (i + 1)..n_genes {
            let (wx, nx, fallback_x) = &columns[i];
            let (wy, ny, fallback_y) = &columns[j];
            let value = if *fallback_x || *fallback_y {
                pearson[(i, j)]
            } else {
                let covariance = wx.iter().zip(wy).map(|(a, b)| a * b).sum::<f64>();
                covariance / (nx * ny)
            };
            result[(i, j)] = value;
            result[(j, i)] = value;
        }
    }
    result
}

fn median(values: &[f64]) -> f64 {
    let mut sorted = values.to_vec();
    sorted.sort_by(f64::total_cmp);
    let middle = sorted.len() / 2;
    if sorted.len() % 2 == 0 {
        (sorted[middle - 1] + sorted[middle]) * 0.5
    } else {
        sorted[middle]
    }
}

fn adjacency(correlation: f64, power: u32, network_type: NetworkType) -> f64 {
    let base = match network_type {
        NetworkType::Signed => (correlation + 1.0) * 0.5,
        NetworkType::Unsigned => correlation.abs(),
        NetworkType::SignedHybrid => correlation.max(0.0),
    };
    base.powf(f64::from(power))
}

fn scale_free_fit(connectivity: &[f64]) -> (f64, f64) {
    let positive: Vec<_> = connectivity
        .iter()
        .copied()
        .filter(|value| value.is_finite() && *value > 0.0)
        .collect();
    if positive.len() < 2 {
        return (0.0, 0.0);
    }

    let min = positive.iter().copied().fold(f64::INFINITY, f64::min);
    let max = positive.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if max <= min {
        return (0.0, 0.0);
    }

    let width = (max - min) / 10.0;
    let mut counts = [0usize; 10];
    for value in positive.iter().copied() {
        let bin = (((value - min) / width).floor() as usize).min(9);
        counts[bin] += 1;
    }

    let mut points = Vec::with_capacity(10);
    for (index, count) in counts.into_iter().enumerate() {
        if count == 0 {
            continue;
        }
        let center = min + (index as f64 + 0.5) * width;
        points.push((center.log10(), (count as f64).log10()));
    }
    if points.len() < 2 {
        return (0.0, 0.0);
    }

    let mean_x = points.iter().map(|point| point.0).sum::<f64>() / points.len() as f64;
    let mean_y = points.iter().map(|point| point.1).sum::<f64>() / points.len() as f64;
    let (mut covariance, mut square_x, mut square_y) = (0.0, 0.0, 0.0);
    for &(x, y) in &points {
        let centered_x = x - mean_x;
        let centered_y = y - mean_y;
        covariance += centered_x * centered_y;
        square_x += centered_x * centered_x;
        square_y += centered_y * centered_y;
    }
    if square_x == 0.0 || square_y == 0.0 {
        return (0.0, 0.0);
    }

    let slope = covariance / square_x;
    let r_squared = covariance * covariance / (square_x * square_y);
    (-slope.signum() * r_squared, slope)
}

#[cfg(test)]
fn select_power(
    fits: &[PowerFit],
    min_power: u32,
    scale_free_fit_cut: f64,
) -> Result<u32, MethodsErrors> {
    fits.iter()
        .filter(|fit| {
            fit.power > min_power && fit.scale_free_fit_r_squared >= scale_free_fit_cut
        })
        .map(|fit| fit.power)
        .min()
        .ok_or_else(|| {
            CoreErrors::InvalidArgument(
                "hdWGCNA found no power above min_power that meets the scale-free fit cutoff"
                    .to_owned(),
            )
            .into()
        })
}

#[cfg(test)]
mod tests {
    use super::*;
    use faer::Mat;

    #[test]
    fn test_soft_powers_reports_uniform_connectivity() {
        let expression = Mat::from_fn(4, 4, |i, _| (i + 1) as f64);
        let fits = test_soft_powers(
            expression.as_ref(),
            &[1],
            NetworkType::Signed,
            CorrelationMethod::Pearson,
        )
        .unwrap();

        assert_eq!(fits.len(), 1);
        assert_eq!(fits[0].power, 1);
        assert!((fits[0].mean_connectivity - 3.0).abs() < 1e-12);
        assert_eq!(fits[0].scale_free_fit_r_squared, 0.0);
        assert_eq!(fits[0].slope, 0.0);
    }

    #[test]
    fn test_scale_free_fit_is_negative_slope_for_heavy_tailed_connectivity() {
        let mut connectivity = Vec::new();
        for (degree, count) in [
            (1.0, 100),
            (2.0, 25),
            (3.0, 11),
            (4.0, 6),
            (5.0, 4),
            (6.0, 3),
            (7.0, 2),
            (8.0, 2),
            (9.0, 1),
        ] {
            connectivity.extend(std::iter::repeat_n(degree, count));
        }

        let (r_squared, slope) = scale_free_fit(&connectivity);

        assert!(slope < 0.0);
        assert!(r_squared > 0.8);
    }

    #[test]
    fn test_soft_powers_applies_network_type_transform() {
        let expression = Mat::from_fn(4, 2, |i, j| {
            if j == 0 { i as f64 } else { (3 - i) as f64 }
        });
        let fits = [NetworkType::Signed, NetworkType::Unsigned, NetworkType::SignedHybrid]
            .map(|network_type| {
                test_soft_powers(
                    expression.as_ref(),
                    &[1],
                    network_type,
                    CorrelationMethod::Pearson,
                )
                .unwrap()[0]
                    .mean_connectivity
            });

        assert_eq!(fits[0], 0.0);
        assert!((fits[1] - 1.0).abs() < 1e-12);
        assert_eq!(fits[2], 0.0);
    }

    #[test]
    fn test_soft_powers_preserves_requested_power_order() {
        let expression = Mat::from_fn(4, 3, |i, _| (i + 1) as f64);
        let fits = test_soft_powers(
            expression.as_ref(),
            &[2, 1],
            NetworkType::Signed,
            CorrelationMethod::Pearson,
        )
        .unwrap();

        assert_eq!(fits.iter().map(|fit| fit.power).collect::<Vec<_>>(), [2, 1]);
    }

    #[test]
    fn test_bicor_resists_an_outlier_that_reverses_pearson() {
        let x: Vec<_> = (0..100)
            .map(f64::from)
            .chain([10_000.0])
            .collect();
        let y: Vec<_> = (1..=100)
            .map(f64::from)
            .chain([-10_000.0])
            .collect();
        let expression = Mat::from_fn(x.len(), 2, |i, j| if j == 0 { x[i] } else { y[i] });
        let pearson = correlation_matrix(expression.as_ref(), CorrelationMethod::Pearson);
        let bicor = correlation_matrix(expression.as_ref(), CorrelationMethod::Bicor);

        assert!(pearson[(0, 1)] < 0.0);
        assert!(bicor[(0, 1)] > 0.99);
    }

    #[test]
    fn test_soft_powers_constant_gene_has_zero_connectivity() {
        let expression = Mat::from_fn(4, 2, |i, j| if j == 0 { 5.0 } else { i as f64 });
        let fits = test_soft_powers(
            expression.as_ref(),
            &[1],
            NetworkType::Unsigned,
            CorrelationMethod::Pearson,
        )
        .unwrap();

        assert_eq!(fits[0].mean_connectivity, 0.0);
        assert_eq!(fits[0].scale_free_fit_r_squared, 0.0);
    }

    #[test]
    fn test_soft_powers_rejects_nonfinite_expression() {
        let expression = Mat::from_fn(3, 2, |i, j| {
            if i == 1 && j == 1 { f64::NAN } else { i as f64 }
        });

        assert!(test_soft_powers(
            expression.as_ref(),
            &[1],
            NetworkType::Signed,
            CorrelationMethod::Pearson,
        )
        .is_err());
    }

    #[test]
    fn test_soft_powers_requires_three_samples_and_two_genes() {
        let too_few_samples = Mat::from_fn(2, 2, |i, j| (i + j) as f64);
        let too_few_genes = Mat::from_fn(3, 1, |i, _| i as f64);

        assert!(test_soft_powers(
            too_few_samples.as_ref(),
            &[1],
            NetworkType::Signed,
            CorrelationMethod::Pearson,
        )
        .is_err());
        assert!(test_soft_powers(
            too_few_genes.as_ref(),
            &[1],
            NetworkType::Signed,
            CorrelationMethod::Pearson,
        )
        .is_err());
    }

    #[test]
    fn test_soft_powers_rejects_empty_and_zero_powers() {
        let expression = Mat::from_fn(3, 2, |i, j| (i + j) as f64);

        assert!(test_soft_powers(
            expression.as_ref(),
            &[],
            NetworkType::Signed,
            CorrelationMethod::Pearson,
        )
        .is_err());
        assert!(test_soft_powers(
            expression.as_ref(),
            &[0],
            NetworkType::Signed,
            CorrelationMethod::Pearson,
        )
        .is_err());
    }

    #[test]
    fn test_auto_power_selects_lowest_qualifying_power_above_minimum() {
        let fits = [
            PowerFit {
                power: 3,
                scale_free_fit_r_squared: 0.9,
                slope: -1.0,
                mean_connectivity: 2.0,
            },
            PowerFit {
                power: 4,
                scale_free_fit_r_squared: 0.79,
                slope: -1.0,
                mean_connectivity: 1.5,
            },
            PowerFit {
                power: 6,
                scale_free_fit_r_squared: 0.8,
                slope: -1.0,
                mean_connectivity: 1.0,
            },
            PowerFit {
                power: 8,
                scale_free_fit_r_squared: 0.9,
                slope: -1.0,
                mean_connectivity: 0.5,
            },
        ];

        assert_eq!(select_power(&fits, 3, 0.8).unwrap(), 6);
    }

    #[test]
    fn test_auto_power_errors_when_no_candidate_meets_fit_cutoff() {
        let fits = [PowerFit {
            power: 4,
            scale_free_fit_r_squared: 0.79,
            slope: -1.0,
            mean_connectivity: 1.5,
        }];

        assert!(select_power(&fits, 3, 0.8).is_err());
    }
}
