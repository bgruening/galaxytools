"""Generate interactive regression plots from true and predicted targets."""

import argparse
from dataclasses import dataclass
from html import escape
from pathlib import Path
from typing import Dict, List, Optional, Tuple, Union

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots


FilePath = Union[str, Path]
Metrics = Dict[str, Union[int, float]]
RESIDUAL_LABEL = "Residual (predicted − true)"
SINGLE_PLOT_WIDTH = 1100
SINGLE_PLOT_HEIGHT = 900

# Distinct blue, vermilion and green inks for figures and vector exports.
COLORS = {
    "actual": "#0072B2",
    "predicted": "#D55E00",
    "residual": "#009E73",
    "reference": "#343A40",
    "text": "#20262E",
    "grid": "#E5E7EB",
}
# Shared, ordered multi-hue scale: low density is purple and peaks are yellow.
# White is reserved for empty bins and the region outside the KDE contours.
DENSITY_COLORSCALE = [
    [0.0, "#FFFFFF"],
    [0.001, "#440154"],
    [0.2, "#414487"],
    [0.4, "#2A788E"],
    [0.6, "#22A884"],
    [0.8, "#7AD151"],
    [1.0, "#FDE725"],
]
KDE_COLORSCALE = [
    [0.0, "#440154"],
    [0.2, "#414487"],
    [0.4, "#2A788E"],
    [0.6, "#22A884"],
    [0.8, "#7AD151"],
    [1.0, "#FDE725"],
]


@dataclass
class RegressionData:
    """Validated observations and model predictions, paired by row position."""

    actual: np.ndarray
    predicted: np.ndarray
    prediction_name: str

    @property
    def axis_bounds(self) -> List[float]:
        """Return padded bounds shared by both parity axes."""
        low = min(self.actual.min(), self.predicted.min())
        high = max(self.actual.max(), self.predicted.max())
        padding = (high - low) * 0.05 if high > low else max(abs(low) * 0.05, 1.0)
        return [low - padding, high + padding]


def load_values(
    actual_file: FilePath,
    prediction_file: FilePath,
    header: bool = True,
) -> RegressionData:
    """Read numeric observations without dropping or reordering invalid rows."""
    actual = pd.read_csv(actual_file, sep="\t", header=0 if header else None)
    predicted = pd.read_csv(prediction_file, sep="\t", header=0 if header else None)
    if len(actual) != len(predicted) or len(actual) == 0:
        raise ValueError(
            "True and predicted files must contain the same nonzero number of rows."
        )

    selected = predicted.iloc[:, -1]
    try:
        actual_values = actual.iloc[:, -1].to_numpy(dtype=float)
        predicted_values = selected.to_numpy(dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValueError(
            "Selected true and prediction columns must contain numeric values."
        ) from exc
    if not np.isfinite(actual_values).all() or not np.isfinite(predicted_values).all():
        raise ValueError(
            "Selected values must be finite: missing values, NaN and infinity "
            "are not supported."
        )

    prediction_name = str(selected.name) if header else "Predicted"
    return RegressionData(actual_values, predicted_values, prediction_name)


def calculate_metrics(actual: np.ndarray, predicted: np.ndarray) -> Metrics:
    """Calculate regression scores; R² is undefined for constant targets."""
    residual = predicted - actual
    squared_error = np.sum(residual**2)
    total_variation = np.sum((actual - actual.mean()) ** 2)
    pearson, spearman = calculate_correlations(actual, predicted)
    return {
        "N": len(actual),
        "R2": 1 - squared_error / total_variation if total_variation > 0 else np.nan,
        "MAE": np.mean(np.abs(residual)),
        "RMSE": np.sqrt(np.mean(residual**2)),
        "Bias": np.mean(residual),
        "Pearson_r": pearson,
        "Spearman_rho": spearman,
    }


def calculate_correlations(
    actual: np.ndarray, predicted: np.ndarray
) -> Tuple[float, float]:
    """Return Pearson r and tie-aware Spearman rho, or NaN if undefined."""
    if len(actual) < 2 or np.ptp(actual) == 0 or np.ptp(predicted) == 0:
        return np.nan, np.nan
    actual_series = pd.Series(actual)
    predicted_series = pd.Series(predicted)
    pearson = actual_series.corr(predicted_series)
    spearman = actual_series.rank().corr(predicted_series.rank())
    return pearson, spearman


def rec_curve(errors: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Return the exact error ECDF, including zero errors and tied tolerances."""
    tolerances, counts = np.unique(errors, return_counts=True)
    coverage = np.cumsum(counts) / len(errors)
    if tolerances[0] > 0:
        tolerances = np.r_[0.0, tolerances]
        coverage = np.r_[0.0, coverage]
    return tolerances, coverage


def save_figure(
    figure: go.Figure,
    filename: FilePath,
    x_title: Optional[str] = None,
    y_title: Optional[str] = None,
) -> None:
    """Apply common styling and write a self-contained HTML document."""
    if "xaxis2" not in figure.layout:
        figure.update_layout(width=SINGLE_PLOT_WIDTH, height=SINGLE_PLOT_HEIGHT)
    figure.update_layout(
        template="plotly_white",
        hovermode="closest",
        paper_bgcolor="white",
        plot_bgcolor="white",
        font=dict(family="Arial, Helvetica, sans-serif", size=15, color=COLORS["text"]),
        title=dict(
            x=0.5,
            xanchor="center",
            xref="container",
            font=dict(size=20, color=COLORS["text"]),
        ),
        colorway=[COLORS["actual"], COLORS["predicted"], COLORS["residual"]],
        legend=dict(
            bgcolor="rgba(255,255,255,0.9)",
            font=dict(size=13),
            orientation="h",
            x=0.5,
            xanchor="center",
            y=-0.25,
            yanchor="top",
        ),
        margin=dict(t=100, b=140, l=85, r=85),
    )
    figure.update_xaxes(
        showline=True,
        linewidth=1.2,
        linecolor=COLORS["reference"],
        ticks="outside",
        tickcolor=COLORS["reference"],
        gridcolor=COLORS["grid"],
        gridwidth=0.6,
        zeroline=False,
    )
    figure.update_yaxes(
        showline=True,
        linewidth=1.2,
        linecolor=COLORS["reference"],
        ticks="outside",
        tickcolor=COLORS["reference"],
        gridcolor=COLORS["grid"],
        gridwidth=0.6,
        zeroline=False,
    )
    if x_title:
        figure.update_xaxes(title_text=x_title)
    if y_title:
        figure.update_yaxes(title_text=y_title)
    figure.write_html(str(filename), include_plotlyjs=True, full_html=True)
    # Plotly gives fixed-width graphs a left-aligned div by default. Center it
    # within the exported document while allowing fluid-width graphs to fill it.
    output_path = Path(filename)
    html = output_path.read_text(encoding="utf-8")
    html = html.replace(
        "</head>",
        "<style>body{margin:0;}"
        ".plotly-graph-div{margin-left:auto;margin-right:auto;}"
        "</style></head>",
        1,
    )
    output_path.write_text(html, encoding="utf-8")


def create_actual_predicted_plot(data: RegressionData) -> go.Figure:
    """Plot the true and predicted columns in their original row order."""
    rows = np.arange(1, len(data.actual) + 1)
    figure = go.Figure(
        [
            go.Scatter(
                x=rows,
                y=data.actual,
                mode="lines+markers",
                name="True targets",
                line=dict(color=COLORS["actual"], width=2),
                marker=dict(color=COLORS["actual"], size=5, symbol="circle"),
            ),
            go.Scatter(
                x=rows,
                y=data.predicted,
                mode="lines+markers",
                name="Predicted targets",
                line=dict(color=COLORS["predicted"], width=2, dash="dash"),
                marker=dict(color=COLORS["predicted"], size=5, symbol="diamond"),
            ),
        ]
    )
    figure.update_layout(
        title="True vs predicted targets",
        legend=dict(title=dict(text="True and Predicted targets")),
    )
    figure.update_xaxes(title_text="Number of data points")
    figure.update_yaxes(title_text="Target values")
    return figure


def configure_parity_axes(figure: go.Figure, bounds: List[float]) -> None:
    """Add the identity line and enforce equal scales for true and predicted values."""
    figure.add_trace(
        go.Scatter(
            x=bounds,
            y=bounds,
            mode="lines",
            name="Identity (y = x)",
            line=dict(color=COLORS["reference"], dash="dash", width=2),
            showlegend=False,
        )
    )
    figure.update_xaxes(title_text="True", range=bounds, constrain="domain")
    figure.update_yaxes(
        title_text="Predicted",
        range=bounds,
        scaleanchor="x",
        scaleratio=1,
        constrain="domain",
    )


def annotate_metrics(figure: go.Figure, score: Metrics, data: RegressionData) -> None:
    """Place prediction scores in the reserved space beside the scatter axes."""
    r2 = "NA" if np.isnan(score["R2"]) else f'{score["R2"]:.3f}'
    pearson, spearman = calculate_correlations(data.actual, data.predicted)
    pearson_label = "NA" if np.isnan(pearson) else f"{pearson:.3f}"
    spearman_label = "NA" if np.isnan(spearman) else f"{spearman:.3f}"
    figure.add_annotation(
        x=0.78,
        y=1.0,
        xref="paper",
        yref="paper",
        text=(
            f'R²={r2}<br>MAE={score["MAE"]:.3g}'
            f'<br>RMSE={score["RMSE"]:.3g}<br>Bias={score["Bias"]:.3g}'
            f"<br>Pearson r = {pearson_label}<br>Spearman ρ = {spearman_label}"
            f'<br>N={score["N"]:d}'
        ),
        showarrow=False,
        xanchor="left",
        yanchor="top",
        bgcolor="rgba(255,255,255,0.95)",
        bordercolor=COLORS["grid"],
        borderwidth=1,
        borderpad=7,
        align="left",
        font=dict(size=14, color=COLORS["text"]),
    )


def create_parity_plot(
    data: RegressionData, score: Metrics, density: bool = False
) -> go.Figure:
    """Plot only the true and predicted columns as scatter or binned density."""
    if density:
        trace = go.Histogram2d(
            x=data.actual,
            y=data.predicted,
            colorscale=DENSITY_COLORSCALE,
            zmin=0,
            showscale=True,
            colorbar=dict(title="Count", len=0.65),
            name=escape(data.prediction_name),
        )
    else:
        trace = go.Scatter(
            x=data.actual,
            y=data.predicted,
            mode="markers",
            name=escape(data.prediction_name),
            marker=dict(color=COLORS["actual"], opacity=0.75, size=6),
        )
    figure = go.Figure(trace)
    configure_parity_axes(figure, data.axis_bounds)
    if not density:
        figure.update_layout(showlegend=False)
        annotate_metrics(figure, score, data)
    title = (
        "True vs predicted — binned observation density"
        if density
        else "True vs predicted"
    )
    figure.update_layout(title=title)
    if not density:
        # Reserve a separate column for metrics; keep equal true/predicted scales.
        figure.update_xaxes(domain=[0, 0.72])
    return figure


def estimate_joint_density(
    data: RegressionData, grid_size: int = 100
) -> Tuple[np.ndarray, np.ndarray]:
    """Evaluate Scott-bandwidth Gaussian KDE on a shared true/predicted grid.

    All paired observations contribute. Evaluation is batched to bound temporary
    memory. A full-rank two-dimensional sample is required for a valid density.
    """
    if len(data.actual) < 3:
        raise ValueError("At least three non-collinear observations are required.")
    samples = np.vstack([data.actual, data.predicted])
    spread = samples.std(axis=1)
    if (
        np.any(spread == 0)
        or np.linalg.matrix_rank(
            (samples - samples.mean(axis=1, keepdims=True)) / spread[:, None]
        )
        < 2
    ):
        raise ValueError(
            "Joint KDE is undefined for constant or perfectly collinear values."
        )
    try:
        # Scott's factor is n**(-1/(d+4)); d=2 for true/predicted pairs.
        covariance = np.cov(samples) * len(data.actual) ** (-1.0 / 3.0)
        cholesky = np.linalg.cholesky(covariance)
    except (ValueError, np.linalg.LinAlgError) as exc:
        raise ValueError(
            "Joint KDE is undefined for constant or perfectly collinear values."
        ) from exc

    coordinates = np.linspace(*data.axis_bounds, grid_size)
    x_grid, y_grid = np.meshgrid(coordinates, coordinates)
    positions = np.vstack([x_grid.ravel(), y_grid.ravel()])
    center = samples.mean(axis=1, keepdims=True)
    whitened_samples = np.linalg.solve(cholesky, samples - center)
    whitened_positions = np.linalg.solve(cholesky, positions - center)
    normalizer = 2 * np.pi * np.prod(np.diag(cholesky)) * len(data.actual)
    density = np.empty(positions.shape[1])
    # Limit pairwise distances to roughly 16 MiB, even for large input tables.
    batch_size = max(1, min(256, 2_000_000 // len(data.actual)))
    for start in range(0, positions.shape[1], batch_size):
        stop = start + batch_size
        squared_distance = np.zeros(
            (len(data.actual), positions[:, start:stop].shape[1])
        )
        for axis in range(2):
            difference = (
                whitened_samples[axis, :, None]
                - whitened_positions[axis, None, start:stop]
            )
            squared_distance += difference**2
        density[start:stop] = np.exp(-0.5 * squared_distance).sum(axis=0) / normalizer
    return coordinates, density.reshape(grid_size, grid_size)


def create_kde_plot(data: RegressionData) -> go.Figure:
    """Show filled joint-density contours inspired by the reference panel c."""
    figure = go.Figure()
    try:
        coordinates, density = estimate_joint_density(data)
    except ValueError as exc:
        # Do not invent a two-dimensional distribution by adding random jitter.
        figure.add_trace(
            go.Scatter(
                x=data.actual,
                y=data.predicted,
                mode="markers",
                name=escape(data.prediction_name),
                marker=dict(color=COLORS["actual"], size=6, opacity=0.75),
            )
        )
        figure.add_annotation(
            x=0.5,
            y=0.02,
            xref="paper",
            yref="paper",
            showarrow=False,
            text=f"KDE unavailable: {escape(str(exc))}<br>Paired observations shown.",
            bgcolor="rgba(255,255,255,0.95)",
            font=dict(size=12),
        )
    else:
        maximum = float(density.max())
        minimum = maximum * 0.05
        # Leave low-density tails white instead of filling the entire square.
        visible_density = np.where(density >= minimum, density, np.nan)
        figure.add_trace(
            go.Contour(
                x=coordinates,
                y=coordinates,
                z=visible_density,
                colorscale=KDE_COLORSCALE,
                zmin=minimum,
                zmax=maximum,
                connectgaps=False,
                hoverongaps=False,
                autocontour=False,
                contours=dict(
                    start=maximum * 0.05,
                    end=maximum * 0.95,
                    size=maximum * 0.1,
                    coloring="fill",
                    showlines=True,
                ),
                line=dict(color="rgba(255,255,255,0.75)", width=0.8),
                colorbar=dict(title="Density", len=0.7),
                hovertemplate=(
                    "True: %{x:.4g}<br>Predicted: %{y:.4g}"
                    "<br>Density: %{z:.4g}<extra></extra>"
                ),
                name="Joint KDE",
            )
        )
    configure_parity_axes(figure, data.axis_bounds)
    _, rho = calculate_correlations(data.actual, data.predicted)
    rho_label = "NA" if np.isnan(rho) else f"{rho:.3f}"
    figure.add_annotation(
        x=0.02,
        y=0.98,
        xref="x domain",
        yref="y domain",
        showarrow=False,
        xanchor="left",
        yanchor="top",
        text=f"Spearman ρ = {rho_label}<br>N = {len(data.actual)}",
        bgcolor="rgba(255,255,255,0.95)",
        font=dict(size=14, color=COLORS["text"]),
    )
    figure.update_layout(title="True vs predicted — KDE density contours")
    return figure


def create_residual_plot(data: RegressionData) -> go.Figure:
    """Show signed prediction errors against predicted values."""
    figure = go.Figure(
        go.Scatter(
            x=data.predicted,
            y=data.predicted - data.actual,
            mode="markers",
            name=escape(data.prediction_name),
            marker=dict(color=COLORS["residual"], opacity=0.75, size=6),
        )
    )
    figure.add_hline(
        y=0, line_dash="dash", line_color=COLORS["reference"], line_width=2
    )
    figure.update_layout(title="Residuals vs predicted values")
    return figure


def create_residual_distribution_plot(data: RegressionData) -> go.Figure:
    """Compare signed residual densities and absolute-error distributions."""
    figure = make_subplots(
        rows=1, cols=2, subplot_titles=("Signed residual density", "Absolute errors")
    )
    label = escape(data.prediction_name)
    residual = data.predicted - data.actual
    figure.add_trace(
        go.Histogram(
            x=residual,
            histnorm="probability density",
            name=label,
            opacity=0.9,
            legendgroup=label,
            marker=dict(
                color=COLORS["residual"],
                line=dict(color="white", width=0.6),
            ),
        ),
        row=1,
        col=1,
    )
    figure.add_trace(
        go.Box(
            y=np.abs(residual),
            name=label,
            legendgroup=label,
            showlegend=False,
            boxpoints="outliers",
            line=dict(color=COLORS["predicted"], width=2),
            fillcolor="rgba(213,94,0,0.25)",
            marker=dict(color=COLORS["predicted"], size=5, opacity=0.8),
        ),
        row=1,
        col=2,
    )
    figure.update_layout(
        title="Prediction error distributions", barmode="overlay", showlegend=False
    )
    figure.update_xaxes(title_text=RESIDUAL_LABEL, row=1, col=1)
    figure.update_yaxes(title_text="Probability density", row=1, col=1)
    figure.update_xaxes(title_text="Predicted values", row=1, col=2)
    figure.update_yaxes(title_text="Absolute error", row=1, col=2)
    return figure


def create_rec_plot(data: RegressionData) -> go.Figure:
    """Show coverage as the tolerated absolute prediction error increases."""
    tolerances, coverage = rec_curve(np.abs(data.predicted - data.actual))
    figure = go.Figure(
        go.Scatter(
            x=tolerances,
            y=coverage,
            mode="lines",
            name=escape(data.prediction_name),
            line_shape="hv",
            line=dict(color=COLORS["actual"], width=3),
        )
    )
    figure.update_layout(title="Regression Error Characteristic (REC)")
    figure.update_yaxes(range=[0, 1.02], tickformat=".0%")
    return figure


def quantile_groups(values: np.ndarray, max_bins: int) -> List[np.ndarray]:
    """Return nonempty quantile groups without splitting equal-valued samples.

    Duplicate edges are collapsed. Constant values form one group, so even a
    single observation remains visible rather than being dropped by binning.
    """
    edges = np.unique(
        np.quantile(values, np.linspace(0, 1, min(max_bins, len(values)) + 1))
    )
    if len(edges) == 1:
        return [np.arange(len(values))]
    assignments = np.searchsorted(edges[1:-1], values, side="left")
    return [
        indices
        for index in range(len(edges) - 1)
        if len(indices := np.flatnonzero(assignments == index)) > 0
    ]


def create_calibration_plot(data: RegressionData) -> go.Figure:
    """Compare mean predictions and mean observations in prediction quantiles."""
    groups = quantile_groups(data.predicted, max_bins=10)
    mean_predicted = [float(data.predicted[group].mean()) for group in groups]
    mean_actual = [float(data.actual[group].mean()) for group in groups]
    details = [
        [
            len(group),
            float(data.predicted[group].min()),
            float(data.predicted[group].max()),
        ]
        for group in groups
    ]
    figure = go.Figure(
        go.Scatter(
            x=mean_actual,
            y=mean_predicted,
            mode="lines+markers",
            name="Binned means",
            customdata=details,
            line=dict(color=COLORS["actual"], width=2.5),
            marker=dict(
                color=COLORS["predicted"], size=9, line=dict(color="white", width=1)
            ),
            hovertemplate=(
                "Mean true: %{x:.4g}<br>Mean predicted: %{y:.4g}"
                "<br>N: %{customdata[0]:.0f}"
                "<br>Prediction range: %{customdata[1]:.4g} to %{customdata[2]:.4g}"
                "<extra></extra>"
            ),
        )
    )
    configure_parity_axes(figure, data.axis_bounds)
    figure.update_xaxes(title_text="Mean true value")
    figure.update_yaxes(title_text="Mean predicted value")
    figure.update_layout(title="Binned prediction calibration")
    figure.add_annotation(
        x=0.5,
        y=1.08,
        xref="paper",
        yref="paper",
        showarrow=False,
        xanchor="center",
        text=f"{len(groups)} prediction quantile bins",
        font=dict(size=12, color=COLORS["text"]),
    )
    return figure


def create_error_by_target_plot(data: RegressionData) -> go.Figure:
    """Compare signed residuals across up to four true-value quantile groups."""
    groups = quantile_groups(data.actual, max_bins=4)
    residual = data.predicted - data.actual
    figure = go.Figure()
    box_colors = [COLORS["actual"], COLORS["residual"], "#7B3294", COLORS["predicted"]]
    for index, group in enumerate(groups):
        lower, upper = data.actual[group].min(), data.actual[group].max()
        label = f"Bin {index + 1}<br>{lower:.3g} to {upper:.3g}<br>n={len(group)}"
        color = box_colors[index]
        figure.add_trace(
            go.Box(
                y=residual[group],
                name=label,
                showlegend=False,
                boxpoints="outliers",
                line=dict(color=color, width=2),
                fillcolor=color,
                opacity=0.75,
                marker=dict(color=color, size=5),
            )
        )
    figure.add_hline(
        y=0, line_dash="dash", line_color=COLORS["reference"], line_width=2
    )
    figure.update_xaxes(
        title_text="True-value quantile bins (observed ranges)", type="category"
    )
    figure.update_yaxes(title_text=RESIDUAL_LABEL)
    figure.update_layout(title="Prediction errors by target range")
    return figure


def main(
    infile_input: FilePath,
    infile_output: FilePath,
    header: bool = True,
) -> None:
    """Load paired inputs, calculate scores, and write all Galaxy outputs."""
    data = load_values(infile_input, infile_output, header)
    score = calculate_metrics(data.actual, data.predicted)
    pd.DataFrame([score], index=[data.prediction_name]).rename_axis("Model").to_csv(
        "output_metrics.tabular", sep="\t", na_rep="NA", float_format="%.10g"
    )
    save_figure(
        create_actual_predicted_plot(data),
        "output_actual_vs_pred.html",
        "Number of data points",
        "Target values",
    )
    save_figure(create_parity_plot(data, score), "output_scatter_plot.html")
    save_figure(
        create_parity_plot(data, score, density=True), "output_density_plot.html"
    )
    save_figure(create_kde_plot(data), "output_kde_plot.html")
    save_figure(
        create_residual_plot(data),
        "output_residual_plot.html",
        "Predicted",
        RESIDUAL_LABEL,
    )
    save_figure(
        create_residual_distribution_plot(data), "output_residual_distribution.html"
    )
    save_figure(
        create_rec_plot(data),
        "output_rec_curve.html",
        "Absolute error tolerance",
        "Fraction within tolerance",
    )
    save_figure(create_calibration_plot(data), "output_calibration_plot.html")
    save_figure(create_error_by_target_plot(data), "output_error_by_target_plot.html")


def create_argument_parser() -> argparse.ArgumentParser:
    """Define the command-line interface used by the Galaxy wrapper."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "-i",
        "--input",
        dest="infile_input",
        required=True,
        help="Tab-separated true values (last column).",
    )
    parser.add_argument(
        "-j",
        "--output",
        dest="infile_output",
        required=True,
        help="Tab-separated predicted values (last column).",
    )
    parser.add_argument(
        "--no-header", action="store_true", help="Read both files without header rows."
    )
    return parser


if __name__ == "__main__":
    parser = create_argument_parser()
    args = parser.parse_args()
    try:
        main(args.infile_input, args.infile_output, not args.no_header)
    except ValueError as exc:
        parser.error(str(exc))
