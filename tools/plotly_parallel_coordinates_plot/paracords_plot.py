import argparse
import re
from html import escape
from math import isfinite

import pandas as pd
import plotly.graph_objects as go
from pandas.api.types import is_bool_dtype, is_numeric_dtype


def selected_columns(columns, selection, mode):
    if mode == "by_index":
        indices = [int(value) for value in selection.split(",")]
        if any(index < 1 or index > len(columns) for index in indices):
            raise ValueError("Dimension column numbers must be within the input table.")
        names = [columns[index - 1] for index in indices]
    elif mode == "by_name":
        if "*" in selection:
            pattern = re.compile(selection.strip())
            names = [name for name in columns if pattern.search(name)]
        else:
            names = [name.strip() for name in selection.split(",")]
    else:
        raise ValueError(f"Unknown dimension selection mode: {mode}")
    if not names or any(name not in columns for name in names):
        raise ValueError("Select at least one dimension and use existing column names.")
    return list(dict.fromkeys(names))


def categorical_values(series):
    return [escape(str(value)) if pd.notna(value) else "(Missing)" for value in series]


def is_continuous(series, categorized):
    return (
        categorized == "boolfalse"
        and is_numeric_dtype(series)
        and not is_bool_dtype(series)
        and all(isfinite(value) for value in series)
    )


def save_plot(figure, title, filename, height=610):
    figure.update_layout(
        title=dict(text=title, x=0.5, xanchor="center"),
        template="plotly_white",
        font=dict(color="#1e293b", size=14),
        height=height,
        margin=dict(l=80, r=80, t=115, b=70),
    )
    html = figure.to_html(
        config={"displaylogo": False, "toImageButtonOptions": {"format": "svg"}}
    )
    html = html.replace(
        "</head>",
        '<meta name="viewport" content="width=device-width, initial-scale=1">'
        "<style>body { margin: 0; min-height: 100vh; display: flex; "
        "background: #f1f5f9; } "
        "body > div { width: 100%; max-width: min(96%, 1440px); margin: auto; }</style></head>",
        1,
    )
    with open(filename, "w", encoding="utf-8") as handle:
        handle.write(html)


def parallel_coordinates(frame, columns, continuous, score, metric, summary):
    dimensions = []
    for column in columns:
        values = frame[column]
        if continuous[column]:
            dimension = dict(values=values.tolist(), tickformat=".5~g")
        else:
            labels = categorical_values(values)
            ticks = list(dict.fromkeys(labels))
            codes = {label: index for index, label in enumerate(ticks)}
            dimension = dict(
                range=[0, max(1, len(ticks) - 1)],
                tickvals=list(codes.values()),
                ticktext=ticks,
                values=[codes[label] for label in labels],
            )
        dimensions.append(dict(label=escape(column), **dimension))
    dimensions.append(dict(values=score, label=metric, tickformat=".5~g"))
    figure = go.Figure(
        go.Parcoords(
            dimensions=dimensions,
            line=dict(
                color=score,
                colorscale="Viridis",
                showscale=True,
                colorbar=dict(title=dict(text=metric, side="top"), tickformat=".5~g"),
            ),
        )
    )
    save_plot(
        figure, f"Parallel coordinates<br><sup>{summary}</sup>", "output.html", 680
    )


def parameter_profiles(frame, columns, continuous, score, metric, trials):
    figure = go.Figure()
    buttons = []
    for index, column in enumerate(columns):
        label = escape(column)
        if continuous[column]:
            trace = go.Scatter(
                x=frame[column].tolist(),
                y=score,
                mode="markers",
                marker=dict(color="#087e8b", opacity=0.75, size=8),
                customdata=trials,
                hovertemplate=(
                    "Trial %{customdata}<br>%{x}<br>Score %{y:.6g}<extra></extra>"
                ),
            )
            axis_type = "linear"
        else:
            trace = go.Box(
                x=categorical_values(frame[column]),
                y=score,
                boxpoints="all",
                jitter=0.25,
                customdata=trials,
                marker=dict(color="#087e8b"),
                hovertemplate=(
                    "Trial %{customdata}<br>%{x}<br>Score %{y:.6g}<extra></extra>"
                ),
            )
            axis_type = "category"
        trace.visible = index == 0
        figure.add_trace(trace)
        x_axis = dict(title=label, type=axis_type)
        buttons.append(
            dict(
                label=label,
                method="update",
                args=[
                    {"visible": [index == other for other in range(len(columns))]},
                    {"xaxis": x_axis},
                ],
            )
        )
        if index == 0:
            figure.update_layout(xaxis=x_axis)
    if buttons:
        figure.update_layout(
            updatemenus=[dict(buttons=buttons, x=0, y=1.13, xanchor="left")]
        )
    else:
        figure.add_annotation(
            text="Select a dimension other than the score column to compare parameters.",
            x=0.5,
            y=0.5,
            xref="paper",
            yref="paper",
            showarrow=False,
        )
    figure.update_layout(showlegend=False, yaxis_title=metric)
    save_plot(figure, "Hyperparameter score profiles", "parameter_profiles.html")


def ranked_trials(frame, columns, score, metric, trials):
    order = sorted(range(len(score)), key=score.__getitem__, reverse=True)
    hover_columns = [categorical_values(frame[column]) for column in columns]
    details = [
        "<br>".join(
            f"{escape(column)}: {values[row]}"
            for column, values in zip(columns, hover_columns)
        )
        for row in order
    ]
    figure = go.Figure(
        go.Scatter(
            x=list(range(1, len(order) + 1)),
            y=[score[row] for row in order],
            mode="lines+markers",
            line=dict(color="#087e8b", width=2),
            marker=dict(size=8),
            text=[
                f"Trial {trials[row]}<br>{detail}"
                for row, detail in zip(order, details)
            ],
            hovertemplate="%{text}<br>Score %{y:.6g}<extra></extra>",
        )
    )
    figure.update_layout(
        xaxis=dict(
            title="Position (highest score first)",
            dtick=1 if len(order) <= 15 else None,
        ),
        yaxis_title=metric,
    )
    save_plot(figure, "Trials ordered by score", "ranked_trials.html")


def main(infile, col_dimensions, categorized, col_color, dimension_mode="by_index"):
    frame = pd.read_csv(infile, sep="\t")
    columns = selected_columns(frame.columns, col_dimensions, dimension_mode)
    color_index = int(col_color)
    if not 1 <= color_index <= len(frame.columns):
        raise ValueError("The score column number must be within the input table.")
    score_column = frame.columns[color_index - 1]
    numeric_scores = pd.to_numeric(frame[score_column], errors="coerce")
    if (frame[score_column].notna() & numeric_scores.isna()).any():
        raise ValueError("The score column must contain numeric values.")
    valid = numeric_scores.map(lambda value: pd.notna(value) and isfinite(value))
    score = numeric_scores[valid].tolist()
    if not score:
        raise ValueError("The score column must contain at least one finite value.")
    frame = frame.loc[valid]
    trials = (frame.index + 1).tolist()
    if score_column in columns:
        columns.remove(score_column)
    continuous = {
        column: is_continuous(frame[column], categorized) for column in columns
    }
    metric = escape(score_column)
    summary = f"{len(score):,} trials"
    if not valid.all():
        summary += f" · {(~valid).sum():,} without finite scores omitted"
    parallel_coordinates(frame, columns, continuous, score, metric, summary)
    parameter_profiles(frame, columns, continuous, score, metric, trials)
    ranked_trials(frame, columns, score, metric, trials)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--input", dest="infile", required=True)
    parser.add_argument("-d", "--col_dimensions", required=True)
    parser.add_argument(
        "-t", "--categorized_datatype", dest="categorized", default="booltrue"
    )
    parser.add_argument("-c", "--col_color", required=True)
    parser.add_argument("-m", "--dimension_mode", default="by_index")
    main(**vars(parser.parse_args()))
