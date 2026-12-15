"""Evaluate paired classification labels and optional class scores."""

import argparse
import csv
import json
from html import escape
from pathlib import Path

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from sklearn.metrics import (
    accuracy_score,
    auc,
    average_precision_score,
    confusion_matrix,
    det_curve,
    precision_recall_curve,
    precision_recall_fscore_support,
    roc_curve,
)


def read_labels(path, header):
    frame = pd.read_csv(
        path,
        sep="\t",
        header=0 if header else None,
        dtype=str,
        keep_default_na=False,
        skip_blank_lines=False,
    )
    labels = frame.iloc[:, -1].to_numpy()
    if not len(labels) or any(not value.strip() for value in labels):
        raise ValueError(
            "Class labels must be nonempty; missing labels are not supported."
        )
    return labels


def read_class_names(path):
    with open(path, encoding="utf-8") as handle:
        mapping = json.load(handle)
    if not isinstance(mapping, dict) or any(
        not name.strip() or type(code) is not int for name, code in mapping.items()
    ):
        raise ValueError("Class names must be a JSON object mapping names to integers.")
    names = {str(code): name for name, code in mapping.items()}
    if len(names) != len(mapping):
        raise ValueError("Class names must map to distinct integers.")
    return names


def read_scores(path, classes, n_rows):
    # Scores always have a header: exact class names determine column alignment.
    with open(path, newline="") as handle:
        names = next(csv.reader(handle, delimiter="\t"), [])
    if len(names) != len(set(names)) or set(names) != set(classes):
        raise ValueError(
            "Score headers must contain each true or predicted class exactly once."
        )
    frame = pd.read_csv(path, sep="\t", skip_blank_lines=False)
    if len(frame) != n_rows:
        raise ValueError("Scores and labels must have the same number of rows.")
    values = frame.loc[:, classes].to_numpy(dtype=float)
    if not np.isfinite(values).all():
        raise ValueError("Class scores must be numeric and finite.")
    return values


def load_trained_model(path):
    from galaxy_ml.model_persist import load_model_from_h5
    from galaxy_ml.utils import clean_params

    return clean_params(load_model_from_h5(path))


def model_scores(model_path, input_path, header, classes, n_rows, return_kind=False):
    """Align model score columns using fitted classes, never class positions."""
    model = load_trained_model(model_path)
    frame = pd.read_csv(
        input_path, sep="\t", header=0 if header else None, skip_blank_lines=False
    )
    features = frame.iloc[:, :-1]
    if features.shape[1] == 0:
        raise ValueError(
            "Model scoring requires feature columns before the true-label column."
        )
    model_classes = np.asarray(getattr(model, "classes_", []))
    if model_classes.ndim != 1 or len(model_classes) < 2:
        raise ValueError(
            "The trained model must be a single-output classifier with classes_."
        )
    names = [str(label) for label in model_classes]
    if len(set(names)) != len(names) or not set(classes).issubset(names):
        raise ValueError(
            "The trained model classes must include every true and predicted class."
        )
    is_probability = callable(getattr(model, "predict_proba", None))
    if is_probability:
        values = np.asarray(model.predict_proba(features), dtype=float)
    elif callable(getattr(model, "decision_function", None)):
        if getattr(model, "decision_function_shape", None) == "ovo":
            raise ValueError(
                "One-versus-one decision scores are not supported; use class probabilities or one-versus-rest scores."
            )
        values = np.asarray(model.decision_function(features), dtype=float)
        if values.ndim == 1 and len(names) == 2:
            values = np.column_stack((-values, values))
    else:
        raise ValueError(
            "The trained model must provide predict_proba or decision_function."
        )
    if values.shape != (n_rows, len(names)) or not np.isfinite(values).all():
        raise ValueError(
            "The trained model must return finite scores with one column per class and one row per observation."
        )
    if is_probability:
        validate_probabilities(values)
    aligned = values[:, [names.index(label) for label in classes]]
    return (aligned, is_probability) if return_kind else aligned


def save_plot(figure, title, filename, x_title, y_title):
    figure.update_layout(
        title=dict(text=title, x=0.5, xanchor="center", xref="paper"),
        template="plotly_white",
        width=1100,
        height=900,
        font=dict(size=16, color="#20262E"),
        xaxis_title=x_title,
        yaxis_title=y_title,
        margin=dict(l=100, r=80, t=110, b=110),
        legend=dict(orientation="h", y=-0.2),
    )
    html = figure.to_html(
        include_plotlyjs=True,
        full_html=True,
        config={"toImageButtonOptions": {"format": "svg"}},
    )
    html = html.replace(
        "</head>",
        "<style>body { display: flex; min-height: 100vh; margin: 0; } "
        "body > div { flex: none; margin: auto; }</style></head>",
        1,
    )
    Path(filename).write_text(html, encoding="utf-8")


def validate_probabilities(values):
    if (
        (values < 0).any()
        or (values > 1).any()
        or not np.allclose(values.sum(axis=1), 1, atol=1e-6, rtol=0)
    ):
        raise ValueError(
            "Class probabilities must be in [0, 1] and sum to one per row."
        )


def ranked_counts(target, score):
    """Return cumulative counts at distinct thresholds, keeping tied scores together."""
    order = np.argsort(-score, kind="stable")
    sorted_scores = score[order]
    ends = np.r_[np.flatnonzero(np.diff(sorted_scores)), len(score) - 1]
    count = ends + 1
    positives = np.cumsum(target[order])[ends]
    return sorted_scores[ends], count, positives


def diagnostic_plots(
    actual, classes, labels, values, is_probability, precision, recall, f1
):
    heatmap = go.Figure(
        go.Heatmap(
            z=np.column_stack((precision, recall, f1)).tolist(),
            x=["Precision", "Recall", "F1"],
            y=labels,
            zmin=0,
            zmax=1,
            colorscale="Viridis",
            texttemplate="%{z:.3f}",
        )
    )
    heatmap.update_yaxes(type="category", autorange="reversed")
    save_plot(
        heatmap,
        "Classification metrics by class",
        "output_metrics_heatmap.html",
        "Metric",
        "Class",
    )
    if values is None:
        return

    specs = {
        "probability_histogram": (
            "Prediction probability distributions",
            "Class probability",
            "Observation count",
            True,
        ),
        "probability_violin": (
            "Prediction probability violin plots",
            "Class and observed status",
            "Class probability",
            True,
        ),
        "gain": (
            "Cumulative gain (one versus rest)",
            "Fraction of observations selected",
            "Fraction of positives captured",
            False,
        ),
        "det": (
            "Detection error tradeoff (one versus rest)",
            "False positive rate",
            "False negative rate",
            False,
        ),
    }
    figures = {name: go.Figure() for name in specs}
    unavailable = []
    for index, label in enumerate(classes):
        target = (actual == label).astype(int)
        score = values[:, index]
        name = labels[index]
        if is_probability:
            for status, mask in (
                ("positive", target == 1),
                ("negative", target == 0),
            ):
                if mask.any():
                    figures["probability_histogram"].add_histogram(
                        x=score[mask].tolist(),
                        name=f"{name}: {status}",
                        opacity=0.55,
                        xbins=dict(start=0, end=1, size=0.05),
                    )
                    figures["probability_violin"].add_violin(
                        y=score[mask].tolist(),
                        name=f"{name}: {status}",
                        box_visible=True,
                        meanline_visible=True,
                        points=False,
                        spanmode="hard",
                    )
        if target.min() == target.max():
            unavailable.append(name)
            continue
        _, count, tp = ranked_counts(target, score)
        r = tp / target.sum()
        fraction = count / len(target)
        figures["gain"].add_scatter(
            x=np.r_[0, fraction].tolist(),
            y=np.r_[0, r].tolist(),
            mode="lines+markers",
            name=name,
        )
        fpr, fnr, _ = det_curve(target, score)
        figures["det"].add_scatter(
            x=fpr.tolist(), y=fnr.tolist(), mode="lines+markers", name=name
        )
    figures["gain"].add_scatter(
        x=[0, 1],
        y=[0, 1],
        name="Random selection",
        mode="lines",
        line=dict(dash="dash"),
    )
    for key, (title, x_title, y_title, probability_only) in specs.items():
        if probability_only and not is_probability:
            continue
        figure = figures[key]
        message = ""
        if unavailable and key in {"gain", "det"}:
            message = (
                "Unavailable (requires positive and negative observations): "
                + ", ".join(unavailable)
            )
        if message:
            figure.add_annotation(
                text=message, x=0.5, y=1.08, xref="paper", yref="paper", showarrow=False
            )
        if key == "probability_histogram":
            figure.update_layout(barmode="overlay")
        if key in {"gain", "det"}:
            figure.update_xaxes(range=[0, 1])
            figure.update_yaxes(range=[0, 1])
        save_plot(figure, title, f"output_{key}.html", x_title, y_title)


def main(
    infile_input,
    infile_output,
    scores=None,
    header=True,
    infile_trained_model=None,
    score_type="decision",
    class_names=None,
):
    actual = read_labels(infile_input, header)
    predicted = read_labels(infile_output, header)
    if len(actual) != len(predicted):
        raise ValueError(
            "True and predicted files must have the same nonzero number of rows."
        )
    classes = sorted(set(actual) | set(predicted))
    if scores and infile_trained_model:
        raise ValueError("Provide either a trained model or a score table, not both.")
    if infile_trained_model:
        values, is_probability = model_scores(
            infile_trained_model,
            infile_input,
            header,
            classes,
            len(actual),
            return_kind=True,
        )
    else:
        values = read_scores(scores, classes, len(actual)) if scores else None
        is_probability = score_type == "probability" and values is not None
        if is_probability:
            validate_probabilities(values)
    names = read_class_names(class_names) if class_names else {}
    display = [
        escape(f"{label} ({names[label]})" if label in names else label)
        for label in classes
    ]
    matrix = confusion_matrix(actual, predicted, labels=classes)
    precision, recall, f1, support = precision_recall_fscore_support(
        actual, predicted, labels=classes, zero_division=0
    )

    for normalized, filename, title in (
        (False, "output_confusion.html", "Confusion matrix — observation counts"),
        (
            True,
            "output_confusion_normalized.html",
            "Confusion matrix — fraction of each true class",
        ),
    ):
        totals = matrix.sum(axis=1, keepdims=True)
        z = (
            np.divide(
                matrix,
                totals,
                out=np.zeros_like(matrix, dtype=float),
                where=totals != 0,
            )
            if normalized
            else matrix
        )
        figure = go.Figure(
            go.Heatmap(
                z=z.tolist(),
                x=display,
                y=display,
                customdata=matrix.tolist(),
                colorscale="Viridis",
                texttemplate="%{z:.2f}" if normalized else "%{z}",
                hovertemplate="True: %{y}<br>Predicted: %{x}<br>Count: %{customdata}<br>Value: %{z}<extra></extra>",
                colorbar=dict(title="Fraction" if normalized else "Count"),
                zmin=0,
                zmax=1 if normalized else None,
            )
        )
        figure.update_yaxes(autorange="reversed", type="category")
        figure.update_xaxes(type="category")
        save_plot(figure, title, filename, "Predicted class", "True class")

    figure = go.Figure()
    for name, metric in (("Precision", precision), ("Recall", recall), ("F1", f1)):
        figure.add_bar(x=display, y=metric.tolist(), name=name)
    figure.update_layout(barmode="group")
    figure.update_yaxes(range=[0, 1])
    figure.update_xaxes(type="category")
    save_plot(
        figure,
        "Per-class precision, recall and F1",
        "output_prf.html",
        "Class",
        "Score",
    )

    diagnostic_plots(
        actual, classes, display, values, is_probability, precision, recall, f1
    )

    per_class = pd.DataFrame(
        {
            "Class": classes,
            "N": support,
            "Precision": precision,
            "Recall": recall,
            "F1": f1,
        }
    )
    if class_names:
        per_class.insert(1, "Class_name", [names.get(label) for label in classes])

    rows = []
    for average in ("macro", "weighted", "micro"):
        p, r, f, _ = precision_recall_fscore_support(
            actual, predicted, labels=classes, average=average, zero_division=0
        )
        rows.append([average, len(actual), p, r, f, np.nan])
    rows.append(
        [
            "accuracy",
            len(actual),
            np.nan,
            np.nan,
            np.nan,
            accuracy_score(actual, predicted),
        ]
    )
    pd.DataFrame(
        rows, columns=["Scope", "N", "Precision", "Recall", "F1", "Accuracy"]
    ).to_csv(
        "output_overall_metrics.tabular",
        sep="\t",
        index=False,
        float_format="%.8g",
        na_rep="NA",
    )

    if values is not None:
        per_class[["ROC_AUC", "Average_precision"]] = score_curves(
            actual, classes, display, values
        )
    per_class.to_csv(
        "output_per_class_metrics.tabular",
        sep="\t",
        index=False,
        float_format="%.8g",
        na_rep="NA",
    )


def score_curves(actual, classes, display, values):
    roc, pr = go.Figure(), go.Figure()
    score_rows = []
    unavailable = []
    for index, label in enumerate(classes):
        target = (actual == label).astype(int)
        if target.min() == target.max():
            unavailable.append(display[index])
            score_rows.append((np.nan, np.nan))
            continue
        fpr, tpr, _ = roc_curve(target, values[:, index])
        p, r, _ = precision_recall_curve(target, values[:, index])
        area = auc(fpr, tpr)
        ap = average_precision_score(target, values[:, index])
        roc.add_scatter(
            x=fpr.tolist(),
            y=tpr.tolist(),
            mode="lines",
            name=f"{display[index]} (AUC = {area:.3f})",
        )
        pr.add_scatter(
            x=r.tolist(),
            y=p.tolist(),
            mode="lines",
            line_shape="hv",
            name=f"{display[index]} (AP = {ap:.3f})",
        )
        score_rows.append((area, ap))
    roc.add_scatter(
        x=[0, 1],
        y=[0, 1],
        mode="lines",
        name="Chance",
        line=dict(dash="dash", color="#343A40"),
    )
    for figure, title, filename, x_title, y_title in (
        (
            roc,
            "Receiver operating characteristic (ROC)",
            "output_roc.html",
            "False positive rate",
            "True positive rate",
        ),
        (
            pr,
            "Precision–recall curves (one versus rest)",
            "output_pr_curve.html",
            "Recall",
            "Precision",
        ),
    ):
        if unavailable:
            figure.add_annotation(
                text="Unavailable (requires positive and negative observations): "
                + ", ".join(unavailable),
                x=0.5,
                y=1.08,
                xref="paper",
                yref="paper",
                showarrow=False,
            )
        figure.update_xaxes(range=[0, 1])
        figure.update_yaxes(range=[0, 1])
        save_plot(figure, title, filename, x_title, y_title)
    return score_rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-i", "--input", dest="infile_input", required=True)
    parser.add_argument("-j", "--output", dest="infile_output", required=True)
    parser.add_argument("--scores")
    parser.add_argument("--class-names")
    parser.add_argument(
        "--score-type", choices=["decision", "probability"], default="decision"
    )
    parser.add_argument("-k", "--model", dest="infile_trained_model")
    parser.add_argument("--no-header", dest="header", action="store_false")
    args = parser.parse_args()
    main(**vars(args))
