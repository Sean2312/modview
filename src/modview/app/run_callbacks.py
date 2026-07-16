from dash import Input, Output, State, ctx, no_update

from modview.pipeline.bam_pipeline_genomic import BamPipelineGenomic
from modview.pipeline.bed_pipeline_genomic import BedPipelineGenomic
from modview.pipeline.bam_pipeline_transcriptomic import BamPipelineTranscriptomic
from modview.pipeline.bed_pipeline_transcriptomic import BedPipelineTranscriptomic

PIPELINE_CLASSES = {
    ("genomic", "bed"): BedPipelineGenomic,
    ("genomic", "bam"): BamPipelineGenomic,
    ("transcriptomic", "bed"): BedPipelineTranscriptomic,
    ("transcriptomic", "bam"): BamPipelineTranscriptomic,
}


def register_run_callbacks(app, state):
    @app.callback(
        Output("screen-store", "data"),
        Output("run-error-message", "children"),
        Input("run-button", "n_clicks"),
        State("alignment-tabs", "value"),
        State("file-type", "value"),
        State("sample-file-paths", "value"),
        State("min-modification-frequency", "value"),
        State("min-coverage", "value"),
        State("reference-gtf-path", "value"),
        State("reference-fasta-path", "value"),
        State("target-type", "value"),
        State("target-value", "value"),
        prevent_initial_call=True,
    )
    def run_analysis(
        _,
        alignment_mode,
        file_type,
        sample_paths,
        min_modification_frequency,
        min_coverage,
        gtf_path,
        fasta_path,
        target_type,
        target_value,
    ):
        # run-button lives inside the dynamically-inserted config screen, so
        # it (like the file-browser buttons) fires once on mount with
        # n_clicks=0; only act on a real click.
        if not ctx.triggered[0]["value"]:
            return no_update, no_update

        try:
            pipeline_cls = PIPELINE_CLASSES.get((alignment_mode, file_type))
            if pipeline_cls is None:
                raise ValueError(f"Unsupported combination: {alignment_mode}/{file_type}")

            files_by_condition = _parse_grouped_paths(sample_paths)
            gtf_path = _require(gtf_path, "Gencode Annotation (GTF) path")
            fasta_path = _require(fasta_path, "Gencode Reference (FASTA) path")
            target_kwargs = _parse_target(target_type, target_value)

            pipeline = (
                pipeline_cls()
                .load_files(files_by_condition)
                .filter(
                    min_coverage=_parse_int(min_coverage, "Min. Coverage"),
                    min_modification_frequency=_parse_float(
                        min_modification_frequency, "Min. Modification Frequency"
                    ),
                )
                .load_reference(gtf_path)
                .load_fasta(fasta_path)
                .set_target(**target_kwargs)
            )
            fig = pipeline.visualize()
        except Exception as e:
            return no_update, str(e)

        state.fig = fig
        state.modview = pipeline.modview
        state.mapped = pipeline.mapped
        return "plot", ""


# ---------------------------------------------------------------------------
# Parsing helpers for the config form's raw string inputs
# ---------------------------------------------------------------------------

def _require(value, label):
    value = (value or "").strip()
    if not value:
        raise ValueError(f"{label} is required")
    return value


def _parse_int(value, label):
    value = (value or "").strip()
    if not value:
        return None
    try:
        return int(value)
    except ValueError:
        raise ValueError(f"{label} must be a whole number")


def _parse_float(value, label):
    value = (value or "").strip()
    if not value:
        return None
    try:
        return float(value)
    except ValueError:
        raise ValueError(f"{label} must be a number")


def _parse_grouped_paths(text: str) -> dict[str, list[str]]:
    """Parses the "[Condition]\\npath\\npath\\n\\n[Condition2]\\n..." format
    from the sample-file-paths textarea into a files-by-condition dict."""
    files_by_condition: dict[str, list[str]] = {}
    current = None

    for raw_line in (text or "").splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith("[") and line.endswith("]"):
            current = line[1:-1].strip()
            files_by_condition.setdefault(current, [])
        elif current is not None:
            files_by_condition[current].append(line)
        else:
            raise ValueError(
                "Input file paths must be grouped under a [Condition] header"
            )

    if not files_by_condition:
        raise ValueError("At least one input file is required")
    return files_by_condition


def _parse_target(target_type, target_value):
    value = (target_value or "").strip()
    if not value:
        raise ValueError("Target identifier is required")

    if target_type == "gene":
        return {"gene_name": value}
    if target_type == "transcript":
        return {"transcript_id": value}
    if target_type == "position":
        try:
            chromosome, rest = value.split(":")
            start, end = rest.split("-")
            return {"genomic_position": (chromosome, int(start), int(end))}
        except ValueError:
            raise ValueError(
                "Genomic Position must look like chr14:21500986-21511294"
            )

    raise ValueError(f"Unknown target type: {target_type}")
