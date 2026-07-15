from dash import callback, Input, Output, html, dcc
from modview.app.landing_interface import (
    INPUT_STYLE,
    LABEL_STYLE_LIGHT,
    SUBLABEL_STYLE_LIGHT,
    RADIO_LABEL_STYLE_LIGHT,
    GENOMIC_BG,
    GENOMIC_BORDER,
    TRANSCRIPTOMIC_BG,
    CARD_STYLE,
    PANEL_STYLE,
    PANEL_STYLE_FILL,
    ACCENT_COLOR,
    FILE_CHIP_STYLE,
    BROWSE_BUTTON_STYLE,
    GENOMIC_BROWSE_BUTTON_STYLE,
    INFO_BOX_STYLE,
    INFO_BOX_ICON_STYLE,
)

TARGET_PLACEHOLDERS = {
    "gene": "e.g. METTL3",
    "transcript": "e.g. ENST00000264670.11",
    "position": "e.g. chr14:21500986-21511294",
}


def register_landing_callbacks(app):
    @app.callback(
        Output("config-tab-content", "children"),
        Input("alignment-tabs", "value"),
    )
    def render_tab(mode):
        if mode == "genomic":
            return _genomic_form()
        return _transcriptomic_form()

    @app.callback(
        Output("target-value", "placeholder"),
        Input("target-type", "value"),
    )
    def update_target_placeholder(target_type):
        return TARGET_PLACEHOLDERS.get(target_type, "")

    @app.callback(
        Output("upload-data-filenames", "children"),
        Input("upload-data", "filename"),
    )
    def show_data_filenames(filenames):
        if not filenames:
            return None
        return [html.Span(name, style=FILE_CHIP_STYLE) for name in filenames]

    @app.callback(
        Output("upload-gtf-filenames", "children"),
        Input("upload-gtf", "filename"),
    )
    def show_gtf_filename(filename):
        if not filename:
            return None
        return html.Span(filename, style=FILE_CHIP_STYLE)

    @app.callback(
        Output("upload-fasta-filenames", "children"),
        Input("upload-fasta", "filename"),
    )
    def show_fasta_filename(filename):
        if not filename:
            return None
        return html.Span(filename, style=FILE_CHIP_STYLE)

# ---------------------------------------------------------------------------
# Shared building blocks
# ---------------------------------------------------------------------------

def _panel_header(text: str):
    return html.Div(
        [
            #html.Span("▌ ", style={"color": ACCENT_COLOR, "fontWeight": "700"}),
            text,
        ],
        style={**LABEL_STYLE_LIGHT, "marginBottom": "12px", "color": GENOMIC_BORDER},
    )


def _info_box(text: str):
    return html.Div(
        style=INFO_BOX_STYLE,
        children=[
            html.Span("!", style=INFO_BOX_ICON_STYLE),
            text,
        ],
    )


def _upload_box(component_id: str, hint: str, multiple: bool = False, height: str = "56px"):
    return dcc.Upload(
        id=component_id,
        children=html.Div(
            [
                "Drag and Drop or ",
                html.A(
                    "Select Files",
                    style={
                        "color": ACCENT_COLOR,
                        "fontWeight": "700",
                        "textDecoration": "underline",
                    },
                ),
                f" {hint}",
            ],
            style={"color": "#ffffff", "fontSize": "12px"},
        ),
        style={
            "width": "100%",
            "height": height,
            "lineHeight": height,
            "borderWidth": "2px",
            "borderStyle": "dashed",
            "borderColor": ACCENT_COLOR,
            "borderRadius": "8px",
            "textAlign": "center",
            "backgroundColor": "#283044",
            "cursor": "pointer",
        },
        multiple=multiple,
    )

def _path_input_row(component_id: str, placeholder: str, browse_id: str, multiline: bool = False, fill: bool = False, browse_style=BROWSE_BUTTON_STYLE):
    field_style = {**INPUT_STYLE, "marginBottom": "0"}

    if multiline:
        field = dcc.Textarea(
            id=component_id,
            className="placeholder-white",
            style={
                **field_style,
                "height": "100%" if fill else "70px",
                "resize": "none",
                "boxSizing": "border-box",
            },
            placeholder=placeholder,
        )
        align = "stretch" if fill else "flex-start"
    else:
        field = dcc.Input(
            id=component_id,
            type="text",
            className="placeholder-white",
            style=field_style,
            placeholder=placeholder,
        )
        align = "center"

    row_style = {"display": "flex", "alignItems": align, "gap": "0", "marginBottom": "14px"}
    if fill:
        row_style = {**row_style, "flex": "1", "minHeight": "0"}

    return html.Div(
        style=row_style,
        children=[
            html.Div(field, style={"flex": "1"} if not fill else {"flex": "1", "minHeight": "0"}),
            html.Button("Browse…", id=browse_id, style=browse_style),
        ],
    )


# ---------------------------------------------------------------------------
# Genomic form
# ---------------------------------------------------------------------------

def _genomic_form():
    return html.Div(
        style={**CARD_STYLE, "backgroundColor": GENOMIC_BG, "border": f"2px solid {GENOMIC_BORDER}", "--accent": ACCENT_COLOR},
        children=[

            # -- Two columns: Input Files/Filters (left) | Reference/Target (right) --
            html.Div(
                style={"display": "flex", "gap": "16px", "flex": "1", "minHeight": "0"},
                children=[

                    # -- Left column: Input Files + Filters stacked -------
                    html.Div(
                        style={
                            "flex": "1",
                            "display": "flex",
                            "flexDirection": "column",
                            "gap": "16px",
                            "minHeight": "0",
                        },
                        children=[

                            # -- Input files panel -------------------------
                            html.Div(
                                style=PANEL_STYLE_FILL,
                                children=[
                                    _panel_header("Input Files"),

                                    dcc.RadioItems(
                                        id="file-type",
                                        options=[
                                            {"label": " .bed", "value": "bed"},
                                            {"label": " .bam", "value": "bam"},
                                        ],
                                        value="bam",
                                        className="box-option-group",
                                        labelClassName="box-option-label",
                                        inputStyle={"position": "absolute", "opacity": 0},
                                        style={"marginBottom": "14px"},
                                    ),

                                    html.Label("Files", style=SUBLABEL_STYLE_LIGHT),
                                    _path_input_row(
                                        "sample-file-paths",
                                        "One absolute path per line, e.g. /data/sample1",
                                        "browse-samples-button",
                                        multiline=True,
                                        fill=True,
                                        browse_style=GENOMIC_BROWSE_BUTTON_STYLE,
                                    ),
                                ],
                            ),

                            # -- Filters panel ------------------------------
                            html.Div(
                                style=PANEL_STYLE_FILL,
                                children=[
                                    _panel_header("Filters"),
                                    _info_box(
                                        "These filters are applied directly to your input data. "
                                        "Positions called as modified but falling below the entered "
                                        "thresholds are discarded and cannot be recovered later. We "
                                        "recommend filtering out zero values at minimum."
                                    ),
                                    html.Div(
                                        [
                                            html.Div(
                                                [
                                                    html.Label("Min. Modification Frequency", style=SUBLABEL_STYLE_LIGHT),
                                                    dcc.Input(
                                                        id="min-modification-frequency",
                                                        type="text",
                                                        className="placeholder-white",
                                                        style=INPUT_STYLE,
                                                        placeholder="e.g. 10.0",
                                                    ),
                                                ],
                                                style={"flex": "1"},
                                            ),
                                            html.Div(
                                                [
                                                    html.Label("Min. Coverage", style=SUBLABEL_STYLE_LIGHT),
                                                    dcc.Input(
                                                        id="min-coverage",
                                                        type="text",
                                                        className="placeholder-white",
                                                        style=INPUT_STYLE,
                                                        placeholder="e.g. 20",
                                                    ),
                                                ],
                                                style={"flex": "1"},
                                            ),
                                        ],
                                        style={"display": "flex", "gap": "20px"},
                                    ),
                                ],
                            ),
                        ],
                    ),

                    # -- Right column: Reference Files + Target stacked ---
                    html.Div(
                        style={
                            "flex": "1",
                            "display": "flex",
                            "flexDirection": "column",
                            "gap": "16px",
                            "minHeight": "0",
                        },
                        children=[

                            # -- Reference files panel ----------------------
                            html.Div(
                                style=PANEL_STYLE_FILL,
                                children=[
                                    _panel_header("Reference files"),
                                    html.Div(
                                        [
                                            html.Div(
                                                [
                                                    html.Label("Gencode Annotation (GTF)", style=SUBLABEL_STYLE_LIGHT),
                                                    _path_input_row("reference-gtf-path", "/data/gencode.v49.annotation.gtf", "browse-gtf-button", browse_style=GENOMIC_BROWSE_BUTTON_STYLE),
                                                ],
                                            ),
                                            html.Div(
                                                [
                                                    html.Label("Gencode Genome (FASTA)", style=SUBLABEL_STYLE_LIGHT),
                                                    _path_input_row("reference-fasta-path", "/data/GRCh38.primary_assembly.genome.fa", "browse-fasta-button", browse_style=GENOMIC_BROWSE_BUTTON_STYLE),
                                                ],
                                            ),
                                        ],
                                        style={"display": "flex", "flexDirection": "column", "gap": "4px"},
                                    ),
                                ],
                            ),

                            # -- Target panel --------------------------------
                            html.Div(
                                style=PANEL_STYLE_FILL,
                                children=[
                                    _panel_header("Target"),
                                    html.Label("Target type", style=SUBLABEL_STYLE_LIGHT),
                                    dcc.RadioItems(
                                        id="target-type",
                                        options=[
                                            {"label": " Gene", "value": "gene"},
                                            {"label": " Transcript", "value": "transcript"},
                                            {"label": " Genomic Position", "value": "position"},
                                        ],
                                        value="gene",
                                        className="pill-option-group",
                                        labelClassName="pill-option-label",
                                        inputStyle={"position": "absolute", "opacity": 0},
                                        style={"marginBottom": "14px"},
                                    ),
                                    html.Label("Target value", style=SUBLABEL_STYLE_LIGHT),
                                    dcc.Input(
                                        id="target-value",
                                        type="text",
                                        className="placeholder-white",
                                        style=INPUT_STYLE,
                                        placeholder=TARGET_PLACEHOLDERS["gene"],
                                    ),
                                ],
                            ),
                        ],
                    ),
                ],
            ),
        ],
    )


# ---------------------------------------------------------------------------
# Transcriptomic form (kept close to its previous, reduced shape — you
# mentioned you're not styling this one yet)
# ---------------------------------------------------------------------------

def _transcriptomic_form():
    return html.Div(
        style={**CARD_STYLE, "backgroundColor": TRANSCRIPTOMIC_BG},
        children=[
            html.Label("File type", style=LABEL_STYLE_LIGHT),
            dcc.RadioItems(
                id="file-type",
                options=[{"label": " BED", "value": "bed"}, {"label": " BAM", "value": "bam"}],
                value="bam",
                labelStyle=RADIO_LABEL_STYLE_LIGHT,
                style={"marginBottom": "14px"},
            ),
            html.Label("File paths (one per line)", style=LABEL_STYLE_LIGHT),
            dcc.Textarea(id="file-paths", style={**INPUT_STYLE, "height": "80px"}),
            html.Label("Transcript ID", style=LABEL_STYLE_LIGHT),
            dcc.Input(
                id="target-value",
                type="text",
                style=INPUT_STYLE,
                placeholder=TARGET_PLACEHOLDERS["transcript"],
            ),
        ],
    )