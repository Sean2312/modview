from dash import callback, ctx, no_update, Input, Output, html, dcc
from modview.app.landing_interface import (
    INPUT_STYLE,
    TRANSCRIPTOMIC_INPUT_STYLE,
    LABEL_STYLE_LIGHT,
    SUBLABEL_STYLE_LIGHT,
    TRANSCRIPTOMIC_SUBLABEL_STYLE,
    GENOMIC_BORDER,
    TRANSCRIPTOMIC_BG,
    CARD_STYLE,
    PANEL_STYLE,
    PANEL_STYLE_FILL,
    GENOMIC_SECTION_STYLE,
    TRANSCRIPTOMIC_SECTION_STYLE,
    ACCENT_COLOR,
    FILE_CHIP_STYLE,
    BROWSE_BUTTON_STYLE,
    GENOMIC_BROWSE_BUTTON_STYLE,
    TRANSCRIPTOMIC_BROWSE_BUTTON_STYLE,
    HELP_BUTTON_STYLE,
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

    @app.callback(
        Output("format-help-open-store", "data"),
        Input("sample-format-help-button", "n_clicks"),
        Input("format-help-close-button", "n_clicks"),
        prevent_initial_call=True,
    )
    def toggle_format_help(_open_clicks, _close_clicks):
        triggered = ctx.triggered_id
        # Re-rendering the form on tab switch remounts this button with
        # n_clicks=0, which would otherwise re-fire this callback.
        if not ctx.triggered[0]["value"]:
            return no_update
        return triggered == "sample-format-help-button"

    @app.callback(
        Output("format-help-overlay", "className"),
        Input("format-help-open-store", "data"),
    )
    def toggle_format_help_overlay(is_open):
        return "open" if is_open else ""

# ---------------------------------------------------------------------------
# Shared building blocks
# ---------------------------------------------------------------------------

def _hex_to_rgba(hex_color: str, alpha: float) -> str:
    hex_color = hex_color.lstrip("#")
    r, g, b = int(hex_color[0:2], 16), int(hex_color[2:4], 16), int(hex_color[4:6], 16)
    return f"rgba({r},{g},{b},{alpha})"


def _panel_header(text: str, icon_src: str = None, color: str = GENOMIC_BORDER):
    children = [text]
    if icon_src:
        children = [
            html.Img(
                src=icon_src,
                style={
                    "height": "24px",
                    "width": "24px",
                    "marginRight": "14px",
                    "verticalAlign": "middle",
                },
            ),
            text,
        ]
    return html.Div(
        children,
        style={
            **LABEL_STYLE_LIGHT,
            "marginBottom": "8px",
            "paddingBottom": "8px",
            "borderBottom": f"1px solid {_hex_to_rgba(color, 0.15)}",
            "color": color,
        },
    )


def _label_with_help(text: str, label_style: dict, help_id: str):
    """A field label with a small "?" button next to it that opens a help
    popup (see create_group_format_help_modal)."""
    return html.Div(
        [
            html.Label(text, style={**label_style, "marginBottom": "0"}),
            html.Button("?", id=help_id, n_clicks=0, className="help-btn", title="Format help", style=HELP_BUTTON_STYLE),
        ],
        style={"display": "flex", "alignItems": "center", "gap": "6px", "marginBottom": "6px"},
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

def _path_input_row(component_id: str, placeholder: str, browse_id: str, multiline: bool = False, fill: bool = False, browse_style=BROWSE_BUTTON_STYLE, textarea_height: str = "70px", input_style=INPUT_STYLE):
    field_style = {**input_style, "marginBottom": "0"}

    if multiline:
        field = dcc.Textarea(
            id=component_id,
            className="placeholder-white",
            style={
                **field_style,
                "height": "100%" if fill else textarea_height,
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

    row_style = {"display": "flex", "flexWrap": "wrap", "alignItems": align, "gap": "0"}
    if fill:
        row_style = {**row_style, "flex": "1", "minHeight": "0"}

    return html.Div(
        style=row_style,
        children=[
            html.Div(field, style={"flex": "1", "minWidth": "0"} if not fill else {"flex": "1", "minWidth": "0", "minHeight": "0"}),
            html.Button("Browse…", id=browse_id, className="browse-btn", style=browse_style),
        ],
    )


# ---------------------------------------------------------------------------
# ---------------------------------------------------------------------------

def _genomic_form():
    return html.Div(
        style={
            **CARD_STYLE,
            "--accent": ACCENT_COLOR,
        },
        children=[

            # -- Input files panel -------------------------------------
            html.Div(
                style=GENOMIC_SECTION_STYLE,
                children=[
                    _panel_header("Input Files", icon_src="/assets/file.svg", color="#7f8c8d"),

                    dcc.RadioItems(
                        id="file-type",
                        options=[
                            {"label": " .bed", "value": "bed"},
                            {"label": " .bam", "value": "bam"},
                        ],
                        value="bed",
                        className="box-option-group",
                        labelClassName="box-option-label",
                        inputStyle={"position": "absolute", "opacity": 0},
                        style={"marginBottom": "12px"},
                    ),

                    _label_with_help("Upload Your Files Here", SUBLABEL_STYLE_LIGHT, "sample-format-help-button"),
                    _path_input_row(
                        "sample-file-paths",
                        "e.g.\n[HEK]\n/data/sample1\n/data/sample2\n\n[UHRR]\n/data/sample3",
                        "browse-samples-button",
                        multiline=True,
                        textarea_height="115px",
                        browse_style=GENOMIC_BROWSE_BUTTON_STYLE,
                    ),
                ],
            ),

            # -- Filters panel --------------------------------------------
            html.Div(
                style=GENOMIC_SECTION_STYLE,
                children=[
                    _panel_header("Filters", icon_src="/assets/filter.svg", color="#7f8c8d"),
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
                                style={"flex": "1", "minWidth": "0"},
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
                                style={"flex": "1", "minWidth": "0"},
                            ),
                        ],
                        style={"display": "flex", "flexWrap": "wrap", "gap": "12px"},
                    ),
                ],
            ),

            # -- Reference files panel --------------------------------------
            html.Div(
                style=GENOMIC_SECTION_STYLE,
                children=[
                    _panel_header("Reference files", icon_src="/assets/reference.svg", color="#7f8c8d"),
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
                                    html.Label("Gencode Reference (FASTA)", style=SUBLABEL_STYLE_LIGHT),
                                    _path_input_row("reference-fasta-path", "/data/GRCh38.primary_assembly.genome.fa", "browse-fasta-button", browse_style=GENOMIC_BROWSE_BUTTON_STYLE),
                                ],
                            ),
                        ],
                        style={"display": "flex", "flexDirection": "column", "gap": "14px"},
                    ),
                ],
            ),

            # -- Target panel ------------------------------------------------
            html.Div(
                style=GENOMIC_SECTION_STYLE,
                children=[
                    _panel_header("Target", icon_src="/assets/target.svg", color="#7f8c8d"),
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
                        style={"marginBottom": "8px"},
                    ),
                    html.Label("Identifier (Ensembl)", style=SUBLABEL_STYLE_LIGHT),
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
    )


# ---------------------------------------------------------------------------
# Transcriptomic form — identical layout to the genomic one, just re-themed
# in the transcriptomic red, and Target is locked to "Transcript".
# ---------------------------------------------------------------------------

def _transcriptomic_form():
    return html.Div(
        style={
            **CARD_STYLE,
            "--accent": ACCENT_COLOR,
        },
        children=[

            # -- Input files panel -------------------------------------
            html.Div(
                style=TRANSCRIPTOMIC_SECTION_STYLE,
                children=[
                    _panel_header("Input Files", icon_src="/assets/file_transcriptomic.svg", color="#7f8c8d"),

                    dcc.RadioItems(
                        id="file-type",
                        options=[
                            {"label": " .bed", "value": "bed"},
                            {"label": " .bam", "value": "bam"},
                        ],
                        value="bed",
                        className="box-option-group transcriptomic",
                        labelClassName="box-option-label",
                        inputStyle={"position": "absolute", "opacity": 0},
                        style={"marginBottom": "12px"},
                    ),

                    _label_with_help("Upload Your Files Here", TRANSCRIPTOMIC_SUBLABEL_STYLE, "sample-format-help-button"),
                    _path_input_row(
                        "sample-file-paths",
                        "e.g.\n[HEK]\n/data/sample1\n/data/sample2\n\n[UHRR]\n/data/sample3",
                        "browse-samples-button",
                        multiline=True,
                        textarea_height="115px",
                        browse_style=TRANSCRIPTOMIC_BROWSE_BUTTON_STYLE,
                        input_style=TRANSCRIPTOMIC_INPUT_STYLE,
                    ),
                ],
            ),

            # -- Filters panel --------------------------------------------
            html.Div(
                style=TRANSCRIPTOMIC_SECTION_STYLE,
                children=[
                    _panel_header("Filters", icon_src="/assets/filter_transcriptomic.svg", color="#7f8c8d"),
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
                                    html.Label("Min. Modification Frequency", style=TRANSCRIPTOMIC_SUBLABEL_STYLE),
                                    dcc.Input(
                                        id="min-modification-frequency",
                                        type="text",
                                        className="placeholder-white",
                                        style=TRANSCRIPTOMIC_INPUT_STYLE,
                                        placeholder="e.g. 10.0",
                                    ),
                                ],
                                style={"flex": "1", "minWidth": "0"},
                            ),
                            html.Div(
                                [
                                    html.Label("Min. Coverage", style=TRANSCRIPTOMIC_SUBLABEL_STYLE),
                                    dcc.Input(
                                        id="min-coverage",
                                        type="text",
                                        className="placeholder-white",
                                        style=TRANSCRIPTOMIC_INPUT_STYLE,
                                        placeholder="e.g. 20",
                                    ),
                                ],
                                style={"flex": "1", "minWidth": "0"},
                            ),
                        ],
                        style={"display": "flex", "flexWrap": "wrap", "gap": "12px"},
                    ),
                ],
            ),

            # -- Reference files panel --------------------------------------
            html.Div(
                style=TRANSCRIPTOMIC_SECTION_STYLE,
                children=[
                    _panel_header("Reference files", icon_src="/assets/reference_transcriptomic.svg", color="#7f8c8d"),
                    html.Div(
                        [
                            html.Div(
                                [
                                    html.Label("Gencode Annotation (GTF)", style=TRANSCRIPTOMIC_SUBLABEL_STYLE),
                                    _path_input_row("reference-gtf-path", "/data/gencode.v49.annotation.gtf", "browse-gtf-button", browse_style=TRANSCRIPTOMIC_BROWSE_BUTTON_STYLE, input_style=TRANSCRIPTOMIC_INPUT_STYLE),
                                ],
                            ),
                            html.Div(
                                [
                                    html.Label("Gencode Reference (FASTA)", style=TRANSCRIPTOMIC_SUBLABEL_STYLE),
                                    _path_input_row("reference-fasta-path", "/data/GRCh38.primary_assembly.genome.fa", "browse-fasta-button", browse_style=TRANSCRIPTOMIC_BROWSE_BUTTON_STYLE, input_style=TRANSCRIPTOMIC_INPUT_STYLE),
                                ],
                            ),
                        ],
                        style={"display": "flex", "flexDirection": "column", "gap": "14px"},
                    ),
                ],
            ),

            # -- Target panel ------------------------------------------------
            html.Div(
                style=TRANSCRIPTOMIC_SECTION_STYLE,
                children=[
                    _panel_header("Target", icon_src="/assets/target_transcriptomic.svg", color="#7f8c8d"),
                    html.Label("Target type", style=TRANSCRIPTOMIC_SUBLABEL_STYLE),
                    dcc.RadioItems(
                        id="target-type",
                        options=[
                            {"label": " Transcript", "value": "transcript"},
                        ],
                        value="transcript",
                        className="pill-option-group transcriptomic",
                        labelClassName="pill-option-label",
                        inputStyle={"position": "absolute", "opacity": 0},
                        style={"marginBottom": "8px"},
                    ),
                    html.Label("Identifier (Ensembl)", style=TRANSCRIPTOMIC_SUBLABEL_STYLE),
                    dcc.Input(
                        id="target-value",
                        type="text",
                        className="placeholder-white",
                        style=TRANSCRIPTOMIC_INPUT_STYLE,
                        placeholder=TARGET_PLACEHOLDERS["transcript"],
                    ),
                ],
            ),
        ],
    )