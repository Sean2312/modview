import os
from pathlib import Path

from dash import Input, Output, State, html, ALL, ctx, no_update

from modview.app.landing_interface import ACCENT_COLOR

TARGET_EXTENSIONS = {
    "reference-gtf-path": {".gtf", ".gff", ".gff3"},
    "reference-fasta-path": {".fa", ".fasta"},
    "sample-file-paths": {".bam", ".bed"},
}
MULTI_TARGETS = {"sample-file-paths"}

TARGET_BUTTON_MAP = {
    "browse-samples-button": "sample-file-paths",
    "browse-gtf-button": "reference-gtf-path",
    "browse-fasta-button": "reference-fasta-path",
}


def register_file_browser_callbacks(app):

    @app.callback(
        Output("browser-open-store", "data"),
        Output("browser-target-store", "data"),
        Output("browser-dir-store", "data"),
        Output("browser-selected-store", "data"),
        Input("browse-samples-button", "n_clicks"),
        Input("browse-gtf-button", "n_clicks"),
        Input("browse-fasta-button", "n_clicks"),
        Input("browser-close-button", "n_clicks"),
        prevent_initial_call=True,
    )
    def open_or_close_browser(*_):
        triggered = ctx.triggered_id
        # Dynamically-inserted buttons (e.g. re-rendering a tab) fire their
        # Input once on mount with n_clicks=0; ignore anything that isn't a
        # real click.
        if not ctx.triggered[0]["value"]:
            return no_update, no_update, no_update, no_update

        if triggered == "browser-close-button":
            return False, no_update, no_update, []

        target = TARGET_BUTTON_MAP.get(triggered)
        if target is None:
            return no_update, no_update, no_update, no_update

        return True, target, str(Path.home()), []

    @app.callback(
        Output("file-browser-overlay", "className"),
        Input("browser-open-store", "data"),
    )
    def toggle_overlay(is_open):
        return "open" if is_open else ""

    @app.callback(
        Output("browser-dir-store", "data", allow_duplicate=True),
        Input("browser-up-button", "n_clicks"),
        State("browser-dir-store", "data"),
        prevent_initial_call=True,
    )
    def go_up(_, current_dir):
        if not current_dir:
            return no_update
        return str(Path(current_dir).parent)

    @app.callback(
        Output("browser-current-path-label", "children"),
        Output("browser-listing", "children"),
        Input("browser-dir-store", "data"),
        Input("browser-selected-store", "data"),
        State("browser-target-store", "data"),
    )
    def render_listing(current_dir, selected, target):
        if not current_dir:
            return "", []

        try:
            entries = sorted(
                os.scandir(current_dir),
                key=lambda e: (not e.is_dir(), e.name.lower()),
            )
        except (PermissionError, FileNotFoundError) as e:
            return current_dir, [html.Div(
                f"Cannot read this folder: {e}",
                style={"color": "#e74c3c", "fontSize": "12px", "padding": "8px"},
            )]

        allowed_ext = TARGET_EXTENSIONS.get(target, set())
        selected = selected or []
        rows = []

        for entry in entries:
            if entry.name.startswith("."):
                continue
            if entry.is_dir():
                rows.append(_dir_row(entry.path, entry.name))
            else:
                if allowed_ext and Path(entry.name).suffix.lower() not in allowed_ext:
                    continue
                rows.append(_file_row(entry.path, entry.name, entry.path in selected))

        if not rows:
            rows = [html.Div(
                "No matching files in this folder",
                style={"color": "#7f8c8d", "fontSize": "12px", "padding": "8px"},
            )]

        return current_dir, rows

    @app.callback(
        Output("browser-dir-store", "data", allow_duplicate=True),
        Output("browser-selected-store", "data", allow_duplicate=True),
        Output("reference-gtf-path", "value"),
        Output("reference-fasta-path", "value"),
        Output("browser-open-store", "data", allow_duplicate=True),
        Input({"type": "browser-entry", "kind": "dir", "path": ALL}, "n_clicks"),
        Input({"type": "browser-entry", "kind": "file", "path": ALL}, "n_clicks"),
        State("browser-target-store", "data"),
        State("browser-selected-store", "data"),
        prevent_initial_call=True,
    )
    def handle_entry_click(_dir_clicks, _file_clicks, target, selected):
        triggered = ctx.triggered_id
        if triggered is None:
            return no_update, no_update, no_update, no_update, no_update

        # Re-rendering browser-listing (e.g. after selecting a file) mounts a
        # fresh batch of dir/file rows, which re-fires this pattern-matching
        # callback even though nothing was actually clicked. Those mount
        # events report n_clicks 0 (or an unchanged stale value); only act
        # on a real click.
        if not ctx.triggered[0]["value"]:
            return no_update, no_update, no_update, no_update, no_update

        kind, path = triggered.get("kind"), triggered.get("path")

        if kind == "dir":
            return path, [], no_update, no_update, no_update

        if target in MULTI_TARGETS:
            selected = list(selected or [])
            if path in selected:
                selected.remove(path)
            else:
                selected.append(path)
            return no_update, selected, no_update, no_update, no_update

        if target == "reference-gtf-path":
            return no_update, no_update, path, no_update, False
        if target == "reference-fasta-path":
            return no_update, no_update, no_update, path, False

        return no_update, no_update, no_update, no_update, no_update

    @app.callback(
        Output("sample-file-paths", "value"),
        Output("browser-selected-store", "data", allow_duplicate=True),
        Output("browser-open-store", "data", allow_duplicate=True),
        Input("browser-add-button", "n_clicks"),
        State("browser-selected-store", "data"),
        State("sample-file-paths", "value"),
        prevent_initial_call=True,
    )
    def add_selected_samples(_, selected, existing_value):
        if not selected:
            return no_update, no_update, False
        existing_lines = [line for line in (existing_value or "").splitlines() if line.strip()]
        combined = existing_lines + [p for p in selected if p not in existing_lines]
        return "\n".join(combined), [], False


def _dir_row(path, name):
    return html.Div(
        f"📁 {name}",
        id={"type": "browser-entry", "kind": "dir", "path": path},
        n_clicks=0,
        className="browser-row",
    )


def _file_row(path, name, is_selected):
    icon = "☑" if is_selected else "☐"
    return html.Div(
        f"{icon} {name}",
        id={"type": "browser-entry", "kind": "file", "path": path},
        n_clicks=0,
        className="browser-row",
        style={"color": ACCENT_COLOR if is_selected else "#ffffff"},
    )