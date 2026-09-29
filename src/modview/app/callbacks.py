import plotly.graph_objects as go

from dash import callback, Input, Output, State, no_update
from modview.config.view import View

def register_callbacks(app, state):
    """Registers the plot screen's interactivity callbacks once at app
    startup. Each callback reads modview/mapped off `state` at call time
    (rather than closing over fixed values) since the pipeline they belong
    to isn't built yet when this function runs — it's populated later by
    the run-analysis callback, and replaced on every subsequent run."""

    # Button -> update store
    @app.callback(
        Output("range-store", "data", allow_duplicate=True),
        Output("start-input", "value", allow_duplicate=True),
        Output("end-input", "value", allow_duplicate=True),
        Output("error-message", "children"),
        Input("apply-button", "n_clicks"),
        State("start-input", "value"),
        State("end-input", "value"),
        State("range-store", "data"),
        prevent_initial_call=True
    )

    def apply_inputs(_, start, end, stored_range):
        modview = state.modview
        current_start = stored_range["start"]
        current_end = stored_range["end"]
        start = start if start is not None else current_start
        end = end if end is not None else current_end

        if not (modview.start + 1 <= start <= modview.end):
            return(no_update, current_start, current_end, "Start is outside target range")
        if not (modview.start + 1 <= end <= modview.end):
            return(no_update, current_start, current_end, "End is outside target range")
        if start >= end:
            return(no_update, current_start, current_start, "Start must be smaller than end")
    
        return{"start": int(start), "end": int(end)}, start, end, ""

    # Graph zoom/pan -> update store
    @app.callback(
        Output("range-store", "data", allow_duplicate=True),
        Output("error-message", "children", allow_duplicate=True),
        Input("modview-graph", "relayoutData"),
        prevent_initial_call=True  
    )

    def graph_relayout(relayout):
        modview = state.modview
        if not relayout:
            return no_update, no_update

        if "xaxis.range[0]" in relayout:
            start = int(relayout["xaxis.range[0]"])
            end = int(relayout["xaxis.range[1]"])
        elif "xaxis.range" in relayout:
            start, end = int(relayout["xaxis.range"][0]), int(relayout["xaxis.range"][1])
        elif "xaxis.autorange" in relayout:
            return {"start": modview.start + 1, "end": modview.end}, ""
        else:
            return no_update, no_update
        
        return {"start": start, "end": end}, ""

    # Store -> update graph (axis + sequence)
    @app.callback(
        Output("modview-graph", "figure"),
        Input("range-store", "data"),
        State("modview-graph", "figure")
    )

    def update_figure(range_data, fig_dict):
        modview, mapped = state.modview, state.mapped
        if not range_data:
            return no_update

        start, end = range_data["start"], range_data["end"]
        window = abs(end - start)
        fig = go.Figure(fig_dict)

        fig.update_xaxes(range=[start, end])
        fig.data = tuple(t for t in fig.data if t.name != "__sequence__")

        seq_row = len(mapped) + 1
        axis_kwargs = {
            "xaxis": f"x{seq_row}" if seq_row > 1 else "x",
            "yaxis": f"y{seq_row}" if seq_row > 1 else "y"
        }

        if window <= View.WINDOW_SIZE:
            # start/end are 1-based inclusive (same convention as the axis labels);
            # modview.sequence is a 0-based buffer whose index 0 is modview.start + 1.
            offset_start = start - modview.start - 1
            offset_end = end - modview.start
            window_seq = modview.sequence[offset_start:offset_end]
            x_positions = list(range(start, end + 1))

            fig.add_trace(go.Scatter(
                x=x_positions,
                y=[0] * len(x_positions),
                mode="text",
                text=list(window_seq),
                textfont=dict(
                    family="monospace", size=16,
                    color=[View.NUCLEOTIDE_COLORS.get(b, "black") for b in window_seq]
                ),
                showlegend=False, name="__sequence__",
                hoverinfo="text",
                hovertext=[f"Position: {i}<br>Base: {b}"
                           for i, b in zip(x_positions, window_seq)],
                **axis_kwargs
            ))
        else:
            fig.add_trace(go.Scatter(
                x=[(start + end) / 2], y=[0],
                mode="text",
                text=["Sequence hidden (window too large)"],
                textfont=dict(size=14, color="gray"),
                showlegend=False, name="__sequence__",
                hoverinfo="skip",
                **axis_kwargs
            ))

        return fig

    # Store -> update input fields 
    @app.callback(
        Output("start-input", "value", allow_duplicate=True),
        Output("end-input", "value", allow_duplicate=True),
        Input("range-store", "data"),
        prevent_initial_call=True
    )
    def update_inputs(range_data):
        if not range_data:
            return no_update, no_update
        return range_data["start"], range_data["end"]
    
    # Reset Button -> update graph (axis + sequence)
    @app.callback(
        Output("range-store", "data", allow_duplicate=True),
        Output("error-message", "children", allow_duplicate=True),
        Input("reset-button", "n_clicks"),
        prevent_initial_call = True
    )

    def reset(reset):
        modview = state.modview
        return{"start": modview.start + 1, "end": modview.end}, ""