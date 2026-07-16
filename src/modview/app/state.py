class PipelineState:
    """Holds the output of the most recent analysis run.

    A new run overwrites this in place; there is exactly one active
    analysis per app instance (per the "new instance per analysis" model),
    so a single mutable singleton is enough to bridge the config screen's
    run callback and the plot screen's layout/callbacks.
    """

    def __init__(self):
        self.fig = None
        self.modview = None
        self.mapped = None


state = PipelineState()
