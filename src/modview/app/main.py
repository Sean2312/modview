from modview.app.app import app
from modview.app.state import state
from modview.app.callbacks import register_callbacks
from modview.app.main_layout import create_main_layout, register_router_callbacks
from modview.app.run_callbacks import register_run_callbacks
from modview.app.landing_callbacks import register_landing_callbacks
from modview.app.file_browser_callbacks import register_file_browser_callbacks


def main():
    app.config.suppress_callback_exceptions = True
    app.layout = create_main_layout()

    register_router_callbacks(app, state)
    register_landing_callbacks(app)
    register_file_browser_callbacks(app)
    register_run_callbacks(app, state)
    register_callbacks(app, state)

    app.run(debug=True)


if __name__ == "__main__":
    main()
