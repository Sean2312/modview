import modview.app.callbacks

from modview.app.app import app
from modview.app.layout import create_layout

app.layout = create_layout()

if __name__ == "__main__":
    app.run(debug=True)