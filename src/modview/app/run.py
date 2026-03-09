from modview.REFACTORING.app.app import app
from modview.REFACTORING.app.layout import create_layout
import modview.REFACTORING.app.callbacks

app.layout = create_layout()

if __name__ == "__main__":
    app.run(debug=True)