import dash
 
app = dash.Dash(__name__)
 
app.index_string = '''
<!DOCTYPE html>
<html>
    <head>
        {%metas%}
        <title>modview</title>
        {%favicon%}
        {%css%}
        <link rel="preconnect" href="https://fonts.googleapis.com">
        <link href="https://fonts.googleapis.com/css2?family=DM+Mono:wght@400;500;600;700&display=swap" rel="stylesheet">
        <style>
            *, *::before, *::after { box-sizing: border-box; margin: 0; padding: 0; }
            body { background-color: #f7f8fa; overflow-x: hidden; }
            input[type=number]::-webkit-inner-spin-button,
            input[type=number]::-webkit-outer-spin-button { -webkit-appearance: none; margin: 0; }
            input[type=number] { -moz-appearance: textfield; }
            button:hover { opacity: 0.85; transition: opacity 0.15s ease; }
            input:focus { border-color: #2c3e50 !important; box-shadow: 0 0 0 3px rgba(44,62,80,0.1); }
        </style>
    </head>
    <body>
        {%app_entry%}
        <footer>
            {%config%}
            {%scripts%}
            {%renderer%}
        </footer>
    </body>
</html>
'''