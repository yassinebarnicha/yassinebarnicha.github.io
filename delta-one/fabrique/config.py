"""Page "Delta One" (read by construire.py)."""

# template marker -> JavaScript file of fabrique/
MOTEURS = {"DELTA": "d1.js", "DON": "donnees.js"}

# code shown in the "Source code" tab: (group, [patterns relative to the project folder])
FICHIERS = [
    ("Curves from option prices", ["code/deltaone/market.py", "code/deltaone/curves.py", "code/deltaone/american.py"]),
    ("Linear products and risk", ["code/deltaone/products.py", "code/deltaone/risk.py"]),
    ("Cancellable TRS", ["code/deltaone/cancellable.py"]),
    ("Securities lending", ["code/deltaone/seclending.py"]),
    ("Hedge, taxes, collateral", ["code/deltaone/strategies.py", "code/deltaone/xva.py"]),
    ("Pipeline, validation, tests", ["code/run_all.py", "code/make_tables.py", "code/validate_quantlib.py", "code/tests/test_deltaone.py"]),
    ("JavaScript port (this page)", ["fabrique/d1.js"]),
    ("Report (LaTeX source)", ["rapport/report.tex"]),
]
