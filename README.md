# Calculus Boundary Experiment

Base of operations for a test of how causal Riemann-Liouville operator compares with the infinite-domain Weyl wave multiplier near x=0.
This marks the starting point of higher and complex order differential/integral formulations. 

## Files
- `operators.py`: mathematical functions only.
- `verify.py`: numerical checks and printed tables.
- `plots.py`: figures generated from operator functions.
- `requirements.txt`: dependencies.

## Setup
```bash
python -m venv .venv
# Windows:
.venv\Scripts\activate
# macOS/Linux:
source .venv/bin/activate
pip install -r requirements.txt
```

## Run
```bash
python verify.py
python plots.py
```

## Important mathematical cautions
- Weyl branch uses `arg(i*omega)=sign(omega)*pi/2`.
- `exp2_quad` is only for `0 < Re(alpha) < 1`.
- `wx` is left unimplemented as the notes I had were ambiguous over parentheses & exponential factors
- Match b/w runs are only a check for consistency at the chosen values and not an analytical proof.# calculus
# calculus
