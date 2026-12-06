# EEE 6516 Midterm: CHSH with personal analyser angles (Family C)

Student ID: 0426062310

Personal parameters: pair |Ψ⁻⟩, b = 3π/8, N = 4000 shots, seed 87735, gate error rate p = 0.02.

## Files

| File | Purpose |
|---|---|
| `midterm.py` | Main script: runs Tasks 1-4, prints every number, writes the figures |
| `midterm.ipynb` | Same code, one task per cell |
| `eee6516_helpers.py` | Course helper module, needed by the script |
| `output.txt` | Output of `python midterm.py` |
| `S_vs_b`, `error_vs_N`, `S_vs_noise` (`.pdf`, `.png`) | Plots made by the script |
| `circuit` (`.pdf`, `.png`), `circuit_*.txt` | Circuit drawings made by the script |

## How to re-run

Keep all three code files in the same folder, then run:

```
python midterm.py
```

The script prints the package versions and every seed (87735 to 87794, 60 Aer runs),
reproduces every number in `output.txt`, and writes fresh copies of all plots
and circuit drawings into a `figures/` folder next to the script.
For the notebook, use Kernel > Restart Kernel and Run All Cells.

## Versions used

Course environment: Python 3.12.16, Qiskit 2.5.2, Qiskit Aer 0.17.2, NumPy 2.5.3,
Matplotlib 3.11.2 (`pylatexenc` is also needed for the circuit drawing).
