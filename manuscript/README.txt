Exact multiplicities in Ayyer and Singla's stationary denominator problem
Haobo Ma and Wenlin Zhang, 2026. CC BY 4.0.

Build with Tectonic 0.17.0 from this directory.

    tectonic note.tex

Alternatively run pdflatex note.tex twice. The bibliography is inline.

Optional exact computations require Python 3.9 or later and SymPy 1.14.0.

    python3 check.py

The script counts all multiplier fibres, solves the balance equations
over the rational function field and compares the least common denominators
with Theorems 1 and 2. Each line gives a tuple of moduli and the integral
denominator for the product of the indicated residue rings. The 27 examples
include single moduli 1 through 16, 18, 24, 30 and 36, and products with
moduli (2,2), (2,4), (4,4), (2,2,3), (2,8), (3,9) and (2,2,4).
For 30 it also checks the ratio 4 in Section 3. Success gives exit code 0.
The proofs in the text apply independently of these examples.
