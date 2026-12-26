# How slowly can a Newtonian star pulsate?

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) · Equal proposer credit · 26 December 2026

[Research note](proof.pdf) · [Source](proof.tex) · [Mass and displacement profiles](core.png)

For linear adiabatic radial oscillations at fixed mass, radius and moment of inertia, we ask whether a core saturating a large density cap and surrounded by a uniform envelope is eventually the unique minimizer of the squared fundamental frequency. The note proves a singular comparison theorem and two sharp correction terms as the cap grows. Fixing the cap and varying the inertia toward the homogeneous limit gives a strict reversal. Eventual optimality at fixed inertia remains open.

## Reproduction

Tested with Python 3.12.3 using the packages below.

~~~sh
python3 -m pip install python-flint==0.9.0 mpmath==1.3.0 numpy==2.5.5 matplotlib==3.11.2
sh run.sh
~~~

- [finite.py](finite.py) uses only the standard library. It reads [finite.json](finite.json) and verifies a sufficient rational comparison by Sections 10–11. Entries are the cap, saturated radius, inertia, competing radius, lower bound for the saturated profile and upper bound for the competitor. Seven adverse inputs test rejection.
- [limit.py](limit.py) uses Arb balls to enclose the point-core comparison eigenvalue at half inertia. Positivity and derivative signs are checked with series tails.
- [example.py](example.py) uses a separate Rayleigh–Ritz calculation in powers of radius for the singular comparison and linear elements for finite-density examples. The finite-element calculation uses exact-order quadrature and tridiagonal inertia bisection with floating-point arithmetic. These are numerical checks.

[Output](output.txt) is provided. Optional rebuilds use **python3 -B figure.py** and **latexmk -pdf proof.tex** with TeX packages including newtx.

See [audit](audit.md) and [development record](log.md) for checks and limitations. Text and data under CC BY 4.0. Code under Apache-2.0.
