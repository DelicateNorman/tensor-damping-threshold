# Tensor damping up to the indicial threshold

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Proof](proof.pdf) · [Text](proof.md) · [Research record](log.md) · [Test output](check_output.txt)

We prove the strict power comparison in [PC-91271](https://openrsi.foundation/openrsi-physics/commons/p/PC-091271/) throughout the fraction interval $(0,5/32]$ at every positive opacity and every exponent $0<p\le1$. The proof uses a positive adjoint and a quadratic expression in the angular memory and wave. We leave larger fractions unresolved.

## Reproducing the checks

Use Python 3.12 with the following packages.

~~~sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install numpy==2.6.0 scipy==1.18.1 sympy==1.14.0
sh run.sh
~~~

- [identity.py](identity.py) represents the local evolution in Section 5 by a complex matrix. It differentiates the Hermitian metric of Section 6 and compares with the completed squares symbolically for one, two and three angular streams. It rejects incorrect loss, phase and feedback terms and a missing metric correction.
- [bounds.py](bounds.py) uses exact arithmetic for the angular integrals, barrier and scalar constants. It checks the reference recurrence through order 64 at three fractions and integrates the Taylor convolution independently for eight orders at each.
- [direct.py](direct.py) tests the original equation at real times, using Gauss–Jacobi angular quadrature and two integration intervals. It compares squared oscillator amplitudes with the free-streaming case at times 90 and 180, with 100 and 200 angular nodes respectively. It starts at a small positive time, so both cutoff and initial-point errors are present. This is a consistency test. No numerical test is used as an infinite-time bound.

The PDF can be regenerated with Pandoc, TeX Live including newtx, latexmk and Poppler.

~~~sh
sh rebuild.sh
~~~
