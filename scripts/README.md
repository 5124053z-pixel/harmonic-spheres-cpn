# Check scripts

These scripts check examples. The proofs in the paper do not depend on them.

| Script | Purpose | Needs |
|---|---|---|
| `example_exact.py` | Minors, cusp conditions and ranks for the explicit example, exact | sympy |
| `ker.py` | Module: kernel of the linearized equation for the pair of subbundles over a prime field | python-flint |
| `full.py SEED SECONDS` | Compares that kernel with the expected dimension for random full curves with prescribed ramification | python-flint |
| `example_mod_p.py` | The same kernel for sextics with four cusps, full in CP^3 and projected to CP^2 | python-flint |
| `hess.py` | Module: discretized energy Hessian on an icosphere | numpy, scipy |
| `hessian_normal.py` | Near-zero eigenvalues of the normal part for the family f_kappa | numpy, scipy |
| `hessian_full.py LEVELS NAMES` | Total Hessian for full maps to CP^3, e.g. `hessian_full.py 4,5 quartic_unram` | numpy, scipy, sympy |
| `hessian_n4_nonfull.py` | Total Hessian for two full maps to CP^4 and two non-full maps to CP^3 | numpy, scipy |

The `hessian_*` scripts use floating point arithmetic and take longer on fine meshes. The kernel in `example_mod_p.py` for the map that is not full (20) describes only the deformations of the pair of subbundles; the space of all Jacobi fields has complex dimension 21.
