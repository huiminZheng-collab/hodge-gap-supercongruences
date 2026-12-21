# All orders at seven for hypergeometric truncations at one

**Anonymous research notes for review · 21 December 2026**

[中文结果概览](REPORT-ZH.md) · [Statement and proof](septenary-theorem.md) · [Internal review](REVIEW.md)

We study the ordinary prime seven and the argument $+1$ in the setting of [Roberts and Rodriguez Villegas, Conjecture 1](https://arxiv.org/pdf/1803.10834v1#page=3). For $d\ge3$ upper parameters in complete primitive rational orbits with denominators prime to seven and lower parameters all one, write
$$
 F(N)=\sum_{j=0}^{N-1}\prod_{\alpha}\frac{(\alpha)_j}{j!}.
$$
Assume $F(7)$ is a unit. The [theorem](septenary-theorem.md) uses the stated comparison, filtration, weak admissibility and polarization of an actual stable extreme factor. If its first positive Hodge degree is $r$ and its unit eigenvalue is $\gamma$, then
$$
       F(N7^s)-\gamma F(N7^{s-1})\in7^{rs}\mathbf Z_7\qquad(N,s\ge1).
$$
The comparison and existence of the factor matter. We do not construct that factor in general.

## Reading order

The [case split](septenary-theorem.md) links all branches. For arguments applicable at other odd primes see the [joint rank test](bridge.md) §§1–2, the [two-column argument](two-columns.md), the [rank-one return test](singular.md) and [reflection](half.md). Each has its own hypotheses. Several later steps of the proof at seven still use arithmetic specific to that prime.

## Checking the release

Run these commands from this directory with Python 3.10 or later. The signature check needs Python cryptography. The computation uses the Python standard library and a C++17 compiler supporting unsigned 128-bit integers.
~~~text
python -B verify_release.py
python -B replay.py
~~~
To choose a compiler, append **--cxx** and the compiler path to the second command. The driver runs the checks with assertions enabled in temporary directories. The [separate one-deletion lift](many/independent.cpp) checks the small counts again using different arithmetic. The [review](REVIEW.md) describes the different kinds of evidence. The ZIP contains the computational inputs. For local links to earlier mathematical results, preserve the sibling directories under releases.

See the [timestamp](timestamp/VERIFICATION.md), [authorship protocol](AUTHORSHIP-PROTOCOL.md) and [rights](RIGHTS.md). These notes include AI-assisted research and internal review. No external peer review, formal verification or priority is claimed.
