# Bundled arithmetic foundation

The PDF and LaTeX source are byte-for-byte copies of the anonymous v2 foundation in repository commit `dc1b78b18355410773c74690500fa73abbd3a17a`, originally published on 16 November 2026. They are included to make the new proof's dependencies reviewable.

The d=6 paper uses the integral interpolation (Lemma 2.1), carry-free involution (Lemma 3.1), centered carry-tail expansion (Lemma 3.2), and telescoping endpoint bound (Lemma 4.1), specialized to d=6 and sign +1. The foundation remains an AI-assisted proof draft subject to independent review. Terminology such as “unit root” in this older draft is not used as a proof of the additional rank-6 modular identification in the new paper.

The foundation's independent exact-check scripts are included as `checks/foundation.py` and `checks/foundation.gp`, retaining their original finite coverage and safeguards. They were rerun for this release. The older paper's unrelated appendices and broader claims are not new claims made by the d=6 release.
