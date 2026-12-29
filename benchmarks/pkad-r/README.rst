PKAD-R development benchmark
============================

Use **smoke** to check that a change runs, **development** to study its
effect on individual sites, and **validation** to measure its effect across
the full benchmark. The tiers are cumulative, not independent training and
test sets. The ``tier`` column gives the first tier containing each site.

===========  =================================  ==========  =========
Tier         Structures                         Candidates  Unflagged
===========  =================================  ==========  =========
Smoke        4LZT                               21          21
Development  Smoke + 3EBX, 4PTI, 1ERT, 2RN2     77          77
Validation   All 104 structures                 615         575
===========  =================================  ==========  =========

Smoke includes both termini of lysozyme. Development includes six termini
and examples of shifts in both directions, including His6 of 3EBX (pKa 2.80,
shift -3.74). Validation retains 40 structurally flagged sites for inspection.
For PypKa accuracy, use **all 575 unflagged measurements** from 92 structures:
547 side chains and 28 termini.

Running the benchmark
---------------------

Run these commands from the repository root. **Rescoring** reads the frozen
``predictions.csv`` and needs only the Python standard library (tested with
Python 3.9 and 3.12). Both commands finish silently if the scores match:

.. code-block:: bash

   python3 benchmarks/pkad-r/benchmark.py | cmp - benchmarks/pkad-r/metrics.csv
   python3 benchmarks/pkad-r/shift_metrics.py | cmp - benchmarks/pkad-r/shift_metrics.csv

**Recalculating** replaces only the ``pypka_dev`` column in a new output
directory. The v3 checkout uses Python 3 PDB2PQR and NextGenPB Lite by
default. You do not need DelPhi, Python 2 or any of the comparison
predictors for this rerun. The historical environments described below
apply to the frozen results, not to current installations.

.. code-block:: bash

   pixi run python benchmarks/pkad-r/benchmark.py --rerun smoke --cpus 2 --out build/pkad-smoke
   pixi run python benchmarks/pkad-r/shift_metrics.py build/pkad-smoke/predictions.csv \
       > build/pkad-smoke/shift_metrics.csv

Replace ``smoke`` with ``development`` or ``validation`` and choose a fresh
``--out`` directory for each run. The runner checks each input hash, imports
PypKa from this checkout and runs one structure at a time in a separate
process and working directory. ``--cpus`` sets the workers per structure
(default 2, range 1-64). Each PDB log records the import path and warnings.
The output includes the selected tier and all smaller tiers.

Reading a change
----------------

1. Check coverage first. In ``metrics.csv``, ``eligible`` counts sites in
   the subset, ``n`` counts numerical pairs and ``coverage`` is their ratio
   (``n / eligible``). If coverage changes, compare the same ``pkadr_id``
   values across runs and report which predictions were gained or lost.
2. For ``method=pypka_dev`` and ``subset=unflagged``, compare rows with
   ``reference=experiment`` to measure accuracy. Rows with
   ``reference=pypka_ref`` measure changes from the release, not accuracy.
   Error is prediction minus reference. RMSE, mean absolute error (MAE),
   mean signed error (bias) and maximum absolute error are in pKa units.
   Each matched site counts once, without protein or uncertainty weighting.
3. Check the three RMSEs and counts in ``shift_metrics.csv``. An improvement
   on the many small shifts can hide a regression on strongly shifted sites.

The frozen PypKa 2.10.0 release and checkout produced identical predictions
for all 601 sites with a PypKa point estimate, including every unflagged site.
These are the **unflagged** scores against experiment for 2.10.0, not
expected outputs for v3, which defaults to a different solver:

===========  ==================  =====  =====  ======  ========  ========
Tier         Small/Medium/Large  RMSE   MAE    Bias    Skill     Response
===========  ==================  =====  =====  ======  ========  ========
Smoke        12/7/2              0.889  0.764  -0.173  +30.54%   0.427
Development  56/15/6             1.029  0.753  -0.278  +20.87%   0.365
Validation   440/101/34          1.107  0.756  -0.170  +2.89%    0.275
===========  ==================  =====  =====  ======  ========  ========

Shift skill and response
------------------------

These are diagnostics defined for this benchmark. The experimental shift
``x = experiment - null`` uses the model-compound pKa of the group. The
signed error is ``e = prediction - experiment``. Bin by the magnitude of
the **experimental** shift, using the reported decimal values:

* Small: ``|x| < 1``
* Medium: ``1 <= |x| < 2``
* Large: ``|x| >= 2``

**Shift skill** compares the mean of the three bin RMSEs with the same
quantity for a predictor that always returns the model-compound pKa.
Within each bin, calculate the predictor RMSE and the null RMSE on exactly
the same sites. Average the RMSEs before taking the ratio::

   mean_bin_rmse   = (RMSE_small + RMSE_medium + RMSE_large) / 3
   shift_skill_pct = 100 * (1 - mean_bin_rmse / null_mean_bin_rmse)

Each bin contributes equally. Perfect predictions score 100%, the null
scores 0%, and negative scores are worse than the null. Both composite
values are blank if any bin has no matched sites.

**Shift response** describes the trend in a plot of signed error against
experimental shift. Fit ``e = a + b*x`` by least squares with an intercept.
``shift_response = 1 + b`` is the slope of predicted versus experimental
shift. A value of 0 means no linear response, 1 means the observed scale is
reproduced, and a negative value means the trend is reversed. The slope is
undefined if all matched shifts are equal. A constant prediction bias can
still give a response of 1, so read it alongside the errors.

Comparing predictors
--------------------

Use ``common`` for a comparison on identical unflagged sites across all
eight columns. These are 18, 69 and 526 side chains in smoke, development
and validation, respectively. The validation comparison below comprises
407 small, 90 medium and only 29 large shifts. Small differences in skill
should be interpreted cautiously.

==========  =====  =====  ======  =====  ======  ========
Predictor   RMSE   Small  Medium  Large  Skill   Response
==========  =====  =====  ======  =====  ======  ========
Null        0.994  0.467  1.377   2.994   0.00%  0.000
PypKa       0.988  0.679  1.155   2.661  +7.09%  0.278
PROPKA      1.036  0.643  1.280   2.925  -0.19%  0.281
pKAI        1.060  0.706  1.218   2.962  -0.98%  0.213
pKAI+       0.959  0.486  1.228   2.949  +3.65%  0.107
DelPhiPKa   1.028  0.690  1.320   2.662  +3.44%  0.260
MCCE        1.334  1.185  1.351   2.634  -6.82%  0.793
==========  =====  =====  ======  =====  ======  ========

Small, Medium and Large are within-bin RMSEs. For example, pKAI+ has lower
overall RMSE than PypKa on these sites, but PypKa has lower RMSE in the
medium and large bins. The two PypKa columns share one row here.

Do not substitute this comparison for full PypKa validation. pKAI, pKAI+
and DelPhiPKa do not predict termini. MCCE reports limits on 21 of the
547 unflagged side chains. Those 21 alone account for 25.6% of PypKa's
squared error on those side chains. ``common_termini`` compares the methods
that support termini on 28 shared sites. ``side_chains`` and ``termini``
instead use each method's available unflagged predictions.

A blank prediction is not a zero error. ``missing.csv`` explains every
blank in the frozen table, including censored limits such as ``>14.0``.
No value is clipped or imputed. The frozen ``timings.csv`` records stage
times and selected structure-level warnings, not site flags. Jobs overlapped
on a shared machine; peak memory is per process and timings are not a
controlled speed comparison. Neither file describes subsequent reruns.

Measurements and structural checks
----------------------------------

Please cite `Chen, Panday, Ri, Alexov, Brooks and Damjanovic (2025)
<https://doi.org/10.1142/S2737416525500164>`_ for `PKAD-R
<https://compbio.clemson.edu/pkad-r/>`_. The measurements come from
`PKAD-R-250211.json <https://compbio.clemson.edu/pkad-r/file?kind=dt&name=PKAD-R-250211.json>`_
(SHA-256 ``9ee3cfb885306ca944e177c9b21fa700dd19b8cc985e4bdb08f42513ae269937``).

Select the representative entry (``pKa_Classification=Main``), no mutation
(``Mut_Pos`` empty), a single numeric ``Expt_pKa`` and no ``Warning``
except ``C/N-term`` for a terminal group. Uncertainty, temperature and
salt are retained as reported, not required for inclusion. ``NTR`` and
``CTR`` denote the free N- and C-termini. ``pkadr_id`` is the source Index.

``structures.csv`` lists chains, sizes and SHA-256 hashes for the original
uncompressed PDB files and the normalized files in ``inputs/``. Coordinates
are derived from the `RCSB Protein Data Bank <https://www.rcsb.org/>`_
(`PDB archive data are CC0 <https://www.rcsb.org/pages/policies>`_).
Use the first model, measured chains, ATOM records and blank or A alternate
locations. Exclude deposited H/D, heterogens, ligands, metals and waters.
For 2L90, omit the lone backbone nitrogen of Lys233 that PDB2PQR could not
repair. All methods used the same protein ending at Lys232.

``pkadr_number`` gives the original identifier, ``pdb_number`` the resolved
PDB position and ``input_number`` the solver position. Chains with insertion
codes or nonpositive numbers are renumbered consecutively from 1. The 4LZT
N-terminus maps from position 0 to Lys1. Match by PDB, chain, input number
**and group** to distinguish this terminus from the Lys1 side chain.

The ``candidates`` subset retains all measurements for audit. The following
mutually exclusive flags exclude sites from primary scores:

* ``linked_target`` (19): a LINK record involves a target atom.
* ``disulfide`` (10): a measured cysteine is in an SSBOND record.
* ``missing_target_atom`` (6): a required group atom, including OXT, is absent.
* ``terminal_mismatch`` (3): the reported terminus is not at the resolved end.
* ``modified_or_missing_residue`` (2): the expected residue is absent or differs.

This is a standardized protein-only comparison. An unflagged site does not
guarantee that the biological assembly (notably 1ERT), redox state, ligands
or experimental conditions are reproduced. To audit the selection, run
``protocol/prepare.py`` from a scratch directory containing the pinned JSON
and ``pdb/{PDB}.pdb`` files from ``https://files.rcsb.org/download/{PDB}.pdb.gz``.
It writes ``cases.json`` and ``inputs/`` there. Preserve fixed-width PDB
columns, including trailing spaces, when checking input hashes.

Frozen calculation protocol
---------------------------

Each predictor considered its full supported set of titratable groups,
not just the measured sites. ``protocol/calculate.py`` records the individual
jobs; the external software and parameter files are not distributed here.

**Null** (``null``). `Thurlkill et al. (2006)
<https://doi.org/10.1110/ps.051840806>`_ model-compound pKas: ASP 3.67,
GLU 4.25, HIS 6.54, LYS 10.40, CYS 8.55, TYR 9.84, NTR 8.00, CTR 3.67.

**PypKa**. ``pypka_ref`` is PyPI 2.10.0. ``pypka_dev`` is checkout
``d99a569e1e2c10b35fd4245f66d2bf0385548fbb``, also reporting 2.10.0.
They ran independently with CPython 3.9.25, NumPy 1.26.4, pdbmender 0.6.1,
delphi4py 1.3.0, psutil 7.2.2 and Python 2.7.15 for PDB2PQR. Settings:
G54A7, 298 K, dielectric 20/80, salt 0.1 M, no PBC, Ser/Thr included,
pH 0-14 by 0.25, seed 1234567, 1000 equilibration and 200000 production
steps. ``getResNumber()`` removes terminal offsets. ``pK=None`` is missing.

**PROPKA** (``propka``). Version 3.5.1, default single-structure calculation
and AVR titratable groups. Map N+ and C- to NTR and CTR. Keep numerical
predictions with warnings, including histidines in 4HHB.

**pKAI and pKAI+** (``pkai``, ``pkai_plus``). Version 1.2.0, PyTorch
1.13.1+cpu, one inference thread. These models are related to PypKa, not
independent experimental controls. SHA-256 of the respective model weights::

   pKAI   0f808c2485181620450d59f38f056ef33b6d9e4464344aaa1eadb515d201dabd
   pKAI+  f65ddb1fcb3648d85654edb77bbe11db5719bb10535f524ae93da66ec5c71b34

**DelPhiPKa** (``delphipka``). delphi001/DelphiPka v2.3, commit
``bfd0339416544c5b61d45df3fab5ee41ef0a3a2a``. AMBER param2, extended
groups, Gaussian sigma 0.70, surface cutoff 20, dielectric 8/80, 0.10 M
salt and pH 0-14 by 0.5. All fits used a 10.1 angstrom network threshold
instead of 12 to limit microstate enumeration. Retain the two-decimal
output; ``undetermined`` is missing. Check CYS HG charge warnings.

Missing side-chain atoms prevented grid focusing in 1BED or left incomplete
networks in other structures. Both stages used the same 159 modeled heavy
atoms for 42 side chains in 1BED, 1FNA, 1I0E, 1JBB, 1ST9, 1THE, 1XSN,
3FT7 and 3WU2. ``protocol/delphi_atoms.json`` contains the exact additions
from PDB2PQR (GROMOS, ``--chain --drop-water``, also ``--nodebump --noopt``
for 1FNA Asp7). No observed atoms were moved, no charges or hydrogens were
imported and the original structural flags were retained.

Serial or MPI builds (MPICH 3.3.2, GSL 2.7.1) produced ``energies.txt`` and
``pairwise.txt``. All fits used the non-MPI algorithm. For 1FEZ and 1GYM,
four threads evaluated independent state energies with serial reduction.
To reproduce that optimization, compile and link with ``-fopenmp`` and add
this directive after ``vecExpN.resize(vecState.size())`` before the ``j``
loop in ``src/delphiPKa/titration2.cpp``::

   #pragma omp parallel for schedule(static) if(vecState.size() >= 256) \
       private(k,m1,m2,pos,bAcid,erg0,ergpolar,ergrxn,ergpair,ergtotal,expn)

The stock serial executable can also be used as ``bin/delphiPKa_omp``.
Both builds gave identical curves and pKas on 1ANS, 4PTI, 1ERT, 2RVQ and 4LZT.

**MCCE** (``mcce``). GunnerLab/MCCE4-Alpha commit
``dfb53c475d3100f7bc8c0ff024c964b0ef502228`` with bundled DelPhi.
Dry input, quick conformer level 1, dielectric 4/80, 0.1 M salt, 298.15 K,
pH 0-14 by 1, six MC runs and seed 1234567. For 7M2Z only, subtract
(173, 196, 228) angstroms from every coordinate to avoid a legacy grid
failure without changing relative positions. Level 1 is not exhaustive
rotamer sampling. Charge parameter warnings are recorded in ``timings.csv``.

To inspect an individual job, run ``python3 /path/to/protocol/calculate.py
METHOD WORKERS`` in a separate directory named by PDB ID containing the
normalized ``protein.pdb``. The driver expects the indicated software trees
under ``protocol/``, MCCE's ``bin`` on ``PATH`` and the corresponding
libraries on the loader search path. Use ``protocol/jobs/delphi_pb/{PDB}``
for ``delphi_pb``, then ``protocol/jobs/delphi_fit/{PDB}`` for
``delphi_fit`` with one worker. These steps are not needed to benchmark a
new PypKa checkout.
