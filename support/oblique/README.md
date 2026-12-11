# The movable-mirror certificate

The threshold is the rational number 53113/2000000. The equilateral container has area one. The principal test includes every axis offset and every tilt \(3/40\le\tan(\delta)/\sqrt3\le1/3\). The median bound proves the remaining small-angle interval by a rational comparison.

## Reproduce

Use a C++17 compiler and Python 3. From this directory run the following on a POSIX system. The arithmetic checks have no third-party dependencies.

```sh
c++ -O2 -std=c++17 oblique_cover.cpp -o oblique_cover
c++ -O2 -std=c++17 -DTHREE_CONTACTS oblique_cover.cpp -o direct_cover
c++ -O2 -std=c++17 -DTILE_PARAM=18 projection_replay.cpp -o projection_tiled
c++ -O2 -std=c++17 positive_controls.cpp -o positive_controls
python run_cover.py
python run_cover.py --three
python run_projection.py 6 --tiled
python run_projection.py 3 --tiled
python audit_geometry.py --program ./positive_controls
python check_receipts.py --with-direct-projection
```

In a Visual Studio x64 Developer Command Prompt the corresponding build commands are

```bat
cl /nologo /O2 /EHsc /std:c++17 oblique_cover.cpp /Fe:oblique_cover.exe
cl /nologo /O2 /EHsc /std:c++17 /DTHREE_CONTACTS oblique_cover.cpp /Fe:direct_cover.exe
cl /nologo /O2 /EHsc /std:c++17 /DTILE_PARAM=18 projection_replay.cpp /Fe:projection_tiled.exe
cl /nologo /O2 /EHsc /std:c++17 positive_controls.cpp /Fe:positive_controls.exe
```

The Python commands are the same on Windows, using `python audit_geometry.py --program positive_controls.exe`. The drivers accept `--workers N`; changing concurrency leaves the counts unchanged. Save a copy of the supplied receipts before regenerating them for a byte-level comparison. A single run takes three integers (tilt endpoints followed by the singleton rank) for a height-based program, and a fourth integer (contact count 3 or 6) for the projection program.

For finer-grained parallel scheduling of the three-contact projection run, `python project_by_strip.py 5 6 --workers 6` runs the individual closed strips for singleton ranks 5 and 6. Its per-rank sums in `by-strip/` agree with the corresponding entries of `run_projection.py 3 --tiled`. The latter driver is sufficient to reproduce the complete table.

The three-contact normalization is a translation and a uniform dilation. It preserves a reflected configuration and reaches each side of the outer triangle. Empty three-contact charts give the bound on *every* reflected layout. The six-contact test adds the classical midpoint condition, valid for global maximizers. Tied indices are included within and across sides. Both coordinate systems complete both covers. The small-angle proof and the rotation certificate complete the proof of trivial Euclidean symmetry.

## Arithmetic

The first implementation represents heights by integer endpoints with denominator 600000, and the tilt by endpoints with denominator 6000. The second represents the physical projections `x=s+pu` and `v=|u-3ps+b|` with denominator 360000, and the tilt with denominator 3600. Endpoint integers specify closed intervals of **real** numbers. Every cut is a necessary inequality for the unrounded problem. Both children of a binary split, and all three children of a ternary split, include their common endpoints.

For the first implementation the area threshold in grid units is rounded down from `U G^2/(1+3 p_max^2)`. For the second it is rounded down from `U G^2(1+3 p_min^2)`. Pair gaps are rounded down as necessary lower bounds. Affine cuts round permitted displacement upwards. The integer products forming the thresholds are below 400,000,000,000,000,000. The linear bounds and signed determinants are smaller. The programs use signed 64-bit arithmetic for these products. A depth or precision stop produces an unresolved box and a nonzero return code.

The positive controls generate 96 rational 13-point sets at eight tilts (including both ends). The three contact patterns use midpoints as single sites, two distinct sites on each side, or shared orbit ranks between consecutive boundary pieces. For each set, the independent checker first evaluates all 286 determinants in the physical coordinates. The C++ harness then tests containment of the true parameters after repeated contractions with four enclosing widths in both coordinate systems. It verifies 768 enclosures.

## Comparison and attribution

The thirteen integer pairs in `audit_geometry.py` are the published layout truncated to a common denominator of one billion. Its exact minimum is 26556528466255127/10^18. Its discovery is credited to Tej Stead. [Record and provenance](https://math.tejstead.com/heilbronn/triangle/13/) · [Refined reference coordinates](https://github.com/sunil123456897/lean-dag-rsi/blob/main/heilbronn_pr_package/n13_exact_500dps.json)

Cantrell's historical comparison is separate from the proof. The dated HTML entry credits the layout to him in June 2007. Its linked third drawing survives in a June 2010 capture. To reproduce the pixel comparison, obtain that 235 by 204 GIF, then run `python compare_historical.py ht13c.gif ../mirror-local-exact.json` with Pillow, NumPy and SciPy. The receipt specifies the hash of the graphic and the detected marker centers. The graphic itself remains at the original archive. [Historical table](https://web.archive.org/web/20071021091728/http://stetson.edu:80/~efriedma/heiltri/) · [Archived diagram](https://web.archive.org/web/20100613010619id_/http://www2.stetson.edu/~efriedma/heiltri/ht13c.gif)

