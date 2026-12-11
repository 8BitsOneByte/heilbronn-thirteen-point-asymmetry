# Every maximizing thirteen-point Heilbronn configuration in an equilateral triangle is asymmetric

Theorem 1.1 proves a strict area gap between all Euclidean-symmetric thirteen-point sets and an explicit asymmetric competitor. Section 2 treats rotations about any center, Section 3 proves the sharp median bound, and Section 4 covers all mirror offsets and angles. Appendix A proves the threefold optimum used in Section 2. [Manuscript](thirteen-point-asymmetry.pdf) · [LaTeX](thirteen-point-asymmetry.tex) · [Prior work](prior-work.md)

## Compile

Run `pdflatex -halt-on-error thirteen-point-asymmetry.tex` twice from this directory. Both typeset figures are included.

## Verify the comparison and arbitrary mirrors

Run the following in `support/oblique`. The first command evaluates all 286 determinants of the rational comparison. The second aggregates the 98 supplied run reports, checks coverage over the full parameter interval and prints the source and report hashes. Compare its output with the saved JSON. To regenerate the reports and test the C++ routines on known feasible boxes, follow the [full build and replay commands](support/oblique/README.md). A historical section number in a preserved source comment refers to Section 4 in this edition.

```sh
python audit_geometry.py
python check_receipts.py --with-direct-projection
```

## Reproduce the global thirteen-point mirror certificate

Run this section in the `support` directory. Both programs process a specified axial rank from 0 to 6. The loop below covers all 147 normalized charts on a POSIX shell.

```sh
c++ -O2 -std=c++17 -DSHARP_MIRROR mirror_ordered.cpp -o mirror-sharp
c++ -O2 -std=c++17 mirror_replay.cpp -o mirror-replay
for i in 0 1 2 3 4 5 6; do
  ./mirror-sharp "$i" "new-sharp-$i.json"
  ./mirror-replay "$i" "new-replay-$i.json"
done
```

From a Windows x64 Developer PowerShell use

```powershell
cl /nologo /O2 /EHsc /std:c++17 /DSHARP_MIRROR mirror_ordered.cpp /Fe:mirror-sharp.exe
cl /nologo /O2 /EHsc /std:c++17 mirror_replay.cpp /Fe:mirror-replay.exe
foreach ($i in 0..6) {
    .\mirror-sharp.exe $i "new-sharp-$i.json"
    .\mirror-replay.exe $i "new-replay-$i.json"
}
```

The binary cover visits 24,051,943 nodes and transfers 1,142 boxes to the certified local region. The ternary cover visits 16,252,989 regions and transfers 992. All fourteen output records have `complete=true` and `unresolved=0`. Counts are deterministic. The local certificate uses eleven contact equations in ten geometric variables and the area. Its standard-library verifier recomputes all 286 determinants and obtains the same strictly negative inverse-row bounds. The area has algebraic degree 32. The full minimal polynomial and the field witnesses are in [the elimination certificate](support/mirror-polynomial-exact.json). To regenerate the eliminant from the two-variable contact equations, run `python mirror_polynomial.py --interpolate`. The separate value checker reads the field witnesses directly.



Run the local median checks and the algebraic value check in `support`. The polynomial programs use SymPy.

```sh
python mirror_local.py
python audit_mirror.py
python check_mirror_value.py
```

## Verify the rotational optimum

Run these commands in `support/rotation`. They reproduce the global enclosures and the local and algebraic checks in Appendix A. The verifiers use C++17 and Python 3. SymPy supplies the polynomial operations.

```sh
c++ -O2 -std=c++17 symmetry_bound.cpp -o cover
c++ -O2 -std=c++17 replay_rotation.cpp -o replay
./cover 3 18 98257 4000000 new-cover.json rotation-box.txt
./replay 98257 4000000 39 new-replay.json rotation-box.txt
python rotation_local.py
python audit_local.py
python rotation_polynomial.py
python verify.py rotation-witness.json seeds/triangle-13.json
```

The threefold proof and its original integer certificates have been incorporated from an earlier project note. The asymmetric construction is credited to Stead and the historical median construction to Cantrell.
