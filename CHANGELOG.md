# Changelog

## 2.1.0
- Second, independent identification of the net from local topology (coordination sequences to
  10 shells and point symbols, the ToposPro approach), shown next to the Systre canonical key in
  the GUI, the identification file and the report, with an explicit agreement / mismatch notice.
- Reference table of local invariants for the 2,930 RCSR archive nets (`pyclade.local --build`).
- PDF report of the complete analysis (`*_report.pdf`, parameter `report`).
- Homotopy certificate: Euler characteristic of the voxel solid versus V - E of the strict graph.
- CIF reader tolerates typographic quotes and a comma after a quoted value.
- Packaging for GitHub / pip (`pyproject.toml`, LICENSE, NOTICE, CITATION.cff, CI workflow).

## 2.0.0
- Renamed to Clade (pyclade). Systre canonical key with the RCSR archive; maximum symmetry
  embedding; natural tiling and transitivity [v e f t]; 3D viewer; surface area in m2/g.
