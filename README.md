# Clade

**Clade** (Python package `pyclade`) analyses the topology of framework (reticular)
crystals — MOFs, COFs, zeolites and other covalent networks — directly from a CIF,
following the deconstruction scheme of *Crystal Topology* (F. J. Uribe-Romo).
A clade is a family of related forms: here, the isoreticular family a crystal belongs to.
Intended for research and education.

```
van der Waals volume = crystal space S ──► vdWSur = ∂S
   └─ deconstruction D(S) = N  (deformation retract: periodic homotopic thinning)
        └─ quotient graph Q_N = N/Z³ ──► V_N (p q u v w)
             └─ Systre canonical key ──► RCSR name  (N = pcu, dia, …)      global topology
             └─ coordination sequences + point symbols ──► RCSR name     local topology (TOPOS approach)
             └─ maximum symmetry embedding (MSE, G_max) ──► natural tiling ──► transitivity [v e f t]
```

## Install

```bash
python3 -m venv .venv && source .venv/bin/activate
python3 -m pip install -r requirements.txt   # numpy scipy scikit-image numba gemmi spglib networkx matplotlib flask
```

Python ≥ 3.9. Nothing needs internet at run time (three.js and the RCSR archive are bundled).

## Run

**GUI** (opens http://127.0.0.1:8050 in your browser):

```bash
python3 -m pyclade
```

Drop a `.cif`, adjust parameters if needed, press **Analyze**. Tabs: Summary, 3D viewer
(repeat cells, show/hide *S*, vdWSur, vertices and edges of *N*, sizes, export PNG with *G*),
Quotient graph *Q_N*, **Identification** (every step from *Q_N*(crystal) to *Q_N*(RCSR)),
**MSE** (*N* = name, *G*_max, Wyckoff positions, natural tiling, transitivity [*v e f t*]),
Images and Files.

**Command line**:

```bash
python3 -m pyclade my_mof.cif -o results/
python3 -m pyclade *.cif -o batch/ --spacing 0.4 --collapse-sbu false
python3 -m pyclade positions_only.cif --symmetry detect --bonding autocn
python3 -m pyclade my_mof.cif --primitive-cell random            # any primitive cell for Q_N
python3 -m pyclade my_zeolite.cif --archives /path/to/zeolites.arc --max-ring 12
python3 -m pyclade --help                                        # all parameters
```

**Python**:

```python
from pyclade import pipeline
s = pipeline.run("my_mof.cif", "out", pipeline.Params(spacing=0.3))
print(s["net_name"], s["gmax"]["transitivity4"], s["identification"][0]["key"])
```

## Net identification (Systre method)

Clade identifies nets exactly as Systre does (Delgado-Friedrichs & O'Keeffe, *Acta Cryst.*
A59, 351–360, 2003), with a Python port of Systre's canonical-key algorithm that uses exact
rational arithmetic. The key is looked up in the RCSR archive shipped with Systre
(`pyclade/data/rcsr.arc`, 2,930 nets: 2,730 three-periodic, 200 two-periodic). The port was
validated by recomputing the keys of more than 300 randomly chosen archive nets, up to 408 vertices
per cell (all identical to Systre's).

The Identification tab and `*_identification.txt` list each step:

1. *Q_N* of the crystal in the chosen (arbitrary) primitive cell;
2. one copy of the net (for interpenetrated nets), labels rewritten in the basis of its own lattice;
3. barycentric placement (exact), stability check;
4. minimal translation cell (extra translations of the net; e.g. MOF-5's cell is 2× pcu's);
5. canonical traversal over all candidate bases → Systre key;
6. archive lookup → *N* = RCSR name;

plus the change of basis *T* (crystal → canonical), the vertex correspondence and the image
of every edge (p q u v w) of *Q_N*(crystal) in *Q_N*(RCSR), and the same key computed from the
MSE with its own change of basis. More archives (zeolites, EPINET) can be added with
`--archives`.

## Two methods of identification

Clade reports the net by two independent methods and compares them (Identification tab,
`*_identification.txt`, PDF report):

| method | what is compared | complete? |
|---|---|---|
| **SYSTRE** (global topology) | canonical key of the labelled quotient graph *Q_N* | yes, except for nets with vertex collisions |
| **TOPOS approach** (local topology) | coordination sequences to 10 shells (TD10) and point symbols of every vertex | no |

The reference table for the local method (`pyclade/data/rcsr_local.json.gz`) is computed from the
same RCSR archive (`python3 -m pyclade.local --build`, about 2 min); it does not use ToposPro or its
TTD collection. Of the 2,930 archive nets, 68 fall into 33 groups that these local invariants do not
separate (for example fnh / noz / vma), which is why the canonical key decides. If the two methods
disagree, Clade prints a mismatch notice stating that SYSTRE is unambiguous except for collision nets.

## Homotopy certificate

Before any building unit is collapsed, Clade compares the Euler characteristic of the voxel solid on
the 3-torus with *V* − *E* of the strict skeleton graph. They are equal when the deconstruction is a
homotopy equivalence; the van der Waals surface then has χ = 2(*V* − *E*). The numbers are in the log,
the summary (`strict_deconstruction`) and the report (MOF-5: χ = −64 = 88 − 152 per conventional cell,
strict genus 17 per primitive cell; **pcu** after collapsing the Zn₄O(CO₂)₆ clusters).

## Natural tiling and transitivity [*v e f t*]

In the MSE, rings are enumerated, strong rings kept, crossing ring surfaces resolved by
removing the orbit with the larger rings, and space is divided into tiles on a voxel grid; faces
and tiles are classified into *G*_max orbits. Checked against the RCSR transitivities of
23 nets (pcu, dia, srs, nbo, bcu, fcu, flu, sod, qtz, lvt, acs, reo, ana, tbo, rht, pts, scu, ths,
cds, gis, pto, soc, ftw — all correct). For stp the ring search exceeds the default limits
(933 strong 12-rings) and the tiling is reported as not determined; ring search is bounded by
`max_ring`, a path budget, 400 strong rings and 180 s. This is an independent implementation of the definition
of Blatov, Delgado-Friedrichs, O'Keeffe & Proserpio (2007); treat results for unusual nets as
provisional and compare with ToposPro or 3dt.

## Outputs (filenames carry *G*, e.g. `MOF-5_Fm-3m_225_…`)

| file | content |
|---|---|
| `*_S_vdW_volume.stl` / `.png` | closed solid *S* inside the unit cell (Å); *G* in header and title |
| `*_vdWSur_surface.stl` / `.png` | periodic van der Waals surface (Å) |
| `*_N_net.stl` / `.png` / `.json` | the underlying net *N* (the JSON feeds the viewer) |
| `*_N.cif`, `*_N_P1.cif` | *N* in *G* (vertices V#, edge centres E#) and in P1 |
| `*_Q_N_quotient_graph.png/.svg`, `*_Q_N_minimal_cell.png` | *Q_N* with vertex numbers and edge labels |
| `*_V_N.txt/.json`, `*_Q_N.cgd` | vector representation, Systre input |
| `*_identification.txt` | Systre key, RCSR name, all steps and the crystal → canonical correspondence |
| `*_MSE_<G_max>_N_MSE.cif/.stl/.png` | *N* in its maximum symmetry embedding |
| `*_MSE_<G_max>_Q_N.png`, `*_MSE_<G_max>_topology.txt/.json` | *Q_N* in *G*_max; *N* = name, transitivity [*v e f t*], tiles, faces, Wyckoff positions, CS, TD10 |
| `*_adjacency.txt` | AutoCN connectivity with distances and VDP solid angles |
| `*_report.pdf` | PDF report of the whole analysis: result, both identifications, *S*, *N*, *Q_N*, MSE, transitivity, parameters, log |
| `*_summary.json`, `*_log.txt` | every reported number, including surface area in Å² and m² g⁻¹ |

## Main parameters

| parameter | default | meaning |
|---|---|---|
| `spacing` | 0.35 Å | voxel size for *S* |
| `radius_scale` | 1.0 | scales all van der Waals radii |
| `collapse_sbu` | on | barycentric deconstruction of finite metal clusters (off = strict retract) |
| `cut_contacts` | on | separate atoms that touch without being bonded |
| `bonding` | autocn | AutoCN-style Voronoi–Dirichlet connectivity, or `distance` |
| `symmetry`, `symprec` | auto, 0.1 Å | detect the space group of P1 / positions-only CIFs |
| `primitive_cell` | reduced | `reduced`, `standard`, `random`, `custom` (+ `primitive_origin`) |
| `archives` | — | extra Systre `.arc` files |
| `compute_gmax`, `compute_tiling`, `max_ring` | on, on, 12 | MSE, natural tiling, largest ring searched |
| `report` | on | write the PDF report |

## Tests

```bash
python3 examples/make_examples.py   # synthetic example CIFs
python3 tests/test_examples.py      # Systre keys, local invariants, natural tilings, examples, homotopy certificate
```

## Credits and licences

* Systre canonical-key algorithm and `rcsr.arc`: Gavrog project by Olaf Delgado-Friedrichs,
  Apache License 2.0 (`pyclade/data/GAVROG_LICENSE_Apache-2.0.txt`); the archive data come from
  the RCSR (O'Keeffe, Peskov, Ramsden, Yaghi, *Acc. Chem. Res.* 41, 1782, 2008), free for research
  and education.
* three.js (MIT licence), bundled in `pyclade/static/vendor`.
* Clade itself: Apache License 2.0 (`LICENSE`).
* Clade was written in Python with the assistance of Claude (Anthropic).

## How to cite

Uribe-Romo, F. J., Furst, J.I. (2025). Crystal Topology for the Study and Design of Metal-Organic and Covalent-Organic 
Frameworks. In: Bu, XH., Ma, S. (eds) Handbook of Metal-Organic Frameworks. Springer, Singapore. 
doi: 10.1007/978-981-99-8242-4_41-1, and
the Clade repository. See `CITATION.cff`.
