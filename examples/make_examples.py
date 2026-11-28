"""Generate small synthetic test crystals with known underlying nets."""
import os
import gemmi

HERE = os.path.dirname(os.path.abspath(__file__))


def make_cif(name, hm, cell, sites):
    sg = gemmi.find_spacegroup_by_name(hm)
    a, b, c, al, be, ga = cell
    out = [f"data_{name}", f"_cell_length_a {a}", f"_cell_length_b {b}", f"_cell_length_c {c}",
           f"_cell_angle_alpha {al}", f"_cell_angle_beta {be}", f"_cell_angle_gamma {ga}",
           f"_symmetry_space_group_name_H-M '{sg.xhm()}'", f"_symmetry_Int_Tables_number {sg.number}",
           "loop_", "_symmetry_equiv_pos_as_xyz"]
    out += [f"'{op.triplet()}'" for op in sg.operations()]
    out += ["loop_", "_atom_site_label", "_atom_site_type_symbol", "_atom_site_fract_x",
            "_atom_site_fract_y", "_atom_site_fract_z", "_atom_site_occupancy"]
    for i, (el, x, y, z) in enumerate(sites):
        out.append(f"{el}{i + 1} {el} {x:.6f} {y:.6f} {z:.6f} 1.0")
    with open(os.path.join(HERE, name + ".cif"), "w") as fh:
        fh.write("\n".join(out) + "\n")


chain = [("Zn", 0, 0, 0), ("C", 0.17, 0, 0), ("C", 0.33, 0, 0), ("C", 0.5, 0, 0)]
make_cif("toy_pcu", "P m -3 m", (9, 9, 9, 90, 90, 90), chain)
make_cif("toy_pcu_2fold_interpenetrated", "I m -3 m", (9, 9, 9, 90, 90, 90), chain)
make_cif("cristobalite_dia", "F d -3 m:1", (7.16, 7.16, 7.16, 90, 90, 90),
         [("Si", 0, 0, 0), ("O", 0.125, 0.125, 0.125)])
make_cif("silica_sodalite_sod", "I m -3 m", (8.9, 8.9, 8.9, 90, 90, 90),
         [("Si", 0.25, 0, 0.5), ("O", 0.125, 0.125, 0.5)])
make_cif("toy_sql_layers", "P 4/m m m", (9, 9, 6.5, 90, 90, 90), chain)
make_cif("toy_hcb_layers", "P 6/m m m", (7.0, 7.0, 6.5, 90, 90, 120),
         [("C", 1 / 3, 2 / 3, 0), ("C", 0.5, 0.5, 0), ("C", 0.4167, 0.5833, 0)])
# pcu described in the rhombohedral (hexagonal-axes) setting of R-3m
ah, ch = 9 * 2 ** 0.5, 9 * 3 ** 0.5
make_cif("toy_pcu_rhombohedral", "R -3 m:H", (ah, ah, ch, 90, 90, 120),
         [("Zn", 0, 0, 0)] + [("C", 2 * x / 3, x / 3, x / 3) for x in (0.17, 0.33, 0.5)])
# molecular crystal: isolated CO2 molecules
make_cif("molecular_co2", "P 1", (6, 6, 6, 90, 90, 90),
         [("C", 0.5, 0.5, 0.5), ("O", 0.5 + 1.16 / 6, 0.5, 0.5), ("O", 0.5 - 1.16 / 6, 0.5, 0.5)])
# pcu framework with guest CO2 in the pore + hydrogens on the chain
make_cif("toy_pcu_with_guest", "P 1", (9, 9, 9, 90, 90, 90),
         [("Zn", 0, 0, 0)] + [("C", x, 0, 0) for x in (0.17, 0.33, 0.5, 0.67, 0.83)]
         + [("C", 0, x, 0) for x in (0.17, 0.33, 0.5, 0.67, 0.83)]
         + [("C", 0, 0, x) for x in (0.17, 0.33, 0.5, 0.67, 0.83)]
         + [("C", 0.5, 0.5, 0.5), ("O", 0.5 + 1.16 / 9, 0.5, 0.5), ("O", 0.5 - 1.16 / 9, 0.5, 0.5)])
print("examples written to", HERE)

# MOF-5 (IRMOF-1), Zn4O(BDC)3, idealised coordinates (Fm-3m, a = 25.832 A)
import numpy as np
a5 = 25.832
c3 = np.array([0.0268, 0.2830, 0.2830])
c2 = np.array([0.0540, 0.25, 0.25])
d = (c3 - c2) * a5; d[0] = 0.0
h = c3 + d / np.linalg.norm(d) * 1.08 / a5
make_cif("MOF-5_IRMOF-1", "F m -3 m", (a5, a5, a5, 90, 90, 90),
         [("Zn", 0.2066, 0.2066, 0.2066), ("O", 0.25, 0.25, 0.25), ("O", 0.1343, 0.2194, 0.2194),
          ("C", 0.1117, 0.25, 0.25), ("C", 0.0540, 0.25, 0.25), ("C", *c3), ("H", *h)])

# triclinic pcu (P-1, oblique cell): tests non-orthogonal grids
make_cif("toy_pcu_triclinic", "P -1", (9.2, 9.6, 10.0, 80, 95, 105),
         [("Zn", 0, 0, 0), ("C", 0.17, 0, 0), ("C", 0.33, 0, 0), ("C", 0.5, 0, 0),
          ("C", 0, 0.16, 0), ("C", 0, 0.33, 0), ("C", 0, 0.5, 0),
          ("C", 0, 0, 0.16), ("C", 0, 0, 0.33), ("C", 0, 0, 0.5)])

# 2-fold interpenetrated pcu whose nets touch (3.2 A between nets < 2 x 1.70 A):
# needs the non-bonded contact separation to be resolved correctly
make_cif("toy_pcu_2fold_touching", "I m -3 m", (6.4, 6.4, 6.4, 90, 90, 90),
         [("Zn", 0, 0, 0), ("C", 0.24, 0, 0), ("C", 0.5, 0, 0)])

# "positions only" CIF: the full MOF-5 cell in P1, no symmetry operators, no type
# symbols, coordinates slightly perturbed (tests space-group detection + AutoCN bonding)
st = gemmi.read_small_structure(os.path.join(HERE, "MOF-5_IRMOF-1.cif"))
st.setup_cell_images()
rng = np.random.default_rng(1)
lines = ["data_MOF5_positions_only"] + [f"_cell_length_{x} 25.832" for x in "abc"] + \
        [f"_cell_angle_{x} 90" for x in ("alpha", "beta", "gamma")] + \
        ["loop_", "_atom_site_label", "_atom_site_fract_x", "_atom_site_fract_y", "_atom_site_fract_z"]
for i, s in enumerate(st.get_all_unit_cell_sites()):
    f = np.array([s.fract.x, s.fract.y, s.fract.z]) % 1.0 + rng.normal(0, 0.0008, 3)
    lines.append(f"{s.element.name}{i + 1} {f[0]:.5f} {f[1]:.5f} {f[2]:.5f}")
with open(os.path.join(HERE, "MOF-5_positions_only_P1.cif"), "w") as fh:
    fh.write("\n".join(lines) + "\n")
