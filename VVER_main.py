
import openmc

FUEL_TYPE = "UO2"          # one of "UO2", "UC", "UN"  (paper Table 4)
BORON_PPM = 600.0          # A7 -- paper sweeps this, no stated base case
FUEL_TEMP_K = 900.0        # A11
CLAD_TEMP_K = 600.0
MOD_TEMP_K = 580.0
FUEL_ATOM_DENSITIES = {
    "UN": {
        1.3: {"U235": 4.50e20, "U238": 3.37e22, "N14": 3.40e22, "N15": 1.24e20},
        2.4: {"U235": 8.30e20, "U238": 3.33e22, "N14": 3.41e22, "N15": 1.24e20},
        3.3: {"U235": 1.13e21, "U238": 3.30e22, "N14": 3.41e22, "N15": 1.24e20},
        3.6: {"U235": 1.23e21, "U238": 3.29e22, "N14": 3.41e22, "N15": 1.24e20},
        4.0: {"U235": 1.38e21, "U238": 3.28e22, "N14": 3.41e22, "N15": 1.24e20},
        4.4: {"U235": 1.52e21, "U238": 3.27e22, "N14": 3.41e22, "N15": 1.24e20},
    },
    "UC": {
        1.3: {"U235": 4.31e20, "U238": 3.23e22, "C12": 3.24e22, "C13": 3.51e20},
        2.4: {"U235": 7.96e20, "U238": 3.20e22, "C12": 3.24e22, "C13": 3.51e20},
        3.3: {"U235": 1.09e21, "U238": 3.17e22, "C12": 3.24e22, "C13": 3.51e20},
        3.6: {"U235": 1.19e21, "U238": 3.16e22, "C12": 3.24e22, "C13": 3.51e20},
        4.0: {"U235": 1.33e21, "U238": 3.14e22, "C12": 3.24e22, "C13": 3.51e20},
        4.4: {"U235": 1.46e21, "U238": 3.13e22, "C12": 3.24e22, "C13": 3.51e20},
    },
    "UO2": {
        1.3: {"U235": 3.05e20, "U238": 2.29e22, "O16": 4.63e22, "O17": 1.76e19, "O18": 9.51e19},
        2.4: {"U235": 5.64e20, "U238": 2.26e22, "O16": 4.63e22, "O17": 1.76e19, "O18": 9.51e19},
        3.3: {"U235": 8.05e20, "U238": 2.24e22, "O16": 4.63e22, "O17": 1.76e19, "O18": 9.51e19},
        3.6: {"U235": 9.04e20, "U238": 2.23e22, "O16": 4.63e22, "O17": 1.76e19, "O18": 9.51e19},
        4.0: {"U235": 1.01e21, "U238": 2.22e22, "O16": 4.63e22, "O17": 1.76e19, "O18": 9.51e19},
        4.4: {"U235": 1.03e21, "U238": 2.22e22, "O16": 4.63e22, "O17": 1.76e19, "O18": 9.51e19},
    },
}



def make_fuel_material(name, fuel_type, enrichment_pct, gd2o3_wt_pct=0.0):

    dens = FUEL_ATOM_DENSITIES[fuel_type][enrichment_pct]
    mat = openmc.Material(name=name)
    mat.temperature = FUEL_TEMP_K

    if gd2o3_wt_pct <= 0.0:
        total = sum(dens.values())
        for nuc, adens in dens.items():
            mat.add_nuclide(nuc, adens / total, "ao")

        mat.set_density("atom/cm3", total)
    else:

        gd_frac = gd2o3_wt_pct / 100.0
        fuel_frac = 1.0 - gd_frac
        total_fuel = sum(dens.values())
        for nuc, adens in dens.items():
            mat.add_nuclide(nuc, fuel_frac * adens / total_fuel, "ao")

        gd_isotopes = {
            "Gd152": 0.002, "Gd154": 0.0218, "Gd155": 0.148,
            "Gd156": 0.2047, "Gd157": 0.1565, "Gd158": 0.2484, "Gd160": 0.2186,
        }
        gd_atoms_per_unit = 2.0
        o_atoms_per_unit = 3.0
        norm = gd_atoms_per_unit + o_atoms_per_unit
        for iso, frac in gd_isotopes.items():
            mat.add_nuclide(iso, gd_frac * (gd_atoms_per_unit / norm) * frac, "ao")
        mat.add_nuclide("O16", gd_frac * (o_atoms_per_unit / norm), "ao")
        mat.set_density("atom/cm3", total_fuel)  # approximation, see A5

    return mat


helium = openmc.Material(name="He gas gap")
helium.add_element("He", 1.0)
helium.set_density("g/cm3", 0.0001786)
helium.temperature = CLAD_TEMP_K

zr_nb = openmc.Material(name="Zr+1%Nb cladding/guide-tube (E110)")
zr_nb.add_element("Zr", 0.99, "wo")
zr_nb.add_element("Nb", 0.01, "wo")
zr_nb.set_density("g/cm3", 6.55)
zr_nb.temperature = CLAD_TEMP_K

water = openmc.Material(name="Borated light water coolant/moderator")
water.add_element("H", 2.0, "ao")
water.add_element("O", 1.0, "ao")
water.add_element("B", BORON_PPM * 1e-6, "ao")
water.set_density("g/cm3", 0.72)
water.temperature = MOD_TEMP_K
water.add_s_alpha_beta("c_H_in_H2O")

steel_304 = openmc.Material(name="08Cr18Ni10Ti core baffle/barrel (A8, sourced)")
steel_304.add_element("Fe", 0.700, "wo")
steel_304.add_element("Cr", 0.180, "wo")
steel_304.add_element("Ni", 0.100, "wo")
steel_304.add_element("Ti", 0.007, "wo")
steel_304.add_element("C", 0.0008, "wo")
steel_304.add_element("Mn", 0.012, "wo")
steel_304.set_density("g/cm3", 7.90)
steel_304.temperature = MOD_TEMP_K

carbon_steel = openmc.Material(name="RPV carbon steel (placeholder)")
carbon_steel.add_element("Fe", 0.98, "wo")
carbon_steel.add_element("C", 0.02, "wo")
carbon_steel.set_density("g/cm3", 7.85)

fuel_13 = make_fuel_material(f"{FUEL_TYPE} 1.3% (Z13 driver)", FUEL_TYPE, 1.3)
fuel_24 = make_fuel_material(f"{FUEL_TYPE} 2.4% (Z24 driver)", FUEL_TYPE, 2.4)
fuel_40 = make_fuel_material(f"{FUEL_TYPE} 4.0% (Z40 driver)", FUEL_TYPE, 4.0)
fuel_33 = make_fuel_material(f"{FUEL_TYPE} 3.3% (Z33 driver)", FUEL_TYPE, 3.3)
fuel_44 = make_fuel_material(f"{FUEL_TYPE} 4.4% (Z44B2 driver)", FUEL_TYPE, 4.4)

gd_z33z9 = make_fuel_material(f"{FUEL_TYPE} IBA 2.4%+8%Gd2O3 (Z33Z9)", FUEL_TYPE, 2.4, gd2o3_wt_pct=8.0)
gd_z44b2 = make_fuel_material(f"{FUEL_TYPE} IBA 3.6%+5%Gd2O3 (Z44B2)", FUEL_TYPE, 3.6, gd2o3_wt_pct=5.0)
gd_z33z2 = make_fuel_material(f"{FUEL_TYPE} IBA 2.4%+8%Gd2O3 (Z33Z2)", FUEL_TYPE, 2.4, gd2o3_wt_pct=8.0)

materials = openmc.Materials([
    fuel_13, fuel_24, fuel_40, fuel_33, fuel_44,
    gd_z33z9, gd_z44b2, gd_z33z2,
    helium, zr_nb, water, steel_304, carbon_steel,
])
materials.export_to_xml()

PELLET_OD = 0.76        # cm, fuel pellet diameter
PELLET_HOLE_OD = 0.12   # cm, central hole diameter
CLAD_IR = 0.773 / 2.0
CLAD_OR = 0.91 / 2.0
GUIDE_IR = 1.09 / 2.0
GUIDE_OR = 1.29 / 2.0
INSTR_OR = 1.12 / 2.0   # A2: sourced (Kolev et al. 2004 OECD/NEA VVER-1000 benchmark, via
                        # "Modeling VVER-1200 RPV using CFD Tools") -- central rod dia 11.2 mm
INSTR_IR = INSTR_OR - 0.09  # A2: wall thickness assumed equal to guide tube's (0.09 cm), ID unsourced
PIN_PITCH = 1.275       # cm, rod-to-rod pitch
ASSEMBLY_PITCH = 23.51  # cm, Table 2
ACTIVE_HEIGHT = 375.0   # cm, "fuel rod height" Table 2 (A11: treated as active fuel length)


def build_fuel_pin_universe(fuel_mat, name):
    """Fuel pin: annular pellet (central hole) / He gap / Zr+1%Nb clad / water."""
    hole = openmc.ZCylinder(r=PELLET_HOLE_OD / 2.0)
    pellet_or = openmc.ZCylinder(r=PELLET_OD / 2.0)
    clad_ir = openmc.ZCylinder(r=CLAD_IR)
    clad_or = openmc.ZCylinder(r=CLAD_OR)

    hole_cell = openmc.Cell(fill=None, region=-hole)  # A1: central hole left void
    pellet_cell = openmc.Cell(fill=fuel_mat, region=+hole & -pellet_or)
    gap_cell = openmc.Cell(fill=helium, region=+pellet_or & -clad_ir)
    clad_cell = openmc.Cell(fill=zr_nb, region=+clad_ir & -clad_or)
    water_cell = openmc.Cell(fill=water, region=+clad_or)

    u = openmc.Universe(name=name)
    u.add_cells([hole_cell, pellet_cell, gap_cell, clad_cell, water_cell])
    return u


def build_tube_universe(name, ir, orr, fill_inner=water):

    tube_ir = openmc.ZCylinder(r=ir)
    tube_or = openmc.ZCylinder(r=orr)
    inner_cell = openmc.Cell(fill=fill_inner, region=-tube_ir)
    tube_cell = openmc.Cell(fill=zr_nb, region=+tube_ir & -tube_or)
    outer_cell = openmc.Cell(fill=water, region=+tube_or)
    u = openmc.Universe(name=name)
    u.add_cells([inner_cell, tube_cell, outer_cell])
    return u


pin_13 = build_fuel_pin_universe(fuel_13, "pin 1.3%")
pin_24 = build_fuel_pin_universe(fuel_24, "pin 2.4%")
pin_40 = build_fuel_pin_universe(fuel_40, "pin 4.0%")
pin_33 = build_fuel_pin_universe(fuel_33, "pin 3.3%")
pin_44 = build_fuel_pin_universe(fuel_44, "pin 4.4%")
pin_gd_z33z9 = build_fuel_pin_universe(gd_z33z9, "IBA pin Z33Z9")
pin_gd_z44b2 = build_fuel_pin_universe(gd_z44b2, "IBA pin Z44B2")
pin_gd_z33z2 = build_fuel_pin_universe(gd_z33z2, "IBA pin Z33Z2")
guide_tube_u = build_tube_universe("guide tube", GUIDE_IR, GUIDE_OR)
instr_tube_u = build_tube_universe("instrument tube", INSTR_IR, INSTR_OR)
water_hole_u = openmc.Universe(name="unfilled water hole")
water_hole_u.add_cell(openmc.Cell(fill=water))

def hex_ring_size(ring_number):
    return 1 if ring_number == 0 else 6 * ring_number


def build_hex_universes(num_rings, ring_universe_fn):
    rows = []
    for ring_number in range(num_rings - 1, -1, -1):
        size = hex_ring_size(ring_number)
        rows.append([ring_universe_fn(ring_number, i) for i in range(size)])
    return rows


def _expand(tokens):

    out = []
    for tok in tokens:
        if tok[0] == "repeat":
            _, n, sub = tok
            for _ in range(n):
                out.extend(_expand(sub))
        else:
            letter, n = tok
            out.extend([letter] * n)
    return out


R10 = [("F", 60)]
R9  = [("F", 54)]
R7  = [("F", 42)]
R6  = [("F", 3), ("G", 1), ("repeat", 5, [("F", 5), ("G", 1)]), ("F", 2)]
R5  = [("G", 1), ("repeat", 5, [("F", 4), ("G", 1)]), ("F", 4)]
R3  = [("F", 1), ("G", 1), ("repeat", 5, [("F", 2), ("G", 1)]), ("F", 1)]
R2  = [("F", 12)]
R1  = [("F", 6)]
R0  = [("G", 1)]   # single central instrument-tube position

# Rings that vary by assembly type:
R4_PLAIN = [("F", 11), ("G", 1), ("F", 12)]                          # Z13 / Z24 / Z40
R8_PLAIN = [("F", 48)]                                               # Z13 / Z24 / Z40

R4_GD12  = [("F", 1), ("B", 1), ("repeat", 2, [("F", 3), ("B", 1)]),
            ("F", 1), ("G", 1),
            ("F", 1), ("B", 1), ("repeat", 2, [("F", 3), ("B", 1)]),
            ("F", 2)]                                                # Z33Z2 / Z44B2
R8_GD    = [("B", 1), ("repeat", 5, [("F", 7), ("B", 1)]), ("F", 7)]  # Z33Z2 / Z44B2 / Z33Z9
R4_GD9   = [("repeat", 3, [("F", 7), ("B", 1)])]                     # Z33Z9 only


def build_assembly_universe(name, driver_pin_u, r4_tokens, r8_tokens, gd_pin_u=None):

    ring_specs = {
        10: R10, 9: R9, 8: r8_tokens, 7: R7, 6: R6,
        5: R5, 4: r4_tokens, 3: R3, 2: R2, 1: R1, 0: R0,
    }
    letter_map = {"F": driver_pin_u, "B": gd_pin_u, "G": guide_tube_u}

    rows = []
    for ring_number in range(10, -1, -1):
        letters = _expand(ring_specs[ring_number])
        expected = hex_ring_size(ring_number)
        assert len(letters) == expected, (
            f"{name} ring {ring_number}: got {len(letters)} positions, "
            f"expected {expected}")
        if ring_number == 0:
            rows.append([instr_tube_u])
        else:
            rows.append([letter_map[l] for l in letters])

    lat = openmc.HexLattice(name=name)
    lat.center = (0.0, 0.0)
    lat.pitch = (PIN_PITCH,)
    lat.orientation = "y"
    lat.universes = rows
    lat.outer = water_hole_u

    hex_bound = openmc.model.HexagonalPrism(edge_length=ASSEMBLY_PITCH / 3**0.5,
                                             orientation="y", boundary_type="transmission")
    asm_cell = openmc.Cell(fill=lat, region=hex_bound)
    u = openmc.Universe(name=name)
    u.add_cell(asm_cell)
    return u


# Six assembly types, Table 3 counts/enrichments/Gd:
assembly_Z13   = build_assembly_universe("Z13",   pin_13, R4_PLAIN, R8_PLAIN)
assembly_Z24   = build_assembly_universe("Z24",   pin_24, R4_PLAIN, R8_PLAIN)
assembly_Z40   = build_assembly_universe("Z40",   pin_40, R4_PLAIN, R8_PLAIN)
assembly_Z33Z2 = build_assembly_universe("Z33Z2", pin_33, R4_GD12,  R8_GD, gd_pin_u=pin_gd_z33z2)
assembly_Z33Z9 = build_assembly_universe("Z33Z9", pin_33, R4_GD9,   R8_GD, gd_pin_u=pin_gd_z33z9)
assembly_Z44B2 = build_assembly_universe("Z44B2", pin_44, R4_GD12,  R8_GD, gd_pin_u=pin_gd_z44b2)

water_assembly_slot = openmc.Universe(name="non-core water slot")
water_assembly_slot.add_cell(openmc.Cell(fill=water))

ASSEMBLY_TYPE_COUNTS = [
    ("Z13", 48, assembly_Z13),
    ("Z24", 42, assembly_Z24),
    ("Z40", 12, assembly_Z40),
    ("Z33Z9", 24, assembly_Z33Z9),
    ("Z44B2", 24, assembly_Z44B2),
    ("Z33Z2", 13, assembly_Z33Z2),
]  # sums to 163, Table 3


water_assembly_slot = openmc.Universe(cells=[openmc.Cell(fill=water)])

CORE_LETTER_MAP = {
    "Y": assembly_Z13, "R": assembly_Z24, "P": assembly_Z40,
    "B": assembly_Z33Z9, "G": assembly_Z33Z2, "C": assembly_Z44B2,
    "U": water_assembly_slot,
}

CORE_R7 = [("repeat", 6, [("U", 1), ("P", 1), ("C", 4), ("P", 1)])]
CORE_R6 = [("repeat", 6, [("B", 1), ("R", 1), ("G", 1), ("R", 1), ("G", 1), ("R", 1)])]
CORE_R5 = [("repeat", 6, [("R", 1), ("Y", 4)])]
CORE_R4 = [("repeat", 6, [("Y", 1), ("B", 1), ("R", 1), ("B", 1)])]
CORE_R3 = [("repeat", 6, [("R", 1), ("Y", 2)])]
CORE_R2 = [("repeat", 6, [("R", 1), ("B", 1)])]
CORE_R1 = [("Y", 6)]
CORE_R0 = [("G", 1)]

CORE_RING_SPECS = {
    7: CORE_R7, 6: CORE_R6, 5: CORE_R5, 4: CORE_R4,
    3: CORE_R3, 2: CORE_R2, 1: CORE_R1, 0: CORE_R0,
}

core_rows = []
for ring_number in range(7, -1, -1):
    letters = _expand(CORE_RING_SPECS[ring_number])
    expected = hex_ring_size(ring_number)
    assert len(letters) == expected, (
        f"core ring {ring_number}: got {len(letters)} positions, "
        f"expected {expected}")
    core_rows.append([CORE_LETTER_MAP[l] for l in letters])

core_lattice = openmc.HexLattice(name="VVER-1200 core")
core_lattice.center = (0.0, 0.0)
core_lattice.pitch = (ASSEMBLY_PITCH,)
core_lattice.orientation = "y"
core_lattice.universes = core_rows
core_lattice.outer = water_assembly_slot

core_outer_r = openmc.model.HexagonalPrism(
    edge_length=8 * ASSEMBLY_PITCH / 3**0.5, orientation="y")  # loosely bounds 8-ring core
baffle_ir = openmc.ZCylinder(r=298.0 / 2.0)          # Louis (2021) Table 1: baffle ID (A8)
baffle_or = openmc.ZCylinder(r=347.0 / 2.0)          # Table 2 / Louis Table 1 (agree): baffle OD
barrel_ir = openmc.ZCylinder(r=349.0 / 2.0)          # Table 2 / Louis Table 1 (agree): barrel ID
barrel_or = openmc.ZCylinder(r=361.0 / 2.0)          # Louis (2021) Table 1: barrel OD (A8)
vessel_ir = openmc.ZCylinder(r=425.0 / 2.0)          # Table 2: vessel inner dia (A8: conflicts w/ Louis's 452 cm)
vessel_or = openmc.ZCylinder(r=464.5 / 2.0, boundary_type="vacuum")  # Table 2 / Louis (agree): vessel outer dia

z_min = openmc.ZPlane(z0=-ACTIVE_HEIGHT / 2.0 - 30.0, boundary_type="vacuum")  # +axial water reflector
z_max = openmc.ZPlane(z0=ACTIVE_HEIGHT / 2.0 + 30.0, boundary_type="vacuum")

core_cell = openmc.Cell(name="core", fill=core_lattice, region=-core_outer_r & +z_min & -z_max)
pre_baffle_water_cell = openmc.Cell(name="core-to-baffle water", fill=water,
                                     region=+core_outer_r & -baffle_ir & +z_min & -z_max)
baffle_cell = openmc.Cell(name="baffle (steel shell)", fill=steel_304,
                           region=+baffle_ir & -baffle_or & +z_min & -z_max)
baffle_barrel_gap_cell = openmc.Cell(name="baffle-barrel water gap", fill=water,
                                      region=+baffle_or & -barrel_ir & +z_min & -z_max)
barrel_cell = openmc.Cell(name="core barrel (steel shell)", fill=steel_304,
                           region=+barrel_ir & -barrel_or & +z_min & -z_max)
downcomer_cell = openmc.Cell(name="downcomer water", fill=water,
                              region=+barrel_or & -vessel_ir & +z_min & -z_max)
vessel_cell = openmc.Cell(name="RPV shell", fill=carbon_steel,
                           region=+vessel_ir & -vessel_or & +z_min & -z_max)

root_universe = openmc.Universe(cells=[core_cell, pre_baffle_water_cell, baffle_cell,
                                        baffle_barrel_gap_cell, barrel_cell,
                                        downcomer_cell, vessel_cell])
geometry = openmc.Geometry(root_universe)
geometry.export_to_xml()

settings = openmc.Settings()
settings.run_mode = "eigenvalue"
settings.particles = 1_000_000          # paper: 10^6 histories/batch
settings.batches = 150
settings.inactive = 50
settings.temperature = {"method": "interpolation"}

lower_left = (-vessel_or.r, -vessel_or.r, -ACTIVE_HEIGHT / 2.0)
upper_right = (vessel_or.r, vessel_or.r, ACTIVE_HEIGHT / 2.0)
uniform_dist = openmc.stats.Box(lower_left, upper_right, only_fissionable=True)
settings.source = openmc.IndependentSource(space=uniform_dist)

settings.export_to_xml()

tallies = openmc.Tallies()

energy_filter = openmc.EnergyFilter([0.0, 0.625, 1.0e5, 1.0e6, 2.0e7])  # thermal/epi/fast bins, Sec 2.2

coarse_mesh = openmc.RegularMesh()
coarse_mesh.dimension = (1, 1, 75)
coarse_mesh.lower_left = lower_left
coarse_mesh.upper_right = upper_right
coarse_mesh_filter = openmc.MeshFilter(coarse_mesh)

power_tally = openmc.Tally(name="core-wide axial power (coarse 1x1x75 mesh)")
power_tally.filters = [coarse_mesh_filter]
power_tally.scores = ["fission-q-recoverable"]
tallies.append(power_tally)

flux_tally = openmc.Tally(name="energy-resolved flux (coarse mesh)")
flux_tally.filters = [coarse_mesh_filter, energy_filter]
flux_tally.scores = ["flux"]
tallies.append(flux_tally)

tallies.export_to_xml()

print("Materials, geometry, and settings XML written for "
      f"VVER-1200 / {FUEL_TYPE} fuel. See module docstring for the full "
      "list of assumptions (A1-A11).")