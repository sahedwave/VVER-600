
import openmc
 
FUEL_TYPE = "UO2"          
BORON_PPM = 600.0          
FUEL_TEMP_K = 900.0        
CLAD_TEMP_K = 600.0
MOD_TEMP_K = 586.7        
 
 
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
 
 
GD2O3_WT_DENSITY = 7.41  
 
 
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
        mat.set_density("atom/cm3", total_fuel) 
 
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
 
PELLET_OD = 0.76        
PELLET_HOLE_OD = 0.12   
CLAD_IR = 0.773 / 2.0
CLAD_OR = 0.91 / 2.0
GUIDE_IR = 1.09 / 2.0
GUIDE_OR = 1.29 / 2.0
INSTR_OR = 1.12 / 2.0   
                        
INSTR_IR = INSTR_OR - 0.09 
PIN_PITCH = 1.275       
ASSEMBLY_PITCH = 23.51  
ACTIVE_HEIGHT = 375.0   
 
 
def build_fuel_pin_universe(fuel_mat, name):
   
    hole = openmc.ZCylinder(r=PELLET_HOLE_OD / 2.0)
    pellet_or = openmc.ZCylinder(r=PELLET_OD / 2.0)
    clad_ir = openmc.ZCylinder(r=CLAD_IR)
    clad_or = openmc.ZCylinder(r=CLAD_OR)
 
    hole_cell = openmc.Cell(fill=None, region=-hole)   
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
 
 
def symmetric_offsets(ring_number, count):
   
    size = hex_ring_size(ring_number)
    if count == 0:
        return set()
    if count % 6 == 0 and ring_number > 0:
        per_sector = count // 6
        sector_len = ring_number
        offsets = set()
        for s in range(6):
            base = s * sector_len
            for k in range(per_sector):
                idx = int(base + (k + 0.5) * sector_len / per_sector) % size
                offsets.add(idx)
        return offsets
    step = size / count
    return set(int(round(i * step)) % size for i in range(count))
 
 
 def build_assembly_universe(name, driver_pin_u, gd_pin_u=None, n_gd=0):
 
    NUM_RINGS = 11 
 
    guide_positions = {(4, i) for i in symmetric_offsets(4, 6)} | \
                       {(7, i) for i in symmetric_offsets(7, 12)}
    gd_positions = set()
    if n_gd:
        
        gd_positions = {(6, i) for i in symmetric_offsets(6, n_gd)}
 
    def ring_fn(ring_number, index):
        if ring_number == 0:
            return instr_tube_u
        if (ring_number, index) in guide_positions:
            return guide_tube_u
        if (ring_number, index) in gd_positions:
            return gd_pin_u
        return driver_pin_u
 
    lat = openmc.HexLattice(name=name)
    lat.center = (0.0, 0.0)
    lat.pitch = (PIN_PITCH,)
    lat.orientation = "y"
    lat.universes = build_hex_universes(NUM_RINGS, ring_fn)
    lat.outer = water_hole_u   
 
    hex_bound = openmc.model.HexagonalPrism(edge_length=ASSEMBLY_PITCH / 3**0.5,
                                             orientation="y", boundary_type="transmission")
    asm_cell = openmc.Cell(fill=lat, region=hex_bound)
    u = openmc.Universe(name=name)
    u.add_cell(asm_cell)
    return u
 
 
assembly_Z13 = build_assembly_universe("Z13", pin_13)
assembly_Z24 = build_assembly_universe("Z24", pin_24)
assembly_Z40 = build_assembly_universe("Z40", pin_40)
assembly_Z33Z9 = build_assembly_universe("Z33Z9", pin_33, pin_gd_z33z9, n_gd=9)
assembly_Z44B2 = build_assembly_universe("Z44B2", pin_44, pin_gd_z44b2, n_gd=12)
assembly_Z33Z2 = build_assembly_universe("Z33Z2", pin_33, pin_gd_z33z2, n_gd=12)
 
water_assembly_slot = openmc.Universe(name="non-core water slot")
water_assembly_slot.add_cell(openmc.Cell(fill=water))
 
ASSEMBLY_TYPE_COUNTS = [
    ("Z13", 48, assembly_Z13),
    ("Z24", 42, assembly_Z24),
    ("Z40", 12, assembly_Z40),
    ("Z33Z9", 24, assembly_Z33Z9),
    ("Z44B2", 24, assembly_Z44B2),
    ("Z33Z2", 13, assembly_Z33Z2),
]   
 
 
 def build_core_type_list():
    
    NUM_RINGS = 8  
    outer_ring = NUM_RINGS - 1  
    corner_offsets = {int(k * outer_ring) % hex_ring_size(outer_ring) for k in range(6)}
 
    ordered_positions = []
    for ring_number in range(outer_ring, -1, -1):
        size = hex_ring_size(ring_number)
        for i in range(size):
            if ring_number == outer_ring and i in corner_offsets:
                continue
            ordered_positions.append((ring_number, i))
    assert len(ordered_positions) == 163
 
 
    fill_queue = []
    for type_name, count, _u in [
        ("Z13", 48, assembly_Z13), ("Z24", 42, assembly_Z24),
        ("Z33Z9", 24, assembly_Z33Z9), ("Z44B2", 24, assembly_Z44B2),
        ("Z33Z2", 13, assembly_Z33Z2), ("Z40", 12, assembly_Z40),
    ]:
        u = {"Z13": assembly_Z13, "Z24": assembly_Z24, "Z33Z9": assembly_Z33Z9,
             "Z44B2": assembly_Z44B2, "Z33Z2": assembly_Z33Z2, "Z40": assembly_Z40}[type_name]
        fill_queue.extend([u] * count)
    assert len(fill_queue) == 163
 
    return {pos: fill_queue[n] for n, pos in enumerate(ordered_positions)}
 
 
core_map = build_core_type_list()
core_ring_fn = lambda r, i: core_map.get((r, i), water_assembly_slot)
 
core_lattice = openmc.HexLattice(name="VVER-1200 core")
core_lattice.center = (0.0, 0.0)
core_lattice.pitch = (ASSEMBLY_PITCH,)
core_lattice.orientation = "y"
core_lattice.universes = build_hex_universes(8, core_ring_fn)
core_lattice.outer = water_assembly_slot
 

core_outer_r = openmc.model.HexagonalPrism( edge_length=8 * ASSEMBLY_PITCH / 3**0.5, orientation="y") 
baffle_or = openmc.ZCylinder(r=347.0 / 2.0)        
barrel_ir = openmc.ZCylinder(r=349.0 / 2.0)         
vessel_ir = openmc.ZCylinder(r=425.0 / 2.0)       
vessel_or = openmc.ZCylinder(r=464.5 / 2.0, boundary_type="vacuum") 
 
z_min = openmc.ZPlane(z0=-ACTIVE_HEIGHT / 2.0 - 30.0, boundary_type="vacuum")  
z_max = openmc.ZPlane(z0=ACTIVE_HEIGHT / 2.0 + 30.0, boundary_type="vacuum")
 
core_cell = openmc.Cell(name="core", fill=core_lattice, region=-core_outer_r & +z_min & -z_max)
baffle_cell = openmc.Cell(name="baffle+downcomer water", fill=water,
                           region=+core_outer_r & -baffle_or & +z_min & -z_max)
barrel_cell = openmc.Cell(name="core barrel", fill=steel_304,
                           region=+baffle_or & -barrel_ir & +z_min & -z_max)
downcomer_cell = openmc.Cell(name="downcomer water", fill=water,
                              region=+barrel_ir & -vessel_ir & +z_min & -z_max)
vessel_cell = openmc.Cell(name="RPV shell", fill=carbon_steel,
                           region=+vessel_ir & -vessel_or & +z_min & -z_max)
 
root_universe = openmc.Universe(cells=[core_cell, baffle_cell, barrel_cell,
                                        downcomer_cell, vessel_cell])
geometry = openmc.Geometry(root_universe)
geometry.export_to_xml()
 
 
settings = openmc.Settings()
settings.run_mode = "eigenvalue"
settings.particles = 1_000_000      
settings.batches = 150
settings.inactive = 50
settings.temperature = {"method": "interpolation"}
 
lower_left = (-vessel_or.r, -vessel_or.r, -ACTIVE_HEIGHT / 2.0)
upper_right = (vessel_or.r, vessel_or.r, ACTIVE_HEIGHT / 2.0)
uniform_dist = openmc.stats.Box(lower_left, upper_right, only_fissionable=True)
settings.source = openmc.IndependentSource(space=uniform_dist)
 
settings.export_to_xml()
 

 
print("Materials, geometry, and settings XML written for "
      f"VVER-1200 / {FUEL_TYPE} fuel. See module docstring for the full "
      "list of assumptions (A1-A11).")
 
