#!/usr/bin/env python3
"""
Seven samples on a flat DiMES head (dimes tilt angle = 0): one at the centre and six on
a 1 cm ring, all within the 2.5 cm DiMES disk. The three top samples are angled, the rest flush disks.
Run from the repo root:  python -m examples.angled_samples_flat_dimes
"""

import math
from gmsh_automated_scripts.data_structures import AngledSample, Disk, MeshConfig
from gmsh_automated_scripts import build_dimes_domain

scale = 0.01  # cm -> m
dimes_location = [148.5, 0., -125.] # DiMES location in the DIII-D frame of reference [cm]

# Sample geometry
sample_r      = 0.3   # cm
sample_height = 0.001 # cm
sample_angle  = math.radians(10)
sample_z_cut  = 0.025 # cm  (must be < 2 * r * tan(angle) ≈ 0.106 cm)

L_tile = 8.  # tile side [cm]

# Samples placed at (dx, dy) cm from the DiMES centre, converted to m
x0, y0, z0 = dimes_location

def angled(dx, dy):
    return AngledSample(center=[x0 + dx, y0 + dy, z0], r=sample_r, height=sample_height,
                        angle=sample_angle, z_cut=sample_z_cut).scale_position(scale).scale_size(scale)

def disk(dx, dy):
    return Disk(sample_r, [x0 + dx, y0 + dy, z0]).scale_position(scale).scale_size(scale)

c30, s30 = math.cos(math.radians(30)), math.sin(math.radians(30))
samples = {
    "sample_top_left":     angled(-c30,  s30),
    "sample_top":          angled( 0.,   1. ),
    "sample_top_right":    angled( c30,  s30),
    "sample_centre":       disk(   0.,   0. ),
    "sample_bottom_left":  disk(  -c30, -s30),
    "sample_bottom":       disk(   0.,  -1. ),
    "sample_bottom_right": disk(   c30, -s30),
}
labels = list(samples)
shapes = list(samples.values())

mesh = MeshConfig().scale_parameters(scale)

objects = build_dimes_domain(
    shapes=shapes,
    labels=labels,
    dimes_location=dimes_location,
    L_tile = L_tile,
    L_frame = L_tile + 4,  # frame around the tile, 2 cm wide on each side
    angle=0.,           # flat DiMES head
    mesh=mesh,
    GUI_geo=True,
    GUI_msh=True,
    scale=scale,
)

for obj in objects:
    print(f"{obj.label:20s}  surface_tag={obj.surface_tag}")
