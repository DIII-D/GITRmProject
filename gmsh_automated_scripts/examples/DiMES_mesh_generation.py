#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on May 30 2026

@author: cappellil
"""
# %%

# x, y, z coordinates are conform with the standard order of cylindrical coordinates (r, phi, z) in the DiMES frame of reference.

from gmsh_automated_scripts.data_structures import *
from gmsh_automated_scripts import build_dimes_domain
import numpy as np
import os

scale = 0.01 # scale factor to convert from cm to m
dimes_location = [148.5, 0., -125.] # DiMES location in the DIII-D frame of reference [cm]

WEST_sample = Rectangle(1.2, 1.2, [-0.6 + dimes_location[0], 0. + dimes_location[1], 0. + dimes_location[2]]).scale_position(scale=scale).scale_size(scale=scale)
W_std_button = Disk(0.3, [0. + dimes_location[0], -1. + dimes_location[1], 0. + dimes_location[2]]).scale_position(scale=scale).scale_size(scale=scale)
W_coating = Annulus(2.1, 2.48, (250, 350), [0. + dimes_location[0], 0. + dimes_location[1], 0. + dimes_location[2]]).scale_position(scale=scale).scale_size(scale=scale)

shapes = [WEST_sample, W_std_button, W_coating]
labels = ["WEST_sample", "W_std_button", "W_coating"]

# DiMES head (and the tile around it) must sit at the same location as the samples
dimes_shape = Disk(2.5, dimes_location).scale_position(scale=scale).scale_size(scale=scale)

L_tile = 8.  # tile side [cm]

# mesh sizes in cm (scaled to m): 2 mm elements, refined to 0.3 mm within 1 mm of the DiMES rim,
# growing back to 2 mm at 5 mm from it
mesh = MeshConfig(rim_size=0.03, rim_dist_min=0.1, rim_dist_max=0.5).scale_parameters(scale=scale)

base_path = os.path.expanduser("~")

objects = build_dimes_domain(
    shapes=shapes,
    dimes_location=dimes_location,
    labels=labels,
    L_tile = L_tile,
    L_frame = L_tile + 4,  # frame around the tile, 2 cm wide on each side
    dimes_shape=dimes_shape,
    mesh=mesh,
    dimes_min_height=0.001,  # lift DiMES 10 um so its side wall never collapses into the tile plane
    rot_axis=[1., 0., 0.],
    angle=np.deg2rad(5),
    GUI_msh=True,
    GUI_geo=False,
    save_output=True,
    save_ply=True,
    save_all=True,
    save_all_without={"all_wo_buffer": ["frame"]},  # everything except the frame (buffer)
    base_path = base_path,
    scale = scale
)
