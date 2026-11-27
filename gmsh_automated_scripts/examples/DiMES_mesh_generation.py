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

L_tile = 10.  # tile side [cm]

base_path = os.path.expanduser("~")

objects = build_dimes_domain(
    shapes=shapes,
    dimes_location=dimes_location,
    labels=labels,
    L_tile = L_tile,
    L_frame = L_tile + 2,  # frame around the tile, 1 cm wide on each side
    dimes_shape=dimes_shape,
    rot_axis=[1., 0., 0.],
    angle=np.deg2rad(5),
    GUI_msh=True,
    GUI_geo=False,
    save_output=True,
    save_ply=True,
    save_all=True,
    base_path = base_path,
    scale = scale
)
