#!/usr/bin/env python3
"""Area-average macro temperature and inward normal flux on all RVE faces."""
from __future__ import annotations

import numpy as np

from rve_boundary_mapping import bilinear_sample_history

RVE_FACES = ("x_low", "x_high", "y_low", "y_high", "z_low", "z_high")


def area_average_face_history(r_centers_m, z_centers_m, field_history,
                              center_r_m, center_z_m, edge_m, face,
                              quadrature_order=8):
    """Integrate an RVE square-face scalar using 2-D Gauss quadrature.

    Local x is radial, local y is circumferential, and local z is axial.
    Axisymmetric samples use r=sqrt((r0+x)^2+y^2) for all face orientations.
    """
    if face not in RVE_FACES or edge_m <= 0.0 or quadrature_order < 2:
        raise ValueError("invalid RVE face quadrature request")
    history = np.asarray(field_history, dtype=float)
    nodes, weights = np.polynomial.legendre.leggauss(quadrature_order)
    offsets = 0.5*edge_m*nodes
    w = 0.5*weights
    result = np.zeros(history.shape[0], dtype=float)
    sign = 1.0 if face.endswith("high") else -1.0
    if face[0] == "z":
        z = center_z_m+sign*0.5*edge_m
        points = ((np.sqrt((center_r_m+x)**2+y**2), z, w[i]*w[j])
                  for i,x in enumerate(offsets) for j,y in enumerate(offsets))
    elif face[0] == "x":
        x = sign*0.5*edge_m
        points = ((np.sqrt((center_r_m+x)**2+y**2), center_z_m+z, w[i]*w[j])
                  for i,y in enumerate(offsets) for j,z in enumerate(offsets))
    else:
        y = sign*0.5*edge_m
        points = ((np.sqrt((center_r_m+x)**2+y**2), center_z_m+z, w[i]*w[j])
                  for i,x in enumerate(offsets) for j,z in enumerate(offsets))
    for r, z, weight in points:
        result += weight*bilinear_sample_history(r_centers_m,z_centers_m,history,r,z)
    return result


def map_macro_faces(r_centers_m,z_centers_m,temperature_history_K,
                    radial_heat_flux_history_W_m2,axial_heat_flux_history_W_m2,
                    center_r_m,center_z_m,edge_m,quadrature_order=8):
    """Map face values.  Flux is diagnostic; select one BC mode downstream."""
    temp, qr, qz = (np.asarray(temperature_history_K,float),
                    np.asarray(radial_heat_flux_history_W_m2,float),
                    np.asarray(axial_heat_flux_history_W_m2,float))
    if temp.shape != qr.shape or temp.shape != qz.shape:
        raise ValueError("macro T/qr/qz fields must share [time,r,z] shape")
    t_faces, q_faces = {}, {}
    for face in RVE_FACES:
        t_faces[face] = area_average_face_history(r_centers_m,z_centers_m,temp,
            center_r_m,center_z_m,edge_m,face,quadrature_order)
        if face[0] == "x":
            q = area_average_face_history(r_centers_m,z_centers_m,qr,
                center_r_m,center_z_m,edge_m,face,quadrature_order)
            q_faces[face] = q if face == "x_low" else -q
        elif face[0] == "z":
            q = area_average_face_history(r_centers_m,z_centers_m,qz,
                center_r_m,center_z_m,edge_m,face,quadrature_order)
            q_faces[face] = q if face == "z_low" else -q
        else:
            # Axisymmetry implies zero macroscopic circumferential heat flux.
            q_faces[face] = np.zeros(temp.shape[0], dtype=float)
    return t_faces, q_faces
