"""Evaluate the Fig. 3 functions from the public source ZIP."""
import ast
from pathlib import Path
import sys
from zipfile import ZipFile

import numpy as np

with ZipFile(sys.argv[1]) as source:
    code = source.read("Data Upload/code/figure_3_contour.py").decode()
names = {"B_array", "beta_function", "F_array", "a_max_function",
         "U_eff_function", "temp_increase"}
functions = [node for node in ast.parse(code).body
             if isinstance(node, ast.FunctionDef) and node.name in names]
assert {node.name for node in functions} == names
ns = dict(np=np, tau=2*np.pi, hbar=1.054e-34, kb=1.38e-23, c=2.997e8,
          muB=9.27401e-28, m_Yb=174*1.660539e-27, gamma=2*np.pi*29.13e6,
          gamma_es=3e7, k=2*np.pi*100*25068.222,
          k_es=2*np.pi*100*(34350.65-25068.222))
exec(compile(ast.Module(body=functions, type_ignores=[]), "archived_fig3", "exec"), ns)
rows = []
for power in np.logspace(-4, 2):
    for waist in .01*np.logspace(-1.5, .5):
        p, w, delta = power, waist, 10*ns["gamma_es"]
        rows.append((p, w, ns["beta_function"](p,w,delta)/100,
                     ns["a_max_function"](p,w,delta),
                     1e3*ns["U_eff_function"](p,w,delta),
                     1e3*ns["temp_increase"](p,w,delta)))
np.savetxt(Path(__file__).with_name("archive_grid.csv"), rows, delimiter=",",
           header="power_W,waist_m,beta_G_cm,acceleration_m_s2,depth_mK,heating_mK",
           comments="", fmt="%.16g")
