"""Evaluate the archived instantaneous rate functions at a fixed test point."""
import ast
import pickle
from pathlib import Path
import sys
from zipfile import ZipFile

import numpy as np

root = Path(__file__).parent
with ZipFile(sys.argv[1]) as archive:
    script = archive.read("Data Upload/code/simulation_functions_bare.py").decode()
    params = pickle.loads(archive.read("Data Upload/code/data/parametersoot_sim_delta_t_full.pkl"))
    mot = pickle.loads(archive.read("Data Upload/code/data/parametersmot_sim.pkl"))
m, hbar, mu = 171*1.67e-27, 1.054e-34, 9.27e-24
kg = 2*np.pi/399e-9
env = dict(np=np, jit=lambda f:f, NDArray=np.ndarray, Dict=dict,
           gamma_ge=1.76e8, gamma_es=3e7, k_ge=kg, gF_e=1., mu=mu,
           hbar=hbar, k_es=2*np.pi/1077e-9)
needed = {"shift_B_concurrent", "shift_scattering_rate_concurrent", "effective_B",
          "sat_params", "sublevel_coefficients", "scattering_rate_partial",
          "cooling_scattering_rate"}
funs = [f for f in ast.parse(script).body if isinstance(f,ast.FunctionDef) and f.name in needed]
assert {f.name for f in funs} == needed
exec(compile(ast.Module(body=funs,type_ignores=[]),"archived_rates","exec"),env)
pos, vel = np.array([50e-6,-100e-6,75e-6]), np.array([.1,-.05,.2])
p = params["100"]
rows = []
for q in range(4):
    shift, cool = p["shift"], p["cooling"]
    t = (q+.5)*shift["delta_t"]
    rate, sat = env["cooling_scattering_rate"](t,pos,vel,p["dBdr"],shift,cool)
    aux = env["shift_scattering_rate_concurrent"](t,pos,sat/(2*(2+sat)),shift)
    rows.append((q+1,*(hbar*kg/m*(rate@cool["k_hat"])),aux))
# The archived MOT call lacks a no-quad guard. Supply zero auxiliary field to the reference rate.
env["shift_B_concurrent"] = lambda t,r,shift: np.zeros(3)
rate, _ = env["cooling_scattering_rate"](0,pos,vel,mot["dBdr"],mot["shift"],mot["cooling"])
rows.append((-1,*(hbar*kg/m*(rate@mot["cooling"]["k_hat"])),0))
np.savetxt(root/"archive_fixed_point.csv",rows,delimiter=",",
           header="phase,ax_m_s2,ay_m_s2,az_m_s2,aux_Hz",comments="")
